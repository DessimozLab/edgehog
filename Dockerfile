ARG PYTHON_VERSION=3.14

FROM python:${PYTHON_VERSION}-slim AS builder
COPY --from=ghcr.io/astral-sh/uv:0.13.17 /uv /bin/uv

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never

WORKDIR /app

# ete4 is only distributed as source and needs a C compiler to build
RUN apt-get update && apt-get install -y --no-install-recommends gcc libc6-dev && rm -rf /var/lib/apt/lists/*

# install dependencies first so they are cached independently of source changes;
# the oma extra (pyoma, pytables) enables --hdf5 and --out-format HDF5
COPY pyproject.toml uv.lock README.md LICENSE.txt ./
RUN --mount=type=cache,target=/root/.cache/uv uv sync --locked --no-dev --extra oma --no-install-project

COPY edgehog ./edgehog
RUN --mount=type=cache,target=/root/.cache/uv uv sync --locked --no-dev --extra oma --no-editable


FROM python:${PYTHON_VERSION}-slim AS runtime
WORKDIR /app

ENV VIRTUAL_ENV=/app/.venv \
    PATH="/app/.venv/bin:$PATH"

COPY --from=builder ${VIRTUAL_ENV} ${VIRTUAL_ENV}

ENTRYPOINT ["edgehog"]
