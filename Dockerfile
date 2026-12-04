# The Rust toolchain comes from the official image; it is only needed to build the extension in ./rust.
FROM rust:1-slim-bookworm AS rust

# --- Build stage: the Python environment, including the cycloid_core extension compiled from ./rust ---
FROM ghcr.io/astral-sh/uv:python3.10-bookworm-slim AS build

COPY --from=rust /usr/local/rustup /usr/local/rustup
COPY --from=rust /usr/local/cargo /usr/local/cargo

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/opt/venv \
    RUSTUP_HOME=/usr/local/rustup \
    CARGO_HOME=/usr/local/cargo \
    PATH="/usr/local/cargo/bin:$PATH"

# rustc needs a C linker
RUN apt-get update \
    && apt-get install -y --no-install-recommends gcc libc6-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# .python-version (an exact pyenv pin) is deliberately not copied: the image's
# Python 3.10 satisfies requires-python, so uv won't download another interpreter.
COPY pyproject.toml uv.lock ./
COPY rust ./rust
RUN uv sync --locked --no-install-project

# --- Runtime image: the finished environment without the Rust toolchain ---
FROM ghcr.io/astral-sh/uv:python3.10-bookworm-slim

ENV UV_PROJECT_ENVIRONMENT=/opt/venv \
    PATH="/opt/venv/bin:$PATH"

COPY --from=build /opt/venv /opt/venv

WORKDIR /app
COPY pyproject.toml uv.lock ./
COPY src ./src
WORKDIR /app/src

EXPOSE 8888

# Password: rhinos
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", \
     "--PasswordIdentityProvider.hashed_password=sha1:97756b342378:9974c5dda1cdb015077383fde55f0f8bd4b44621"]
