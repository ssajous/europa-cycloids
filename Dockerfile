# The Rust toolchain comes from the official image. It builds the cycloid_core extension in ./rust.
FROM rust:1-slim-bookworm AS rust

FROM ghcr.io/astral-sh/uv:python3.10-bookworm-slim

# The toolchain stays in the image. uv treats the extension like any other package of the environment, so
# `uv sync` and `uv add` inside a container need to be able to rebuild it.
COPY --from=rust /usr/local/rustup /usr/local/rustup
COPY --from=rust /usr/local/cargo /usr/local/cargo

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/opt/venv \
    RUSTUP_HOME=/usr/local/rustup \
    CARGO_HOME=/usr/local/cargo \
    PATH="/opt/venv/bin:/usr/local/cargo/bin:$PATH"

# rustc needs a C linker
RUN apt-get update \
    && apt-get install -y --no-install-recommends gcc libc6-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# .python-version (an exact pyenv pin) is deliberately not copied: the image's
# Python 3.10 satisfies requires-python, so uv won't download another interpreter.
COPY pyproject.toml uv.lock ./

# The Python packages go in a layer of their own, so that an edit under rust/ only recompiles the extension.
# uv needs the extension's pyproject.toml to check the lock file even when it does not install it.
# uv's download cache and the Rust build folder are not needed once the packages are installed.
COPY rust/pyproject.toml ./rust/pyproject.toml
RUN uv sync --locked --no-install-project --no-install-package cycloid-core \
    && uv cache clean

COPY rust ./rust
RUN uv sync --locked --no-install-project \
    && uv cache clean \
    && rm -rf rust/target "$CARGO_HOME/registry"

COPY src ./src
WORKDIR /app/src

EXPOSE 8888

# Password: rhinos
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", \
     "--PasswordIdentityProvider.hashed_password=sha1:97756b342378:9974c5dda1cdb015077383fde55f0f8bd4b44621"]
