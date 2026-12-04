FROM ghcr.io/astral-sh/uv:python3.10-bookworm-slim

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/opt/venv \
    PATH="/opt/venv/bin:$PATH"

WORKDIR /app

# .python-version (an exact pyenv pin) is deliberately not copied: the image's
# Python 3.10 satisfies requires-python, so uv won't download another interpreter.
COPY pyproject.toml uv.lock ./
RUN uv sync --locked --no-install-project

COPY src ./src
WORKDIR /app/src

EXPOSE 8888

# Password: rhinos
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", \
     "--PasswordIdentityProvider.hashed_password=sha1:97756b342378:9974c5dda1cdb015077383fde55f0f8bd4b44621"]
