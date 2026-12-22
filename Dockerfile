FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

COPY pyproject.toml README.md LICENSE MANIFEST.in ./
COPY src/ ./src/

RUN python -m pip install --upgrade pip \
    && python -m pip install . \
    && python -m pip check

WORKDIR /work

CMD ["gordian-score", "--help"]