FROM ghcr.io/astral-sh/uv:0.12.17-python3.13-trixie-slim@sha256:5b7499c3e4048c8f9afcca908c2f2c486923cd441b857976fb6a871e6a090737

WORKDIR /app
ENV UV_PYTHON_DOWNLOADS=never UV_LINK_MODE=copy
COPY pyproject.toml README.md LICENSE NOTICE ./
COPY LICENSES/ LICENSES/
COPY src/ src/
RUN uv sync --no-cache --no-editable --group dev --extra cli --extra frame --extra duckdb

COPY tests/ tests/
COPY docs/ docs/
ARG REVISION
LABEL org.opencontainers.image.title="protein-fasta" \
      org.opencontainers.image.description="Protein FASTA digestion and ProForma precursor inventories" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.url="https://github.com/anndata-omics-bridge/protein-fasta" \
      org.opencontainers.image.source="https://github.com/anndata-omics-bridge/protein-fasta" \
      org.opencontainers.image.version="$REVISION" \
      org.opencontainers.image.revision="$REVISION"
ENV PATH="/app/.venv/bin:$PATH" HOME=/tmp PYTHONDONTWRITEBYTECODE=1 \
    COVERAGE_FILE=/tmp/.coverage UV_OFFLINE=1
USER 65532:65532
CMD ["protein-fasta", "--help"]
