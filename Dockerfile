# Lumen for a shared server: the app with all its examples, and the Python package.
#   docker build -t lumen .
#   docker run --rm -p 8080:8080 lumen                                      the app at http://localhost:8080
#   docker run --rm -v "$PWD":/data lumen run section.h5ad results          a whole analysis without a screen
FROM python:3.12-slim
LABEL org.opencontainers.image.source="https://github.com/lumen-omics/lumen-omics.github.io" org.opencontainers.image.licenses="MIT" org.opencontainers.image.description="Spatial omics analysis. Research use only, not for clinical use."
COPY pyproject.toml README.md LICENSE THIRD_PARTY.md /opt/lumen/
COPY lumen /opt/lumen/lumen
RUN pip install --no-cache-dir -e "/opt/lumen[images]" && useradd --create-home lumen && mkdir -p /data && chown lumen /data
ENV PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=/tmp
USER lumen
WORKDIR /data
EXPOSE 8080
ENTRYPOINT ["lumen"]
CMD ["serve", "--host", "0.0.0.0"]
