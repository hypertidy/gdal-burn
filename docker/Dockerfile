# gdal-burn images.
#   docker build -f docker/Dockerfile --target plugin -t gdal-burn .
#   docker build -f docker/Dockerfile --target lab -t gdal-burn-lab .
ARG GDAL_IMAGE=ghcr.io/osgeo/gdal:ubuntu-full-latest

FROM ${GDAL_IMAGE} AS build
RUN apt-get update \
 && apt-get install -y --no-install-recommends build-essential cmake ninja-build git ca-certificates \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
RUN cmake -S . -B /build -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=/opt/gdal-burn -DGDAL_BURN_PLUGIN_DIR=plugins \
 && cmake --build /build \
 && GDAL_DRIVER_PATH=/build ctest --test-dir /build --output-on-failure \
 && cmake --install /build --component plugin

# The plugin on top of the stock GDAL image, nothing else.
FROM ${GDAL_IMAGE} AS plugin
COPY --from=build /opt/gdal-burn /opt/gdal-burn
ENV GDAL_DRIVER_PATH=/opt/gdal-burn/plugins
CMD ["gdal", "driver", "burn", "--help"]

# Lab: the plugin plus the tools for experiments and differential tests.
# GEOS main, exactextract, the Rust crate and the R and Python packages are
# added here as the Stage 0 harness grows.
FROM plugin AS lab
RUN apt-get update \
 && apt-get install -y --no-install-recommends build-essential cmake ninja-build git \
      python3-pip python3-venv curl ca-certificates \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /work
