# gdal-burn

A GDAL plugin for sparse rasterization with
[controlledburn](https://github.com/hypertidy/controlledburn): burn polygons,
lines and points onto a grid as tables of runs and boundary cells, with exact
coverage fractions, and turn them into rasters only when needed.

Status: scaffold (Stage 2 of the
[plan](https://claude.ai/artifact/RzMwwYBtEGWY3J9mNZYG9P), started early).
Formats and commands will change.

## What works

- `gdal driver burn create`: burn the features of a vector layer onto a grid
  given by `--like <raster>` or `--extent` and `--size`, in `coverage` or
  `approx` mode, on all cores. Writes a burn directory: one table each for
  runs, edges, lines, points, notes and features (Parquet when GDAL has the
  Parquet driver, else CSV, or `--table-format`), plus `manifest.json` with the
  grid and burn options.
- `gdal driver burn materialize`: write a burn as a raster of summed coverage,
  feature count, or last feature id.
- `gdal driver burn zonal`: coverage-weighted weight, sum, mean, min and max
  of a raster on the burn's grid, per feature, to CSV or Parquet. Each row
  of the raster is read once, and only where the burn has records.
- The BURN raster driver opens a burn directory as a one-band raster, so
  `gdalinfo`, `gdal_translate`, `gdalwarp` and friends read it directly.
  Open option `VALUE=coverage|count|id`. Values are computed per block from
  the tables, and `GetDataCoverageStatus` reports empty blocks, so
  `gdal_translate -co SPARSE_OK=TRUE` skips them.

```sh
gdal driver burn create polygons.gpkg out.burn --like dem.tif
gdal driver burn materialize out.burn coverage.tif
gdal_translate -oo VALUE=id out.burn ids.tif
gdal driver burn zonal out.burn dem.tif dem_by_polygon.parquet
```

## Build

Needs GDAL 3.12 or later (for the `gdal` command's driver algorithms) and a
C++17 compiler. The controlledburn C++ core is fetched at configure time, at
the commit pinned in `CMakeLists.txt`; pass
`-DCONTROLLEDBURN_SOURCE_DIR=/path/to/controlledburn` to use a local checkout.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
export GDAL_DRIVER_PATH=$PWD/build:$(gdal-config --plugindir)
gdal driver burn --help
```

Setting `GDAL_DRIVER_PATH` replaces GDAL's default plugin directory, so
keep that directory in the list (as above) or drivers such as Parquet
disappear.

With conda-forge: `libgdal-core cmake ninja cxx-compiler` is enough to build
and test. Add `libgdal-arrow-parquet` for Parquet tables.

Docker:

```sh
docker build -f docker/Dockerfile --target plugin -t gdal-burn .
docker run --rm -v $PWD:/data gdal-burn gdal driver burn create /data/in.gpkg /data/out.burn --like /data/grid.tif
```

## Next

- Raster reads that fetch only the row groups a block needs; the driver
  reads all tables at open for now.
- Arrow C Data Interface out of the burn (`ArrowArrayStream` per table) for
  Python and R. Tables are already written as Arrow batches.
- Zonal on rasters that are not on the burn's grid, and more statistics
  (quantiles, mode, weighted variance).
- Rotated, rectilinear and curvilinear grids through index space.
- The lab image: GEOS main, exactextract, the controlledburn Rust crate, and
  the November experiments as a differential harness.

## Provenance

This repository was written with Claude (an LLM), directed and reviewed by
Michael Sumner. It is not part of GDAL. GDAL's policy on AI tools (RFC 111)
means that nothing here is submitted to GDAL as it stands; any upstream work
is written separately by a person.

Apache License 2.0; see `LICENSE` and `NOTICE`.
