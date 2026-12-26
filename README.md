# gdal-burn

A GDAL plugin for sparse rasterization with
[controlledburn](https://github.com/hypertidy/controlledburn): burn polygons,
lines and points onto a grid as tables of runs and boundary cells, with exact
coverage fractions, and turn them into rasters only when needed.

One of the [gdal-plugins](https://github.com/mdsumner/osgeo-upstream/tree/main/gdal-plugins) family.

Status: working draft (Stage 2 of the
[plan](https://claude.ai/artifact/RzMwwYBtEGWY3J9mNZYG9P), started early).
The format is a draft ([FORMAT.md](FORMAT.md)) and will change before 1.0.

## What works

- `gdal driver burn create`: burn the features of a vector layer onto a grid
  given by `--like <raster>` or `--extent` and `--size`, in `coverage` or
  `approx` mode, on all cores. Any GDAL geotransform: north-up grids are
  burned in grid coordinates, rotated and south-up ones in index space.
  Options: `--layout runs-edges|stretches`, `--tile-size` (default 512,512),
  `--id-type int32|int64`, `--where`, `--table-format`.
- Two layouts for the polygon tables, the same matrix either way:
  controlledburn's runs and edges, and burnscars' stretches (a CSR list of
  runs and blocks per feature and row). See [FORMAT.md](FORMAT.md).
- Tiles: records are grouped and sorted by tile, with a `tiles` table of
  counts, so a reader fetches one tile without touching the rest.
- `gdal driver burn convert`: re-encode a burn in another layout, tiling,
  id type or table format. Lossless: runs-edges to stretches and back gives
  the same tables, and so does stretches to runs-edges and back.
- `gdal driver burn info`: the manifest and record counts as JSON.
- `gdal driver burn materialize`: write a burn as a raster of summed
  coverage, polygon record count, largest feature id, summed line length or
  point count.
- `gdal driver burn zonal`: coverage-weighted count, weight, sum, mean,
  standard deviation, min and max per feature, for one or more bands
  (`-b 1 -b 2`), to any OGR table format. A raster that is not on the
  burn's grid is warped onto it on the fly (`--resampling`, default
  `near`). Interior runs cost O(1) each through per-row prefix sums.
- The BURN driver opens a burn directory as a one-band raster, so
  `gdalinfo`, `gdal_translate`, `gdalwarp` and friends read it directly.
  Open option `VALUE=coverage|count|id|length|points`. Blocks are tiles and
  are computed from that tile's records only; `GetDataCoverageStatus`
  reports empty tiles, so `gdal_translate -co SPARSE_OK=TRUE` skips them.
- The same driver opens a burn as a vector dataset whose layers are the
  tables, so `ogrinfo` lists them and Python or R get each table as an
  Arrow stream through OGR.

```sh
gdal driver burn create polygons.gpkg out.burn --like dem.tif
gdal driver burn create polygons.gpkg st.burn --like dem.tif --layout stretches
gdal driver burn info st.burn
gdal driver burn convert st.burn re.burn --layout runs-edges --tile-size 1024,1024
gdal driver burn materialize out.burn coverage.tif
gdal_translate -oo VALUE=id out.burn ids.tif
gdal driver burn zonal out.burn dem.tif dem_by_polygon.parquet
gdal driver burn zonal out.burn other_grid.tif stats.csv -b 1 -b 2 --resampling bilinear
```

From Python (any GDAL with the plugin on `GDAL_DRIVER_PATH`):

```python
from osgeo import gdal
import pyarrow as pa

gdal.UseExceptions()
ds = gdal.OpenEx("st.burn", gdal.OF_VECTOR)
stretches = pa.table(ds.GetLayerByName("stretches"))
coverage = gdal.Open("st.burn").ReadAsArray()
```

On a test burn of 20,000 overlapping polygons on a 20,000 x 20,000 grid
(74 million runs and edges, 418 MB of Parquet), one 512 x 512 window reads
in 0.3 s, `zonal` over the whole burn takes 10 s and a full `materialize`
to a tiled, deflated GeoTIFF 18 s, on 4 cores.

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

- Weighted quantiles and mode in `zonal` (they need each feature's values,
  not running sums).
- A Parquet list column for stretch weights, and Hive-style partitioning
  by tile, as options.
- Rectilinear and curvilinear grids.
- The lab image: GEOS main, exactextract, the controlledburn Rust crate and
  burnscars, and the November experiments as a differential harness.

## Provenance

This repository was written with Claude (an LLM), directed and reviewed by
Michael Sumner. It is not part of GDAL. GDAL's policy on AI tools (RFC 111)
means that nothing here is submitted to GDAL as it stands; any upstream work
is written separately by a person.

Apache License 2.0; see `LICENSE` and `NOTICE`.
