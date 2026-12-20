# Burn format 0.1 (draft)

A burn is the sparse result of rasterizing features onto a grid: for every
feature, the cells it touches and a weight per cell (the covered fraction
of the cell for polygons, the length in the cell for lines, 1 for points).
As a matrix it is `W[feature, cell]`, and coverage-weighted zonal statistics
of a raster `v` are `(W v) / (W 1)`.

A burn is a directory:

```
example.burn/
  manifest.json
  tiles.parquet
  runs.parquet  edges.parquet        (layout runs-edges)
  stretches.parquet  weights.parquet (layout stretches)
  lines.parquet  points.parquet
  features.parquet  notes.parquet
```

Tables are written with any OGR driver; Parquet is the default, CSV (with
a `.csvt` for the column types) where GDAL has no Parquet driver. The
manifest names each table's file.

This is a draft. It will change before 1.0, and readers check
`burn_format`.

## Grid

The grid is a GDAL grid: `XSIZE` columns, `YSIZE` rows and a six-value
GDAL geotransform, so cell `(row, col)` covers the pixel square whose top
left corner is at `GT[0] + col*GT[1] + row*GT[2]`,
`GT[3] + col*GT[4] + row*GT[5]`. Rows and columns are 0-based whole-grid
indices, and every `col_end` is exclusive.

A north-up grid (`GT[2] = GT[4] = 0`, `GT[1] > 0`, `GT[5] < 0`) is burned in
grid coordinates (`burn_space: "grid"`). Any other geotransform (rotated,
sheared, south-up) is burned in index space (`burn_space: "index"`): each
geometry is mapped by the inverse geotransform to (column, line). Coverage
fractions are ratios of areas, which an affine map keeps, so they are
exact either way; line lengths in index space are in cell units.

## Tiles

Cells are grouped in tiles of `TILE_XSIZE` by `TILE_YSIZE` cells, numbered
row-major from the top left: tile `t` = `(row / TILE_YSIZE) * ntx +
col / TILE_XSIZE`, where `ntx = ceil(XSIZE / TILE_XSIZE)`. Every record lies
in one tile (runs are split at tile column boundaries), and every table is
sorted by tile first, so a tile's records are one contiguous range of each
table. One tile for the whole grid is allowed.

The `tiles` table lists the tiles that hold records, in increasing order,
with the record count of each table:

| column | type | |
|---|---|---|
| tile | int64 | tile number |
| n_runs / n_stretches | int64 | records in runs (or stretches) |
| n_edges / n_weights | int64 | records in edges (or weights) |
| n_lines | int64 | records in lines |
| n_points | int64 | records in points |

The first record of tile `t` in a table is the sum of that table's counts
over the tiles before `t`. A reader can seek there (Parquet row groups are
written with 65,536 rows), or read the table front to back and split it by
the counts. Every record table also has a `tile` column, for filters and
partitioning by other tools.

## Feature ids

`id` is the feature's position in the input layer (0-based), and the
`features` table maps it to the source FID:

| column | type |
|---|---|
| id | int32 or int64 |
| fid | int64 |

`id_type` in the manifest says which integer type the id columns of every
table use. Readers accept any integer type, including unsigned (burnscars
uses u32).

## Polygons, layout runs-edges

The controlledburn layout. Interior cells, at weight 1, as runs; boundary
cells one by one, with their fraction.

`runs`: `tile int32, row int32, col_start int32, col_end int32, id`

`edges`: `tile int32, row int32, col int32, fraction float32, id`

Within a tile, records are sorted by `(id, row, col)`.

## Polygons, layout stretches

The burnscars layout (after Finch.jl's run and block lists), a CSR form of
`W` whose rows are fibers. A fiber is one feature in one row (and, here,
one tile). It holds stretches of columns, sorted and not overlapping. A
stretch with one weight is a run (all its cells have that weight); a
stretch of n cells with n weights is a block.

`stretches`: `tile int32, id, row int32, col_start int32, col_end int32,
value_ptr int64`

`weights`: `tile int32, weight float32`

The weights of stretch `s` are `weight[value_ptr[s] .. value_ptr[s+1] - 1]`
(for the last stretch, up to the end of `weights`). `value_ptr` counts
from the start of the whole `weights` table, so within a tile the
offsets start at that tile's first weight. Stretches are sorted by
`(tile, id, row, col_start)`; within one tile they make a valid burnscars
`Stretches` table with `Origin::Grid` indices.

A burn without weights (`has_values: false`, approx mode) is a pattern:
`value_ptr` and `weights` are left out, and every stored cell counts 1.

## The two layouts are the same matrix

Converting between them (`gdal driver burn convert`) is lossless:

- runs-edges to stretches: each run becomes a run stretch at weight 1;
  adjacent edges of one fiber become a block, a lone edge a one-cell run
  stretch.
- stretches to runs-edges: run stretches at weight 1 become runs; every
  other weight becomes an edge.
- Runs that touch and have the same weight are joined before tiling, so a
  change of tiling does not leave split runs behind.

An edge whose fraction is exactly 1 becomes a one-cell run in a round trip
through stretches: the weights are unchanged, the tables can differ by
that. Round trips with no such edge give identical tables.

## Lines, points, notes

`lines`: `tile int32, row int32, col int32, length float32, id`

`points`: `tile int32, row int32, col int32, id`

`notes`: `geom_index int64, message string` (geometries the engine could
not burn, and why)

## Manifest

```json
{
  "burn_format": "0.1.0-draft",
  "engine": "controlledburn-cpp",
  "mode": "coverage",
  "layout": "stretches",
  "has_values": true,
  "id_type": "int32",
  "fill_rule": "nonzero-winding",
  "edge_threshold": 1e-06,
  "table_format": "Parquet",
  "grid": {
    "XSIZE": 40, "YSIZE": 40,
    "GEOTRANSFORM": [0.0, 0.25, 0.0, 10.0, 0.0, -0.25],
    "SRS": "<WKT2>",
    "burn_space": "grid"
  },
  "tiling": { "TILE_XSIZE": 512, "TILE_YSIZE": 512 },
  "tables": { "stretches": "stretches.parquet", "...": "..." }
}
```

Burns from format 0.0.1 (no `tiling`, no `layout`) are read as one untiled
runs-edges burn.
