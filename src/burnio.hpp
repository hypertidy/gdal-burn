// Reading and writing a burn: the sparse tables as OGR layers, one dataset
// per table, plus a JSON manifest, in one directory. FORMAT.md is the spec.
#ifndef GDAL_BURN_BURNIO_HPP
#define GDAL_BURN_BURNIO_HPP

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gdal.h"

#include "controlledburn/burn.hpp"
#include "controlledburn/output.hpp"

class GDALDataset;
class OGRLayer;

namespace gdalburn
{

constexpr const char *FORMAT_VERSION = "0.1.0-draft";
constexpr const char *MANIFEST_NAME = "manifest.json";

// How the polygon tables are encoded.
enum class Layout
{
    RunsEdges,  // controlledburn: runs (interior, weight 1) and edges
    Stretches   // burnscars: CSR stretches per fiber (id, row)
};

const char *LayoutName(Layout layout);
bool ParseLayout(const std::string &osName, Layout &layout);

struct Grid
{
    int nx = 0;
    int ny = 0;
    std::array<double, 6> gt{};  // GDAL geotransform, any affine
    std::string srs_wkt;

    // North-up without rotation: burned in grid coordinates. Any other
    // geotransform (rotated, sheared, south-up) is burned in index space.
    bool NorthUp() const
    {
        return gt[2] == 0 && gt[4] == 0 && gt[1] > 0 && gt[5] < 0;
    }

    // The grid that controlledburn burns onto: the grid's own extent when
    // north-up, else index space (x = column, y = -line).
    controlledburn::GridSpec Spec() const;

    // Applies the inverse geotransform: grid coordinates to (column, -line).
    bool ToIndexSpace(double &x, double &y) const;
};

// A run of cells with one weight: interior runs have weight 1; a
// stretches run can have any weight (a one-cell stretch at a boundary).
struct Run
{
    int32_t row;
    int32_t col_start;
    int32_t col_end;  // exclusive
    int64_t id;
    float weight;
};

// One cell with a weight: a coverage fraction (edges, blocks) or a length
// (lines).
struct Cell
{
    int32_t row;
    int32_t col;
    int64_t id;
    float weight;
};

struct Point
{
    int32_t row;
    int32_t col;
    int64_t id;
};

struct Note
{
    int64_t geom_index;
    std::string message;
};

// The burn's records, independent of the layout they are stored in.
struct Records
{
    std::vector<Run> runs;
    std::vector<Cell> cells;
    std::vector<Cell> lines;
    std::vector<Point> points;

    bool empty() const
    {
        return runs.empty() && cells.empty() && lines.empty() &&
               points.empty();
    }

    void clear()
    {
        runs.clear();
        cells.clear();
        lines.clear();
        points.clear();
    }

    // Appends a controlledburn result: runs at weight 1, edges as cells.
    void Append(const controlledburn::BurnResult &res);
};

// Tiles of tile_w x tile_h cells, numbered row-major from the top left.
struct Tiling
{
    int tile_w = 0;
    int tile_h = 0;
    int ntx = 1;
    int nty = 1;

    void Init(const Grid &grid, int w, int h);

    int64_t Count() const
    {
        return static_cast<int64_t>(ntx) * nty;
    }

    int64_t Of(int row, int col) const
    {
        return static_cast<int64_t>(row / tile_h) * ntx + col / tile_w;
    }
};

// The manifest.
struct BurnInfo
{
    std::string format_version = FORMAT_VERSION;
    Grid grid;
    std::string mode;  // "coverage" or "approx"
    Layout layout = Layout::RunsEdges;
    bool tiled = false;  // false only in burns from before format 0.1
    Tiling tiling;
    bool id64 = false;
    bool has_values = true;  // stretches: false for a pattern (no weights)
    std::string table_format;
    std::string engine = "controlledburn-cpp";
    std::map<std::string, std::string> tables;  // name -> file
};

struct Burn
{
    BurnInfo info;
    Records rec;
    std::vector<int64_t> fids;  // source FID of feature id i
    std::vector<Note> notes;
};

// Writes the burn into directory osDir (created if missing), as
// burn.info.layout, tiling and id64 say. osFormat is an OGR driver short
// name; an empty string picks Parquet when available, otherwise CSV.
// Sorts and splits burn.rec in place.
bool WriteBurn(const std::string &osDir, const std::string &osFormat,
               Burn &burn, GDALProgressFunc pfnProgress = nullptr,
               void *pProgressData = nullptr);

// Counts of records in one tile.
struct TileCounts
{
    int64_t tile = 0;
    int64_t runs = 0;  // runs-edges: runs; stretches: stretches
    int64_t cells = 0;  // runs-edges: edges; stretches: weights
    int64_t lines = 0;
    int64_t points = 0;
    // Index of the tile's first record in each table: tables are sorted by
    // tile, so these are running sums of the counts.
    int64_t runs_start = 0;
    int64_t cells_start = 0;
    int64_t lines_start = 0;
    int64_t points_start = 0;
};

// Reads a burn, a tile at a time or whole.
class BurnReader
{
  public:
    BurnReader();
    ~BurnReader();
    BurnReader(const BurnReader &) = delete;
    BurnReader &operator=(const BurnReader &) = delete;

    bool Open(const std::string &osDir);

    const BurnInfo &Info() const
    {
        return m_info;
    }

    // The tiles that hold records, sorted (empty for an untiled burn).
    const std::vector<TileCounts> &Tiles() const
    {
        return m_tiles;
    }

    // Index into Tiles() of tile k, or -1 when the tile is empty.
    int64_t FindTile(int64_t k) const;

    // Appends the records of tile k (all records when untiled).
    bool ReadTile(int64_t k, Records &out, bool bPolygonsOnly = false);

    // As ReadTile, for a pass over the tiles in increasing order: each table
    // is read front to back through its Arrow stream, which is much faster
    // than seeking when most tiles are read.
    bool ScanTile(int64_t k, Records &out, bool bPolygonsOnly = false);

    bool ReadAll(Records &out, bool bPolygonsOnly = false);
    bool ReadFeatures(std::vector<int64_t> &fids);
    bool ReadNotes(std::vector<Note> &notes);

    // Opens the dataset of table osName (nullptr if it has none).
    std::unique_ptr<GDALDataset> OpenTable(const std::string &osName) const;

  private:
    bool ReadTileImpl(int64_t k, Records &out, bool bPolygonsOnly,
                      bool bSequential);

    struct Impl;
    std::unique_ptr<Impl> m_impl;
    BurnInfo m_info;
    std::string m_dir;
    std::vector<TileCounts> m_tiles;
};

// True if osPath is a directory holding a burn manifest.
bool IsBurnDirectory(const std::string &osPath);

}  // namespace gdalburn

#endif
