#include "burnio.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <tuple>

#include "cpl_conv.h"
#include "cpl_json.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "gdal_priv.h"
#include "ogr_recordbatch.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

const char *LayoutName(Layout layout)
{
    return layout == Layout::Stretches ? "stretches" : "runs-edges";
}

bool ParseLayout(const std::string &osName, Layout &layout)
{
    if (EQUAL(osName.c_str(), "runs-edges"))
        layout = Layout::RunsEdges;
    else if (EQUAL(osName.c_str(), "stretches"))
        layout = Layout::Stretches;
    else
        return false;
    return true;
}

controlledburn::GridSpec Grid::Spec() const
{
    controlledburn::GridSpec s{};
    s.ncol = nx;
    s.nrow = ny;
    if (NorthUp())
    {
        s.xmin = gt[0];
        s.xmax = gt[0] + gt[1] * nx;
        s.ymax = gt[3];
        s.ymin = gt[3] + gt[5] * ny;
    }
    else
    {
        s.xmin = 0;
        s.xmax = nx;
        s.ymin = -ny;
        s.ymax = 0;
    }
    return s;
}

bool Grid::ToIndexSpace(double &x, double &y) const
{
    const double det = gt[1] * gt[5] - gt[2] * gt[4];
    if (det == 0 || !std::isfinite(det))
        return false;
    const double dx = x - gt[0];
    const double dy = y - gt[3];
    const double col = (gt[5] * dx - gt[2] * dy) / det;
    const double line = (-gt[4] * dx + gt[1] * dy) / det;
    x = col;
    y = -line;
    return true;
}

void Records::Append(const controlledburn::BurnResult &res)
{
    runs.reserve(runs.size() + res.runs.size());
    for (const auto &r : res.runs)
        runs.push_back({r.row, r.col_start, r.col_end, r.id, 1.0f});
    cells.reserve(cells.size() + res.edges.size());
    for (const auto &e : res.edges)
        cells.push_back({e.row, e.col, e.id, e.fraction});
    lines.reserve(lines.size() + res.lines.size());
    for (const auto &l : res.lines)
        lines.push_back({l.row, l.col, l.id, l.length});
    points.reserve(points.size() + res.points.size());
    for (const auto &p : res.points)
        points.push_back({p.row, p.col, p.id});
}

void Tiling::Init(const Grid &grid, int w, int h)
{
    tile_w = w <= 0 ? grid.nx : std::min(w, grid.nx);
    tile_h = h <= 0 ? grid.ny : std::min(h, grid.ny);
    ntx = (grid.nx + tile_w - 1) / tile_w;
    nty = (grid.ny + tile_h - 1) / tile_h;
}

namespace
{

/************************************************************************/
/*                               Writing                                */
/************************************************************************/

// One column of a table: its OGR field type, its Arrow format and values.
struct Column
{
    const char *name;
    OGRFieldType type;
    OGRFieldSubType subtype;
    const char *arrowFormat;  // "i" int32, "l" int64, "f" float32
    const void *values;
    size_t elementSize;
};

Column I32(const char *name, const std::vector<int32_t> &v)
{
    return {name, OFTInteger, OFSTNone, "i", v.data(), sizeof(int32_t)};
}

Column F32(const char *name, const std::vector<float> &v)
{
    return {name, OFTReal, OFSTFloat32, "f", v.data(), sizeof(float)};
}

Column I64(const char *name, const std::vector<int64_t> &v)
{
    return {name, OFTInteger64, OFSTNone, "l", v.data(), sizeof(int64_t)};
}

// An id column, int32 or int64 as the burn asks. Holds the values.
struct IdColumn
{
    bool id64 = false;
    std::vector<int32_t> v32;
    std::vector<int64_t> v64;

    void resize(size_t n)
    {
        if (id64)
            v64.resize(n);
        else
            v32.resize(n);
    }

    void set(size_t i, int64_t id)
    {
        if (id64)
            v64[i] = id;
        else
            v32[i] = static_cast<int32_t>(id);
    }

    void push_back(int64_t id)
    {
        if (id64)
            v64.push_back(id);
        else
            v32.push_back(static_cast<int32_t>(id));
    }

    Column col(const char *name) const
    {
        return id64 ? I64(name, v64) : I32(name, v32);
    }
};

const char *PickFormat(const std::string &osFormat)
{
    if (!osFormat.empty())
        return osFormat.c_str();
    if (GDALGetDriverByName("Parquet"))
        return "Parquet";
    return "CSV";
}

std::string Extension(GDALDriver *poDriver)
{
    const char *pszExt = poDriver->GetMetadataItem(GDAL_DMD_EXTENSION);
    if (pszExt && pszExt[0])
        return pszExt;
    const char *pszExts = poDriver->GetMetadataItem(GDAL_DMD_EXTENSIONS);
    if (pszExts && pszExts[0])
    {
        const CPLStringList aosExts(CSLTokenizeString(pszExts));
        if (aosExts.size() > 0)
            return aosExts[0];
    }
    return "dat";
}

// Row groups small enough that a tile's records span few of them, so that
// a filter on the tile column skips the rest.
constexpr const char *PARQUET_ROW_GROUP_SIZE = "65536";

// Creates one dataset holding one attribute-only layer with the given
// columns, or returns nullptr.
std::unique_ptr<GDALDataset> CreateTable(GDALDriver *poDriver,
                                         const std::string &osPath,
                                         const char *pszName,
                                         const std::vector<Column> &cols,
                                         OGRLayer *&poLayer)
{
    std::unique_ptr<GDALDataset> poDS(
        poDriver->Create(osPath.c_str(), 0, 0, 0, GDT_Unknown, nullptr));
    if (!poDS)
        return nullptr;
    CPLStringList aosLCO;
    const std::string osDriver = poDriver->GetDescription();
    if (osDriver == "Parquet")
        aosLCO.SetNameValue("ROW_GROUP_SIZE", PARQUET_ROW_GROUP_SIZE);
    else if (osDriver == "CSV")
        aosLCO.SetNameValue("CREATE_CSVT", "YES");
    poLayer = poDS->CreateLayer(pszName, nullptr, wkbNone, aosLCO.List());
    if (!poLayer)
        return nullptr;
    for (const auto &c : cols)
    {
        OGRFieldDefn oField(c.name, c.type);
        oField.SetSubType(c.subtype);
        if (poLayer->CreateField(&oField) != OGRERR_NONE)
            return nullptr;
    }
    return poDS;
}

// The schema and arrays below point into the caller's column vectors;
// release only marks them released, as WriteArrowBatch may call it.
void ReleaseSchema(ArrowSchema *s)
{
    s->release = nullptr;
}

void ReleaseArray(ArrowArray *a)
{
    a->release = nullptr;
}

constexpr int64_t BATCH_ROWS = 1 << 20;

// Writes numeric columns of nRows values through OGRLayer::WriteArrowBatch,
// in batches of BATCH_ROWS. Drivers with a native Arrow writer (Parquet,
// Arrow) take the columns as they are; the others go through GDAL's generic
// per-feature path.
bool WriteColumns(OGRLayer *poLayer, const std::vector<Column> &cols,
                  int64_t nRows)
{
    const size_t n = cols.size();
    std::vector<ArrowSchema> childSchemas(n);
    std::vector<ArrowSchema *> childSchemaPtrs(n);
    for (size_t i = 0; i < n; ++i)
    {
        childSchemas[i] = ArrowSchema{};
        childSchemas[i].format = cols[i].arrowFormat;
        childSchemas[i].name = cols[i].name;
        childSchemas[i].release = ReleaseSchema;
        childSchemaPtrs[i] = &childSchemas[i];
    }
    ArrowSchema schema{};
    schema.format = "+s";
    schema.name = "";
    schema.n_children = static_cast<int64_t>(n);
    schema.children = childSchemaPtrs.data();
    schema.release = ReleaseSchema;

    for (int64_t start = 0; start < nRows; start += BATCH_ROWS)
    {
        const int64_t len = std::min(BATCH_ROWS, nRows - start);
        std::vector<ArrowArray> children(n);
        std::vector<ArrowArray *> childPtrs(n);
        std::vector<std::array<const void *, 2>> buffers(n);
        for (size_t i = 0; i < n; ++i)
        {
            buffers[i] = {nullptr, static_cast<const GByte *>(cols[i].values) +
                                       start * cols[i].elementSize};
            children[i] = ArrowArray{};
            children[i].length = len;
            children[i].n_buffers = 2;
            children[i].buffers = buffers[i].data();
            children[i].release = ReleaseArray;
            childPtrs[i] = &children[i];
        }
        const void *structBuffers[1] = {nullptr};
        ArrowArray array{};
        array.length = len;
        array.n_buffers = 1;
        array.buffers = structBuffers;
        array.n_children = static_cast<int64_t>(n);
        array.children = childPtrs.data();
        array.release = ReleaseArray;
        if (!poLayer->WriteArrowBatch(&schema, &array, nullptr))
            return false;
    }
    return true;
}

class TableWriter
{
  public:
    TableWriter(GDALDriver *poDriver, std::string osDir)
        : m_driver(poDriver), m_dir(std::move(osDir)),
          m_ext(Extension(poDriver))
    {
    }

    bool Numeric(const char *pszName, const std::vector<Column> &cols,
                 int64_t nRows)
    {
        OGRLayer *poLayer = nullptr;
        auto poDS = Create(pszName, cols, poLayer);
        if (!poDS || !WriteColumns(poLayer, cols, nRows))
            return false;
        return Finish(std::move(poDS), pszName);
    }

    // Notes hold strings and are few, so they are written feature by
    // feature.
    bool Notes(const std::vector<Note> &notes)
    {
        const char *pszName = "notes";
        OGRLayer *poLayer = nullptr;
        auto poDS = Create(
            pszName,
            {{"geom_index", OFTInteger64, OFSTNone, "l", nullptr, 0},
             {"message", OFTString, OFSTNone, "u", nullptr, 0}},
            poLayer);
        if (!poDS)
            return false;
        for (const auto &note : notes)
        {
            OGRFeature oFeature(poLayer->GetLayerDefn());
            oFeature.SetField(0, static_cast<GIntBig>(note.geom_index));
            oFeature.SetField(1, note.message.c_str());
            if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE)
                return false;
        }
        return Finish(std::move(poDS), pszName);
    }

    std::map<std::string, std::string> &Tables()
    {
        return m_tables;
    }

  private:
    std::unique_ptr<GDALDataset> Create(const char *pszName,
                                        const std::vector<Column> &cols,
                                        OGRLayer *&poLayer)
    {
        const std::string osPath = Path(pszName);
        VSIUnlink(osPath.c_str());
        if (m_ext == "csv")
            VSIUnlink((osPath + "t").c_str());
        return CreateTable(m_driver, osPath, pszName, cols, poLayer);
    }

    bool Finish(std::unique_ptr<GDALDataset> poDS, const char *pszName)
    {
        if (poDS->Close() != CE_None)
            return false;
        m_tables[pszName] = std::string(pszName) + "." + m_ext;
        return true;
    }

    std::string Path(const char *pszName) const
    {
        const std::string osFile = std::string(pszName) + "." + m_ext;
        return CPLFormFilenameSafe(m_dir.c_str(), osFile.c_str(), nullptr);
    }

    GDALDriver *m_driver;
    std::string m_dir;
    std::string m_ext;
    std::map<std::string, std::string> m_tables;
};

// Joins runs of one id in one row that touch and have the same weight,
// such as runs split at the tiles of another tiling.
void MergeRuns(std::vector<Run> &runs)
{
    std::stable_sort(runs.begin(), runs.end(),
                     [](const Run &a, const Run &b)
                     {
                         return std::make_tuple(a.id, a.row, a.col_start) <
                                std::make_tuple(b.id, b.row, b.col_start);
                     });
    size_t n = 0;
    for (size_t i = 0; i < runs.size(); ++i)
    {
        if (n > 0)
        {
            Run &prev = runs[n - 1];
            const Run &r = runs[i];
            if (prev.id == r.id && prev.row == r.row &&
                prev.col_end == r.col_start && prev.weight == r.weight)
            {
                prev.col_end = r.col_end;
                continue;
            }
        }
        runs[n++] = runs[i];
    }
    runs.resize(n);
}

// Splits runs where they cross a tile column boundary, so every record
// belongs to one tile.
void SplitRuns(std::vector<Run> &runs, int tile_w)
{
    size_t nExtra = 0;
    for (const auto &r : runs)
        if (r.col_end > r.col_start)
            nExtra += static_cast<size_t>((r.col_end - 1) / tile_w -
                                          r.col_start / tile_w);
    if (nExtra == 0)
        return;
    std::vector<Run> out;
    out.reserve(runs.size() + nExtra);
    for (const auto &r : runs)
    {
        int c = r.col_start;
        while (c < r.col_end)
        {
            const int next = std::min(r.col_end, (c / tile_w + 1) * tile_w);
            out.push_back({r.row, c, next, r.id, r.weight});
            c = next;
        }
    }
    runs.swap(out);
}

template <class R, class ColFn>
void SortByTile(std::vector<R> &v, const Tiling &t, ColFn col)
{
    std::stable_sort(v.begin(), v.end(),
                     [&](const R &a, const R &b)
                     {
                         return std::make_tuple(t.Of(a.row, col(a)), a.id,
                                                a.row, col(a)) <
                                std::make_tuple(t.Of(b.row, col(b)), b.id,
                                                b.row, col(b));
                     });
}

// The stretches of all fibers, in fiber order.
struct StretchColumns
{
    std::vector<int32_t> tile, row, col_start, col_end;
    IdColumn id;
    std::vector<int64_t> value_ptr;
    std::vector<int32_t> weight_tile;
    std::vector<float> weight;

    void Add(int32_t t, int64_t i, int32_t r, int32_t c0, int32_t c1,
             const float *w, size_t nw)
    {
        tile.push_back(t);
        id.push_back(i);
        row.push_back(r);
        col_start.push_back(c0);
        col_end.push_back(c1);
        value_ptr.push_back(static_cast<int64_t>(weight.size()));
        for (size_t k = 0; k < nw; ++k)
        {
            weight_tile.push_back(t);
            weight.push_back(w[k]);
        }
    }
};

// Encodes one fiber (one id in one row of one tile) as stretches: each
// run is a stretch of one value, and adjacent cells make a block (one
// cell alone is a stretch of one value). Runs and cells are sorted by
// column. Overlapping records (which controlledburn does not write) are
// summed cell by cell and written as blocks.
void EncodeFiber(int32_t tile, int64_t id, int32_t row, const Run *runs,
                 size_t nRuns, const Cell *cells, size_t nCells,
                 StretchColumns &out)
{
    bool bOverlap = false;
    {
        size_t a = 0, b = 0;
        int32_t prevEnd = std::numeric_limits<int32_t>::min();
        while (a < nRuns || b < nCells)
        {
            const bool takeRun =
                b == nCells || (a < nRuns && runs[a].col_start <= cells[b].col);
            const int32_t c0 = takeRun ? runs[a].col_start : cells[b].col;
            const int32_t c1 = takeRun ? runs[a].col_end : cells[b].col + 1;
            if (c0 < prevEnd)
            {
                bOverlap = true;
                break;
            }
            prevEnd = c1;
            takeRun ? ++a : ++b;
        }
    }
    std::vector<float> block;
    int32_t blockStart = 0;
    auto flush = [&]()
    {
        if (!block.empty())
            out.Add(tile, id, row, blockStart,
                    blockStart + static_cast<int32_t>(block.size()),
                    block.data(), block.size());
        block.clear();
    };
    if (bOverlap)
    {
        std::map<int32_t, double> sum;
        for (size_t k = 0; k < nRuns; ++k)
            for (int32_t c = runs[k].col_start; c < runs[k].col_end; ++c)
                sum[c] += runs[k].weight;
        for (size_t k = 0; k < nCells; ++k)
            sum[cells[k].col] += cells[k].weight;
        for (const auto &kv : sum)
        {
            if (block.empty() ||
                kv.first != blockStart + static_cast<int32_t>(block.size()))
            {
                flush();
                blockStart = kv.first;
            }
            block.push_back(static_cast<float>(kv.second));
        }
        flush();
        return;
    }
    size_t a = 0, b = 0;
    while (a < nRuns || b < nCells)
    {
        const bool takeRun =
            b == nCells || (a < nRuns && runs[a].col_start <= cells[b].col);
        if (takeRun)
        {
            flush();
            const Run &r = runs[a++];
            out.Add(tile, id, row, r.col_start, r.col_end, &r.weight, 1);
        }
        else
        {
            const Cell &c = cells[b++];
            if (block.empty() ||
                c.col != blockStart + static_cast<int32_t>(block.size()))
            {
                flush();
                blockStart = c.col;
            }
            block.push_back(c.weight);
        }
    }
    flush();
}

void EncodeStretches(const Records &rec, const Tiling &t,
                     StretchColumns &out)
{
    using Key = std::tuple<int64_t, int64_t, int32_t>;
    auto runKey = [&](const Run &r)
    { return Key(t.Of(r.row, r.col_start), r.id, r.row); };
    auto cellKey = [&](const Cell &c)
    { return Key(t.Of(c.row, c.col), c.id, c.row); };
    size_t a = 0, b = 0;
    const size_t nRuns = rec.runs.size(), nCells = rec.cells.size();
    while (a < nRuns || b < nCells)
    {
        Key key;
        if (b == nCells)
            key = runKey(rec.runs[a]);
        else if (a == nRuns)
            key = cellKey(rec.cells[b]);
        else
            key = std::min(runKey(rec.runs[a]), cellKey(rec.cells[b]));
        const size_t a0 = a, b0 = b;
        while (a < nRuns && runKey(rec.runs[a]) == key)
            ++a;
        while (b < nCells && cellKey(rec.cells[b]) == key)
            ++b;
        EncodeFiber(static_cast<int32_t>(std::get<0>(key)), std::get<1>(key),
                    std::get<2>(key), rec.runs.data() + a0, a - a0,
                    rec.cells.data() + b0, b - b0, out);
    }
}

bool CheckIds(const Records &rec, const std::vector<int64_t> &fids,
              bool id64)
{
    if (id64)
        return true;
    auto bad = [](int64_t id)
    {
        return id < std::numeric_limits<int32_t>::min() ||
               id > std::numeric_limits<int32_t>::max();
    };
    bool ok = static_cast<int64_t>(fids.size()) <=
              std::numeric_limits<int32_t>::max();
    for (const auto &r : rec.runs)
        ok = ok && !bad(r.id);
    for (const auto &r : rec.cells)
        ok = ok && !bad(r.id);
    for (const auto &r : rec.lines)
        ok = ok && !bad(r.id);
    for (const auto &r : rec.points)
        ok = ok && !bad(r.id);
    if (!ok)
        CPLError(CE_Failure, CPLE_AppDefined,
                 "Feature ids do not fit in int32: use --id-type int64");
    return ok;
}

}  // namespace

bool WriteBurn(const std::string &osDir, const std::string &osFormat,
               Burn &burn, GDALProgressFunc pfnProgress, void *pProgressData)
{
    const char *pszFormat = PickFormat(osFormat);
    auto poDriver = GetGDALDriverManager()->GetDriverByName(pszFormat);
    if (!poDriver)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "Driver %s not available",
                 pszFormat);
        return false;
    }
    VSIStatBufL sStat;
    if (VSIStatL(osDir.c_str(), &sStat) != 0 &&
        VSIMkdirRecursive(osDir.c_str(), 0755) != 0)
    {
        CPLError(CE_Failure, CPLE_FileIO, "Cannot create directory %s",
                 osDir.c_str());
        return false;
    }
    auto progress = [&](double dfDone)
    {
        return !pfnProgress || pfnProgress(dfDone, "", pProgressData);
    };

    BurnInfo &info = burn.info;
    Records &rec = burn.rec;
    info.format_version = FORMAT_VERSION;
    info.table_format = poDriver->GetDescription();
    if (!info.tiled || info.tiling.tile_w <= 0)
        info.tiling.Init(info.grid, info.tiling.tile_w, info.tiling.tile_h);
    info.tiled = true;
    const Tiling &t = info.tiling;
    if (t.Count() > std::numeric_limits<int32_t>::max())
    {
        CPLError(CE_Failure, CPLE_AppDefined, "Too many tiles: use larger tiles");
        return false;
    }
    if (!CheckIds(rec, burn.fids, info.id64))
        return false;

    // Runs-edges stores runs at weight 1 only: other runs become cells.
    if (info.layout == Layout::RunsEdges)
    {
        std::vector<Run> keep;
        keep.reserve(rec.runs.size());
        for (const auto &r : rec.runs)
        {
            if (r.weight == 1.0f)
                keep.push_back(r);
            else
                for (int32_t c = r.col_start; c < r.col_end; ++c)
                    rec.cells.push_back({r.row, c, r.id, r.weight});
        }
        rec.runs.swap(keep);
    }
    MergeRuns(rec.runs);
    SplitRuns(rec.runs, t.tile_w);
    SortByTile(rec.runs, t, [](const Run &r) { return r.col_start; });
    SortByTile(rec.cells, t, [](const Cell &c) { return c.col; });
    SortByTile(rec.lines, t, [](const Cell &c) { return c.col; });
    SortByTile(rec.points, t, [](const Point &p) { return p.col; });
    if (!progress(0.2))
        return false;

    std::map<int64_t, TileCounts> tiles;
    auto count = [&](int64_t k) -> TileCounts &
    {
        auto &tc = tiles[k];
        tc.tile = k;
        return tc;
    };
    for (const auto &l : rec.lines)
        ++count(t.Of(l.row, l.col)).lines;
    for (const auto &p : rec.points)
        ++count(t.Of(p.row, p.col)).points;

    TableWriter writer(poDriver, osDir);
    std::vector<int32_t> tile, row, c0, c1;
    std::vector<float> measure;
    IdColumn id;
    id.id64 = info.id64;
    auto reset = [&](size_t n)
    {
        tile.resize(n);
        row.resize(n);
        c0.resize(n);
        c1.resize(n);
        measure.resize(n);
        id.resize(n);
    };
    bool ok = true;
    const char *pszPolyCountA = "n_runs";
    const char *pszPolyCountB = "n_edges";

    if (info.layout == Layout::RunsEdges)
    {
        info.has_values = true;
        reset(rec.runs.size());
        for (size_t i = 0; i < rec.runs.size(); ++i)
        {
            const auto &r = rec.runs[i];
            const int64_t k = t.Of(r.row, r.col_start);
            ++count(k).runs;
            tile[i] = static_cast<int32_t>(k);
            row[i] = r.row;
            c0[i] = r.col_start;
            c1[i] = r.col_end;
            id.set(i, r.id);
        }
        ok = writer.Numeric("runs",
                            {I32("tile", tile), I32("row", row),
                             I32("col_start", c0), I32("col_end", c1),
                             id.col("id")},
                            static_cast<int64_t>(rec.runs.size()));
        reset(rec.cells.size());
        for (size_t i = 0; i < rec.cells.size(); ++i)
        {
            const auto &e = rec.cells[i];
            const int64_t k = t.Of(e.row, e.col);
            ++count(k).cells;
            tile[i] = static_cast<int32_t>(k);
            row[i] = e.row;
            c0[i] = e.col;
            measure[i] = e.weight;
            id.set(i, e.id);
        }
        ok = ok && writer.Numeric("edges",
                                  {I32("tile", tile), I32("row", row),
                                   I32("col", c0), F32("fraction", measure),
                                   id.col("id")},
                                  static_cast<int64_t>(rec.cells.size()));
    }
    else
    {
        pszPolyCountA = "n_stretches";
        pszPolyCountB = "n_weights";
        bool bPattern = rec.cells.empty();
        for (const auto &r : rec.runs)
            bPattern = bPattern && r.weight == 1.0f;
        info.has_values = !bPattern;
        StretchColumns sc;
        sc.id.id64 = info.id64;
        EncodeStretches(rec, t, sc);
        for (size_t i = 0; i < sc.tile.size(); ++i)
            ++count(sc.tile[i]).runs;
        std::vector<Column> cols = {
            I32("tile", sc.tile),         sc.id.col("id"),
            I32("row", sc.row),           I32("col_start", sc.col_start),
            I32("col_end", sc.col_end)};
        if (info.has_values)
        {
            cols.push_back(I64("value_ptr", sc.value_ptr));
            for (int32_t k : sc.weight_tile)
                ++count(k).cells;
        }
        ok = writer.Numeric("stretches", cols,
                            static_cast<int64_t>(sc.tile.size()));
        if (info.has_values)
            ok = ok && writer.Numeric(
                           "weights",
                           {I32("tile", sc.weight_tile),
                            F32("weight", sc.weight)},
                           static_cast<int64_t>(sc.weight.size()));
    }
    if (!ok || !progress(0.6))
        return false;

    reset(rec.lines.size());
    for (size_t i = 0; i < rec.lines.size(); ++i)
    {
        const auto &r = rec.lines[i];
        tile[i] = static_cast<int32_t>(t.Of(r.row, r.col));
        row[i] = r.row;
        c0[i] = r.col;
        measure[i] = r.weight;
        id.set(i, r.id);
    }
    ok = writer.Numeric("lines",
                        {I32("tile", tile), I32("row", row), I32("col", c0),
                         F32("length", measure), id.col("id")},
                        static_cast<int64_t>(rec.lines.size()));

    reset(rec.points.size());
    for (size_t i = 0; i < rec.points.size(); ++i)
    {
        const auto &r = rec.points[i];
        tile[i] = static_cast<int32_t>(t.Of(r.row, r.col));
        row[i] = r.row;
        c0[i] = r.col;
        id.set(i, r.id);
    }
    ok = ok && writer.Numeric("points",
                              {I32("tile", tile), I32("row", row),
                               I32("col", c0), id.col("id")},
                              static_cast<int64_t>(rec.points.size()));

    ok = ok && writer.Notes(burn.notes);

    reset(burn.fids.size());
    for (size_t i = 0; i < burn.fids.size(); ++i)
        id.set(i, static_cast<int64_t>(i));
    ok = ok && writer.Numeric("features", {id.col("id"), I64("fid", burn.fids)},
                              static_cast<int64_t>(burn.fids.size()));

    std::vector<int64_t> tk, na, nb, nl, np;
    for (const auto &kv : tiles)
    {
        tk.push_back(kv.first);
        na.push_back(kv.second.runs);
        nb.push_back(kv.second.cells);
        nl.push_back(kv.second.lines);
        np.push_back(kv.second.points);
    }
    ok = ok && writer.Numeric("tiles",
                              {I64("tile", tk), I64(pszPolyCountA, na),
                               I64(pszPolyCountB, nb), I64("n_lines", nl),
                               I64("n_points", np)},
                              static_cast<int64_t>(tk.size()));
    if (!ok)
        return false;
    info.tables = writer.Tables();

    CPLJSONDocument oDoc;
    auto oRoot = oDoc.GetRoot();
    oRoot.Add("burn_format", FORMAT_VERSION);
    oRoot.Add("engine", info.engine);
    oRoot.Add("mode", info.mode);
    oRoot.Add("layout", LayoutName(info.layout));
    if (info.layout == Layout::Stretches)
        oRoot.Add("has_values", info.has_values);
    oRoot.Add("id_type", info.id64 ? "int64" : "int32");
    oRoot.Add("fill_rule", "nonzero-winding");
    oRoot.Add("edge_threshold", 1e-6);
    oRoot.Add("table_format", info.table_format);
    CPLJSONObject oGrid;
    oGrid.Add("XSIZE", info.grid.nx);
    oGrid.Add("YSIZE", info.grid.ny);
    CPLJSONArray oGT;
    for (double v : info.grid.gt)
        oGT.Add(v);
    oGrid.Add("GEOTRANSFORM", oGT);
    oGrid.Add("SRS", info.grid.srs_wkt);
    oGrid.Add("burn_space", info.grid.NorthUp() ? "grid" : "index");
    oRoot.Add("grid", oGrid);
    CPLJSONObject oTiling;
    oTiling.Add("TILE_XSIZE", t.tile_w);
    oTiling.Add("TILE_YSIZE", t.tile_h);
    oRoot.Add("tiling", oTiling);
    CPLJSONObject oTables;
    for (const auto &kv : info.tables)
        oTables.Add(kv.first, kv.second);
    oRoot.Add("tables", oTables);
    const std::string osManifest =
        CPLFormFilenameSafe(osDir.c_str(), MANIFEST_NAME, nullptr);
    return oDoc.Save(osManifest) && progress(1.0);
}

bool IsBurnDirectory(const std::string &osPath)
{
    VSIStatBufL sStat;
    if (VSIStatL(osPath.c_str(), &sStat) != 0 || !VSI_ISDIR(sStat.st_mode))
        return false;
    const std::string osManifest =
        CPLFormFilenameSafe(osPath.c_str(), MANIFEST_NAME, nullptr);
    return VSIStatL(osManifest.c_str(), &sStat) == 0;
}

/************************************************************************/
/*                               Reading                                */
/************************************************************************/

namespace
{

bool IsValid(const ArrowArray *a, int64_t i)
{
    if (a->null_count == 0 || a->n_buffers < 1 || !a->buffers[0])
        return true;
    const auto *bits = static_cast<const uint8_t *>(a->buffers[0]);
    const int64_t j = a->offset + i;
    return (bits[j >> 3] >> (j & 7)) & 1;
}

template <class T, class S>
void AppendNumbers(const ArrowArray *a, int64_t i0, int64_t i1,
                   std::vector<T> &out)
{
    const S *v = static_cast<const S *>(a->buffers[1]) + a->offset;
    for (int64_t i = i0; i < i1; ++i)
        out.push_back(IsValid(a, i) ? static_cast<T>(v[i]) : T(0));
}

template <class T, class O>
void AppendStrings(const ArrowArray *a, int64_t i0, int64_t i1,
                   std::vector<T> &out)
{
    const O *off = static_cast<const O *>(a->buffers[1]) + a->offset;
    const char *data = static_cast<const char *>(a->buffers[2]);
    std::string s;
    for (int64_t i = i0; i < i1; ++i)
    {
        if (!IsValid(a, i))
        {
            out.push_back(T(0));
            continue;
        }
        s.assign(data + off[i], static_cast<size_t>(off[i + 1] - off[i]));
        if constexpr (std::is_integral_v<T>)
            out.push_back(static_cast<T>(CPLAtoGIntBig(s.c_str())));
        else
            out.push_back(static_cast<T>(CPLAtof(s.c_str())));
    }
}

// Appends rows i0 .. i1 - 1 of an Arrow column of any numeric (or numeric
// string) type.
template <class T>
bool AppendArrow(const ArrowSchema *s, const ArrowArray *a, int64_t i0,
                 int64_t i1, std::vector<T> &out)
{
    const char *f = s->format;
    if (!f || !f[0] || f[1] != 0)
        return false;
    switch (f[0])
    {
        case 'c':
            AppendNumbers<T, int8_t>(a, i0, i1, out);
            return true;
        case 'C':
            AppendNumbers<T, uint8_t>(a, i0, i1, out);
            return true;
        case 's':
            AppendNumbers<T, int16_t>(a, i0, i1, out);
            return true;
        case 'S':
            AppendNumbers<T, uint16_t>(a, i0, i1, out);
            return true;
        case 'i':
            AppendNumbers<T, int32_t>(a, i0, i1, out);
            return true;
        case 'I':
            AppendNumbers<T, uint32_t>(a, i0, i1, out);
            return true;
        case 'l':
            AppendNumbers<T, int64_t>(a, i0, i1, out);
            return true;
        case 'L':
            AppendNumbers<T, uint64_t>(a, i0, i1, out);
            return true;
        case 'f':
            AppendNumbers<T, float>(a, i0, i1, out);
            return true;
        case 'g':
            AppendNumbers<T, double>(a, i0, i1, out);
            return true;
        case 'u':
            AppendStrings<T, int32_t>(a, i0, i1, out);
            return true;
        case 'U':
            AppendStrings<T, int64_t>(a, i0, i1, out);
            return true;
        default:
            return false;
    }
}

// The values of one column, as integers or reals.
struct ColumnValues
{
    ColumnValues(const char *pszName, bool bReal, bool bOptional = false)
        : name(pszName), real(bReal), optional(bOptional)
    {
    }

    const char *name;
    bool real;
    bool optional;
    std::vector<int64_t> i;
    std::vector<double> d;
    bool present = false;
};

}  // namespace

// A table read front to back through its Arrow stream, a given number of
// rows at a time.
class StreamCursor
{
  public:
    StreamCursor() = default;
    StreamCursor(const StreamCursor &) = delete;
    StreamCursor &operator=(const StreamCursor &) = delete;

    ~StreamCursor()
    {
        Close();
    }

    bool Open(std::unique_ptr<GDALDataset> poDS)
    {
        m_ds = std::move(poDS);
        if (!m_ds || m_ds->GetLayerCount() != 1)
            return false;
        CPLStringList aosOptions;
        aosOptions.SetNameValue("INCLUDE_FID", "NO");
        if (!m_ds->GetLayer(0)->GetArrowStream(&m_stream, aosOptions.List()))
            return false;
        return m_stream.get_schema(&m_stream, &m_schema) == 0;
    }

    int64_t Position() const
    {
        return m_consumed;
    }

    // Appends the next n rows of the requested columns (none: skip them).
    bool Take(int64_t n, std::vector<ColumnValues> *cols)
    {
        std::vector<int64_t> idx;
        if (cols)
        {
            for (auto &c : *cols)
            {
                c.i.clear();
                c.d.clear();
                int64_t j = -1;
                for (int64_t k = 0; k < m_schema.n_children; ++k)
                    if (EQUAL(m_schema.children[k]->name, c.name))
                        j = k;
                c.present = j >= 0;
                if (j < 0 && !c.optional)
                {
                    CPLError(CE_Failure, CPLE_AppDefined, "%s: no column %s",
                             m_ds->GetDescription(), c.name);
                    return false;
                }
                idx.push_back(j);
            }
        }
        while (n > 0)
        {
            if (!m_array.release || m_pos == m_array.length)
            {
                if (m_array.release)
                    m_array.release(&m_array);
                m_array = ArrowArray{};
                m_pos = 0;
                if (m_stream.get_next(&m_stream, &m_array) != 0 ||
                    !m_array.release)
                {
                    CPLError(CE_Failure, CPLE_AppDefined,
                             "%s: fewer records than the tiles table says",
                             m_ds->GetDescription());
                    return false;
                }
            }
            const int64_t m = std::min(n, m_array.length - m_pos);
            for (size_t k = 0; cols && k < cols->size(); ++k)
            {
                if (idx[k] < 0)
                    continue;
                auto &c = (*cols)[k];
                const ArrowSchema *s = m_schema.children[idx[k]];
                const ArrowArray *a = m_array.children[idx[k]];
                const bool ok = c.real ? AppendArrow(s, a, m_pos, m_pos + m, c.d)
                                       : AppendArrow(s, a, m_pos, m_pos + m, c.i);
                if (!ok)
                {
                    CPLError(CE_Failure, CPLE_AppDefined,
                             "%s: column %s has unsupported type %s",
                             m_ds->GetDescription(), c.name, s->format);
                    return false;
                }
            }
            m_pos += m;
            m_consumed += m;
            n -= m;
        }
        return true;
    }

  private:
    void Close()
    {
        if (m_array.release)
            m_array.release(&m_array);
        if (m_schema.release)
            m_schema.release(&m_schema);
        if (m_stream.release)
            m_stream.release(&m_stream);
        m_ds.reset();
    }

    std::unique_ptr<GDALDataset> m_ds;
    ArrowArrayStream m_stream{};
    ArrowSchema m_schema{};
    ArrowArray m_array{};
    int64_t m_pos = 0;
    int64_t m_consumed = 0;
};

struct BurnReader::Impl
{
    std::map<std::string, std::unique_ptr<GDALDataset>> datasets;
    std::map<std::string, std::unique_ptr<StreamCursor>> cursors;
};

BurnReader::BurnReader() : m_impl(std::make_unique<Impl>())
{
}

BurnReader::~BurnReader() = default;

std::unique_ptr<GDALDataset>
BurnReader::OpenTable(const std::string &osName) const
{
    const auto it = m_info.tables.find(osName);
    if (it == m_info.tables.end())
        return nullptr;
    const std::string osPath =
        CPLFormFilenameSafe(m_dir.c_str(), it->second.c_str(), nullptr);
    return std::unique_ptr<GDALDataset>(GDALDataset::Open(
        osPath.c_str(), GDAL_OF_VECTOR | GDAL_OF_VERBOSE_ERROR));
}

namespace
{

// Reads columns of the one layer of poDS through its Arrow stream, with
// pszFilter as attribute filter.
bool ReadColumns(GDALDataset *poDS, const char *pszFilter,
                 std::vector<ColumnValues> &cols)
{
    if (poDS->GetLayerCount() != 1)
        return false;
    OGRLayer *poLayer = poDS->GetLayer(0);
    if (poLayer->SetAttributeFilter(pszFilter) != OGRERR_NONE)
        return false;
    for (auto &c : cols)
    {
        c.i.clear();
        c.d.clear();
        c.present = false;
    }
    CPLStringList aosOptions;
    aosOptions.SetNameValue("INCLUDE_FID", "NO");
    ArrowArrayStream stream{};
    if (!poLayer->GetArrowStream(&stream, aosOptions.List()))
        return false;
    ArrowSchema schema{};
    bool ok = stream.get_schema(&stream, &schema) == 0;
    std::vector<int64_t> idx(cols.size(), -1);
    if (ok)
    {
        for (size_t k = 0; k < cols.size(); ++k)
        {
            for (int64_t j = 0; j < schema.n_children; ++j)
                if (EQUAL(schema.children[j]->name, cols[k].name))
                    idx[k] = j;
            cols[k].present = idx[k] >= 0;
            if (idx[k] < 0 && !cols[k].optional)
            {
                CPLError(CE_Failure, CPLE_AppDefined,
                         "%s: no column %s", poDS->GetDescription(),
                         cols[k].name);
                ok = false;
            }
        }
    }
    while (ok)
    {
        ArrowArray array{};
        if (stream.get_next(&stream, &array) != 0)
        {
            const char *pszErr = stream.get_last_error(&stream);
            CPLError(CE_Failure, CPLE_AppDefined, "%s: %s",
                     poDS->GetDescription(), pszErr ? pszErr : "read error");
            ok = false;
            break;
        }
        if (!array.release)
            break;
        for (size_t k = 0; ok && k < cols.size(); ++k)
        {
            if (idx[k] < 0)
                continue;
            const ArrowSchema *s = schema.children[idx[k]];
            const ArrowArray *a = array.children[idx[k]];
            ok = cols[k].real ? AppendArrow(s, a, 0, a->length, cols[k].d)
                              : AppendArrow(s, a, 0, a->length, cols[k].i);
            if (!ok)
                CPLError(CE_Failure, CPLE_AppDefined,
                         "%s: column %s has unsupported type %s",
                         poDS->GetDescription(), cols[k].name, s->format);
        }
        array.release(&array);
    }
    if (schema.release)
        schema.release(&schema);
    stream.release(&stream);
    poLayer->SetAttributeFilter(nullptr);
    return ok;
}

// Reads columns of nCount features of the one layer of poDS from feature
// index nStart on. Tables are sorted by tile, so this reads one tile; with
// Parquet, SetNextByIndex() seeks to the row group, which is much faster
// than an attribute filter.
bool ReadRange(GDALDataset *poDS, int64_t nStart, int64_t nCount,
               std::vector<ColumnValues> &cols)
{
    if (poDS->GetLayerCount() != 1)
        return false;
    OGRLayer *poLayer = poDS->GetLayer(0);
    const OGRFeatureDefn *poDefn = poLayer->GetLayerDefn();
    std::vector<int> idx(cols.size(), -1);
    for (size_t k = 0; k < cols.size(); ++k)
    {
        auto &c = cols[k];
        c.i.clear();
        c.d.clear();
        idx[k] = poDefn->GetFieldIndex(c.name);
        c.present = idx[k] >= 0;
        if (idx[k] < 0 && !c.optional)
        {
            CPLError(CE_Failure, CPLE_AppDefined, "%s: no column %s",
                     poDS->GetDescription(), c.name);
            return false;
        }
        if (c.real)
            c.d.reserve(static_cast<size_t>(nCount));
        else
            c.i.reserve(static_cast<size_t>(nCount));
    }
    poLayer->SetAttributeFilter(nullptr);
    poLayer->ResetReading();
    if (nStart > 0 && poLayer->SetNextByIndex(nStart) != OGRERR_NONE)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: cannot seek to record %s",
                 poDS->GetDescription(),
                 CPLSPrintf(CPL_FRMT_GIB, static_cast<GIntBig>(nStart)));
        return false;
    }
    for (int64_t n = 0; n < nCount; ++n)
    {
        std::unique_ptr<OGRFeature> poFeature(poLayer->GetNextFeature());
        if (!poFeature)
        {
            CPLError(CE_Failure, CPLE_AppDefined, "%s: fewer records than "
                     "the tiles table says", poDS->GetDescription());
            return false;
        }
        for (size_t k = 0; k < cols.size(); ++k)
        {
            if (idx[k] < 0)
                continue;
            if (cols[k].real)
                cols[k].d.push_back(poFeature->GetFieldAsDouble(idx[k]));
            else
                cols[k].i.push_back(poFeature->GetFieldAsInteger64(idx[k]));
        }
    }
    return true;
}

}  // namespace

bool BurnReader::Open(const std::string &osDir)
{
    m_dir = osDir;
    CPLJSONDocument oDoc;
    const std::string osManifest =
        CPLFormFilenameSafe(osDir.c_str(), MANIFEST_NAME, nullptr);
    if (!oDoc.Load(osManifest))
        return false;
    const auto oRoot = oDoc.GetRoot();
    BurnInfo &info = m_info;
    info.format_version = oRoot.GetString("burn_format");
    info.engine = oRoot.GetString("engine", "controlledburn-cpp");
    info.mode = oRoot.GetString("mode");
    info.table_format = oRoot.GetString("table_format");
    if (!ParseLayout(oRoot.GetString("layout", "runs-edges"), info.layout))
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: unknown layout %s",
                 osManifest.c_str(), oRoot.GetString("layout").c_str());
        return false;
    }
    info.has_values = oRoot.GetBool("has_values", true);
    info.id64 = oRoot.GetString("id_type", "int32") == "int64";

    const auto oGrid = oRoot.GetObj("grid");
    info.grid.nx = oGrid.GetInteger("XSIZE");
    info.grid.ny = oGrid.GetInteger("YSIZE");
    const auto oGT = oGrid.GetArray("GEOTRANSFORM");
    if (oGT.Size() != 6 || info.grid.nx <= 0 || info.grid.ny <= 0)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: invalid grid",
                 osManifest.c_str());
        return false;
    }
    for (int i = 0; i < 6; ++i)
        info.grid.gt[i] = oGT[i].ToDouble();
    info.grid.srs_wkt = oGrid.GetString("SRS");

    const auto oTiling = oRoot.GetObj("tiling");
    info.tiled = oTiling.IsValid();
    if (info.tiled)
        info.tiling.Init(info.grid, oTiling.GetInteger("TILE_XSIZE"),
                         oTiling.GetInteger("TILE_YSIZE"));
    else
        info.tiling.Init(info.grid, 0, 0);

    for (const auto &oChild : oRoot.GetObj("tables").GetChildren())
        info.tables[oChild.GetName()] = oChild.ToString();

    m_tiles.clear();
    if (info.tiled)
    {
        auto poDS = OpenTable("tiles");
        if (!poDS)
            return false;
        const bool bStretches = info.layout == Layout::Stretches;
        std::vector<ColumnValues> cols = {
            {"tile", false},
            {bStretches ? "n_stretches" : "n_runs", false},
            {bStretches ? "n_weights" : "n_edges", false},
            {"n_lines", false},
            {"n_points", false}};
        if (!ReadColumns(poDS.get(), nullptr, cols))
            return false;
        for (size_t i = 0; i < cols[0].i.size(); ++i)
        {
            TileCounts tc;
            tc.tile = cols[0].i[i];
            tc.runs = cols[1].i[i];
            tc.cells = cols[2].i[i];
            tc.lines = cols[3].i[i];
            tc.points = cols[4].i[i];
            m_tiles.push_back(tc);
        }
        std::sort(m_tiles.begin(), m_tiles.end(),
                  [](const TileCounts &a, const TileCounts &b)
                  { return a.tile < b.tile; });
        int64_t nRuns = 0, nCells = 0, nLines = 0, nPoints = 0;
        for (auto &tc : m_tiles)
        {
            tc.runs_start = nRuns;
            tc.cells_start = nCells;
            tc.lines_start = nLines;
            tc.points_start = nPoints;
            nRuns += tc.runs;
            nCells += tc.cells;
            nLines += tc.lines;
            nPoints += tc.points;
        }
    }
    return true;
}

int64_t BurnReader::FindTile(int64_t k) const
{
    const auto it = std::lower_bound(m_tiles.begin(), m_tiles.end(), k,
                                     [](const TileCounts &tc, int64_t v)
                                     { return tc.tile < v; });
    if (it == m_tiles.end() || it->tile != k)
        return -1;
    return it - m_tiles.begin();
}

bool BurnReader::ReadTile(int64_t k, Records &out, bool bPolygonsOnly)
{
    return ReadTileImpl(k, out, bPolygonsOnly, false);
}

bool BurnReader::ScanTile(int64_t k, Records &out, bool bPolygonsOnly)
{
    return ReadTileImpl(k, out, bPolygonsOnly, m_info.tiled);
}

bool BurnReader::ReadTileImpl(int64_t k, Records &out, bool bPolygonsOnly,
                              bool bSequential)
{
    const TileCounts *tc = nullptr;
    if (m_info.tiled && k >= 0)
    {
        const int64_t i = FindTile(k);
        if (i < 0)
            return true;
        tc = &m_tiles[static_cast<size_t>(i)];
    }

    // Each table's dataset stays open for the next tile.
    auto table = [this](const char *pszName) -> GDALDataset *
    {
        auto &poDS = m_impl->datasets[pszName];
        if (!poDS)
            poDS = OpenTable(pszName);
        return poDS.get();
    };
    // A whole table is read through its Arrow stream; a tile by position.
    auto read = [&](const char *pszName, int64_t nStart, int64_t nCount,
                    std::vector<ColumnValues> &cols) -> int
    {
        // 1: read, 0: skipped (no rows or no table), -1: error.
        if (tc && nCount == 0)
            return 0;
        if (m_info.tables.find(pszName) == m_info.tables.end())
            return 0;
        // A forward gap this small is cheaper to read through than to seek
        // over, so reads of tiles in order (as CreateCopy does) stream.
        constexpr int64_t SCAN_GAP = 1 << 20;
        bool bStream = bSequential;
        if (tc && !bStream)
        {
            const auto it = m_impl->cursors.find(pszName);
            const int64_t pos =
                it != m_impl->cursors.end() && it->second
                    ? it->second->Position()
                    : 0;
            bStream = nStart >= pos && nStart - pos <= SCAN_GAP;
        }
        if (tc && bStream)
        {
            auto &cursor = m_impl->cursors[pszName];
            if (!cursor || cursor->Position() > nStart)
            {
                cursor = std::make_unique<StreamCursor>();
                if (!cursor->Open(OpenTable(pszName)))
                    return -1;
            }
            const bool ok =
                cursor->Take(nStart - cursor->Position(), nullptr) &&
                cursor->Take(nCount, &cols);
            return ok ? 1 : -1;
        }
        GDALDataset *poDS = table(pszName);
        if (!poDS)
            return -1;
        const bool ok = tc ? ReadRange(poDS, nStart, nCount, cols)
                           : ReadColumns(poDS, nullptr, cols);
        return ok ? 1 : -1;
    };
    auto i32 = [](int64_t v) { return static_cast<int32_t>(v); };

    if (m_info.layout == Layout::RunsEdges)
    {
        std::vector<ColumnValues> rc = {{"row", false},
                                        {"col_start", false},
                                        {"col_end", false},
                                        {"id", false}};
        int st = read("runs", tc ? tc->runs_start : 0, tc ? tc->runs : 0, rc);
        if (st < 0)
            return false;
        if (st > 0)
            for (size_t i = 0; i < rc[0].i.size(); ++i)
                out.runs.push_back({i32(rc[0].i[i]), i32(rc[1].i[i]),
                                    i32(rc[2].i[i]), rc[3].i[i], 1.0f});
        std::vector<ColumnValues> ec = {
            {"row", false}, {"col", false}, {"fraction", true}, {"id", false}};
        st = read("edges", tc ? tc->cells_start : 0, tc ? tc->cells : 0, ec);
        if (st < 0)
            return false;
        if (st > 0)
            for (size_t i = 0; i < ec[0].i.size(); ++i)
                out.cells.push_back({i32(ec[0].i[i]), i32(ec[1].i[i]),
                                     ec[3].i[i],
                                     static_cast<float>(ec[2].d[i])});
    }
    else
    {
        std::vector<ColumnValues> sc = {{"id", false},
                                        {"row", false},
                                        {"col_start", false},
                                        {"col_end", false},
                                        {"value_ptr", false, true}};
        int st = read("stretches", tc ? tc->runs_start : 0, tc ? tc->runs : 0, sc);
        if (st < 0)
            return false;
        std::vector<ColumnValues> wc = {{"weight", true}};
        const bool bValues = m_info.has_values && sc[4].present;
        if (st > 0 && bValues &&
            read("weights", tc ? tc->cells_start : 0, tc ? tc->cells : 0, wc) < 0)
            return false;
        const auto &w = wc[0].d;
        const size_t n = sc[0].i.size();
        const int64_t base = n > 0 && bValues ? sc[4].i[0] : 0;
        for (size_t s = 0; s < n; ++s)
        {
            const int32_t row = i32(sc[1].i[s]);
            const int32_t c0 = i32(sc[2].i[s]);
            const int32_t c1 = i32(sc[3].i[s]);
            const int64_t id = sc[0].i[s];
            if (!bValues)
            {
                out.runs.push_back({row, c0, c1, id, 1.0f});
                continue;
            }
            const int64_t v0 = sc[4].i[s] - base;
            const int64_t v1 = s + 1 < n ? sc[4].i[s + 1] - base
                                         : static_cast<int64_t>(w.size());
            if (v0 < 0 || v1 < v0 || v1 > static_cast<int64_t>(w.size()) ||
                c1 < c0 || (v1 - v0 != 1 && v1 - v0 != c1 - c0))
            {
                CPLError(CE_Failure, CPLE_AppDefined,
                         "%s: inconsistent value_ptr at stretch %d",
                         m_dir.c_str(), static_cast<int>(s));
                return false;
            }
            if (v1 - v0 == 1)
                out.runs.push_back(
                    {row, c0, c1, id, static_cast<float>(w[v0])});
            else
                for (int32_t c = c0; c < c1; ++c)
                    out.cells.push_back(
                        {row, c, id, static_cast<float>(w[v0 + (c - c0)])});
        }
    }
    if (bPolygonsOnly)
        return true;

    std::vector<ColumnValues> lc = {
        {"row", false}, {"col", false}, {"length", true}, {"id", false}};
    int st = read("lines", tc ? tc->lines_start : 0, tc ? tc->lines : 0, lc);
    if (st < 0)
        return false;
    if (st > 0)
        for (size_t i = 0; i < lc[0].i.size(); ++i)
            out.lines.push_back({i32(lc[0].i[i]), i32(lc[1].i[i]), lc[3].i[i],
                                 static_cast<float>(lc[2].d[i])});
    std::vector<ColumnValues> pc = {{"row", false}, {"col", false},
                                    {"id", false}};
    st = read("points", tc ? tc->points_start : 0, tc ? tc->points : 0, pc);
    if (st < 0)
        return false;
    if (st > 0)
        for (size_t i = 0; i < pc[0].i.size(); ++i)
            out.points.push_back(
                {i32(pc[0].i[i]), i32(pc[1].i[i]), pc[2].i[i]});
    return true;
}

bool BurnReader::ReadAll(Records &out, bool bPolygonsOnly)
{
    return ReadTile(-1, out, bPolygonsOnly);
}

bool BurnReader::ReadFeatures(std::vector<int64_t> &fids)
{
    fids.clear();
    auto poDS = OpenTable("features");
    if (!poDS)
        return m_info.tables.find("features") == m_info.tables.end();
    std::vector<ColumnValues> cols = {{"id", false}, {"fid", false}};
    if (!ReadColumns(poDS.get(), nullptr, cols))
        return false;
    for (size_t i = 0; i < cols[0].i.size(); ++i)
    {
        const int64_t id = cols[0].i[i];
        if (id < 0)
            continue;
        if (static_cast<uint64_t>(id) >= fids.size())
            fids.resize(static_cast<size_t>(id) + 1, -1);
        fids[static_cast<size_t>(id)] = cols[1].i[i];
    }
    return true;
}

bool BurnReader::ReadNotes(std::vector<Note> &notes)
{
    notes.clear();
    auto poDS = OpenTable("notes");
    if (!poDS)
        return m_info.tables.find("notes") == m_info.tables.end();
    if (poDS->GetLayerCount() != 1)
        return false;
    for (auto &&poFeature : poDS->GetLayer(0))
        notes.push_back({poFeature->GetFieldAsInteger64(0),
                         poFeature->GetFieldAsString(1)});
    return true;
}

}  // namespace gdalburn
