#include "burnio.hpp"

#include <algorithm>
#include <array>
#include <memory>

#include "cpl_conv.h"
#include "cpl_json.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "gdal_priv.h"
#include "ogr_recordbatch.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

controlledburn::GridSpec Grid::Spec() const
{
    controlledburn::GridSpec s{};
    s.xmin = gt[0];
    s.xmax = gt[0] + gt[1] * nx;
    s.ymax = gt[3];
    s.ymin = gt[3] + gt[5] * ny;
    s.ncol = nx;
    s.nrow = ny;
    return s;
}

namespace
{

// One column of a table: its OGR field type and, for numeric columns, its
// Arrow format and values.
struct Column
{
    const char *name;
    OGRFieldType type;
    OGRFieldSubType subtype;
    const char *arrowFormat;  // "i" int32, "l" int64, "f" float32
    const void *values;
    size_t elementSize;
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
    poLayer = poDS->CreateLayer(pszName, nullptr, wkbNone, nullptr);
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

bool FinishTable(std::unique_ptr<GDALDataset> poDS, const char *pszName,
                 const std::string &osFile, CPLJSONObject &oTables)
{
    if (poDS->Close() != CE_None)
        return false;
    oTables.Add(pszName, osFile);
    return true;
}

bool WriteNumericTable(GDALDriver *poDriver, const std::string &osDir,
                       const std::string &osExt, const char *pszName,
                       const std::vector<Column> &cols, int64_t nRows,
                       CPLJSONObject &oTables)
{
    const std::string osFile = std::string(pszName) + "." + osExt;
    const std::string osPath =
        CPLFormFilenameSafe(osDir.c_str(), osFile.c_str(), nullptr);
    OGRLayer *poLayer = nullptr;
    auto poDS = CreateTable(poDriver, osPath, pszName, cols, poLayer);
    if (!poDS || !WriteColumns(poLayer, cols, nRows))
        return false;
    return FinishTable(std::move(poDS), pszName, osFile, oTables);
}

// Notes hold strings and are few, so they are written feature by feature.
bool WriteNotes(GDALDriver *poDriver, const std::string &osDir,
                const std::string &osExt,
                const std::vector<controlledburn::BurnResult::Note> &notes,
                CPLJSONObject &oTables)
{
    const char *pszName = "notes";
    const std::string osFile = std::string(pszName) + "." + osExt;
    const std::string osPath =
        CPLFormFilenameSafe(osDir.c_str(), osFile.c_str(), nullptr);
    OGRLayer *poLayer = nullptr;
    auto poDS = CreateTable(
        poDriver, osPath, pszName,
        {{"geom_index", OFTInteger, OFSTNone, "i", nullptr, 0},
         {"message", OFTString, OFSTNone, "u", nullptr, 0}},
        poLayer);
    if (!poDS)
        return false;
    for (const auto &note : notes)
    {
        OGRFeature oFeature(poLayer->GetLayerDefn());
        oFeature.SetField(0, note.geom_index);
        oFeature.SetField(1, note.message.c_str());
        if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE)
            return false;
    }
    return FinishTable(std::move(poDS), pszName, osFile, oTables);
}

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

}  // namespace

bool WriteBurn(const std::string &osDir, const std::string &osFormat,
               const Burn &burn)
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
    const std::string osExt = Extension(poDriver);
    const auto &res = burn.result;
    CPLJSONObject oTables;

    // The burn's records are arrays of structs; the tables want columns.
    std::vector<int32_t> row, c0, c1, id;
    std::vector<float> measure;
    auto reset = [&](size_t n)
    {
        row.resize(n);
        c0.resize(n);
        c1.resize(n);
        id.resize(n);
        measure.resize(n);
    };

    reset(res.runs.size());
    for (size_t i = 0; i < res.runs.size(); ++i)
    {
        const auto &r = res.runs[i];
        row[i] = r.row;
        c0[i] = r.col_start;
        c1[i] = r.col_end;
        id[i] = r.id;
    }
    bool ok = WriteNumericTable(
        poDriver, osDir, osExt, "runs",
        {I32("row", row), I32("col_start", c0), I32("col_end", c1),
         I32("id", id)},
        static_cast<int64_t>(res.runs.size()), oTables);

    reset(res.edges.size());
    for (size_t i = 0; i < res.edges.size(); ++i)
    {
        const auto &r = res.edges[i];
        row[i] = r.row;
        c0[i] = r.col;
        measure[i] = r.fraction;
        id[i] = r.id;
    }
    ok = ok && WriteNumericTable(poDriver, osDir, osExt, "edges",
                                 {I32("row", row), I32("col", c0),
                                  F32("fraction", measure), I32("id", id)},
                                 static_cast<int64_t>(res.edges.size()),
                                 oTables);

    reset(res.lines.size());
    for (size_t i = 0; i < res.lines.size(); ++i)
    {
        const auto &r = res.lines[i];
        row[i] = r.row;
        c0[i] = r.col;
        measure[i] = r.length;
        id[i] = r.id;
    }
    ok = ok && WriteNumericTable(poDriver, osDir, osExt, "lines",
                                 {I32("row", row), I32("col", c0),
                                  F32("length", measure), I32("id", id)},
                                 static_cast<int64_t>(res.lines.size()),
                                 oTables);

    reset(res.points.size());
    for (size_t i = 0; i < res.points.size(); ++i)
    {
        const auto &r = res.points[i];
        row[i] = r.row;
        c0[i] = r.col;
        id[i] = r.id;
    }
    ok = ok && WriteNumericTable(poDriver, osDir, osExt, "points",
                                 {I32("row", row), I32("col", c0),
                                  I32("id", id)},
                                 static_cast<int64_t>(res.points.size()),
                                 oTables);

    ok = ok && WriteNotes(poDriver, osDir, osExt, res.notes, oTables);

    reset(burn.fids.size());
    for (size_t i = 0; i < burn.fids.size(); ++i)
        id[i] = static_cast<int32_t>(i);
    ok = ok && WriteNumericTable(poDriver, osDir, osExt, "features",
                                 {I32("id", id), I64("fid", burn.fids)},
                                 static_cast<int64_t>(burn.fids.size()),
                                 oTables);
    if (!ok)
        return false;

    CPLJSONDocument oDoc;
    auto oRoot = oDoc.GetRoot();
    oRoot.Add("burn_format", FORMAT_VERSION);
    oRoot.Add("engine", "controlledburn-cpp");
    oRoot.Add("mode", burn.mode);
    oRoot.Add("fill_rule", "nonzero-winding");
    oRoot.Add("edge_threshold", 1e-6);
    oRoot.Add("table_format", pszFormat);
    CPLJSONObject oGrid;
    oGrid.Add("XSIZE", burn.grid.nx);
    oGrid.Add("YSIZE", burn.grid.ny);
    CPLJSONArray oGT;
    for (double v : burn.grid.gt)
        oGT.Add(v);
    oGrid.Add("GEOTRANSFORM", oGT);
    oGrid.Add("SRS", burn.grid.srs_wkt);
    oRoot.Add("grid", oGrid);
    oRoot.Add("tables", oTables);
    const std::string osManifest =
        CPLFormFilenameSafe(osDir.c_str(), MANIFEST_NAME, nullptr);
    return oDoc.Save(osManifest);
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

namespace
{

// Calls fn(feature) for every feature of the table named in the manifest;
// a table missing from the manifest is treated as empty.
template <class Fn>
bool ReadTable(const std::string &osDir, const CPLJSONObject &oTables,
               const char *pszName, Fn fn)
{
    const std::string osFile = oTables.GetString(pszName);
    if (osFile.empty())
        return true;
    const std::string osPath =
        CPLFormFilenameSafe(osDir.c_str(), osFile.c_str(), nullptr);
    std::unique_ptr<GDALDataset> poDS(GDALDataset::Open(
        osPath.c_str(), GDAL_OF_VECTOR | GDAL_OF_VERBOSE_ERROR));
    if (!poDS || poDS->GetLayerCount() != 1)
        return false;
    for (auto &&poFeature : poDS->GetLayer(0))
        fn(*poFeature);
    return true;
}

}  // namespace

bool ReadBurn(const std::string &osDir, Burn &burn)
{
    CPLJSONDocument oDoc;
    const std::string osManifest =
        CPLFormFilenameSafe(osDir.c_str(), MANIFEST_NAME, nullptr);
    if (!oDoc.Load(osManifest))
        return false;
    const auto oRoot = oDoc.GetRoot();
    const auto oGrid = oRoot.GetObj("grid");
    burn.mode = oRoot.GetString("mode");
    burn.grid.nx = oGrid.GetInteger("XSIZE");
    burn.grid.ny = oGrid.GetInteger("YSIZE");
    const auto oGT = oGrid.GetArray("GEOTRANSFORM");
    if (oGT.Size() != 6 || burn.grid.nx <= 0 || burn.grid.ny <= 0)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: invalid grid",
                 osManifest.c_str());
        return false;
    }
    for (int i = 0; i < 6; ++i)
        burn.grid.gt[i] = oGT[i].ToDouble();
    burn.grid.srs_wkt = oGrid.GetString("SRS");

    const auto oTables = oRoot.GetObj("tables");
    auto &res = burn.result;
    return ReadTable(osDir, oTables, "runs",
                     [&res](const OGRFeature &f)
                     {
                         res.runs.push_back({f.GetFieldAsInteger(0),
                                             f.GetFieldAsInteger(1),
                                             f.GetFieldAsInteger(2),
                                             f.GetFieldAsInteger(3)});
                     }) &&
           ReadTable(osDir, oTables, "edges",
                     [&res](const OGRFeature &f)
                     {
                         res.edges.push_back(
                             {f.GetFieldAsInteger(0), f.GetFieldAsInteger(1),
                              static_cast<float>(f.GetFieldAsDouble(2)),
                              f.GetFieldAsInteger(3)});
                     }) &&
           ReadTable(osDir, oTables, "lines",
                     [&res](const OGRFeature &f)
                     {
                         res.lines.push_back(
                             {f.GetFieldAsInteger(0), f.GetFieldAsInteger(1),
                              static_cast<float>(f.GetFieldAsDouble(2)),
                              f.GetFieldAsInteger(3)});
                     }) &&
           ReadTable(osDir, oTables, "points",
                     [&res](const OGRFeature &f)
                     {
                         res.points.push_back({f.GetFieldAsInteger(0),
                                               f.GetFieldAsInteger(1),
                                               f.GetFieldAsInteger(2)});
                     }) &&
           ReadTable(osDir, oTables, "features",
                     [&burn](const OGRFeature &f)
                     {
                         const int id = f.GetFieldAsInteger(0);
                         if (id < 0)
                             return;
                         if (static_cast<size_t>(id) >= burn.fids.size())
                             burn.fids.resize(static_cast<size_t>(id) + 1, -1);
                         burn.fids[static_cast<size_t>(id)] =
                             f.GetFieldAsInteger64(1);
                     });
}

}  // namespace gdalburn
