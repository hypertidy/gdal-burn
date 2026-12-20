#include "burnio.hpp"

#include <memory>

#include "cpl_conv.h"
#include "cpl_json.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "gdal_priv.h"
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

struct Column
{
    const char *name;
    OGRFieldType type;
    OGRFieldSubType subtype;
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

// Creates one dataset holding one attribute-only layer and returns it with
// the layer, or nullptr on failure.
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

template <class Record, class Fill>
bool WriteTable(GDALDriver *poDriver, const std::string &osDir,
                const std::string &osExt, const char *pszName,
                const std::vector<Column> &cols,
                const std::vector<Record> &records, Fill fill,
                CPLJSONObject &oTables)
{
    const std::string osFile = std::string(pszName) + "." + osExt;
    const std::string osPath =
        CPLFormFilenameSafe(osDir.c_str(), osFile.c_str(), nullptr);
    OGRLayer *poLayer = nullptr;
    auto poDS = CreateTable(poDriver, osPath, pszName, cols, poLayer);
    if (!poDS)
        return false;
    const bool bTransaction = poLayer->StartTransaction() == OGRERR_NONE;
    for (const auto &r : records)
    {
        OGRFeature oFeature(poLayer->GetLayerDefn());
        fill(oFeature, r);
        if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE)
            return false;
    }
    if (bTransaction && poLayer->CommitTransaction() != OGRERR_NONE)
        return false;
    if (poDS->Close() != CE_None)
        return false;
    oTables.Add(pszName, osFile);
    return true;
}

const OGRFieldType I32 = OFTInteger;
const OGRFieldSubType NONE = OFSTNone;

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

    bool ok = WriteTable(
        poDriver, osDir, osExt, "runs",
        {{"row", I32, NONE},
         {"col_start", I32, NONE},
         {"col_end", I32, NONE},
         {"id", I32, NONE}},
        res.runs,
        [](OGRFeature &f, const controlledburn::GridRun &r)
        {
            f.SetField(0, r.row);
            f.SetField(1, r.col_start);
            f.SetField(2, r.col_end);
            f.SetField(3, r.id);
        },
        oTables);
    ok = ok && WriteTable(
                   poDriver, osDir, osExt, "edges",
                   {{"row", I32, NONE},
                    {"col", I32, NONE},
                    {"fraction", OFTReal, OFSTFloat32},
                    {"id", I32, NONE}},
                   res.edges,
                   [](OGRFeature &f, const controlledburn::GridEdge &r)
                   {
                       f.SetField(0, r.row);
                       f.SetField(1, r.col);
                       f.SetField(2, static_cast<double>(r.fraction));
                       f.SetField(3, r.id);
                   },
                   oTables);
    ok = ok && WriteTable(
                   poDriver, osDir, osExt, "lines",
                   {{"row", I32, NONE},
                    {"col", I32, NONE},
                    {"length", OFTReal, OFSTFloat32},
                    {"id", I32, NONE}},
                   res.lines,
                   [](OGRFeature &f, const controlledburn::GridLine &r)
                   {
                       f.SetField(0, r.row);
                       f.SetField(1, r.col);
                       f.SetField(2, static_cast<double>(r.length));
                       f.SetField(3, r.id);
                   },
                   oTables);
    ok = ok && WriteTable(
                   poDriver, osDir, osExt, "points",
                   {{"row", I32, NONE}, {"col", I32, NONE}, {"id", I32, NONE}},
                   res.points,
                   [](OGRFeature &f, const controlledburn::GridPoint &r)
                   {
                       f.SetField(0, r.row);
                       f.SetField(1, r.col);
                       f.SetField(2, r.id);
                   },
                   oTables);
    ok = ok && WriteTable(
                   poDriver, osDir, osExt, "notes",
                   {{"geom_index", I32, NONE}, {"message", OFTString, NONE}},
                   res.notes,
                   [](OGRFeature &f, const controlledburn::BurnResult::Note &r)
                   {
                       f.SetField(0, r.geom_index);
                       f.SetField(1, r.message.c_str());
                   },
                   oTables);
    std::vector<int64_t> ids(burn.fids.size());
    for (size_t i = 0; i < ids.size(); ++i)
        ids[i] = static_cast<int64_t>(i);
    ok = ok && WriteTable(
                   poDriver, osDir, osExt, "features",
                   {{"id", I32, NONE}, {"fid", OFTInteger64, NONE}}, ids,
                   [&burn](OGRFeature &f, int64_t i)
                   {
                       f.SetField(0, static_cast<int>(i));
                       f.SetField(1, static_cast<GIntBig>(
                                         burn.fids[static_cast<size_t>(i)]));
                   },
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
                     });
}

}  // namespace gdalburn
