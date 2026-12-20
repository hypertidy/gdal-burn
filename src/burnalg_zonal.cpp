// gdal driver burn zonal: summarise a value raster by the features of a
// burn, weighting each cell by its coverage fraction.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

#include "cpl_string.h"
#include "gdal_priv.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

namespace
{

struct Stats
{
    double weight = 0;
    double sum = 0;
    double min = std::numeric_limits<double>::infinity();
    double max = -std::numeric_limits<double>::infinity();
};

class BurnZonalAlgorithm final : public GDALAlgorithm
{
  public:
    BurnZonalAlgorithm()
        : GDALAlgorithm("zonal",
                        "Coverage-weighted statistics of a raster by burn "
                        "feature",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddArg("input", 'i', "Input burn directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("raster", 'r', "Value raster, on the burn's grid", &m_raster,
               GDAL_OF_RASTER)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output table (.csv or .parquet, or use -f)",
               &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("band", 'b', "Band of the value raster", &m_band)
            .SetDefault(m_band)
            .SetMinValueIncluded(1);
        AddArg("output-format", 'f', "OGR driver for the output table",
               &m_format);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    std::string m_input{};
    GDALArgDatasetValue m_raster{};
    std::string m_output{};
    int m_band = 1;
    std::string m_format{};
};

bool SameGrid(const Grid &grid, GDALDataset *poDS)
{
    GDALGeoTransform gt;
    if (poDS->GetRasterXSize() != grid.nx ||
        poDS->GetRasterYSize() != grid.ny || poDS->GetGeoTransform(gt) != CE_None)
        return false;
    for (int i = 0; i < 6; ++i)
    {
        const double tol = 1e-9 * std::max(1.0, std::fabs(grid.gt[i]));
        if (std::fabs(gt[i] - grid.gt[i]) > tol)
            return false;
    }
    return true;
}

bool BurnZonalAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                 void *pProgressData)
{
    Burn burn;
    if (!ReadBurn(m_input, burn))
        return false;
    auto poRaster = m_raster.GetDatasetRef();
    if (!SameGrid(burn.grid, poRaster))
    {
        ReportError(CE_Failure, CPLE_AppDefined,
                    "%s is not on the burn's grid (size and geotransform "
                    "must match; warp it first)",
                    m_raster.GetName().c_str());
        return false;
    }
    if (m_band > poRaster->GetRasterCount())
    {
        ReportError(CE_Failure, CPLE_IllegalArg, "No band %d", m_band);
        return false;
    }
    auto poBand = poRaster->GetRasterBand(m_band);
    int bHasNoData = FALSE;
    const double dfNoData = poBand->GetNoDataValue(&bHasNoData);

    const auto &res = burn.result;
    const int nx = burn.grid.nx;
    const int ny = burn.grid.ny;
    RowIndex runIndex, edgeIndex;
    runIndex.Build(res.runs, ny);
    edgeIndex.Build(res.edges, ny);

    std::vector<Stats> stats(burn.fids.size());
    auto add = [&](int id, double w, double v)
    {
        if (id < 0 || static_cast<size_t>(id) >= stats.size() ||
            std::isnan(v) || (bHasNoData && v == dfNoData))
            return;
        Stats &s = stats[static_cast<size_t>(id)];
        s.weight += w;
        s.sum += w * v;
        s.min = std::min(s.min, v);
        s.max = std::max(s.max, v);
    };

    // Each row of the value raster is read at most once, and only if the
    // burn has records in it.
    std::vector<double> values(static_cast<size_t>(nx));
    for (int row = 0; row < ny; ++row)
    {
        if (runIndex.Begin(row) == runIndex.End(row) &&
            edgeIndex.Begin(row) == edgeIndex.End(row))
            continue;
        if (poBand->RasterIO(GF_Read, 0, row, nx, 1, values.data(), nx, 1,
                             GDT_Float64, 0, 0, nullptr) != CE_None)
            return false;
        for (size_t k = runIndex.Begin(row); k < runIndex.End(row); ++k)
        {
            const auto &r = res.runs[runIndex.order[k]];
            for (int c = std::max(r.col_start, 0); c < std::min(r.col_end, nx);
                 ++c)
                add(r.id, 1.0, values[c]);
        }
        for (size_t k = edgeIndex.Begin(row); k < edgeIndex.End(row); ++k)
        {
            const auto &e = res.edges[edgeIndex.order[k]];
            if (e.col >= 0 && e.col < nx)
                add(e.id, e.fraction, values[e.col]);
        }
        if (pfnProgress &&
            !pfnProgress(static_cast<double>(row + 1) / ny, "", pProgressData))
            return false;
    }

    std::string osFormat = m_format;
    if (osFormat.empty())
    {
        const std::string osExt = CPLGetExtensionSafe(m_output.c_str());
        if (EQUAL(osExt.c_str(), "parquet"))
            osFormat = "Parquet";
        else if (EQUAL(osExt.c_str(), "csv"))
            osFormat = "CSV";
        else
        {
            ReportError(CE_Failure, CPLE_IllegalArg,
                        "Cannot guess the format of %s: use -f",
                        m_output.c_str());
            return false;
        }
    }
    auto poDriver = GetGDALDriverManager()->GetDriverByName(osFormat.c_str());
    if (!poDriver)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Driver %s not available",
                    osFormat.c_str());
        return false;
    }
    std::unique_ptr<GDALDataset> poOut(
        poDriver->Create(m_output.c_str(), 0, 0, 0, GDT_Unknown, nullptr));
    if (!poOut)
        return false;
    OGRLayer *poLayer = poOut->CreateLayer(
        CPLGetBasenameSafe(m_output.c_str()).c_str(), nullptr, wkbNone,
        nullptr);
    if (!poLayer)
        return false;
    const struct
    {
        const char *name;
        OGRFieldType type;
    } fields[] = {{"id", OFTInteger},   {"fid", OFTInteger64},
                  {"weight", OFTReal},  {"sum", OFTReal},
                  {"mean", OFTReal},    {"min", OFTReal},
                  {"max", OFTReal}};
    for (const auto &f : fields)
    {
        OGRFieldDefn oField(f.name, f.type);
        if (poLayer->CreateField(&oField) != OGRERR_NONE)
            return false;
    }
    for (size_t i = 0; i < stats.size(); ++i)
    {
        const Stats &s = stats[i];
        OGRFeature oFeature(poLayer->GetLayerDefn());
        oFeature.SetField(0, static_cast<int>(i));
        oFeature.SetField(1, static_cast<GIntBig>(burn.fids[i]));
        oFeature.SetField(2, s.weight);
        oFeature.SetField(3, s.sum);
        if (s.weight > 0)
        {
            oFeature.SetField(4, s.sum / s.weight);
            oFeature.SetField(5, s.min);
            oFeature.SetField(6, s.max);
        }
        if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE)
            return false;
    }
    return poOut->Close() == CE_None;
}

}  // namespace

GDALAlgorithm *NewZonalAlgorithm()
{
    return new BurnZonalAlgorithm();
}

}  // namespace gdalburn
