// gdal driver burn create: burn the features of a vector layer onto a grid
// and write the sparse tables.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>

#include "gdal_priv.h"
#include "ogr_spatialref.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

namespace
{

const char *const kWkt2[] = {"FORMAT=WKT2_2019", nullptr};

class BurnCreateAlgorithm final : public GDALAlgorithm
{
  public:
    BurnCreateAlgorithm()
        : GDALAlgorithm("create",
                        "Burn vector features onto a grid as sparse tables",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddInputDatasetArg(&m_input, GDAL_OF_VECTOR);
        AddArg("output", 'o', "Output burn directory", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("layer", 'l', "Input layer name (default: the first)",
               &m_layer);
        AddArg("like", 0, "Raster whose grid to burn onto", &m_like,
               GDAL_OF_RASTER);
        AddArg("extent", 0, "Grid extent: xmin,ymin,xmax,ymax", &m_extent)
            .SetMinCount(4)
            .SetMaxCount(4)
            .SetRepeatedArgAllowed(false);
        AddArg("size", 0, "Grid size in cells: ncol,nrow", &m_size)
            .SetMinCount(2)
            .SetMaxCount(2)
            .SetRepeatedArgAllowed(false);
        AddArg("mode", 0, "coverage (exact fractions) or approx (cell centre)",
               &m_mode)
            .SetChoices("coverage", "approx")
            .SetDefault(m_mode);
        AddArg("threads", 'j', "Threads (0: all cores)", &m_threads)
            .SetDefault(m_threads)
            .SetMinValueIncluded(0);
        AddArg("table-format", 0,
               "OGR driver for the tables (default: Parquet, else CSV)",
               &m_tableFormat);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    bool MakeGrid(OGRLayer *poLayer, Grid &grid);

    GDALArgDatasetValue m_input{};
    GDALArgDatasetValue m_like{};
    std::string m_output{};
    std::string m_layer{};
    std::vector<double> m_extent{};
    std::vector<int> m_size{};
    std::string m_mode = "coverage";
    int m_threads = 0;
    std::string m_tableFormat{};
};

bool BurnCreateAlgorithm::MakeGrid(OGRLayer *poLayer, Grid &grid)
{
    if (auto poLike = m_like.GetDatasetRef())
    {
        if (!m_extent.empty() || !m_size.empty())
        {
            ReportError(CE_Failure, CPLE_IllegalArg,
                        "--like cannot be combined with --extent or --size");
            return false;
        }
        GDALGeoTransform gt;
        if (poLike->GetGeoTransform(gt) != CE_None)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "%s has no geotransform", m_like.GetName().c_str());
            return false;
        }
        if (gt[2] != 0 || gt[4] != 0 || !(gt[5] < 0))
        {
            ReportError(CE_Failure, CPLE_NotSupported,
                        "Only north-up grids without rotation are supported "
                        "so far");
            return false;
        }
        for (int i = 0; i < 6; ++i)
            grid.gt[i] = gt[i];
        grid.nx = poLike->GetRasterXSize();
        grid.ny = poLike->GetRasterYSize();
        if (auto poSRS = poLike->GetSpatialRef())
            grid.srs_wkt = poSRS->exportToWkt(kWkt2);
        return true;
    }
    if (m_extent.size() != 4 || m_size.size() != 2)
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "Give either --like, or both --extent and --size");
        return false;
    }
    grid.nx = m_size[0];
    grid.ny = m_size[1];
    if (grid.nx <= 0 || grid.ny <= 0 || !(m_extent[2] > m_extent[0]) ||
        !(m_extent[3] > m_extent[1]))
    {
        ReportError(CE_Failure, CPLE_IllegalArg, "Invalid --extent or --size");
        return false;
    }
    grid.gt = {m_extent[0], (m_extent[2] - m_extent[0]) / grid.nx, 0,
               m_extent[3], 0, -(m_extent[3] - m_extent[1]) / grid.ny};
    if (auto poSRS = poLayer->GetSpatialRef())
        grid.srs_wkt = poSRS->exportToWkt(kWkt2);
    return true;
}

bool BurnCreateAlgorithm::RunImpl(GDALProgressFunc, void *)
{
    auto poSrcDS = m_input.GetDatasetRef();
    OGRLayer *poLayer = m_layer.empty() ? poSrcDS->GetLayer(0)
                                        : poSrcDS->GetLayerByName(m_layer.c_str());
    if (!poLayer)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Layer not found");
        return false;
    }

    Burn burn;
    burn.mode = m_mode;
    if (!MakeGrid(poLayer, burn.grid))
        return false;

    std::unique_ptr<OGRCoordinateTransformation> poCT;
    const OGRSpatialReference *poLayerSRS = poLayer->GetSpatialRef();
    if (poLayerSRS && !burn.grid.srs_wkt.empty())
    {
        OGRSpatialReference oGridSRS;
        oGridSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
        oGridSRS.importFromWkt(burn.grid.srs_wkt.c_str());
        if (!poLayerSRS->IsSame(&oGridSRS))
        {
            poCT.reset(
                OGRCreateCoordinateTransformation(poLayerSRS, &oGridSRS));
            if (!poCT)
                return false;
        }
    }

    // The WKB buffers must outlive the spans that point into them.
    std::vector<std::vector<GByte>> wkb;
    for (auto &&poFeature : poLayer)
    {
        burn.fids.push_back(poFeature->GetFID());
        std::vector<GByte> buf;
        if (OGRGeometry *poGeom = poFeature->GetGeometryRef())
        {
            if (poCT && poGeom->transform(poCT.get()) != OGRERR_NONE)
            {
                ReportError(CE_Failure, CPLE_AppDefined,
                            "Cannot reproject feature " CPL_FRMT_GIB,
                            static_cast<GIntBig>(poFeature->GetFID()));
                return false;
            }
            buf.resize(poGeom->WkbSize());
            poGeom->exportToWkb(wkbNDR, buf.data(), wkbVariantIso);
        }
        wkb.push_back(std::move(buf));
    }
    std::vector<controlledburn::WKBSpan> spans;
    spans.reserve(wkb.size());
    for (const auto &b : wkb)
        spans.push_back({b.data(), b.size()});

    const auto opts = m_mode == "approx" ? controlledburn::BurnOptions::approx()
                                         : controlledburn::BurnOptions::coverage();
    try
    {
        burn.result = controlledburn::burn_wkb_par(
            spans, burn.grid.Spec(), opts, static_cast<unsigned>(m_threads));
    }
    catch (const std::exception &e)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Burn failed: %s", e.what());
        return false;
    }
    return WriteBurn(m_output, m_tableFormat, burn);
}

}  // namespace

GDALAlgorithm *NewCreateAlgorithm()
{
    return new BurnCreateAlgorithm();
}

}  // namespace gdalburn
