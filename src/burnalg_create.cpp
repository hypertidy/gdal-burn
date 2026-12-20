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
        AddArg("layout", 0,
               "Polygon tables: runs-edges (controlledburn) or stretches "
               "(burnscars)",
               &m_layout)
            .SetChoices("runs-edges", "stretches")
            .SetDefault(m_layout);
        AddArg("tile-size", 0,
               "Tile size in cells: width,height (records are grouped by "
               "tile; 0,0 for one tile)",
               &m_tileSize)
            .SetMinCount(2)
            .SetMaxCount(2)
            .SetRepeatedArgAllowed(false);
        AddArg("id-type", 0, "Integer type of the feature id columns",
               &m_idType)
            .SetChoices("int32", "int64")
            .SetDefault(m_idType);
        AddArg("where", 0, "Attribute filter on the input layer", &m_where);
        AddProgressArg();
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
    std::string m_layout = "runs-edges";
    std::vector<int> m_tileSize{};
    std::string m_idType = "int32";
    std::string m_where{};
};

// Grid coordinates to controlledburn's index space (x = column,
// y = -line), for grids that are not north-up.
class IndexSpaceTransform final : public OGRCoordinateTransformation
{
  public:
    explicit IndexSpaceTransform(const Grid &grid) : m_grid(grid)
    {
    }

    const OGRSpatialReference *GetSourceCS() const override
    {
        return nullptr;
    }

    const OGRSpatialReference *GetTargetCS() const override
    {
        return nullptr;
    }

    int Transform(size_t nCount, double *x, double *y, double *, double *,
                  int *pabSuccess) override
    {
        bool ok = true;
        for (size_t i = 0; i < nCount; ++i)
        {
            const bool b = m_grid.ToIndexSpace(x[i], y[i]);
            if (pabSuccess)
                pabSuccess[i] = b;
            ok = ok && b;
        }
        return ok;
    }

    OGRCoordinateTransformation *Clone() const override
    {
        return new IndexSpaceTransform(m_grid);
    }

    OGRCoordinateTransformation *GetInverse() const override
    {
        return nullptr;
    }

  private:
    Grid m_grid;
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
        if (gt[1] * gt[5] - gt[2] * gt[4] == 0)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "%s has a degenerate geotransform",
                        m_like.GetName().c_str());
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

bool BurnCreateAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                  void *pProgressData)
{
    auto poSrcDS = m_input.GetDatasetRef();
    OGRLayer *poLayer = m_layer.empty() ? poSrcDS->GetLayer(0)
                                        : poSrcDS->GetLayerByName(m_layer.c_str());
    if (!poLayer)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Layer not found");
        return false;
    }

    if (!m_where.empty() &&
        poLayer->SetAttributeFilter(m_where.c_str()) != OGRERR_NONE)
        return false;

    Burn burn;
    burn.info.mode = m_mode;
    if (!MakeGrid(poLayer, burn.info.grid))
        return false;
    ParseLayout(m_layout, burn.info.layout);
    burn.info.id64 = m_idType == "int64";
    int tileW = 512, tileH = 512;
    if (m_tileSize.size() == 2)
    {
        tileW = m_tileSize[0];
        tileH = m_tileSize[1];
        if (tileW < 0 || tileH < 0)
        {
            ReportError(CE_Failure, CPLE_IllegalArg, "Invalid --tile-size");
            return false;
        }
    }
    burn.info.tiling.Init(burn.info.grid, tileW, tileH);
    burn.info.tiled = true;
    const Grid &grid = burn.info.grid;
    std::unique_ptr<IndexSpaceTransform> poIndexCT;
    if (!grid.NorthUp())
        poIndexCT = std::make_unique<IndexSpaceTransform>(grid);

    std::unique_ptr<OGRCoordinateTransformation> poCT;
    const OGRSpatialReference *poLayerSRS = poLayer->GetSpatialRef();
    if (poLayerSRS && !grid.srs_wkt.empty())
    {
        OGRSpatialReference oGridSRS;
        oGridSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
        oGridSRS.importFromWkt(grid.srs_wkt.c_str());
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
            if (poIndexCT && poGeom->transform(poIndexCT.get()) != OGRERR_NONE)
            {
                ReportError(CE_Failure, CPLE_AppDefined,
                            "Cannot map feature " CPL_FRMT_GIB
                            " to the grid",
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
    if (pfnProgress && !pfnProgress(0.1, "", pProgressData))
        return false;
    try
    {
        const auto res = controlledburn::burn_wkb_par(
            spans, grid.Spec(), opts, static_cast<unsigned>(m_threads));
        burn.rec.Append(res);
        for (const auto &note : res.notes)
            burn.notes.push_back({note.geom_index, note.message});
    }
    catch (const std::exception &e)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Burn failed: %s", e.what());
        return false;
    }
    wkb.clear();
    spans.clear();
    void *pScaled =
        GDALCreateScaledProgress(0.5, 1.0, pfnProgress, pProgressData);
    const bool ok =
        WriteBurn(m_output, m_tableFormat, burn,
                  pScaled ? GDALScaledProgress : nullptr, pScaled);
    GDALDestroyScaledProgress(pScaled);
    return ok;
}

}  // namespace

GDALAlgorithm *NewCreateAlgorithm()
{
    return new BurnCreateAlgorithm();
}

}  // namespace gdalburn
