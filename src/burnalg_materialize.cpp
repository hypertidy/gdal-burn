// gdal driver burn materialize: turn a burn into a dense raster.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <limits>
#include <memory>
#include <vector>

#include "gdal_priv.h"
#include "ogr_spatialref.h"

namespace gdalburn
{

namespace
{

class BurnMaterializeAlgorithm final : public GDALAlgorithm
{
  public:
    BurnMaterializeAlgorithm()
        : GDALAlgorithm("materialize", "Write a burn as a dense raster",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddArg("input", 'i', "Input burn directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output raster", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("output-format", 'f', "Output raster driver", &m_format)
            .SetDefault(m_format);
        AddArg("value", 0,
               "coverage (summed fraction), count (features per cell) or "
               "id (last feature id, -1 where none)",
               &m_value)
            .SetChoices("coverage", "count", "id")
            .SetDefault(m_value);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    std::string m_input{};
    std::string m_output{};
    std::string m_format = "GTiff";
    std::string m_value = "coverage";
};

bool BurnMaterializeAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                       void *pProgressData)
{
    Burn burn;
    if (!ReadBurn(m_input, burn))
        return false;
    const int nx = burn.grid.nx;
    const int ny = burn.grid.ny;
    const size_t n = static_cast<size_t>(nx) * ny;
    const bool bId = m_value == "id";
    const bool bCount = m_value == "count";
    std::vector<double> cells(n, bId ? -1.0 : 0.0);

    // Records are grouped by id in input order, so "last id" is the
    // value of the last record seen for a cell.
    auto add = [&](int row, int col, double fraction, int id)
    {
        if (row < 0 || row >= ny || col < 0 || col >= nx)
            return;
        double &v = cells[static_cast<size_t>(row) * nx + col];
        if (bId)
            v = id;
        else if (bCount)
            v += 1;
        else
            v += fraction;
    };
    for (const auto &r : burn.result.runs)
        for (int c = r.col_start; c < r.col_end; ++c)
            add(r.row, c, 1.0, r.id);
    for (const auto &e : burn.result.edges)
        add(e.row, e.col, e.fraction, e.id);

    auto poMemDriver = GetGDALDriverManager()->GetDriverByName("MEM");
    const GDALDataType eType = bId ? GDT_Int32 : GDT_Float32;
    std::unique_ptr<GDALDataset> poMem(
        poMemDriver->Create("", nx, ny, 1, eType, nullptr));
    if (!poMem)
        return false;
    GDALGeoTransform gt;
    for (int i = 0; i < 6; ++i)
        gt[i] = burn.grid.gt[i];
    poMem->SetGeoTransform(gt);
    if (!burn.grid.srs_wkt.empty())
    {
        OGRSpatialReference oSRS;
        oSRS.importFromWkt(burn.grid.srs_wkt.c_str());
        poMem->SetSpatialRef(&oSRS);
    }
    auto poBand = poMem->GetRasterBand(1);
    if (bId)
        poBand->SetNoDataValue(-1);
    if (poBand->RasterIO(GF_Write, 0, 0, nx, ny, cells.data(), nx, ny,
                         GDT_Float64, 0, 0, nullptr) != CE_None)
        return false;

    auto poDriver = GetGDALDriverManager()->GetDriverByName(m_format.c_str());
    if (!poDriver)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Driver %s not available",
                    m_format.c_str());
        return false;
    }
    std::unique_ptr<GDALDataset> poOut(
        poDriver->CreateCopy(m_output.c_str(), poMem.get(), false, nullptr,
                             pfnProgress, pProgressData));
    return poOut && poOut->Close() == CE_None;
}

}  // namespace

GDALAlgorithm *NewMaterializeAlgorithm()
{
    return new BurnMaterializeAlgorithm();
}

}  // namespace gdalburn
