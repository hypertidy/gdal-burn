// gdal driver burn materialize: turn a burn into a dense raster.
#include "burnalg.hpp"

#include <memory>
#include <string>
#include <vector>

#include "cpl_string.h"
#include "gdal_priv.h"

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
               "coverage (summed fraction), count (polygon records per "
               "cell), id (largest feature id, -1 where none), length "
               "(summed line length) or points (points per cell)",
               &m_value)
            .SetChoices("coverage", "count", "id", "length", "points")
            .SetDefault(m_value);
        AddCreationOptionsArg(&m_creationOptions);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    std::string m_input{};
    std::string m_output{};
    std::string m_format = "GTiff";
    std::string m_value = "coverage";
    std::vector<std::string> m_creationOptions{};
};

bool BurnMaterializeAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                       void *pProgressData)
{
    const char *const apszDrivers[] = {"BURN", nullptr};
    const CPLStringList aosOpenOptions(
        std::vector<std::string>{"VALUE=" + m_value});
    std::unique_ptr<GDALDataset> poSrc(GDALDataset::Open(
        m_input.c_str(), GDAL_OF_RASTER | GDAL_OF_VERBOSE_ERROR, apszDrivers,
        aosOpenOptions.List()));
    if (!poSrc)
        return false;
    auto poDriver = GetGDALDriverManager()->GetDriverByName(m_format.c_str());
    if (!poDriver)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Driver %s not available",
                    m_format.c_str());
        return false;
    }
    const CPLStringList aosCreationOptions(m_creationOptions);
    std::unique_ptr<GDALDataset> poOut(poDriver->CreateCopy(
        m_output.c_str(), poSrc.get(), false, aosCreationOptions.List(),
        pfnProgress, pProgressData));
    return poOut && poOut->Close() == CE_None;
}

}  // namespace

GDALAlgorithm *NewMaterializeAlgorithm()
{
    return new BurnMaterializeAlgorithm();
}

}  // namespace gdalburn
