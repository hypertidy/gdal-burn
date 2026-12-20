// Registers the BURN driver and its "gdal driver burn ..." algorithms.
//
// The driver does not open burns as rasters yet (Stage 2 of the plan); for
// now it exists to identify burn directories and to carry the algorithms.
#include "burnalg.hpp"
#include "burnio.hpp"

#include "gdal_priv.h"

namespace
{

constexpr const char *DRIVER_NAME = "BURN";

int BurnIdentify(GDALOpenInfo *poOpenInfo)
{
    return gdalburn::IsBurnDirectory(poOpenInfo->pszFilename) ? TRUE : FALSE;
}

GDALAlgorithm *BurnInstantiateAlgorithm(const std::vector<std::string> &aosPath)
{
    if (aosPath.size() != 1)
        return nullptr;
    if (aosPath[0] == "create")
        return gdalburn::NewCreateAlgorithm();
    if (aosPath[0] == "materialize")
        return gdalburn::NewMaterializeAlgorithm();
    return nullptr;
}

}  // namespace

extern "C" void CPL_DLL GDALRegisterMe();

void GDALRegisterMe()
{
    if (!GDAL_CHECK_VERSION("BURN driver"))
        return;
    if (GDALGetDriverByName(DRIVER_NAME) != nullptr)
        return;

    auto poDriver = new GDALDriver();
    poDriver->SetDescription(DRIVER_NAME);
    poDriver->SetMetadataItem(GDAL_DCAP_RASTER, "YES");
    poDriver->SetMetadataItem(GDAL_DMD_LONGNAME,
                              "Sparse burn tables (controlledburn)");
    poDriver->SetMetadataItem(GDAL_DMD_HELPTOPIC,
                              "https://github.com/hypertidy/gdal-burn");
    poDriver->pfnIdentify = BurnIdentify;
    poDriver->pfnInstantiateAlgorithm = BurnInstantiateAlgorithm;
    poDriver->DeclareAlgorithm({"create"});
    poDriver->DeclareAlgorithm({"materialize"});
    GetGDALDriverManager()->RegisterDriver(poDriver);
}
