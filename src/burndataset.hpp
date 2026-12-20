#ifndef GDAL_BURN_BURNDATASET_HPP
#define GDAL_BURN_BURNDATASET_HPP

class GDALDataset;
class GDALOpenInfo;

namespace gdalburn
{

GDALDataset *OpenBurnDataset(GDALOpenInfo *poOpenInfo);
const char *BurnOpenOptionList();

}  // namespace gdalburn

#endif
