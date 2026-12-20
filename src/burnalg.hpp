#ifndef GDAL_BURN_BURNALG_HPP
#define GDAL_BURN_BURNALG_HPP

#include "gdalalgorithm.h"

namespace gdalburn
{

GDALAlgorithm *NewCreateAlgorithm();
GDALAlgorithm *NewMaterializeAlgorithm();

}  // namespace gdalburn

#endif
