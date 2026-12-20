#ifndef GDAL_BURN_BURNALG_HPP
#define GDAL_BURN_BURNALG_HPP

#include "gdalalgorithm.h"

namespace gdalburn
{

GDALAlgorithm *NewCreateAlgorithm();
GDALAlgorithm *NewMaterializeAlgorithm();
GDALAlgorithm *NewZonalAlgorithm();

}  // namespace gdalburn

#endif
