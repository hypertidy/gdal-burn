// Reading and writing a burn: the controlledburn tables as OGR layers,
// one dataset per table, plus a JSON manifest, in one directory.
#ifndef GDAL_BURN_BURNIO_HPP
#define GDAL_BURN_BURNIO_HPP

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "controlledburn/burn.hpp"
#include "controlledburn/output.hpp"

namespace gdalburn
{

constexpr const char *FORMAT_VERSION = "0.0.1-draft";
constexpr const char *MANIFEST_NAME = "manifest.json";

struct Grid
{
    int nx = 0;
    int ny = 0;
    std::array<double, 6> gt{};  // GDAL geotransform, north-up only for now
    std::string srs_wkt;

    controlledburn::GridSpec Spec() const;
};

struct Burn
{
    Grid grid;
    std::string mode;  // "coverage" or "approx"
    controlledburn::BurnResult result;
    std::vector<int64_t> fids;  // source FID for each id
};

// Writes the burn into directory osDir (created if missing). osFormat is an
// OGR driver short name; an empty string picks Parquet when available,
// otherwise CSV.
bool WriteBurn(const std::string &osDir, const std::string &osFormat,
               const Burn &burn);

// Reads a burn written by WriteBurn.
bool ReadBurn(const std::string &osDir, Burn &burn);

// True if osPath is a directory holding a burn manifest.
bool IsBurnDirectory(const std::string &osPath);

}  // namespace gdalburn

#endif
