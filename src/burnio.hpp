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

// Record indices grouped by row, compressed-sparse-row style: the records
// of row r are order[offsets[r]] .. order[offsets[r + 1] - 1], in the
// burn's order (which is id-major, so the last one seen for a cell has the
// largest id).
struct RowIndex
{
    std::vector<size_t> offsets;
    std::vector<size_t> order;

    template <class Records> void Build(const Records &recs, int nRows)
    {
        offsets.assign(static_cast<size_t>(nRows) + 1, 0);
        for (const auto &r : recs)
            if (r.row >= 0 && r.row < nRows)
                ++offsets[static_cast<size_t>(r.row) + 1];
        for (int i = 0; i < nRows; ++i)
            offsets[i + 1] += offsets[i];
        order.resize(offsets.back());
        std::vector<size_t> next(offsets.begin(), offsets.end() - 1);
        for (size_t i = 0; i < recs.size(); ++i)
        {
            const int row = recs[i].row;
            if (row >= 0 && row < nRows)
                order[next[row]++] = i;
        }
    }

    size_t Begin(int row) const
    {
        return offsets[row];
    }

    size_t End(int row) const
    {
        return offsets[static_cast<size_t>(row) + 1];
    }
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
