// The BURN raster driver: a burn directory read as a single-band raster
// whose values are computed from the tables on read.
#include "burndataset.hpp"
#include "burnio.hpp"

#include <algorithm>
#include <memory>
#include <vector>

#include "gdal_priv.h"
#include "ogr_spatialref.h"

namespace gdalburn
{

namespace
{

enum class Value
{
    Coverage,
    Count,
    Id
};

constexpr int BLOCK_ROWS = 256;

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

class BurnDataset final : public GDALDataset
{
    friend class BurnBand;

  public:
    static GDALDataset *Open(GDALOpenInfo *poOpenInfo);

    CPLErr GetGeoTransform(GDALGeoTransform &gt) const override
    {
        for (int i = 0; i < 6; ++i)
            gt[i] = m_burn.grid.gt[i];
        return CE_None;
    }

    const OGRSpatialReference *GetSpatialRef() const override
    {
        return m_srs.IsEmpty() ? nullptr : &m_srs;
    }

  private:
    Burn m_burn;
    Value m_value = Value::Coverage;
    RowIndex m_runIndex;
    RowIndex m_edgeIndex;
    OGRSpatialReference m_srs;
};

class BurnBand final : public GDALRasterBand
{
  public:
    BurnBand(BurnDataset *poDS, GDALDataType eType)
    {
        poDS->SetBand(1, this);
        this->poDS = poDS;
        nBand = 1;
        eDataType = eType;
        nBlockXSize = poDS->GetRasterXSize();
        nBlockYSize = std::min(BLOCK_ROWS, poDS->GetRasterYSize());
    }

    double GetNoDataValue(int *pbSuccess = nullptr) override
    {
        const auto poBurnDS = static_cast<BurnDataset *>(poDS);
        if (pbSuccess)
            *pbSuccess = poBurnDS->m_value == Value::Id;
        return -1;
    }

  protected:
    CPLErr IReadBlock(int nBlockXOff, int nBlockYOff, void *pImage) override;
    int IGetDataCoverageStatus(int nXOff, int nYOff, int nXSize, int nYSize,
                               int nMaskFlagStop, double *pdfDataPct) override;
};

CPLErr BurnBand::IReadBlock(int, int nBlockYOff, void *pImage)
{
    const auto poBurnDS = static_cast<BurnDataset *>(poDS);
    const auto &res = poBurnDS->m_burn.result;
    const Value value = poBurnDS->m_value;
    const int nx = nBlockXSize;
    const int row0 = nBlockYOff * nBlockYSize;
    const int row1 = std::min(row0 + nBlockYSize, nRasterYSize);
    const size_t nCells = static_cast<size_t>(nx) * nBlockYSize;

    if (value == Value::Id)
    {
        auto *out = static_cast<GInt32 *>(pImage);
        std::fill(out, out + nCells, -1);
        for (int row = row0; row < row1; ++row)
        {
            GInt32 *line = out + static_cast<size_t>(row - row0) * nx;
            // Runs and edges are each id-major, so merge the two by id to
            // keep "last id wins" across both tables.
            const auto &ri = poBurnDS->m_runIndex;
            const auto &ei = poBurnDS->m_edgeIndex;
            size_t a = ri.Begin(row), b = ei.Begin(row);
            const size_t aEnd = ri.End(row), bEnd = ei.End(row);
            while (a < aEnd || b < bEnd)
            {
                const bool takeRun =
                    b == bEnd || (a < aEnd && res.runs[ri.order[a]].id <=
                                                  res.edges[ei.order[b]].id);
                if (takeRun)
                {
                    const auto &r = res.runs[ri.order[a++]];
                    for (int c = std::max(r.col_start, 0);
                         c < std::min(r.col_end, nx); ++c)
                        line[c] = r.id;
                }
                else
                {
                    const auto &e = res.edges[ei.order[b++]];
                    if (e.col >= 0 && e.col < nx)
                        line[e.col] = e.id;
                }
            }
        }
        return CE_None;
    }

    // Sum in double, as overlapping features add up, then store float.
    auto *out = static_cast<float *>(pImage);
    std::fill(out, out + nCells, 0.0f);
    const bool bCount = value == Value::Count;
    std::vector<double> line(static_cast<size_t>(nx));
    for (int row = row0; row < row1; ++row)
    {
        std::fill(line.begin(), line.end(), 0.0);
        const auto &ri = poBurnDS->m_runIndex;
        for (size_t k = ri.Begin(row); k < ri.End(row); ++k)
        {
            const auto &r = res.runs[ri.order[k]];
            for (int c = std::max(r.col_start, 0); c < std::min(r.col_end, nx);
                 ++c)
                line[c] += 1.0;
        }
        const auto &ei = poBurnDS->m_edgeIndex;
        for (size_t k = ei.Begin(row); k < ei.End(row); ++k)
        {
            const auto &e = res.edges[ei.order[k]];
            if (e.col >= 0 && e.col < nx)
                line[e.col] += bCount ? 1.0 : e.fraction;
        }
        float *dst = out + static_cast<size_t>(row - row0) * nx;
        for (int c = 0; c < nx; ++c)
            dst[c] = static_cast<float>(line[c]);
    }
    return CE_None;
}

int BurnBand::IGetDataCoverageStatus(int nXOff, int nYOff, int nXSize,
                                     int nYSize, int, double *pdfDataPct)
{
    const auto poBurnDS = static_cast<BurnDataset *>(poDS);
    const auto &res = poBurnDS->m_burn.result;
    const int col1 = nXOff + nXSize;
    // Cells with data, counted per window row from runs (clipped) and edges.
    double dfCells = 0;
    for (int row = nYOff; row < nYOff + nYSize; ++row)
    {
        const auto &ri = poBurnDS->m_runIndex;
        for (size_t k = ri.Begin(row); k < ri.End(row); ++k)
        {
            const auto &r = res.runs[ri.order[k]];
            const int lo = std::max(r.col_start, nXOff);
            const int hi = std::min(r.col_end, col1);
            if (hi > lo)
                dfCells += hi - lo;
        }
        const auto &ei = poBurnDS->m_edgeIndex;
        for (size_t k = ei.Begin(row); k < ei.End(row); ++k)
        {
            const int c = res.edges[ei.order[k]].col;
            if (c >= nXOff && c < col1)
                dfCells += 1;
        }
    }
    // Overlapping features can count a cell more than once, so this is an
    // upper bound on the share of cells with data.
    const double dfTotal = static_cast<double>(nXSize) * nYSize;
    const double dfPct = std::min(100.0, 100.0 * dfCells / dfTotal);
    if (pdfDataPct)
        *pdfDataPct = dfPct;
    if (dfCells == 0)
        return GDAL_DATA_COVERAGE_STATUS_EMPTY;
    if (dfPct >= 100.0)
        return GDAL_DATA_COVERAGE_STATUS_DATA;
    return GDAL_DATA_COVERAGE_STATUS_DATA | GDAL_DATA_COVERAGE_STATUS_EMPTY;
}

GDALDataset *BurnDataset::Open(GDALOpenInfo *poOpenInfo)
{
    if (!IsBurnDirectory(poOpenInfo->pszFilename))
        return nullptr;
    if (poOpenInfo->eAccess == GA_Update)
    {
        CPLError(CE_Failure, CPLE_NotSupported,
                 "The BURN driver is read-only");
        return nullptr;
    }
    auto poDS = std::make_unique<BurnDataset>();
    if (!ReadBurn(poOpenInfo->pszFilename, poDS->m_burn))
        return nullptr;

    const char *pszValue =
        CSLFetchNameValueDef(poOpenInfo->papszOpenOptions, "VALUE", "coverage");
    if (EQUAL(pszValue, "coverage"))
        poDS->m_value = Value::Coverage;
    else if (EQUAL(pszValue, "count"))
        poDS->m_value = Value::Count;
    else if (EQUAL(pszValue, "id"))
        poDS->m_value = Value::Id;
    else
    {
        CPLError(CE_Failure, CPLE_IllegalArg, "Invalid VALUE=%s", pszValue);
        return nullptr;
    }

    const auto &grid = poDS->m_burn.grid;
    poDS->nRasterXSize = grid.nx;
    poDS->nRasterYSize = grid.ny;
    if (!grid.srs_wkt.empty())
    {
        poDS->m_srs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
        poDS->m_srs.importFromWkt(grid.srs_wkt.c_str());
    }
    poDS->m_runIndex.Build(poDS->m_burn.result.runs, grid.ny);
    poDS->m_edgeIndex.Build(poDS->m_burn.result.edges, grid.ny);
    poDS->SetMetadataItem("BURN_MODE", poDS->m_burn.mode.c_str());

    new BurnBand(poDS.get(),
                 poDS->m_value == Value::Id ? GDT_Int32 : GDT_Float32);
    poDS->SetDescription(poOpenInfo->pszFilename);
    return poDS.release();
}

}  // namespace

GDALDataset *OpenBurnDataset(GDALOpenInfo *poOpenInfo)
{
    return BurnDataset::Open(poOpenInfo);
}

const char *BurnOpenOptionList()
{
    return "<OpenOptionList>"
           "  <Option name='VALUE' type='string-select' default='coverage' "
           "description='Value of each cell'>"
           "    <Value>coverage</Value>"
           "    <Value>count</Value>"
           "    <Value>id</Value>"
           "  </Option>"
           "</OpenOptionList>";
}

}  // namespace gdalburn
