// The BURN driver: a burn directory read as a single-band raster whose
// values are computed from the tables on read, a tile at a time, and as a
// vector dataset whose layers are the tables.
#include "burndataset.hpp"
#include "burnio.hpp"

#include <algorithm>
#include <memory>
#include <vector>

#include "gdal_priv.h"
#include "ogr_spatialref.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

namespace
{

enum class Value
{
    Coverage,  // summed coverage fraction of the polygons
    Count,     // polygon records per cell
    Id,        // largest polygon id in the cell
    Length,    // summed line length
    Points     // points per cell
};

constexpr int LEGACY_BLOCK_ROWS = 256;

class BurnDataset final : public GDALDataset
{
    friend class BurnBand;

  public:
    static GDALDataset *Open(GDALOpenInfo *poOpenInfo);

    CPLErr GetGeoTransform(GDALGeoTransform &gt) const override
    {
        for (int i = 0; i < 6; ++i)
            gt[i] = m_reader.Info().grid.gt[i];
        return CE_None;
    }

    const OGRSpatialReference *GetSpatialRef() const override
    {
        return m_srs.IsEmpty() ? nullptr : &m_srs;
    }

    int GetLayerCount() const override
    {
        return static_cast<int>(m_tables.size());
    }

    const OGRLayer *GetLayer(int i) const override
    {
        if (i < 0 || i >= GetLayerCount())
            return nullptr;
        return m_tables[static_cast<size_t>(i)]->GetLayer(0);
    }

    using GDALDataset::GetLayer;

  private:
    BurnReader m_reader;
    Value m_value = Value::Coverage;
    OGRSpatialReference m_srs;
    Records m_all;  // every record, for burns written before tiling
    std::vector<std::unique_ptr<GDALDataset>> m_tables;
};

class BurnBand final : public GDALRasterBand
{
  public:
    BurnBand(BurnDataset *poDSIn, GDALDataType eType, int nBlockX, int nBlockY)
    {
        poDS = poDSIn;
        nBand = 1;
        eDataType = eType;
        nBlockXSize = nBlockX;
        nBlockYSize = nBlockY;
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

// Accumulates records into a block of w x h cells whose top left cell is
// (row0, col0), as doubles (or ids).
struct BlockAccumulator
{
    int row0, col0, w, h;
    Value value;
    std::vector<double> sum;
    std::vector<int64_t> id;

    BlockAccumulator(int r0, int c0, int wIn, int hIn, Value v)
        : row0(r0), col0(c0), w(wIn), h(hIn), value(v)
    {
        const size_t n = static_cast<size_t>(w) * h;
        if (v == Value::Id)
            id.assign(n, -1);
        else
            sum.assign(n, 0.0);
    }

    void Span(int row, int c0, int c1, int64_t recId, double weight)
    {
        if (row < row0 || row >= row0 + h)
            return;
        c0 = std::max(c0, col0);
        c1 = std::min(c1, col0 + w);
        const size_t base = static_cast<size_t>(row - row0) * w;
        for (int c = c0; c < c1; ++c)
        {
            const size_t i = base + static_cast<size_t>(c - col0);
            if (value == Value::Id)
                id[i] = std::max(id[i], recId);
            else
                sum[i] += weight;
        }
    }

    void Add(const Records &rec)
    {
        switch (value)
        {
            case Value::Coverage:
            case Value::Count:
            case Value::Id:
            {
                const bool bCount = value == Value::Count;
                for (const auto &r : rec.runs)
                    Span(r.row, r.col_start, r.col_end, r.id,
                         bCount ? 1.0 : r.weight);
                for (const auto &e : rec.cells)
                    Span(e.row, e.col, e.col + 1, e.id,
                         bCount ? 1.0 : e.weight);
                break;
            }
            case Value::Length:
                for (const auto &l : rec.lines)
                    Span(l.row, l.col, l.col + 1, l.id, l.weight);
                break;
            case Value::Points:
                for (const auto &p : rec.points)
                    Span(p.row, p.col, p.col + 1, p.id, 1.0);
                break;
        }
    }
};

CPLErr BurnBand::IReadBlock(int nBlockXOff, int nBlockYOff, void *pImage)
{
    const auto poBurnDS = static_cast<BurnDataset *>(poDS);
    const Value value = poBurnDS->m_value;
    const int row0 = nBlockYOff * nBlockYSize;
    const int col0 = nBlockXOff * nBlockXSize;
    BlockAccumulator acc(row0, col0, nBlockXSize, nBlockYSize, value);
    const BurnInfo &info = poBurnDS->m_reader.Info();
    if (info.tiled)
    {
        const int64_t k =
            static_cast<int64_t>(nBlockYOff) * info.tiling.ntx + nBlockXOff;
        Records rec;
        const bool bPolygons = value == Value::Coverage ||
                               value == Value::Count || value == Value::Id;
        if (!poBurnDS->m_reader.ReadTile(k, rec, bPolygons))
            return CE_Failure;
        acc.Add(rec);
    }
    else
    {
        acc.Add(poBurnDS->m_all);
    }
    const size_t n = acc.sum.size() + acc.id.size();
    if (value == Value::Id)
    {
        if (eDataType == GDT_Int64)
            std::copy(acc.id.begin(), acc.id.end(),
                      static_cast<int64_t *>(pImage));
        else
            for (size_t i = 0; i < n; ++i)
                static_cast<GInt32 *>(pImage)[i] =
                    static_cast<GInt32>(acc.id[i]);
    }
    else
    {
        // Summed in double, as overlapping features add up, stored as float.
        for (size_t i = 0; i < n; ++i)
            static_cast<float *>(pImage)[i] = static_cast<float>(acc.sum[i]);
    }
    return CE_None;
}

int BurnBand::IGetDataCoverageStatus(int nXOff, int nYOff, int nXSize,
                                     int nYSize, int, double *pdfDataPct)
{
    const auto poBurnDS = static_cast<BurnDataset *>(poDS);
    const BurnInfo &info = poBurnDS->m_reader.Info();
    if (!info.tiled)
    {
        if (pdfDataPct)
            *pdfDataPct = -1;
        return GDAL_DATA_COVERAGE_STATUS_DATA |
               GDAL_DATA_COVERAGE_STATUS_EMPTY;
    }
    // A window is empty when no tile it touches holds records; otherwise
    // report the share of its cells in tiles that hold records.
    const Tiling &t = info.tiling;
    const Value value = poBurnDS->m_value;
    double dfCells = 0;
    for (int ty = nYOff / t.tile_h; ty <= (nYOff + nYSize - 1) / t.tile_h;
         ++ty)
    {
        for (int tx = nXOff / t.tile_w; tx <= (nXOff + nXSize - 1) / t.tile_w;
             ++tx)
        {
            const int64_t i =
                poBurnDS->m_reader.FindTile(static_cast<int64_t>(ty) * t.ntx +
                                            tx);
            if (i < 0)
                continue;
            const auto &tc =
                poBurnDS->m_reader.Tiles()[static_cast<size_t>(i)];
            const bool bHas = value == Value::Length   ? tc.lines > 0
                              : value == Value::Points ? tc.points > 0
                                                       : tc.runs + tc.cells > 0;
            if (!bHas)
                continue;
            const int x0 = std::max(nXOff, tx * t.tile_w);
            const int x1 = std::min(nXOff + nXSize, (tx + 1) * t.tile_w);
            const int y0 = std::max(nYOff, ty * t.tile_h);
            const int y1 = std::min(nYOff + nYSize, (ty + 1) * t.tile_h);
            dfCells += static_cast<double>(x1 - x0) * (y1 - y0);
        }
    }
    const double dfPct =
        100.0 * dfCells / (static_cast<double>(nXSize) * nYSize);
    if (pdfDataPct)
        *pdfDataPct = dfPct;
    if (dfCells == 0)
        return GDAL_DATA_COVERAGE_STATUS_EMPTY;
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
    if (!poDS->m_reader.Open(poOpenInfo->pszFilename))
        return nullptr;
    const BurnInfo &info = poDS->m_reader.Info();

    const char *pszValue =
        CSLFetchNameValueDef(poOpenInfo->papszOpenOptions, "VALUE", "coverage");
    if (EQUAL(pszValue, "coverage"))
        poDS->m_value = Value::Coverage;
    else if (EQUAL(pszValue, "count"))
        poDS->m_value = Value::Count;
    else if (EQUAL(pszValue, "id"))
        poDS->m_value = Value::Id;
    else if (EQUAL(pszValue, "length"))
        poDS->m_value = Value::Length;
    else if (EQUAL(pszValue, "points"))
        poDS->m_value = Value::Points;
    else
    {
        CPLError(CE_Failure, CPLE_IllegalArg, "Invalid VALUE=%s", pszValue);
        return nullptr;
    }

    const bool bRaster = (poOpenInfo->nOpenFlags & GDAL_OF_RASTER) != 0;
    const bool bVector = (poOpenInfo->nOpenFlags & GDAL_OF_VECTOR) != 0;
    if (bVector)
    {
        for (const auto &kv : info.tables)
        {
            auto poTable = poDS->m_reader.OpenTable(kv.first);
            if (!poTable || poTable->GetLayerCount() != 1)
                return nullptr;
            poDS->m_tables.push_back(std::move(poTable));
        }
    }
    if (bRaster)
    {
        const auto &grid = info.grid;
        poDS->nRasterXSize = grid.nx;
        poDS->nRasterYSize = grid.ny;
        if (!grid.srs_wkt.empty())
        {
            poDS->m_srs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
            poDS->m_srs.importFromWkt(grid.srs_wkt.c_str());
        }
        int nBlockX = grid.nx;
        int nBlockY = std::min(LEGACY_BLOCK_ROWS, grid.ny);
        if (info.tiled)
        {
            nBlockX = info.tiling.tile_w;
            nBlockY = info.tiling.tile_h;
        }
        else if (!poDS->m_reader.ReadAll(poDS->m_all))
            return nullptr;
        poDS->SetMetadataItem("BURN_MODE", info.mode.c_str());
        poDS->SetMetadataItem("BURN_LAYOUT", LayoutName(info.layout));
        poDS->SetMetadataItem("BURN_FORMAT", info.format_version.c_str());
        poDS->SetMetadataItem("BURN_VALUE", pszValue);
        const GDALDataType eType =
            poDS->m_value != Value::Id ? GDT_Float32
            : info.id64                ? GDT_Int64
                                       : GDT_Int32;
        poDS->SetBand(1, new BurnBand(poDS.get(), eType, nBlockX, nBlockY));
    }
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
           "    <Value>length</Value>"
           "    <Value>points</Value>"
           "  </Option>"
           "</OpenOptionList>";
}

}  // namespace gdalburn
