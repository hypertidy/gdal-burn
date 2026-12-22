// gdal driver burn zonal: summarise a value raster by the features of a
// burn, weighting each cell by its coverage fraction.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

#include "cpl_string.h"
#include "gdal_alg.h"
#include "gdal_priv.h"
#include "gdalwarper.h"
#include "ogrsf_frmts.h"

namespace gdalburn
{

namespace
{

// Coverage-weighted statistics of one feature on one band.
struct Stats
{
    int64_t count = 0;
    double weight = 0;
    double sum = 0;
    double sumsq = 0;
    double min = std::numeric_limits<double>::infinity();
    double max = -std::numeric_limits<double>::infinity();

    void Add(double w, double v)
    {
        if (!(w > 0))
            return;
        ++count;
        weight += w;
        sum += w * v;
        sumsq += w * v * v;
        min = std::min(min, v);
        max = std::max(max, v);
    }

    // n valid cells of one weight w, whose values sum to s and whose squares
    // sum to q, with extremes lo and hi.
    void AddRange(double w, int64_t n, double s, double q, double lo,
                  double hi)
    {
        if (!(w > 0) || n == 0)
            return;
        count += n;
        weight += w * static_cast<double>(n);
        sum += w * s;
        sumsq += w * q;
        min = std::min(min, lo);
        max = std::max(max, hi);
    }

    double Mean() const
    {
        return sum / weight;
    }

    double Stdev() const
    {
        const double m = Mean();
        return std::sqrt(std::max(0.0, sumsq / weight - m * m));
    }
};

// Per row of a window of one band: prefix sums of the valid values, their
// squares and their count, and the minimum and maximum of each block of
// BLOCK cells, so a run costs O(1) for the sums and O(length / BLOCK +
// BLOCK) for the extremes, not O(length).
class RowRanges
{
  public:
    static constexpr int BLOCK = 32;

    void Build(const double *values, int w, int h, double noData)
    {
        m_w = w;
        m_nb = (w + BLOCK - 1) / BLOCK;
        const size_t nRow = static_cast<size_t>(w) + 1;
        const size_t n = static_cast<size_t>(w) * h;
        m_s.resize(nRow * h);
        m_q.resize(nRow * h);
        m_n.resize(nRow * h);
        m_v.resize(n);
        m_lo.resize(n);
        m_bmin.resize(static_cast<size_t>(m_nb) * h);
        m_bmax.resize(static_cast<size_t>(m_nb) * h);
        constexpr double inf = std::numeric_limits<double>::infinity();
        for (int y = 0; y < h; ++y)
        {
            const double *v = values + static_cast<size_t>(y) * w;
            double *s = &m_s[y * nRow];
            double *q = &m_q[y * nRow];
            int64_t *cnt = &m_n[y * nRow];
            double *hi = &m_v[static_cast<size_t>(y) * w];
            double *lo = &m_lo[static_cast<size_t>(y) * w];
            s[0] = q[0] = 0;
            cnt[0] = 0;
            for (int x = 0; x < w; ++x)
            {
                const bool ok = !std::isnan(v[x]) && v[x] != noData;
                s[x + 1] = s[x] + (ok ? v[x] : 0);
                q[x + 1] = q[x] + (ok ? v[x] * v[x] : 0);
                cnt[x + 1] = cnt[x] + (ok ? 1 : 0);
                lo[x] = ok ? v[x] : inf;
                hi[x] = ok ? v[x] : -inf;
            }
            for (int bi = 0; bi < m_nb; ++bi)
            {
                double mn = inf, mx = -inf;
                for (int x = bi * BLOCK; x < std::min(w, (bi + 1) * BLOCK); ++x)
                {
                    mn = std::min(mn, lo[x]);
                    mx = std::max(mx, hi[x]);
                }
                m_bmin[static_cast<size_t>(y) * m_nb + bi] = mn;
                m_bmax[static_cast<size_t>(y) * m_nb + bi] = mx;
            }
        }
    }

    // Adds cells a .. b - 1 of row y at weight wt.
    void Add(Stats &st, double wt, int y, int a, int b) const
    {
        const size_t nRow = static_cast<size_t>(m_w) + 1;
        const size_t r = y * nRow;
        const int64_t n = m_n[r + b] - m_n[r + a];
        if (n == 0)
            return;
        constexpr double inf = std::numeric_limits<double>::infinity();
        double mn = inf, mx = -inf;
        const double *lo = &m_lo[static_cast<size_t>(y) * m_w];
        const double *hi = &m_v[static_cast<size_t>(y) * m_w];
        int x = a;
        for (; x < b && x % BLOCK != 0; ++x)
        {
            mn = std::min(mn, lo[x]);
            mx = std::max(mx, hi[x]);
        }
        const size_t rb = static_cast<size_t>(y) * m_nb;
        for (; x + BLOCK <= b; x += BLOCK)
        {
            mn = std::min(mn, m_bmin[rb + x / BLOCK]);
            mx = std::max(mx, m_bmax[rb + x / BLOCK]);
        }
        for (; x < b; ++x)
        {
            mn = std::min(mn, lo[x]);
            mx = std::max(mx, hi[x]);
        }
        st.AddRange(wt, n, m_s[r + b] - m_s[r + a], m_q[r + b] - m_q[r + a],
                    mn, mx);
    }

  private:
    int m_w = 0;
    int m_nb = 0;
    std::vector<double> m_s, m_q, m_v, m_lo, m_bmin, m_bmax;
    std::vector<int64_t> m_n;
};

// Above this many cells in one window, runs are summed cell by cell rather
// than through RowRanges (only burns from before tiling have such windows).
constexpr size_t MAX_RANGE_CELLS = size_t(1) << 22;

class BurnZonalAlgorithm final : public GDALAlgorithm
{
  public:
    BurnZonalAlgorithm()
        : GDALAlgorithm("zonal",
                        "Coverage-weighted statistics of a raster by burn "
                        "feature",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddArg("input", 'i', "Input burn directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("raster", 'r',
               "Value raster (warped onto the burn's grid if it is not on "
               "it)",
               &m_raster, GDAL_OF_RASTER)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output table", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("band", 'b', "Band(s) of the value raster", &m_bands);
        AddArg("output-format", 'f', "OGR driver for the output table",
               &m_format);
        AddArg("resampling", 0,
               "Resampling when the raster is warped onto the burn's grid",
               &m_resampling)
            .SetChoices("near", "bilinear", "cubic", "cubicspline", "lanczos",
                        "average", "rms", "mode", "min", "max", "med", "q1",
                        "q3", "sum")
            .SetDefault(m_resampling);
        AddOverwriteArg(&m_overwrite);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    GDALDataset *Warp(GDALDataset *poSrc, const Grid &grid);

    std::string m_input{};
    GDALArgDatasetValue m_raster{};
    std::string m_output{};
    std::vector<int> m_bands{};
    std::string m_format{};
    std::string m_resampling = "near";
    bool m_overwrite = false;
};

bool SameGrid(const Grid &grid, GDALDataset *poDS)
{
    GDALGeoTransform gt;
    if (poDS->GetRasterXSize() != grid.nx ||
        poDS->GetRasterYSize() != grid.ny ||
        poDS->GetGeoTransform(gt) != CE_None)
        return false;
    for (int i = 0; i < 6; ++i)
    {
        const double tol = 1e-9 * std::max(1.0, std::fabs(grid.gt[i]));
        if (std::fabs(gt[i] - grid.gt[i]) > tol)
            return false;
    }
    return true;
}

GDALResampleAlg ResampleAlg(const std::string &s)
{
    static const struct
    {
        const char *name;
        GDALResampleAlg alg;
    } algs[] = {{"near", GRA_NearestNeighbour},
                {"bilinear", GRA_Bilinear},
                {"cubic", GRA_Cubic},
                {"cubicspline", GRA_CubicSpline},
                {"lanczos", GRA_Lanczos},
                {"average", GRA_Average},
                {"rms", GRA_RMS},
                {"mode", GRA_Mode},
                {"min", GRA_Min},
                {"max", GRA_Max},
                {"med", GRA_Med},
                {"q1", GRA_Q1},
                {"q3", GRA_Q3},
                {"sum", GRA_Sum}};
    for (const auto &a : algs)
        if (s == a.name)
            return a.alg;
    return GRA_NearestNeighbour;
}

// A virtual warp of the selected bands of poSrc onto the burn's grid, as
// Float64 with NaN where there is no value. Band i of the result is
// m_bands[i] of the source.
GDALDataset *BurnZonalAlgorithm::Warp(GDALDataset *poSrc, const Grid &grid)
{
    CPLStringList aosTO;
    if (!grid.srs_wkt.empty())
        aosTO.SetNameValue("DST_SRS", grid.srs_wkt.c_str());
    void *pTransformer = GDALCreateGenImgProjTransformer2(
        GDALDataset::ToHandle(poSrc), nullptr, aosTO.List());
    if (!pTransformer)
        return nullptr;
    GDALSetGenImgProjTransformerDstGeoTransform(pTransformer,
                                                grid.gt.data());
    GDALWarpOptions *psWO = GDALCreateWarpOptions();
    psWO->hSrcDS = GDALDataset::ToHandle(poSrc);
    psWO->eResampleAlg = ResampleAlg(m_resampling);
    psWO->eWorkingDataType = GDT_Float64;
    psWO->nBandCount = static_cast<int>(m_bands.size());
    psWO->panSrcBands =
        static_cast<int *>(CPLMalloc(sizeof(int) * m_bands.size()));
    psWO->panDstBands =
        static_cast<int *>(CPLMalloc(sizeof(int) * m_bands.size()));
    psWO->padfDstNoDataReal =
        static_cast<double *>(CPLMalloc(sizeof(double) * m_bands.size()));
    bool bSrcNoData = false;
    std::vector<double> srcNoData(m_bands.size(), 0);
    for (size_t i = 0; i < m_bands.size(); ++i)
    {
        psWO->panSrcBands[i] = m_bands[i];
        psWO->panDstBands[i] = static_cast<int>(i) + 1;
        psWO->padfDstNoDataReal[i] = std::numeric_limits<double>::quiet_NaN();
        int bHas = FALSE;
        srcNoData[i] =
            poSrc->GetRasterBand(m_bands[i])->GetNoDataValue(&bHas);
        bSrcNoData = bSrcNoData || bHas;
        if (!bHas)
            srcNoData[i] = std::numeric_limits<double>::quiet_NaN();
    }
    if (bSrcNoData)
    {
        psWO->padfSrcNoDataReal =
            static_cast<double *>(CPLMalloc(sizeof(double) * m_bands.size()));
        std::copy(srcNoData.begin(), srcNoData.end(), psWO->padfSrcNoDataReal);
    }
    psWO->papszWarpOptions =
        CSLSetNameValue(psWO->papszWarpOptions, "INIT_DEST", "NO_DATA");
    psWO->pfnTransformer = GDALGenImgProjTransform;
    psWO->pTransformerArg = pTransformer;
    GDALDatasetH hVRT = GDALCreateWarpedVRT(GDALDataset::ToHandle(poSrc),
                                            grid.nx, grid.ny,
                                            const_cast<double *>(grid.gt.data()),
                                            psWO);
    GDALDestroyWarpOptions(psWO);
    if (!hVRT)
    {
        GDALDestroyGenImgProjTransformer(pTransformer);
        return nullptr;
    }
    auto poVRT = GDALDataset::FromHandle(hVRT);
    if (!grid.srs_wkt.empty())
        poVRT->SetProjection(grid.srs_wkt.c_str());
    return poVRT;
}

std::string GuessFormat(const std::string &osOutput)
{
    const CPLStringList aosDrivers(GDALGetOutputDriversForDatasetName(
        osOutput.c_str(), GDAL_OF_VECTOR, true, false));
    return aosDrivers.size() == 1 ? aosDrivers[0] : std::string();
}

bool BurnZonalAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                 void *pProgressData)
{
    BurnReader reader;
    if (!reader.Open(m_input))
        return false;
    std::vector<int64_t> fids;
    if (!reader.ReadFeatures(fids))
        return false;
    const Grid &grid = reader.Info().grid;

    auto poRaster = m_raster.GetDatasetRef();
    if (m_bands.empty())
        m_bands.push_back(1);
    for (size_t i = 0; i < m_bands.size(); ++i)
    {
        const int b = m_bands[i];
        if (b < 1 || b > poRaster->GetRasterCount())
        {
            ReportError(CE_Failure, CPLE_IllegalArg, "No band %d", b);
            return false;
        }
        if (std::find(m_bands.begin(), m_bands.begin() + i, b) !=
            m_bands.begin() + i)
        {
            ReportError(CE_Failure, CPLE_IllegalArg, "Band %d given twice", b);
            return false;
        }
    }
    VSIStatBufL sStat;
    if (VSIStatL(m_output.c_str(), &sStat) == 0)
    {
        if (!m_overwrite)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "%s exists: use --overwrite", m_output.c_str());
            return false;
        }
        VSIUnlink(m_output.c_str());
        VSIUnlink((m_output + "t").c_str());  // a CSV's .csvt
    }

    // On the burn's grid the bands are read as they are, with their nodata;
    // otherwise through a warp that gives NaN for nodata.
    std::unique_ptr<GDALDataset> poWarped;
    GDALDataset *poValues = poRaster;
    std::vector<int> bandMap = m_bands;
    std::vector<double> noData(m_bands.size(),
                               std::numeric_limits<double>::quiet_NaN());
    if (SameGrid(grid, poRaster))
    {
        for (size_t i = 0; i < m_bands.size(); ++i)
        {
            int bHas = FALSE;
            const double v =
                poRaster->GetRasterBand(m_bands[i])->GetNoDataValue(&bHas);
            if (bHas)
                noData[i] = v;
        }
    }
    else
    {
        poWarped.reset(Warp(poRaster, grid));
        if (!poWarped)
            return false;
        poValues = poWarped.get();
        for (size_t i = 0; i < bandMap.size(); ++i)
            bandMap[i] = static_cast<int>(i) + 1;
    }

    const size_t nBands = m_bands.size();
    const size_t nFeatures = fids.size();
    std::vector<Stats> stats(nFeatures * nBands);

    // Tile by tile: read the tile's records, then the bands over the cells
    // they span, once.
    std::vector<int64_t> tiles;
    if (reader.Info().tiled)
        for (const auto &tc : reader.Tiles())
        {
            if (tc.runs + tc.cells > 0)
                tiles.push_back(tc.tile);
        }
    else
        tiles.push_back(-1);
    std::vector<double> values;
    RowRanges ranges;
    for (size_t ti = 0; ti < tiles.size(); ++ti)
    {
        Records rec;
        if (!reader.ScanTile(tiles[ti], rec, true))
            return false;
        int r0 = std::numeric_limits<int>::max(), r1 = -1;
        int c0 = std::numeric_limits<int>::max(), c1 = -1;
        auto extend = [&](int row, int a, int b)
        {
            r0 = std::min(r0, row);
            r1 = std::max(r1, row + 1);
            c0 = std::min(c0, a);
            c1 = std::max(c1, b);
        };
        for (const auto &r : rec.runs)
            extend(r.row, r.col_start, r.col_end);
        for (const auto &e : rec.cells)
            extend(e.row, e.col, e.col + 1);
        r0 = std::max(r0, 0);
        c0 = std::max(c0, 0);
        r1 = std::min(r1, grid.ny);
        c1 = std::min(c1, grid.nx);
        if (r1 > r0 && c1 > c0)
        {
            const int w = c1 - c0, h = r1 - r0;
            const size_t nCells = static_cast<size_t>(w) * h;
            values.resize(nCells * nBands);
            if (poValues->RasterIO(GF_Read, c0, r0, w, h, values.data(), w,
                                   h, GDT_Float64, static_cast<int>(nBands),
                                   bandMap.data(), 0, 0, 0,
                                   nullptr) != CE_None)
                return false;
            auto add = [&](int64_t id, int row, int col, double weight)
            {
                if (id < 0 || static_cast<uint64_t>(id) >= nFeatures ||
                    row < r0 || row >= r1 || col < c0 || col >= c1)
                    return;
                const size_t cell =
                    static_cast<size_t>(row - r0) * w + (col - c0);
                for (size_t b = 0; b < nBands; ++b)
                {
                    const double v = values[b * nCells + cell];
                    if (std::isnan(v) || v == noData[b])
                        continue;
                    stats[static_cast<size_t>(id) * nBands + b].Add(weight,
                                                                    v);
                }
            };
            if (nCells <= MAX_RANGE_CELLS)
            {
                for (size_t b = 0; b < nBands; ++b)
                {
                    ranges.Build(values.data() + b * nCells, w, h, noData[b]);
                    for (const auto &r : rec.runs)
                    {
                        const int a0 = std::max(r.col_start, c0);
                        const int a1 = std::min(r.col_end, c1);
                        if (r.id < 0 ||
                            static_cast<uint64_t>(r.id) >= nFeatures ||
                            r.row < r0 || r.row >= r1 || a1 <= a0)
                            continue;
                        ranges.Add(stats[static_cast<size_t>(r.id) * nBands + b],
                                   r.weight, r.row - r0, a0 - c0, a1 - c0);
                    }
                }
            }
            else
            {
                for (const auto &r : rec.runs)
                    for (int c = r.col_start; c < r.col_end; ++c)
                        add(r.id, r.row, c, r.weight);
            }
            for (const auto &e : rec.cells)
                add(e.id, e.row, e.col, e.weight);
        }
        if (pfnProgress &&
            !pfnProgress(0.9 * static_cast<double>(ti + 1) / tiles.size(), "",
                         pProgressData))
            return false;
    }

    std::string osFormat = m_format.empty() ? GuessFormat(m_output) : m_format;
    if (osFormat.empty())
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "Cannot guess the format of %s: use -f", m_output.c_str());
        return false;
    }
    auto poDriver = GetGDALDriverManager()->GetDriverByName(osFormat.c_str());
    if (!poDriver)
    {
        ReportError(CE_Failure, CPLE_AppDefined, "Driver %s not available",
                    osFormat.c_str());
        return false;
    }
    std::unique_ptr<GDALDataset> poOut(
        poDriver->Create(m_output.c_str(), 0, 0, 0, GDT_Unknown, nullptr));
    if (!poOut)
        return false;
    OGRLayer *poLayer = poOut->CreateLayer(
        CPLGetBasenameSafe(m_output.c_str()).c_str(), nullptr, wkbNone,
        nullptr);
    if (!poLayer)
        return false;
    const char *const statNames[] = {"count", "weight", "sum", "mean",
                                     "stdev", "min",    "max"};
    const int nStats = 7;
    {
        OGRFieldDefn oId("id", reader.Info().id64 ? OFTInteger64 : OFTInteger);
        OGRFieldDefn oFid("fid", OFTInteger64);
        if (poLayer->CreateField(&oId) != OGRERR_NONE ||
            poLayer->CreateField(&oFid) != OGRERR_NONE)
            return false;
    }
    for (size_t b = 0; b < nBands; ++b)
    {
        for (int s = 0; s < nStats; ++s)
        {
            const std::string osName =
                nBands == 1 ? std::string(statNames[s])
                            : CPLSPrintf("b%d_%s", m_bands[b], statNames[s]);
            OGRFieldDefn oField(osName.c_str(), s == 0 ? OFTInteger64 : OFTReal);
            if (poLayer->CreateField(&oField) != OGRERR_NONE)
                return false;
        }
    }
    const bool bTransaction = poOut->StartTransaction() == OGRERR_NONE;
    for (size_t i = 0; i < nFeatures; ++i)
    {
        OGRFeature oFeature(poLayer->GetLayerDefn());
        oFeature.SetField(0, static_cast<GIntBig>(i));
        oFeature.SetField(1, static_cast<GIntBig>(fids[i]));
        for (size_t b = 0; b < nBands; ++b)
        {
            const Stats &s = stats[i * nBands + b];
            const int f = 2 + static_cast<int>(b) * nStats;
            oFeature.SetField(f, static_cast<GIntBig>(s.count));
            oFeature.SetField(f + 1, s.weight);
            oFeature.SetField(f + 2, s.sum);
            if (s.weight > 0)
            {
                oFeature.SetField(f + 3, s.Mean());
                oFeature.SetField(f + 4, s.Stdev());
                oFeature.SetField(f + 5, s.min);
                oFeature.SetField(f + 6, s.max);
            }
        }
        if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE)
            return false;
    }
    if (bTransaction && poOut->CommitTransaction() != OGRERR_NONE)
        return false;
    const bool ok = poOut->Close() == CE_None;
    if (ok && pfnProgress)
        pfnProgress(1.0, "", pProgressData);
    return ok;
}

}  // namespace

GDALAlgorithm *NewZonalAlgorithm()
{
    return new BurnZonalAlgorithm();
}

}  // namespace gdalburn
