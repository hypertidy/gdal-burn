// gdal driver burn convert: re-encode a burn in another layout, tiling,
// id type or table format, with the same weights.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <string>
#include <vector>

#include "gdal_priv.h"

namespace gdalburn
{

namespace
{

class BurnConvertAlgorithm final : public GDALAlgorithm
{
  public:
    BurnConvertAlgorithm()
        : GDALAlgorithm("convert",
                        "Re-encode a burn: layout, tiling, id type or table "
                        "format",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddArg("input", 'i', "Input burn directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output burn directory", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("layout", 0,
               "Polygon tables: runs-edges or stretches (default: as the "
               "input)",
               &m_layout)
            .SetChoices("runs-edges", "stretches");
        AddArg("tile-size", 0,
               "Tile size in cells: width,height (default: as the input)",
               &m_tileSize)
            .SetMinCount(2)
            .SetMaxCount(2)
            .SetRepeatedArgAllowed(false);
        AddArg("id-type", 0, "Integer type of the id columns", &m_idType)
            .SetChoices("int32", "int64");
        AddArg("table-format", 0,
               "OGR driver for the tables (default: as the input)",
               &m_tableFormat);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc pfnProgress, void *pProgressData) override
    {
        BurnReader reader;
        if (!reader.Open(m_input))
            return false;
        Burn burn;
        burn.info = reader.Info();
        if (!reader.ReadAll(burn.rec) || !reader.ReadFeatures(burn.fids) ||
            !reader.ReadNotes(burn.notes))
            return false;
        if (pfnProgress && !pfnProgress(0.3, "", pProgressData))
            return false;
        BurnInfo &info = burn.info;
        if (!m_layout.empty())
            ParseLayout(m_layout, info.layout);
        if (!m_idType.empty())
            info.id64 = m_idType == "int64";
        if (m_tileSize.size() == 2)
        {
            if (m_tileSize[0] < 0 || m_tileSize[1] < 0)
            {
                ReportError(CE_Failure, CPLE_IllegalArg,
                            "Invalid --tile-size");
                return false;
            }
            info.tiling.Init(info.grid, m_tileSize[0], m_tileSize[1]);
        }
        else if (!info.tiled)
        {
            // A burn from before tiling gets the default tiles of create.
            info.tiling.Init(info.grid, 512, 512);
        }
        info.tiled = true;
        std::string osFormat = m_tableFormat;
        if (osFormat.empty())
            osFormat = info.table_format;
        void *pScaled =
            GDALCreateScaledProgress(0.3, 1.0, pfnProgress, pProgressData);
        const bool ok = WriteBurn(m_output, osFormat, burn,
                                  pScaled ? GDALScaledProgress : nullptr,
                                  pScaled);
        GDALDestroyScaledProgress(pScaled);
        return ok;
    }

  private:
    std::string m_input{};
    std::string m_output{};
    std::string m_layout{};
    std::vector<int> m_tileSize{};
    std::string m_idType{};
    std::string m_tableFormat{};
};

}  // namespace

GDALAlgorithm *NewConvertAlgorithm()
{
    return new BurnConvertAlgorithm();
}

}  // namespace gdalburn
