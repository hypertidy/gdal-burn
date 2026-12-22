// gdal driver burn info: the manifest of a burn and its record counts, as
// JSON.
#include "burnalg.hpp"
#include "burnio.hpp"

#include <string>

#include "cpl_json.h"
#include "gdal_priv.h"

namespace gdalburn
{

namespace
{

class BurnInfoAlgorithm final : public GDALAlgorithm
{
  public:
    BurnInfoAlgorithm()
        : GDALAlgorithm("info", "Describe a burn as JSON",
                        "https://github.com/hypertidy/gdal-burn")
    {
        AddArg("input", 'i', "Input burn directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddOutputStringArg(&m_output);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override
    {
        BurnReader reader;
        if (!reader.Open(m_input))
            return false;
        const BurnInfo &info = reader.Info();
        CPLJSONDocument oDoc;
        auto oRoot = oDoc.GetRoot();
        oRoot.Add("path", m_input);
        oRoot.Add("burn_format", info.format_version);
        oRoot.Add("engine", info.engine);
        oRoot.Add("mode", info.mode);
        oRoot.Add("layout", LayoutName(info.layout));
        oRoot.Add("id_type", info.id64 ? "int64" : "int32");
        oRoot.Add("table_format", info.table_format);
        CPLJSONObject oGrid;
        oGrid.Add("xsize", info.grid.nx);
        oGrid.Add("ysize", info.grid.ny);
        CPLJSONArray oGT;
        for (double v : info.grid.gt)
            oGT.Add(v);
        oGrid.Add("geotransform", oGT);
        oGrid.Add("burn_space", info.grid.NorthUp() ? "grid" : "index");
        oGrid.Add("srs", info.grid.srs_wkt);
        oRoot.Add("grid", oGrid);

        // Record counts: from the tiles table when tiled, else by reading.
        int64_t nA = 0, nB = 0, nL = 0, nP = 0;
        if (info.tiled)
        {
            CPLJSONObject oTiling;
            oTiling.Add("tile_xsize", info.tiling.tile_w);
            oTiling.Add("tile_ysize", info.tiling.tile_h);
            oTiling.Add("tiles", static_cast<GInt64>(info.tiling.Count()));
            oTiling.Add("tiles_with_records",
                        static_cast<GInt64>(reader.Tiles().size()));
            oRoot.Add("tiling", oTiling);
            for (const auto &tc : reader.Tiles())
            {
                nA += tc.runs;
                nB += tc.cells;
                nL += tc.lines;
                nP += tc.points;
            }
        }
        else
        {
            Records rec;
            if (!reader.ReadAll(rec))
                return false;
            nA = static_cast<int64_t>(rec.runs.size());
            nB = static_cast<int64_t>(rec.cells.size());
            nL = static_cast<int64_t>(rec.lines.size());
            nP = static_cast<int64_t>(rec.points.size());
        }
        std::vector<int64_t> fids;
        std::vector<Note> notes;
        if (!reader.ReadFeatures(fids) || !reader.ReadNotes(notes))
            return false;
        CPLJSONObject oCounts;
        const bool bStretches = info.layout == Layout::Stretches;
        oCounts.Add(bStretches ? "stretches" : "runs", static_cast<GInt64>(nA));
        oCounts.Add(bStretches ? "weights" : "edges", static_cast<GInt64>(nB));
        oCounts.Add("lines", static_cast<GInt64>(nL));
        oCounts.Add("points", static_cast<GInt64>(nP));
        oCounts.Add("features", static_cast<GInt64>(fids.size()));
        oCounts.Add("notes", static_cast<GInt64>(notes.size()));
        oRoot.Add("counts", oCounts);
        CPLJSONObject oTables;
        for (const auto &kv : info.tables)
            oTables.Add(kv.first, kv.second);
        oRoot.Add("tables", oTables);
        m_output = oDoc.SaveAsString();
        return true;
    }

  private:
    std::string m_input{};
    std::string m_output{};
};

}  // namespace

GDALAlgorithm *NewInfoAlgorithm()
{
    return new BurnInfoAlgorithm();
}

}  // namespace gdalburn
