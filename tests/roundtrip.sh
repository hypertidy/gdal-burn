#!/bin/sh
# Burn one polygon, materialize it, and check the covered area.
# Usage: roundtrip.sh WORKDIR   (GDAL_DRIVER_PATH must point at the plugin)
set -eu
W=$1
rm -rf "$W" && mkdir -p "$W"
cat > "$W/poly.geojson" <<'J'
{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
"geometry":{"type":"Polygon","coordinates":[[[1,1],[8.9,1],[8.9,9.12],[1,9.12],[1,1]]]}}]}
J
gdal driver burn create "$W/poly.geojson" "$W/poly.burn" \
    --extent 0,0,10,10 --size 20,20 --table-format CSV
test -f "$W/poly.burn/manifest.json"
gdal driver burn materialize "$W/poly.burn" "$W/cov.tif"
# area 7.9 x 8.12 = 64.148 over a 10 x 10 extent: mean coverage 0.64148
mean=$(gdalinfo -stats "$W/cov.tif" | sed -n 's/.*STATISTICS_MEAN=//p')
echo "mean coverage: $mean"
awk -v m="$mean" 'BEGIN { d = m - 0.64148; if (d < 0) d = -d; exit !(d < 1e-6) }'
gdal driver burn materialize "$W/poly.burn" "$W/id.tif" --value id
# Zonal weights sum to the covered cells: 64.148 / 0.25 = 256.592.
gdal driver burn zonal "$W/poly.burn" "$W/cov.tif" "$W/zonal.csv"
weight=$(sed -n 2p "$W/zonal.csv" | cut -d, -f4)
echo "zonal weight: $weight"
awk -v w="$weight" 'BEGIN { d = w - 256.592; if (d < 0) d = -d; exit !(d < 1e-4) }'
# The burn opens as a raster through the BURN driver.
gdalinfo "$W/poly.burn" | grep -q '^Driver: BURN/'
gdalinfo -oo VALUE=id "$W/poly.burn" | grep -q 'Type=Int32'
if gdal --formats | grep -q '^ *Parquet '; then
    gdal driver burn create "$W/poly.geojson" "$W/pq.burn" \
        --extent 0,0,10,10 --size 20,20 --table-format Parquet
    gdal driver burn materialize "$W/pq.burn" "$W/pq.tif"
    mean=$(gdalinfo -stats "$W/pq.tif" | sed -n 's/.*STATISTICS_MEAN=//p')
    echo "parquet mean coverage: $mean"
    awk -v m="$mean" 'BEGIN { d = m - 0.64148; if (d < 0) d = -d; exit !(d < 1e-6) }'
fi
echo "roundtrip OK"
