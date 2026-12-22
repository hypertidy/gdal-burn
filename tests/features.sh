#!/bin/sh
# Layouts, tiling, conversion, rotated grids, warped zonal, lines and
# points, and the vector view of a burn.
# Usage: features.sh WORKDIR   (GDAL_DRIVER_PATH must point at the plugin)
set -eu
W=$1
rm -rf "$W" && mkdir -p "$W"
cd "$W"

# near A B TOL: |A - B| < TOL
near() {
    awk -v a="$1" -v b="$2" -v t="$3" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(d < t) }' || {
        echo "FAIL: $1 is not within $3 of $2"
        exit 1
    }
}
# same A B [VALUE]: the two burns give the same raster
same() {
    v=${3:-coverage}
    gdal raster compare --skip-all-optional --quiet \
        --reference "$1" --input "$2" --oo VALUE="$v" >/dev/null 2>&1 || {
        echo "FAIL: $1 and $2 differ (VALUE=$v)"
        gdal raster compare --skip-all-optional --reference "$1" --input "$2" || true
        exit 1
    }
}
# csvnear A B: two CSV files with the same header and numbers within 1e-9
# (relative); summation order differs between layouts
csvnear() {
    paste -d'|' "$1" "$2" | awk -F'|' '
        NR == 1 { if ($1 != $2) exit 1; next }
        { n = split($1, a, ","); m = split($2, b, ","); if (n != m) exit 1
          for (i = 1; i <= n; i++) {
              d = a[i] - b[i]; if (d < 0) d = -d
              s = a[i] < 0 ? -a[i] : a[i]; if (s < 1) s = 1
              if (d / s > 1e-9) exit 1 } }' || {
        echo "FAIL: $1 and $2 differ"
        exit 1
    }
}
# mean RASTER [OPEN_OPTION]: mean of band 1
mean() {
    gdalinfo -stats ${2:-} "$1" | sed -n 's/.*STATISTICS_MEAN=//p' | head -1
}
# count TABLE_COUNTS_KEY BURN: a record count from "burn info"
count() {
    gdal driver burn info "$2" | sed -n "s/^ *\"$1\":\([0-9]*\).*/\1/p" | head -1
}

cat > poly.geojson <<'J'
{"type":"FeatureCollection","features":[
{"type":"Feature","properties":{"n":1},"geometry":{"type":"Polygon","coordinates":[[[1,1],[8.9,1],[8.9,9.12],[1,9.12],[1,1]]]}},
{"type":"Feature","properties":{"n":2},"geometry":{"type":"Polygon","coordinates":[[[3.3,2.2],[7.7,4.1],[5.1,8.8],[3.3,2.2]]]}},
{"type":"Feature","properties":{"n":3},"geometry":{"type":"MultiPolygon","coordinates":[[[[0.2,0.2],[2.6,0.2],[2.6,2.6],[0.2,0.2]]],[[[6,6],[9.9,6],[9.9,9.9],[6,9.9],[6,6]]]]}}
]}
J
G="--extent 0,0,10,10 --size 40,40"

echo "== layouts and tiles give the same rasters"
gdal driver burn create poly.geojson one.burn $G --tile-size 0,0 --table-format CSV
gdal driver burn create poly.geojson re.burn $G --tile-size 16,16
gdal driver burn create poly.geojson st.burn $G --tile-size 16,16 --layout stretches
gdal driver burn create poly.geojson st64.burn $G --tile-size 7,9 --layout stretches --id-type int64
for b in re.burn st.burn; do
    for v in coverage count id; do same one.burn $b $v; done
done
for v in coverage count; do same one.burn st64.burn $v; done
gdalinfo -oo VALUE=id st64.burn | grep -q 'Type=Int64'
near "$(mean st64.burn '-oo VALUE=id')" "$(mean one.burn '-oo VALUE=id')" 1e-12
gdal driver burn info st.burn | grep -q '"layout":"stretches"'

echo "== convert is lossless both ways"
gdal driver burn convert st.burn st2re.burn --layout runs-edges --tile-size 7,5
gdal driver burn convert st2re.burn back.burn --layout stretches --tile-size 16,16
gdal driver burn convert re.burn re2st.burn --layout stretches
gdal driver burn convert re2st.burn re2.burn --layout runs-edges
for b in st2re.burn back.burn re2st.burn re2.burn; do
    for v in coverage count id; do same one.burn $b $v; done
done
for k in stretches weights; do
    test "$(count $k st.burn)" = "$(count $k back.burn)"
done
for k in runs edges; do
    test "$(count $k re.burn)" = "$(count $k re2.burn)"
done

echo "== the WHERE filter"
gdal driver burn create poly.geojson n2.burn $G --where "n = 2"
test "$(count features n2.burn)" = 1

echo "== zonal: either layout, and a raster that is not on the grid"
gdal driver burn materialize one.burn cov.tif
gdalwarp -q -te -5 -5 15 15 -tr 0.25 0.25 cov.tif wide.tif
gdal driver burn zonal re.burn cov.tif z_re.csv
gdal driver burn zonal st.burn cov.tif z_st.csv
gdal driver burn zonal st.burn wide.tif z_wide.csv
gdalbuildvrt -q -separate two.vrt cov.tif wide.tif
gdal driver burn zonal re.burn two.vrt z_2b.csv -b 1 -b 2
csvnear z_re.csv z_st.csv
csvnear z_re.csv z_wide.csv
head -1 z_2b.csv | grep -q 'b1_stdev'
head -1 z_re.csv | grep -q '^id,fid,count,weight,sum,mean,stdev,min,max'

echo "== rotated and south-up grids"
# 80 x 80 cells of 0.25, rotated 30 degrees, covering the square 1..8.9 x 1..9.12
cat > rot.vrt <<'X'
<VRTDataset rasterXSize="80" rasterYSize="80">
  <GeoTransform>2, 0.21650635094610965, -0.125, 17, -0.125, -0.21650635094610965</GeoTransform>
  <VRTRasterBand dataType="Byte" band="1"/>
</VRTDataset>
X
cat > south.vrt <<'X'
<VRTDataset rasterXSize="40" rasterYSize="40">
  <GeoTransform>0, 0.25, 0, 0, 0, 0.25</GeoTransform>
  <VRTRasterBand dataType="Byte" band="1"/>
</VRTDataset>
X
cat > square.geojson <<'J'
{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
"geometry":{"type":"Polygon","coordinates":[[[1,1],[8.9,1],[8.9,9.12],[1,9.12],[1,1]]]}}]}
J
gdal driver burn create square.geojson rot.burn --like rot.vrt --tile-size 32,32
gdal driver burn info rot.burn | grep -q '"burn_space":"index"'
# covered area = mean coverage x cells x cell area = 64.148
m=$(mean rot.burn)
near "$(awk -v m="$m" 'BEGIN { print m * 6400 * 0.0625 }')" 64.148 1e-3
gdal driver burn create square.geojson south.burn --like south.vrt
m=$(mean south.burn)
near "$(awk -v m="$m" 'BEGIN { print m * 1600 * 0.0625 }')" 64.148 1e-3
# approx mode matches gdal_rasterize (cell centres) on the rotated grid
gdal driver burn create square.geojson rot_approx.burn --like rot.vrt --mode approx
gdal_translate -q -ot Float32 rot.vrt rast.tif
gdal_rasterize -q -burn 1 -l square square.geojson rast.tif
near "$(mean rot_approx.burn)" "$(mean rast.tif)" 1e-9

echo "== lines and points"
cat > lp.geojson <<'J'
{"type":"FeatureCollection","features":[
{"type":"Feature","properties":{},"geometry":{"type":"LineString","coordinates":[[0.1,0.1],[9.9,9.9]]}},
{"type":"Feature","properties":{},"geometry":{"type":"MultiPoint","coordinates":[[1.1,1.1],[5.05,5.05],[5.1,5.1]]}}
]}
J
gdal driver burn create lp.geojson lp.burn $G --tile-size 16,16 --layout stretches
gdal driver burn convert lp.burn lp2.burn --tile-size 8,8
for b in lp.burn lp2.burn; do
    # 9.8 * sqrt(2) = 13.8593 over 1600 cells
    near "$(mean $b "-oo VALUE=length")" "$(awk 'BEGIN { print 9.8 * sqrt(2) / 1600 }')" 1e-7
    near "$(mean $b "-oo VALUE=points")" "$(awk 'BEGIN { print 3 / 1600 }')" 1e-9
done

echo "== the tables as vector layers"
ogrinfo -ro -q st.burn | grep -q 'stretches'
ogrinfo -ro -q st.burn | grep -q 'weights'
test "$(ogrinfo -ro -so st.burn stretches | sed -n 's/^Feature Count: //p')" = "$(count stretches st.burn)"

echo "features OK"
