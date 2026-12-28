#!/usr/bin/env bash
# Downloads the NASA images (76 MB) to assets/ and checks them. ATTRIBUTION.md
# says where each comes from, and on what terms.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p assets && cd assets
base=https://assets.science.nasa.gov/content/dam/science
sums='d225f1f35a6448a4d1d8f6de6e48f3433e470085b70a35800e64f384f269a7b0  world.topo.bathy.200407.3x21600x10800.jpg
1a4d9f6774d80b19eb0c37efd8fb3b9a36a974417c24a52e559c6645accb5965  gebco_08_rev_elev_5400x2700.tif
af0469a359f086ec667934829a22ae3e673babc59edd98c9be12e188e151dc52  gebco_08_rev_bath_5400x2700.tif
4e6e4cc870f220cafa2534c3d3d86eeac509169ef7338223e9de8c354132eb37  starmap_16k.jpg'
for path in \
  esd/eo/images/bmng/bmng-topography-bathymetry/july/world.topo.bathy.200407.3x21600x10800.jpg \
  esd/eo/images/bmng/topography/gebco_08_rev_elev_5400x2700.tif \
  esd/eo/images/bmng/bathymetry/gebco_08_rev_bath_5400x2700.tif \
  cds/svs/a000000/a003800/a003895/starmap_16k.jpg
do
  file=${path##*/}
  [[ -f $file ]] || { curl -fL --retry 3 -o "$file.part" "$base/$path" && mv "$file.part" "$file"; }
done
sha256sum -c <<< "$sums"
