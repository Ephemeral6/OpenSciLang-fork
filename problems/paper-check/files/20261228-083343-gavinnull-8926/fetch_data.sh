#!/bin/bash
# Download the GCB data files used by growth_windows.py from the ICOS Carbon Portal (CC BY 4.0).
# Usage: bash fetch_data.sh OUT_DIR      (needs curl; about 12 MB in total)
# Each object is saved as "<ICOS id>__<original file name>". Requesting an object with the
# CpLicenseAcceptedFor cookie means accepting its CC BY 4.0 licence, as on the portal page.
set -eu
out=${1:?usage: bash fetch_data.sh OUT_DIR}
mkdir -p "$out"
while read -r id fn; do
  [ -z "$id" ] && continue
  f="$out/${id}__${fn}"
  [ -s "$f" ] || curl -sSL --max-time 120 -b "CpLicenseAcceptedFor=$id" -o "$f" "https://data.icos-cp.eu/objects/$id"
  echo "$(sha256sum "$f" | cut -c1-16)  $f"
done <<'EOF'
3ouh1IWooae1ZhCym8El-C35 Global_Carbon_Budget_2024_v1.1.xlsx
cRb7i0DQW5_T7hzUaDajKB4U Global_Carbon_Budget_2024_v1.0.xlsx
XDMRHSIoybcj5UAnRE9Y62pn National_Fossil_Carbon_Emissions_2024v1.01.xlsx
mNRkixV0ZZViLvv5ADVGQCtx National_Fossil_Carbon_Emissions_2024v1.0.xlsx
UtUDiUg-PuYWkAiHoUNn83e0 Global_Carbon_Budget_2025_v0.3.xlsx
oAoqlz5lCAtMBbLOfeUVrfAX Global_Carbon_Budget_2025_v0.7.xlsx
qSjPBsV1drZnYdH-yCJMmkGn Global_Carbon_Budget_2025_v1.0.xlsx
GCFsrGBkZ3KHniYKBJtdnRRL Global_Carbon_Budget_2025_v1.1.xlsx
g22P4olx2Ofy9nbcz9vUe5s5 National_Fossil_Carbon_Emissions_2025_v0.1.xlsx
loCXyssaalv6DPdO6Qdj90qQ National_Fossil_Carbon_Emissions_2025_v1.0.xlsx
Zwr-j8cZAl6fSS1YSwrWsnlB Global_Carbon_Budget_2023v1.0.xlsx
NMvAsIKjrLx4KUeha_ckfVPP Global_Carbon_Budget_2023v1.1.xlsx
_9U_AMxuaV1EtI58ZJlOguF9 National_Fossil_Carbon_Emissions_2023v1.0.xlsx
1umMtgeUlhS2Y1YW_Qp94bu3 Global_Carbon_Budget_2022v1.0.xlsx
zL1wtJrG7Q5xdvF39Ylg3lUw National_Fossil_Carbon_Emissions_2022v1.0.xlsx
axNWlHezpbMiXg1Z1VyFI9Fa Global_Carbon_Budget_2021v0.4.xlsx
0ST81nXCND5VfAQdOCSJDveT Global_Carbon_Budget_2021v0.6.xlsx
Ayyw1HeihXdTUoO000dGcxrP Global_Carbon_Budget_2021v1.0.xlsx
rmU_viZcddCV7LdflaFGN-My National_Carbon_Emissions_2021v0.4.xlsx
lApekzcmd4DRC34oGXQqOxbJ National_Carbon_Emissions_2021v1.0.xlsx
6QlPjfn_7uuJtAeuGGFXuPwz Global_Carbon_Budget_2020v1.0.xlsx
xUUehljs1oTazlGlmigAhvfe National_Carbon_Emissions_2020v1.0.xlsx
EOF
