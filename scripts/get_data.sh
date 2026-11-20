#!/bin/bash
# Download O2 GWOSC HDF5 strain frames around GW170817 (GPS 1186960000-1187564800)
# and write LCF frame caches (h1.cache, l1.cache).
# If PYCBC_GWDATA_DIR points to a local O2 archive, index those frames instead.
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "${ROOT_DIR}"

GPS_START=1186960000
GPS_END=1187564800
FRAME_DUR=4096

FIRST_FRAME=$(( (GPS_START / FRAME_DUR - 1) * FRAME_DUR ))
LAST_FRAME=$(( ((GPS_END + FRAME_DUR - 1) / FRAME_DUR) * FRAME_DUR ))
QUERY_END=$(( LAST_FRAME + FRAME_DUR ))

build_cache_from_local() {
    local site="$1" ifo="$2" out="$3"
    local count=0
    : > "${out}"
    for (( t = FIRST_FRAME; t <= LAST_FRAME; t += FRAME_DUR )); do
        local fname="${site}-${ifo}_DATASAMPLER_O2_2048HZ-${t}-${FRAME_DUR}.hdf5"
        local match
        match=$(compgen -G "${PYCBC_GWDATA_DIR}/O2/${ifo}/*/${fname}" | head -n 1 || true)
        if [ -n "${match}" ] && [ -s "${match}" ]; then
            echo "${site} ${ifo}_DATASAMPLER_O2_2048HZ ${t} ${FRAME_DUR} file://$(realpath "${match}")" >> "${out}"
            count=$(( count + 1 ))
        fi
    done
    echo "${ifo}: indexed ${count} local frames -> ${out}"
}

build_cache_from_gwosc() {
    local site="$1" ifo="$2" out="$3"
    local frame_dir="${ROOT_DIR}/frames/${ifo}"
    mkdir -p "${frame_dir}"

    python3 - "${site}" "${ifo}" "${FIRST_FRAME}" "${QUERY_END}" "${frame_dir}" "${out}" <<'PY'
import json
import os
import sys
import urllib.request

site, ifo, start, end, frame_dir, out_cache = sys.argv[1:]
url = f"https://gwosc.org/archive/links/O2_4KHZ_R1/{ifo}/{start}/{end}/json/"
with urllib.request.urlopen(url, timeout=30) as resp:
    entries = [
        e for e in json.loads(resp.read().decode()).get("strain", [])
        if e.get("format") == "hdf5" and int(e.get("duration", 0)) == 4096
    ]

entries.sort(key=lambda e: int(e["GPSstart"]))
with open(out_cache, "w", encoding="utf-8") as fh:
    for e in entries:
        gps = int(e["GPSstart"])
        src = e["url"]
        dest = os.path.join(frame_dir, os.path.basename(src))
        if not os.path.exists(dest) or os.path.getsize(dest) == 0:
            urllib.request.urlretrieve(src, dest)
        fh.write(f"{site} {ifo}_GWOSC_O2_4KHZ_R1 {gps} 4096 file://{os.path.realpath(dest)}\n")
print(f"{ifo}: wrote {len(entries)} GWOSC frames -> {out_cache}")
PY
}

if [ -n "${PYCBC_GWDATA_DIR:-}" ] && [ -d "${PYCBC_GWDATA_DIR}/O2/H1" ] && [ -d "${PYCBC_GWDATA_DIR}/O2/L1" ]; then
    build_cache_from_local H H1 "${ROOT_DIR}/h1.cache"
    build_cache_from_local L L1 "${ROOT_DIR}/l1.cache"
else
    build_cache_from_gwosc H H1 "${ROOT_DIR}/h1.cache"
    build_cache_from_gwosc L L1 "${ROOT_DIR}/l1.cache"
fi
