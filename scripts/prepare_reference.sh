#!/usr/bin/env bash
# Only this optional setup helper downloads data. All prediction is offline.
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo 'Usage: bash scripts/prepare_reference.sh OUTPUT_DIRECTORY' >&2
    exit 2
fi
command -v curl >/dev/null
command -v asfate >/dev/null
target=$1
if [ -e "$target" ]; then
    echo 'Choose a new reference directory.' >&2
    exit 2
fi
base=https://www.genome.jp/ftp/db/kofam/archives
mkdir -p "$target.downloads"
cd "$target.downloads"
curl -fLsS --retry 3 -C - "$base/2025-08-01/ko_list.gz" -o ko_list.gz
curl -fL --retry 3 -C - "$base/2025-08-01/profiles.tar.gz" -o base.tar.gz
curl -fL --retry 3 -C - "$base/2026-10-01/profiles.tar.gz" -o updates.tar.gz
cd - >/dev/null
asfate prepare-db --ko-list "$target.downloads/ko_list.gz" \
    --profiles "$target.downloads/base.tar.gz" \
    --updates "$target.downloads/updates.tar.gz" -o "$target"
echo "ASFate reference ready at $target. Original archives are in $target.downloads."
