#!/usr/bin/env bash
# Download every package of an explicit lock into DIRECTORY/noarch and DIRECTORY/linux-64, and check its SHA-256.
# Check it here, because older conda versions (24.3 for one) reject SHA-256 locks.
set -euo pipefail
lock=$(realpath "$1")
mkdir -p "$2/noarch" "$2/linux-64"
cd "$2"
grep '^https:' "$lock" | while IFS='#' read -r url sha; do
    name=${url##*/} subdir=${url%/*}
    echo "$sha  ${subdir##*/}/$name" >> SHA256SUMS
    printf 'url = "%s"\noutput = "%s"\n' "$url" "${subdir##*/}/$name" >> downloads
done
curl -fsSL --retry 3 --parallel --config downloads
sha256sum --quiet --check SHA256SUMS
rm SHA256SUMS downloads
