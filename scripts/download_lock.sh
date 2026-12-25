#!/usr/bin/env bash
# Put every package of an explicit lock into DIRECTORY/noarch and DIRECTORY/linux-64, and check its SHA-256.
# Check it here, because older conda versions (24.3 for one) reject SHA-256 locks.
#
# The shared cache keeps every package in a file that is named by its SHA-256, so only the first use needs the network.
# A package gets there complete and checked, in one step, so other processes can use the cache at the same time.
set -euo pipefail
lock=$1 directory=$2
cache=${XDG_CACHE_HOME:-$HOME/.cache}/ont-gwflow/packages
mkdir -p "$directory/noarch" "$directory/linux-64" "$cache"
new=$(mktemp -d "$cache/.new.XXXXXX")
trap 'rm -rf -- "$new"' EXIT

is_good() {
    [[ -f $1 && $(sha256sum < "$1") == "$2  -" ]]
}

# Tab-separated: the SHA-256, the URL, and the destination of every package that the cache does not have.
missing=$new/missing
grep '^https:' "$lock" | while IFS='#' read -r url sha; do
    subdir=${url%/*}
    package=$directory/${subdir##*/}/${url##*/}
    # The check is on the copy, so it also finds a file that was damaged in the cache.
    if ! cp "$cache/$sha" "$package" 2> /dev/null || ! is_good "$package" "$sha"; then
        printf '%s\t%s\t%s\n' "$sha" "$url" "$package"
    fi
done > "$missing"
[[ -s $missing ]] || exit 0

while IFS=$'\t' read -r sha url _; do
    printf 'url = "%s"\noutput = "%s"\n' "$url" "$new/$sha"
done < "$missing" > "$new/downloads"
# Without a limit, curl waits 5 minutes for a connection, and forever for a transfer that stalls. A failure of curl shows below as a bad checksum.
curl -fsSL --retry 3 --retry-all-errors --connect-timeout 30 --speed-limit 1000 --speed-time 30 --parallel --config "$new/downloads" || true

failed=0
while IFS=$'\t' read -r sha _ package; do
    if is_good "$new/$sha" "$sha"; then
        cp "$new/$sha" "$package"
        mv "$new/$sha" "$cache/$sha"
    else
        rm -f -- "$package"
        echo "The package ${package##*/} could not be downloaded with the checksum in the lock" >&2
        failed=1
    fi
done < "$missing"
exit "$failed"
