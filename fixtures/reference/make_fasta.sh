#!/usr/bin/env bash
# Write tiny.fa.gz: chr20 up to 200,000 with the first 100,000 bases masked, and all of chrM. See README.md.
set -euo pipefail
output=$(realpath -m "${1:?Usage: make_fasta.sh OUTPUT.fa.gz}")
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
url=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz
image=$("$root/dev" image gwflow-ont-minimap2)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"

# samtools reads only the index and the blocks that hold the region, not the whole genome.
region() {
    apptainer --quiet exec --cleanenv --bind "$work" --pwd "$work" "$image" \
        micromamba run -p /opt/conda/envs/runtime samtools faidx "$url" "$1" > region.fa
    tail -n +2 region.fa | tr -d '\n'
}
{
    echo ">chr20"
    { head -c 100000 /dev/zero | tr '\0' N; region chr20:100001-200000; } | fold -w 60
    printf '\n>chrM\n'
    region chrM | fold -w 60
    echo
} | gzip -9 --no-name > "$output"
echo "bases SHA-256: $(gzip -dc "$output" | sha256sum | cut -d' ' -f1)"
