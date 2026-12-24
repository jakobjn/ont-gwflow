# Stop unless every GRCh38 path of a graph lies within the contig of that name in genome.fa.fai. samtools would otherwise turn
# the alignments on an unknown contig into unmapped reads. A clipped contig has several paths, and a path that starts at base
# 25,244 is named GRCh38#0#chr1[25244].
check_contigs() {
    vg paths --xg "$1" --sample GRCh38 --lengths | awk -F '\t' '
        FILENAME != "-" { size[$1] = $2; next }
        {
            contig = $1
            start = 0
            if (match(contig, /\[[0-9]+/)) {
                start = substr(contig, RSTART + 1, RLENGTH - 1)
                contig = substr(contig, 1, RSTART - 1)
            }
            sub(/^GRCh38#0#/, "", contig)
            paths++
            if (!(contig in size) || start + $2 > size[contig]) {
                printf "The reference has no contig for the graph path %s with %d bases\n", $1, $2 > "/dev/stderr"
                failed = 1
            }
        }
        END {
            if (!paths) print "The graph has no GRCh38 path" > "/dev/stderr"
            exit failed || !paths
        }' genome.fa.fai -
}
