cores=$1 sample=$2
shift 2

# The header is that of the reference FASTA, because the one of vg names the contigs as the graph does, leaves out those that the
# graph lacks, and gives a clipped contig a wrong length.
header() {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    awk -F '\t' '{ print "@SQ\tSN:" $1 "\tLN:" $2 }' genome.fa.fai
    for run in "$@"; do samtools view --header-only --no-PG "$run.bam"; done | awk -F '\t' -v sample="$sample" '
        /^@RG\t/ {
            line = id = ""
            for (field = 1; field <= NF; field++) {
                if ($field ~ /^ID:/) id = $field
                if ($field !~ /^SM:/) line = line $field "\t"
            }
            if (!seen[id]++) print line "SM:" sample
        }'
    printf '@PG\tID:vg\tPN:vg\tVN:%s\n' "$(vg version --slug)"
}

# vg copies the tags of a read from the FASTQ comment to its record, except RG. That one travels as rg.
alignments() {
    for run in "$@"; do samtools fastq -T '*' "$run.bam"; done | sed 's/\tRG:Z:/\trg:Z:/' |
        vg giraffe --threads "$cores" --parameter-preset r10 --gbz-name sampled.gbz --dist-name sampled.dist \
            --minimizer-name sampled.longread.withzip.min --zipcode-name sampled.longread.zipcodes \
            --fastq-in - --comments-as-tags --output-format SAM --ref-name GRCh38 |
        sed -e '/^@/d' -e 's/\tGRCh38#0#/\t/' -e 's/\trg:Z:/\tRG:Z:/'
}

{ header "$@"; alignments "$@"; } |
    samtools sort -@ "$((cores < 4 ? cores : 4))" -m 2G -T "$TMPDIR/sort" --write-index -o alignment.bam##idx##alignment.bam.bai -
