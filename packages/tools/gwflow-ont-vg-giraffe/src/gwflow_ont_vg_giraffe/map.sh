cores=$1 sample=$2
shift 2

# All reads of a run belong to the first read group of its file, with the sample key in SM. Other users of the compute node can read
# the arguments of these commands, and LB holds the sample ID. So a read group stays in a file, and only its ID is ever an argument.
for run in "$@"; do
    samtools view --header-only --no-PG "$run.bam" | awk -F '\t' -v sample="$sample" '
        $1 == "@RG" && !found++ { gsub(/\tSM:[^\t]*/, ""); print $0 "\tSM:" sample }
        END { exit !found }' > "$TMPDIR/$run.read_group"
done

# The header is that of the reference FASTA, because the one of vg names the contigs as the graph does, leaves out those that the
# graph lacks, and gives a clipped contig a wrong length.
header() {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    awk -F '\t' '{ print "@SQ\tSN:" $1 "\tLN:" $2 }' genome.fa.fai
    for run in "$@"; do cat "$TMPDIR/$run.read_group"; done
    printf '@PG\tID:vg\tPN:vg\tVN:%s\n' "$(vg version --slug)"
}

# vg copies the tags of a read from the FASTQ comment to its record, except RG. That one travels as rg.
reads() {
    for run in "$@"; do
        id=$(sed -n 's/.*\tID:\([^\t]*\).*/\1/p' "$TMPDIR/$run.read_group")
        samtools fastq -T '*' "$run.bam" | awk -v id="$id" 'NR % 4 == 1 { sub(/\tRG:Z:[^\t]*/, ""); $0 = $0 "\trg:Z:" id } { print }'
    done
}

# One record for each read. No arm writes secondary records. vg cuts the bases of supplementary ones, and the methylation tags are
# valid only beside all the bases of a read.
alignments() {
    vg giraffe --threads "$cores" --parameter-preset r10 --max-multimaps 1 --no-supplementary --gbz-name sampled.gbz \
        --dist-name sampled.dist --minimizer-name sampled.longread.withzip.min --zipcode-name sampled.longread.zipcodes \
        --fastq-in - --comments-as-tags --output-format SAM --ref-name GRCh38 |
        sed -e '/^@/d' -e 's/\tGRCh38#0#/\t/' -e 's/\trg:Z:/\tRG:Z:/'
}

{ header "$@"; reads "$@" | alignments; } |
    samtools sort -@ "$((cores < 4 ? cores : 4))" -m 2G -T "$TMPDIR/sort" --write-index -o alignment.bam##idx##alignment.bam.bai -
