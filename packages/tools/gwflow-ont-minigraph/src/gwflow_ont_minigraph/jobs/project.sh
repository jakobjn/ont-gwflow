# Project the graph alignment to GRCh38, and sort the result.
complete=$1 restore=$2 cores=$3 sample=$4
shift 4
surject=(vg surject --xg-name graph.xg --into-paths graph.contigs.tsv --gaf-input --sam-output
         --read-length long --supplementary --threads "$cores")

# samtools would turn alignments to an unknown contig into unmapped reads.
awk -F '\t' 'NR == FNR { size[$1] = $2; next }
    size[$1] != $2 { print "The reference has no contig " $1 " of " $2 " bases, but the graph does" > "/dev/stderr"; failed = 1 }
    END { exit failed }' genome.fa.fai graph.contigs.tsv
{
    printf '@HD\tVN:1.6\n'
    awk -F '\t' '{ print "@SQ\tSN:" $1 "\tLN:" $2 }' genome.fa.fai
    for run in "$@"; do
        samtools view --header-only "$run.bam" |
            awk -F '\t' -v sample="$sample" '$1 == "@RG" && !found++ { gsub(/\tSM:[^\t]*/, ""); print $0 "\tSM:" sample }'
    done
    printf '@PG\tID:vg\tPN:vg\tVN:%s\tCL:%s\n' "$(vg version --slug | sed 's/^v//')" "${surject[*]}"
} > header.sam

python -Ic "$complete" "$@" |
    "${surject[@]}" - |
    python -Ic "$restore" |
    samtools sort -@ $((cores < 4 ? cores : 4)) -m 1G --write-index -o alignment.bam##idx##alignment.bam.bai -
