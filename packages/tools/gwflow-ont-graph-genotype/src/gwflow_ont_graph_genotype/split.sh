# Write the graph of each chromosome as a file of its own, which has the same nodes and haplotypes. A chromosome that the graph does not have,
# and a sample without anything to examine, get empty files.
if cut -f 7 windows.tsv | grep --quiet --line-regexp examine; then
    vg chunk --threads 1 --xg-name graph.gbz --gbz --prefix part 2> split.log || {
        echo "The graph could not be split. The messages are in split.log in the work directory of this job." >&2
        exit 1
    }
fi
for contig in CHROMOSOMES; do
    : > "graph.$contig.gbz"
    for part in part_*_"$contig.gbz"; do
        if [ -e "$part" ]; then mv "$part" "graph.$contig.gbz"; fi
    done
done
