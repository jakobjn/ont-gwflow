cores=$1 kmer_length=$2

check_contigs graph.gbz
# Haplotype sampling needs only the distances along each chromosome. All distances of a human graph take far more memory.
vg index --threads "$cores" --dist-name graph.dist --no-nested-distance graph.gbz
vg gbwt --num-threads "$cores" --r-index graph.ri --gbz-input graph.gbz
vg haplotypes --verbosity 1 --threads "$cores" --kmer-length "$kmer_length" --subchain-length 10000 \
    --distance-index graph.dist --r-index graph.ri --haplotype-output graph.hapl graph.gbz
