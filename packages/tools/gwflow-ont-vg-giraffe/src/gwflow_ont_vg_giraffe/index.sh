cores=$1 kmer_length=$2

check_contigs graph.gbz
# Every sample with each of its contigs, so that a benchmark can prove that its samples are not in the graph.
vg paths --xg graph.gbz --metadata | awk -F '\t' '
    NR == 1 { if ($3 != "SAMPLE" || $5 != "LOCUS") exit 1; next }
    !seen[$3, $5]++ { print $3 "\t" $5 }' > samples.tsv
# Haplotype sampling needs only the distances along each chromosome. All distances of a human graph take far more memory.
vg index --threads "$cores" --dist-name graph.dist --no-nested-distance graph.gbz
vg gbwt --num-threads "$cores" --r-index graph.ri --gbz-input graph.gbz
vg haplotypes --verbosity 1 --threads "$cores" --kmer-length "$kmer_length" --subchain-length 10000 \
    --distance-index graph.dist --r-index graph.ri --haplotype-output graph.hapl graph.gbz
