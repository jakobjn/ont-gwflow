cores=$1 num_haplotypes=$2

vg haplotypes --verbosity 1 --threads "$cores" --num-haplotypes "$num_haplotypes" --include-reference --set-reference GRCh38 \
    --haplotype-input graph.hapl --kmer-input kmers.kff --gbz-output sampled.gbz graph.gbz
