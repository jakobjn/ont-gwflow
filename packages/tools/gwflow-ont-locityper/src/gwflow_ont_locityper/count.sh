cores=$1 kmer_length=$2

# The options of the Locityper documentation. The size only sets the first size of the hash table, which can grow.
jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len "$kmer_length" --threads "$cores" \
    --size "$(stat --dereference --format %s genome.fa)" --output counts.jf genome.fa
