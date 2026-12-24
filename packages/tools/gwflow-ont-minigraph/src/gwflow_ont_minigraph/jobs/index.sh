# Turn an SV graph into an XG index with GRCh38 as its paths.
program=$1 prefix=$2 node_length=$3 cores=$4
python -Ic "$program" "$prefix" "$node_length" |
    vg convert --gfa-in --in-rgfa-rank 0 --xg-out --threads "$cores" - > graph.xg
# vg succeeds even with a file that it does not understand, so compare what it made.
vg paths --xg graph.xg --lengths | sort > paths.tsv
sort graph.contigs.tsv | cmp - paths.tsv
