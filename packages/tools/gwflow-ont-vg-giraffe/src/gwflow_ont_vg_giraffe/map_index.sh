cores=$1 graph=$2

check_contigs "$graph.gbz"
vg autoindex --threads "$cores" --tmp-dir "$TMPDIR" --workflow lr-giraffe --gbz "$graph.gbz" --prefix "$graph"
