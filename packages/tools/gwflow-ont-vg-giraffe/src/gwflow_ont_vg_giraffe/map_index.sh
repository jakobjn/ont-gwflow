cores=$1

check_contigs sampled.gbz
vg autoindex --threads "$cores" --tmp-dir "$TMPDIR" --workflow lr-giraffe --gbz sampled.gbz --prefix sampled
