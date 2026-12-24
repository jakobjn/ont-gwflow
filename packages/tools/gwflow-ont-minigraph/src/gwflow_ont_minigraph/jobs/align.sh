# Align the reads of every run to the graph, in the order of the runs. The GAF names the segments of the graph (--vc).
metrics=$1 cores=$2 preset=$3
shift 3
{ for run in "$@"; do samtools fastq "$run.bam"; done; } |
    minigraph -c -x "$preset" --vc --show-unmap=yes -t "$cores" graph.gfa - |
    python -Ic "$metrics" metrics.json |
    bgzip -@ $((cores < 4 ? cores : 4)) > graph.gaf.gz
