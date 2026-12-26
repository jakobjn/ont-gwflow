cores=$1 kmer_length=$2 kmc_memory=$3
shift 3

# KMC can read uBAM itself, but KMC 3.2.4 hangs or fails on reads of a megabase there. It counts them correctly in FASTA.
fasta=$TMPDIR/fasta kmc=$TMPDIR/kmc
mkdir "$fasta" "$kmc"
for run in "$@"; do
    # With threads, `samtools fasta` 1.25 can wait forever for the rest of a file that was cut off.
    samtools quickcheck -u "$run.bam"
    samtools fasta -@ "$cores" -c 1 -0 "$fasta/$run.fa.gz" "$run.bam"
    echo "$fasta/$run.fa.gz"
done > runs.txt
count() { kmc "-k$kmer_length" "-m$kmc_memory" "-t$cores" -fa -okff -hp "$@" kmers "$kmc"; }
count -jsummary.json @runs.txt
if grep -q '"#Unique_counted_k-mers": 0,' summary.json; then
    # vg cannot read a file without k-mers. Give it some that no genome is expected to hold, so that a sample without reads gets an
    # empty alignment, and the quality gate can judge it.
    printf '>none\nGATTACAGGCTTAACCGTATCGGATCCTATG\n' > "$fasta/none.fa"
    count -ci1 "$fasta/none.fa"
fi
