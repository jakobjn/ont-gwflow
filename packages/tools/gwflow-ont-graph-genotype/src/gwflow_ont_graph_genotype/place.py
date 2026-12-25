"""Align the reads near the chosen calls to the graph, and also the reference with each call, which shows whether the graph has it.

It writes one GAF file for each chromosome. A name in it is one of
CHROMOSOME:call:ID      the reference near a call, with the call in it
CHROMOSOME:read:NUMBER  a read
"""

import threading


def main(chromosomes, cores, max_window_reads):
    genome = pysam.FastaFile("genome.fa")
    calls = {contig: chosen(contig, genome) for contig in chromosomes}
    outputs = {contig: pysam.BGZFile(f"placed.{contig}.gaf.gz", "w") for contig in chromosomes}
    if any(calls.values()):
        for line in alignments(genome, calls, cores, max_window_reads):
            if not line.startswith(b"@"):
                # The next steps do not read the qualities, which are most of the file.
                fields = [field for field in line.rstrip(b"\n").split(b"\t") if not field.startswith(b"bq:Z:")]
                outputs[line.partition(b":")[0].decode()].write(b"\t".join(fields) + b"\n")
    for output in outputs.values():
        output.close()


def alignments(genome, calls, cores, max_window_reads):
    """The lines that vg writes for all sequences. It loads the indexes once for the whole sample."""
    vg = subprocess.Popen(["vg", "giraffe", "--threads", str(cores), "--parameter-preset", "r10", "--max-multimaps", "1", "--no-supplementary", "--gbz-name", "graph.gbz",
                           "--dist-name", "graph.dist", "--minimizer-name", "graph.longread.withzip.min", "--zipcode-name", "graph.longread.zipcodes",
                           "--fastq-in", "-", "--output-format", "gaf"], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    failures = []

    def feed():
        try:
            with vg.stdin:
                for sequence in sequences(genome, calls, max_window_reads):
                    vg.stdin.write(sequence.encode())
        except Exception as error:
            failures.append(error)

    feeder = threading.Thread(target=feed)
    feeder.start()
    yield from vg.stdout
    feeder.join()
    if vg.wait():
        raise RuntimeError("vg giraffe failed")
    if failures:
        raise failures[0]


def sequences(genome, calls, max_window_reads):
    """FASTQ records. A read is written once for each chromosome on which it is near a call."""
    with pysam.AlignmentFile("alignment.bam") as alignment:
        for contig, alleles in calls.items():
            written = set()
            for name, allele in alleles.items():
                start, end = allele.window
                reads = reads_near(alignment, contig, start, end, max_window_reads)
                if reads is None:
                    continue  # Without its sequence, the next step knows that the place has too many reads.
                bases = plain(genome.fetch(contig, start, allele.low)) + allele.new + plain(genome.fetch(contig, allele.high, end))
                yield f"@{contig}:call:{name}\n{bases}\n+\n{'I' * len(bases)}\n"
                for read, bases, qualities in reads:
                    if read not in written:
                        written.add(read)
                        yield f"@{contig}:read:{len(written)}\n{bases}\n+\n{qualities}\n"


def reads_near(alignment, contig, start, end, limit):
    """The whole reads with an alignment near a call, or None if there are more than the limit."""
    reads = {}
    for record in alignment.fetch(contig, start, end):
        if not record.is_secondary and record.query_sequence:
            reads.setdefault(record.query_name, (record.query_sequence, record.qual or "I" * len(record.query_sequence)))
            if len(reads) > limit:
                return None
    return [(name, *read) for name, read in reads.items()]


start(main)
