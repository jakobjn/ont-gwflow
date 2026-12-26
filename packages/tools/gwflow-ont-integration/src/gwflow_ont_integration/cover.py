"""Find every place where DeepVariant does not know whether the sample is like the reference.

It reads calls.g.vcf.gz once from its start to its end, because that of a human genome has more than 100 million records. It writes uncovered.tsv.gz with the columns contig, start,
end, and reason. The first line of each contig that DeepVariant looked at has the reason `called`.
"""


class Places:
    """The places of one contig. Neighbors with the same reason become one place."""

    def __init__(self, output, contig, length):
        self.output, self.contig, self.length = output, contig, length
        self.start = self.end = self.reason = None
        output.write(f"{contig}\t0\t0\tcalled\n")

    def add(self, start, end, reason):
        if start != self.end or reason != self.reason:
            self.write()
            self.start, self.reason = start, reason
        self.end = end

    def write(self):
        if self.reason:
            self.output.write(f"{self.contig}\t{self.start}\t{self.end}\t{self.reason}\n")

    def close(self, known):
        """DeepVariant writes nothing after the last base that the reference has."""
        if known < self.length:
            self.add(known, self.length, "no_sequence")
        self.write()


def main(options):
    min_quality = options["min_genotype_quality"]
    lengths, seen = {}, set()
    current = places = None
    known = 0  # The end of what the records of the contig covered so far
    with decompressed("calls.g.vcf.gz") as lines, compressed("uncovered.tsv.gz") as output:
        for line in lines:
            if line[:1] == b"#":
                if line.startswith(b"##contig=<ID="):
                    name, _, rest = line.decode().removeprefix("##contig=<ID=").partition(",length=")
                    lengths[name] = int(rest.partition(",")[0].rstrip(">\n"))
                continue
            contig, position, _, reference, _, _, _, info, keys, values = line.split(b"\t")
            if contig != current:
                if places:
                    places.close(known)
                current, known, name = contig, 0, contig.decode()
                if name in seen or name not in lengths:
                    raise Refused("The gVCF file of DeepVariant is not sorted, or has a contig that its header does not name")
                seen.add(name)
                places = Places(output, name, lengths[name])
            start = int(position) - 1
            end = int(info[4:]) if info[:4] == b"END=" else start + len(reference)
            # A base that two records cover counts for the first one.
            if end <= known:
                continue
            if start > known:
                places.add(known, start, "no_sequence")
            start, known = max(start, known), end
            if keys[:6] != b"GT:GQ:" or b"DP" not in keys[6:12]:
                raise Refused("The records of the gVCF file do not start with a genotype, its quality, and the depth")
            genotype, quality, depth = values.split(b":", 3)[:3]
            if b"." in genotype or quality == b"." or int(quality) < min_quality:
                places.add(start, end, "no_usable_reads" if depth.strip() == b"0" else "low_quality")
        if places:
            places.close(known)


run(main)
