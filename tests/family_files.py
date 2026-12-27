"""What the parents say about an invented sample, in the form of gwflow-ont-family-result. Nothing here is real, and no program computed it.

    .env/bin/python tests/family_files.py DIRECTORY [compared|withheld|not_compared]

The records have the IDs, the places, and the alleles of RECORDS. For a test with other records, give them to `family_files`.
"""

import gzip
import json
import sys
from collections import Counter
from pathlib import Path

from gwflow_ont_family_result import INFO, JOINT_COLUMNS, NEW_COLUMNS, STATES

END = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
CONTIGS = {"chr1": 100_000, "chr2": 50_000, "chrX": 50_000, "chrM": 16_569}
# The place, the ID, the alleles, the tier, the class, the zygosity, and what the parents say. One line for each kind of answer. The sample is a boy.
RECORDS = [
    ("chr1", 1000, "v1", "A", "G", "PASS", "small", "heterozygous", {"ORIGIN": "mother", "MOTHER": "some_copies", "FATHER": "absent", "COPY": "mother", "COPY_BY": "genotypes"}),
    ("chr1", 2000, "v2", "C", "T", "check", "small", "heterozygous",
     {"ORIGIN": "father", "MOTHER": "absent", "FATHER": "some_copies", "PARENT_NOTES": "father/check", "COPY": "father", "COPY_BY": "genotypes"}),
    ("chr1", 3000, "v3", "G", "C", "PASS", "small", "homozygous", {"ORIGIN": "both", "MOTHER": "some_copies", "FATHER": "every_copy", "COPY": "both", "COPY_BY": "genotypes"}),
    ("chr1", 4000, "v4", "T", "C", "PASS", "small", "heterozygous",
     {"ORIGIN": "inherited", "MOTHER": "some_copies", "FATHER": "some_copies", "COPY": "father", "COPY_BY": "phase", "COPY_VOTES": "9,0"}),
    ("chr1", 5000, "v5", "A", "T", "PASS", "small", "homozygous",
     {"ORIGIN": "half_explained", "MOTHER": "some_copies", "FATHER": "absent", "PARENT_NOTES": "father/deletion", "FATHER_READS": "0,14,0"}),
    ("chr1", 6000, "v6", "C", "G", "PASS", "small", "heterozygous",
     {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "absent", "CHILD_READS": "14,15,0", "MOTHER_READS": "0,31,0", "FATHER_READS": "0,27,1", "COPY": "father", "COPY_BY": "phase", "COPY_VOTES": "10,0"}),
    ("chr1", 7000, "v7", "G", "A", "PASS", "small", "heterozygous",
     {"ORIGIN": "maybe_parent", "MOTHER": "reads", "FATHER": "absent", "CHILD_READS": "13,12,0", "MOTHER_READS": "3,28,0", "FATHER_READS": "0,30,0", "COPY": "mother", "COPY_BY": "phase", "COPY_VOTES": "10,0"}),
    ("chr1", 8000, "v8", "CA", "C", "check", "small", "heterozygous",
     {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "absent", "CHILD_READS": "6,20,3", "MOTHER_READS": "0,11,18", "FATHER_READS": "0,22,6", "RUN": "12"}),
    # Nearly all reads of the father show neither the variant nor the reference, so he was not looked at.
    ("chr1", 8500, "v8b", "TAA", "T", "check", "small", "heterozygous",
     {"ORIGIN": "not_known", "MOTHER": "absent", "FATHER": "not_known", "PARENT_NOTES": "father/no_reads", "CHILD_READS": "5,9,14", "MOTHER_READS": "0,3,24", "FATHER_READS": "0,0,27", "RUN": "19"}),
    ("chr1", 9000, "v9", "T", "G", "PASS", "small", "heterozygous",
     {"ORIGIN": "not_known", "MOTHER": "not_known", "FATHER": "absent", "PARENT_NOTES": "mother/not_callable", "CHILD_READS": "9,8,0", "MOTHER_READS": "0,2,0", "FATHER_READS": "0,24,0"}),
    ("chr1", 20_000, "sv1", "N", "<DEL>", "PASS", "structural", "heterozygous",
     {"ORIGIN": "father", "MOTHER": "absent", "FATHER": "some_copies", "PARENT_NOTES": "father/similar", "COPY": "father", "COPY_BY": "genotypes", "JOINT": "joint_1"}),
    ("chr1", 30_000, "sv2", "N", "<INV>", "check", "structural", "unknown",
     {"ORIGIN": "maybe_parent", "MOTHER": "absent", "FATHER": "reads", "PARENT_NOTES": "father/joint", "CHILD_READS": "9,11,0", "MOTHER_READS": "0,30,0", "FATHER_READS": "2,26,0", "JOINT": "joint_2"}),
    ("chr2", 10_000, "depth_DUP_chr2_10000_40000", "N", "<DUP>", "check", "copy_number", "unknown",
     {"ORIGIN": "not_known", "MOTHER": "not_known", "FATHER": "absent", "PARENT_NOTES": "mother/not_judged", "SEGMENT": "segment_1"}),
    ("chrX", 20_000, "v10", "A", "C", "PASS", "small", "hemizygous", {"ORIGIN": "mother", "MOTHER": "some_copies", "FATHER": "no_copy", "COPY": "mother", "COPY_BY": "karyotype"}),
    # A new variant on the only chrX of a boy. His father gave no copy, so the reads of his mother decide alone.
    ("chrX", 21_000, "v11", "G", "T", "PASS", "small", "hemizygous",
     {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "no_copy", "CHILD_READS": "15,0,0", "MOTHER_READS": "0,33,0", "COPY": "mother", "COPY_BY": "karyotype"}),
    ("chrM", 3243, "mitoscope_1", "A", "G", "check", "small", "mitochondrial", {"ORIGIN": "mother", "MOTHER": "has", "FATHER": "no_copy", "PARENT_NOTES": "mother/check", "MOTHER_SHARE": "0.07"}),
]
JOINT = [
    ("joint_1", "chr1", 20_000, 23_000, "DEL", -3000, "PASS", "0/1", 12, 14, "0/0", 0, 30, "0/1", 13, 15, "sv1"),
    ("joint_2", "chr1", 30_000, 34_000, "INV", 4000, "PASS", "0/1", 9, 11, "0/0", 0, 30, "0/0", 2, 26, "sv2"),
    # Too weak in the sample alone, so no callset has it.
    ("joint_3", "chr2", 5000, 5000, "INS", 310, "PASS", "0/1", 2, 16, "0/1", 14, 15, "0/0", 0, 27, "."),
]
LIMITATIONS = ["This is an example of a limitation.", "Whatever a report says about a parent needs the consent of that parent."]


def family_files(state="compared", sample="S1", family="F1", records=RECORDS, joint=JOINT):
    """The content of each file by its name."""
    if state != "compared":
        records = [(*record[:8], {"ORIGIN": "not_known", "MOTHER": "not_compared", "FATHER": "not_compared"}) for record in records]
        joint = []
    found = Counter((record[6], "mosaic" if record[5].startswith("MOSAIC") else record[5], record[8]["ORIGIN"]) for record in records)
    new = sorted((new_variant(*record) for record in records if record[8]["ORIGIN"] in ("new", "maybe_parent")), key=order)
    groups = Counter((row["kind"], row["origin"], row["tier"], row["repeat"] == "yes") for row in new)
    reasons = {"mother": {"cause": "stopped", "text": "A quality gate stopped the sample of the mother."}, "father": {"cause": "not_listed", "text": "The family has no father in the run manifest."}}
    document = {
        "schema_version": 1, "sample": sample, "family": family, "state": state, "text": f"{STATES[state]}.",
        "parents": [{"parent": parent, "compared": state == "compared", "reason": reasons[parent] if state == "not_compared" else None,
                     "consent": {"secondary_findings": parent == "mother"} if state == "compared" else None} for parent in reasons],
        "origins": [] if state == "not_compared" else [{"class": kind, "tier": tier, "origin": origin, "records": number} for (kind, tier, origin), number in found.items()],
        "new_variants": {
            "groups": [{"kind": kind, "origin": origin, "tier": tier, "repeat": repeat, "records": number} for (kind, origin, tier, repeat), number in groups.items()],
            "expected": [{"kinds": ["snv"], "text": "About 75 new single-base variants.", "source": "doi:10.1038/s41586-025-08922-2"}], "text": "Most of the others are errors."},
        "segments": [{"id": "segment_1", "chromosome": "chr2", "start": 0, "end": 50_000, "missing": "father", "kind": "one_parent", "share_of_chromosome": 1.0, "informative": 900, "not_shared": 330,
                      "text": "Both copies seem to be from the mother."}] if state == "compared" else [],
        "findings": [{"finding": "repeats/HD_HTT/1", "mother": "no_finding", "father": "finding"}] if state == "compared" else [],
        "limitations": LIMITATIONS}
    files = {"family.json": json.dumps(document, indent=2) + "\n"}
    if state != "not_compared":
        files |= {"origins.vcf.gz": origins(records), "new_variants.tsv": table(NEW_COLUMNS, [[row[name] for name in NEW_COLUMNS] for row in new]), "joint_calls.tsv": table(JOINT_COLUMNS, joint)}
    return files


def new_variant(contig, position, name, reference, alternative, tier, variant_class, zygosity, says):
    row = dict.fromkeys(NEW_COLUMNS, ".") | {
        "id": name, "contig": contig, "position": position, "reference": reference, "alternative": alternative, "tier": tier, "why_check": "." if tier == "PASS" else "one_error_mode",
        "kind": kind_of(variant_class, reference, alternative), "zygosity": zygosity,
        "repeat": "yes" if "REPEAT" in says or int(says.get("RUN", 0)) >= 7 else "no"}
    row |= {name.lower(): says[name] for name in ("ORIGIN", "MOTHER", "FATHER", "PARENT_NOTES", "RUN", "COPY", "COPY_BY", "COPY_VOTES", "JOINT") if name in says}
    for person in ("child", "mother", "father"):
        if reads := says.get(f"{person.upper()}_READS"):
            shows, reference, other = map(int, reads.split(","))
            row |= {f"{person}_reads_with": shows, f"{person}_reads_reference": reference, f"{person}_reads_other": other}
            # Nothing was missed if a read shows it, and a read that shows neither says nothing.
            if person != "child" and not shows and reference:
                row[f"{person}_chance_missed"] = f"{0.5 ** reference:.2g}"
    return row


def kind_of(variant_class, reference, alternative):
    if variant_class != "small":
        return variant_class
    return "snv" if len(reference) == len(alternative) == 1 else "indel"


def order(row):
    return ["PASS", "check", "mosaic"].index(row["tier"]), row["repeat"] == "yes", row["origin"] != "new", max(doubt(row, parent) for parent in ("mother", "father") if row[parent] not in ("no_copy", "not_compared"))


def doubt(row, parent):
    """How easily this parent can have the variant: the chance that it was missed, or the share of the reads that show it."""
    shows, reference = row[f"{parent}_reads_with"], row[f"{parent}_reads_reference"]
    if shows == ".":
        return 1  # Nobody counted the reads.
    return shows / (shows + reference) if shows else 0.5 ** reference


def table(columns, rows):
    return "".join("\t".join(map(str, row)) + "\n" for row in [columns, *rows])


def origins(records):
    lines = ["##fileformat=VCFv4.2\n", '##FILTER=<ID=check,Description="A person has to look at it">\n',
             *(f'##INFO=<ID={name},Number={number},Type={kind},Description="{text}">\n' for name, (number, kind, text) in INFO.items()),
             *(f"##contig=<ID={name},length={length}>\n" for name, length in CONTIGS.items()), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"]
    for contig, position, name, reference, alternative, tier, _, _, says in records:
        lines.append("\t".join([contig, str(position), name, reference, alternative, ".", tier, ";".join(f"{key}={value}" if value else key for key, value in says.items())]) + "\n")
    return gzip.compress("".join(lines).encode()) + END


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    directory.mkdir(parents=True, exist_ok=True)
    for name, content in family_files(*sys.argv[2:]).items():
        Path(directory, name).write_bytes(content if isinstance(content, bytes) else content.encode())
