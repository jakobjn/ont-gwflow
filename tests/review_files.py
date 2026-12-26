"""Everything that the review of one invented sample reads: results, a referral, and the files of a small genome. Nothing here is real, also where a gene has a real name."""

import gzip
import json
import random

from evidence_files import compressed
from integrated_files import callset, genes, record

LENGTHS = {"chr1": 1_600_000, "chr2": 900_000, "chr9": 400_000, "chr20": 300_000, "chr22": 300_000, "chrX": 300_000, "chrY": 60_000, "chrM": 16_569, "chrUn_1": 5_000}
GENES = {  # The place of each gene, and how its diseases are inherited
    "KCNQ2": ("chr20", 90_000, 130_000, ["Autosomal dominant inheritance"]), "ALDH7A1": ("chr2", 40_000, 90_000, ["Autosomal recessive inheritance"]),
    "POLG": ("chr1", 20_000, 40_000, ["Autosomal recessive inheritance"]), "SCN1A": ("chr2", 200_000, 280_000, ["Autosomal dominant inheritance"]),
    "NRXN1": ("chr2", 400_000, 800_000, ["Autosomal dominant inheritance"]), "CDKL5": ("chrX", 100_000, 180_000, ["X-linked dominant inheritance"]),
    "GRIN2A": ("chr9", 100_000, 180_000, ["Autosomal dominant inheritance"]), "TBC1D24": ("chr22", 40_000, 60_000, ["Autosomal recessive inheritance"]),
    "BCR": ("chr22", 100_000, 160_000, None), "ABL1": ("chr9", 250_000, 330_000, None), "HTT": ("chr1", 300_000, 420_000, ["Autosomal dominant inheritance"]), "MT-ND4": ("chrM", 10_000, 12_000, None),
}
PANEL = ["KCNQ2", "ALDH7A1", "POLG", "SCN1A", "CDKL5", "GRIN2A", "TBC1D24", "NRXN1"]
REFERRAL = {"hpo_terms": ["HP:0001250", "HP:0001263"], "gene_panel": "epilepsy", "specimen_type": "blood", "consent": {"secondary_findings": False, "reanalysis": True, "data_reuse": False}}
TITLES = {"repeats": "Lengths of known repeats", "severus": "Rearrangements", "locityper": "Genes with near copies", "homozygosity": "Regions with only one form of both copies", "never_assessed": "Places that no method here can judge"}
LIMITS = {"best": 30, "of_group": 10, "new_variants": 20, "flank_bases": 500, "whole_bases": 5000}
GAP = "DeepVariant is not sure whether the sample is like the reference there"


def genome(seed=1):
    """The sequence of each contig, with a stretch without known bases."""
    chance = random.Random(seed)
    sequences = {contig: "".join(chance.choices("ACGT", k=length)) for contig, length in LENGTHS.items()}
    sequences["chr1"] = "N" * 10_000 + sequences["chr1"][10_000:]
    return sequences


def fasta(sequences, line=70):
    text, index = [], []
    offset = 0
    for contig, sequence in sequences.items():
        offset += len(contig) + 2
        index.append(f"{contig}\t{len(sequence)}\t{offset}\t{line}\t{line + 1}\n")
        lines = [sequence[at:at + line] for at in range(0, len(sequence), line)]
        text.append(f">{contig}\n" + "\n".join(lines) + "\n")
        offset += len(sequence) + len(lines)
    return "".join(text), "".join(index)


def gff3():
    lines = ["##gff-version 3\n"]
    for name, (contig, start, end, _) in GENES.items():
        shared = f"gene_id=ENSG_{name}.1;gene_name={name}"
        lines += [f"{contig}\tHAVANA\tgene\t{start + 1}\t{end}\t.\t+\t.\tID=ENSG_{name}.1;{shared}\n",
                  f"{contig}\tHAVANA\ttranscript\t{start + 1}\t{end}\t.\t+\t.\tID=ENST_{name}.1;Parent=ENSG_{name}.1;{shared};transcript_id=ENST_{name}.1\n",
                  *(f"{contig}\tHAVANA\texon\t{at + 1}\t{at + 300}\t.\t+\t.\tID=exon:{name}:{at};Parent=ENST_{name}.1;{shared}\n" for at in range(start, end, 5000))]
    return gzip.compress("".join(lines).encode(), mtime=0)


# The candidates


def reason(rule, points, text, source="vep", gene=None):
    return {"rule": rule, "points": points, "source": source, "gene": gene and f"ENSG_{gene}.1", "text": text}


def pair(name, phase, text, reads_say=None, parents_say=None):
    return {"id": name, "phase": phase, "reads_say": reads_say or phase, "parents_say": parents_say, "text": text}


def database(name="colorsdb_small_vcf", count=None, number=2000, state=None, share=None, text=None, reads="long", homozygous=0):
    state = state or ("not_found" if count is None else "found")
    known = state in ("found", "doubtful")
    return {"database": name, "reads": reads, "state": state, "count": count if known else None, "number": number if known else None, "unit": "alleles" if known else None,
            "share": count / number if known else None, "homozygous": homozygous if known else None, "hemizygous": None,
            "match": {"id": "x1", "rule": "same_alleles", "contig": "chr1", "position": 1, "end": 1, "length": 1, "others": 0} if known else None,
            "text": text or {"not_found": "The database does not have it. Nobody says whether its makers could look at this place.", "found": "It has it.",
                             "not_judged": "The database has only small variants, so it says nothing about this one."}.get(state, "It has it.")}


def of_gene(name, consequences=(), hgvsc=None, hgvsp=None, exon=None, intron=None, partners=(), same_codon=(), one_hit=None, left_out=(), panel=PANEL, hpo=("KCNQ2", "ALDH7A1", "SCN1A"), more=(), reasons=(),
            phase_weakest_link="18"):
    transcripts = [{"transcript_id": f"ENST_{name}.1", "choice": "mane_select", "consequences": [*consequences], "hgvsc": hgvsc, "hgvsp": hgvsp, "hgvs_offset": 0, "exon": exon, "intron": intron,
                    "protein_position": None}] if consequences else []
    return {"gene_id": f"ENSG_{name}.1", "gene_name": name, "points": sum(one["points"] for one in reasons), "reasons": [*reasons], "in_panel": None if panel is None else name in panel,
            "hpo_terms": ["HP:0001250"] if name in hpo else [], "inheritance": GENES.get(name, (None,) * 4)[3], "transcripts": transcripts + [*more], "same_codon": [*same_codon], "partners": [*partners],
            "partners_left_out": [*left_out], "one_hit": one_hit, "other_calls": {"calls": 4, "not_frequent": 1},
            "looked_at": {"small": "partly", "structural": "yes", "copy_number": "yes", "phase": "complete", "phase_weakest_link": phase_weakest_link}}


class Invented:
    """The candidates of a sample, together with their records in the callset and the findings of the modules."""

    def __init__(self):
        self.records, self.candidates, self.modules = [], [], {}

    def variant(self, name, contig, position, change, *of_genes, points=0, genotype="0/1", tier="PASS", zygosity="heterozygous", copies="2", reasons=(), clinvar=(), frequencies=None, parents=None, candidate=True,
                **info):
        """`change` is REF>ALT, or the type of a structural variant with its end, as in INV:90000. For a junction it is BND:chr9:300000."""
        kind, _, rest = change.partition(":")
        ref, _, alt = change.partition(">")
        structural = kind in ("DEL", "DUP", "INV", "INS", "BND")
        fields, length, end = dict(info), None, position
        if structural:
            fields = {"SVTYPE": kind} | fields
            ref = "N"
            if kind == "BND":
                mate, _, at = rest.partition(":")
                alt = f"N[{mate}:{at}["
            elif kind == "INS" and not rest.isdigit():
                ref, alt, length = rest[0], rest, len(rest) - 1
                fields["SVLEN"] = length
            else:
                alt = f"<{kind}>"
                length = int(rest) if kind == "INS" else int(rest) - position
                end = position if kind == "INS" else int(rest)
                fields |= {"END": end, "SVLEN": -length if kind == "DEL" else length}
        else:
            end, length = position + len(ref) - 1, abs(len(alt) - len(ref)) or len(ref)
        line = record(contig, position, f"{ref}>{alt}", genotype=genotype, tier=tier, name=name, zygosity=zygosity, copies=copies, **{key: ",".join(value) if isinstance(value, (list, tuple)) else value for key, value in fields.items()})
        line[7].setdefault("CLASS", "structural" if structural else "small")
        self.records.append(line)
        if not candidate:
            return
        call, _, block = genotype.partition(":")
        listed = {key.lower(): [*fields.get(key, [])] for key in ("IN_DELETION", "IN_DUPLICATION", "SAME_EVENT", "MODULES", "FINDINGS", "CONFIRM")}
        self.candidates.append({
            "id": name, "kind": "variant", "rank": 0, "points": points, "gene": of_genes[0]["gene_id"] if of_genes else None, "reasons": [*reasons], "finding": None, "parents": parents,
            "variant": {"contig": contig, "position": position, "end": end, "reference": ref if len(ref) <= 100 else None, "alternative": alt if len(alt) <= 100 or not alt.isalpha() else None,
                        "class": line[7]["CLASS"], "type": kind if structural else None, "length": length, "tier": tier,
                        "why_check": line[7]["WHY_CHECK"].split(",") if "WHY_CHECK" in line[7] else [], "zygosity": zygosity, "expected_copies": copies,
                        "share": float(fields["SHARE"]) if "SHARE" in fields else None, "genotype": call, "phase_set": block or None, **listed},
            "genes": [*of_genes], "frequencies": [database()] if frequencies is None else frequencies, "clinvar": [*clinvar],
            "tools": [{"tool": "vep", "state": "annotated" if of_genes and of_genes[0]["transcripts"] else "not_given", "reason": None if of_genes and of_genes[0]["transcripts"] else "VEP gets no junction of two places.",
                       "genotype": None, "genotype_is_assumed": False},
                      {"tool": "annotsv", "state": "not_run", "reason": "The reference bundle has no annotsv_annotations.", "genotype": None, "genotype_is_assumed": False}]})

    def finding(self, module, locus, title, kind, summary, regions, *of_genes, points=0, records=(), confirm=("not_validated",), limitations=("It cannot tell more than its own method.",)):
        places = [dict(zip(("chromosome", "start", "end"), region)) for region in regions]
        self.locus(module, locus, title, of_genes=[gene["gene_name"] for gene in of_genes], regions=places, limitations=limitations)
        found = self.modules[module]["loci"][locus]
        found["state"] = "finding"
        name = f"{module}/{locus}/{len(found['findings']) + 1}"
        found["findings"].append({"id": name, "kind": kind, "summary": summary, "regions": places, "details": {}, "records": [*records], "confirm": [*confirm]})
        self.candidates.append({
            "id": name, "kind": "finding", "rank": 0, "points": points, "gene": of_genes[0]["gene_id"] if of_genes else None, "reasons": [reason("module_finding", points, f"{title}: {summary}", module)], "variant": None,
            "finding": {"module": module, "locus": locus, "title": title, "kind": kind, "summary": summary, "regions": places, "confirm": [*confirm], "limitations": [*limitations]}, "parents": None,
            "genes": [*of_genes], "frequencies": [], "clinvar": [], "tools": []})

    def locus(self, module, name, title, *, of_genes=(), regions=(), not_assessed=None, limitations=("It cannot tell more than its own method.",)):
        """A locus without a finding, or with `not_assessed` as (cause, reason) one that nobody judged."""
        entry = self.modules.setdefault(module, {"loci": {}, "limitations": [*limitations]})
        entry["loci"].setdefault(name, {
            "name": name, "title": title, "genes": [*of_genes], "regions": [*regions], "decides": [], "state": "not_assessed" if not_assessed else "no_finding",
            "not_assessed": dict(zip(("cause", "reason"), not_assessed)) if not_assessed else None, "findings": None if not_assessed else []})

    def ranked(self):
        found = sorted(self.candidates, key=lambda candidate: -candidate["points"])
        for number, candidate in enumerate(found, start=1):
            candidate["rank"] = found[number - 2]["rank"] if number > 1 and found[number - 2]["points"] == candidate["points"] else number
        return found


def parents_say(origin="new", mother="absent", father="absent", notes=(), copy=None, copy_by=None):
    return {"origin": origin, "mother": mother, "father": father, "notes": [*notes], "copy": copy, "copy_by": copy_by}


def add_findings(invented):
    invented.finding("repeats", "HTT", "Repeat of HTT", "repeat_length", "The longer copy has 45 repeats of CAG, and the shorter one has 17. TRGT and medaka agree.", [("chr1", 303_000, 303_120)], of_gene("HTT"), points=4,
                     limitations=["The length of a repeat that is longer than most reads is only a lower limit."])
    invented.locus("repeats", "FMR1", "Repeat of FMR1", of_genes=["FMR1"])
    invented.locus("homozygosity", "genome", "Regions with only one form of both copies", limitations=["A deletion of one copy looks the same."])
    invented.locus("locityper", "all", "Genes with near copies", not_assessed=("switched_off", "The reference bundle has no locityper_loci."), limitations=["It knows only the forms in its database."])
    invented.locus("never_assessed", "SMN", "Spinal muscular atrophy genes", of_genes=["SMN1", "SMN2"], not_assessed=("always", "The genome has nearly the same copy of these genes at another place."))


def normal(with_parents=True, others=300):
    """An ordinary sample: some variants that matter, one of each kind without a genotype, and many that mean nothing."""
    invented = Invented()
    parents = parents_say if with_parents else lambda *_, **__: None
    invented.variant("small_1", "chr20", 100_123, "A>G", of_gene("KCNQ2", ["missense_variant"], "c.821C>T", "p.Thr274Met", exon="5/17", reasons=[reason("panel_gene", 3, "KCNQ2 is in the gene panel epilepsy", "gene_panels", "KCNQ2")]),
                     points=22, reasons=[reason("clinvar_pathogenic", 10, "ClinVar has it as Pathogenic", "clinvar"), reason("consequence", 5, "It is a missense_variant of KCNQ2", "vep", "KCNQ2"), reason("new", 4, "No parent has it", "family")],
                     clinvar=[{"id": "21778", "classification": "Pathogenic", "conflicting": None, "review": "criteria provided, multiple submitters, no conflicts", "conditions": ["Developmental and epileptic encephalopathy 7"], "rule": "same_alleles"}],
                     frequencies=[database(), database("gnomad_vcf", reads="short", state="not_judged", text="The reference bundle has no gnomad_vcf for this place.")], parents=parents())
    invented.variant("small_2", "chr2", 50_200, "G>A", of_gene("ALDH7A1", ["splice_donor_variant"], "c.834+1G>A", None, intron="9/17", partners=[pair("small_3", "other_copy", "Both are in the phase set 50100, as 0|1 and 1|0.", parents_say="other_copy" if with_parents else None)]),
                     genotype="0|1:50100", points=17, reasons=[reason("consequence", 8, "It is a splice_donor_variant of ALDH7A1", "vep", "ALDH7A1"), reason("other_copy", 5, "The other copy of ALDH7A1 has small_3", "integration", "ALDH7A1")],
                     frequencies=[database(count=3, number=2000)], parents=parents("mother", "some_copies", copy="mother", copy_by="genotypes"))
    invented.variant("small_3", "chr2", 61_700, "C>T", of_gene("ALDH7A1", ["missense_variant"], "c.1279G>C", "p.Glu427Gln", exon="14/18", partners=[pair("small_2", "other_copy", "Both are in the phase set 50100, as 1|0 and 0|1.", parents_say="other_copy" if with_parents else None)]),
                     genotype="1|0:50100", tier="check", WHY_CHECK=["one_error_mode"], CONFIRM=["one_error_mode"], points=15, reasons=[reason("consequence", 5, "It is a missense_variant of ALDH7A1", "vep", "ALDH7A1"), reason("check", -1, "The callset is not sure about it", "integration")],
                     frequencies=[database(count=4, number=2000)], parents=parents("father", "absent", "some_copies", copy="father", copy_by="genotypes"))
    contradict = "The reads say other_copy: both are in the phase set 21000, as 0|1 and 1|0. The parents say same_copy: the mother gave both." if with_parents else "They are in different phase sets, 21000 and 35000."
    said = dict(reads_say="other_copy", parents_say="same_copy") if with_parents else {}
    invented.variant("small_4", "chr1", 25_010, "C>T", of_gene("POLG", ["missense_variant"], "c.1399G>A", "p.Ala467Thr", exon="7/23", hpo=(), partners=[pair("small_5", "unknown", contradict, **said)], phase_weakest_link="1"),
                     genotype="0|1:21000", points=11, reasons=[reason("consequence", 5, "It is a missense_variant of POLG", "vep", "POLG")], frequencies=[database(count=11, number=2000)], parents=parents("mother", "some_copies", copy="mother", copy_by="genotypes"))
    invented.variant("small_5", "chr1", 36_400, "T>C", of_gene("POLG", ["missense_variant"], "c.2243G>C", "p.Trp748Ser", exon="13/23", hpo=(), partners=[pair("small_4", "unknown", contradict, **said)], phase_weakest_link="1"),
                     genotype="1|0:21000", points=11, reasons=[reason("consequence", 5, "It is a missense_variant of POLG", "vep", "POLG")], frequencies=[database(count=9, number=2000)], parents=parents("mother", "some_copies", copy="mother", copy_by="phase"))
    invented.variant("small_6", "chr22", 45_000, "CA>C", of_gene("TBC1D24", ["frameshift_variant"], "c.969_970del", "p.Ser324ThrfsTer3", exon="4/8", hpo=(), one_hit="A disease of TBC1D24 is recessive, and no other candidate can be on the other copy. 4 more calls in the gene are no candidates, and 1 of them is not frequent. All of its bases were judged."),
                     points=10, reasons=[reason("consequence", 8, "It is a frameshift_variant of TBC1D24", "vep", "TBC1D24")], parents=parents("not_known", "not_known", "absent", ["mother/not_callable"]))
    checked = {"tier": "check", "genotype": "./.", "zygosity": "unknown", "CONFIRM": ["one_error_mode"]}
    touched = [reason("structural_in_gene", 4, "It touches the gene", "integration")]
    invented.variant("sv_DEL_1", "chr2", 510_000, "DEL:522_300".replace("_", ""), of_gene("NRXN1", hpo=()), points=9, reasons=touched, genotype="0/1", frequencies=[database("colorsdb_sv_vcf", count=1, number=1900)], parents=parents("father", "absent", "some_copies", copy="father", copy_by="genotypes"))
    invented.variant("sv_INV_1", "chr1", 400_000, "INV:1300000", of_gene("HTT", hpo=()), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **checked, parents=parents("not_known", "not_known", "not_known", ["mother/no_method", "father/no_method"]))
    invented.variant("sv_BND_1", "chr22", 120_500, "BND:chr9:280100", of_gene("BCR", hpo=()), of_gene("ABL1", hpo=()), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf", state="not_judged", text="The database has no junctions.")], **checked, parents=None)
    invented.variant("sv_DUP_1", "chrX", 150_000, "DUP:162000", of_gene("CDKL5", hpo=()), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **checked, parents=None)
    invented.variant("depth_DEL_chr1_600000_1200000", "chr1", 600_000, "DEL:1200000", points=4, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **(checked | {"CLASS": "copy_number"}), parents=parents("not_known", "not_judged", "not_known"))
    invented.variant("mito_1", "chrM", 11_778, "G>A", of_gene("MT-ND4", ["missense_variant"], "c.1019G>A", "p.Arg340His", hpo=()), points=8, zygosity="mitochondrial", copies="many", SHARE="0.31",
                     reasons=[reason("clinvar_pathogenic", 10, "ClinVar has it as Pathogenic", "clinvar")], parents=parents("not_known", "not_known", "no_copy"))
    invented.variant("mosaic_1", "chr20", 100_123, "A>G", genotype="0/1", tier="MOSAIC;check", zygosity="mosaic", WHY_CHECK=["mosaic"], points=1, reasons=[reason("effect_unknown", 0, "VEP did not judge it")], parents=None)
    add_findings(invented)
    chance = random.Random(2)
    for number in range(others):
        contig, position = chance.choice([name for name in LENGTHS if name.startswith("chr") and LENGTHS[name] > 100_000]), chance.randrange(12_000, 290_000)
        name = f"GENE{number % 97}"
        invented.variant(f"other_{number}", contig, position, "C>T", of_gene(name, ["missense_variant"], f"c.{number + 1}C>T", f"p.Ala{number + 1}Val", exon="2/9"), points=chance.randrange(-6, 3),
                         tier="PASS" if number % 4 else "check", reasons=[reason("consequence", 5, f"It is a missense_variant of {name}", "vep", name)], frequencies=[database(count=number % 40 + 1)], parents=parents("mother", "some_copies"))
    invented.variant("quiet_1", "chr9", 5000, "A>G", candidate=False)
    return invented


def hard():
    """300 rearrangements, long insertions, long names, and text that tries to be markup or a formula."""
    invented = normal()
    for number in range(300):
        contig, other = ("chr1", "chr2") if number % 2 else ("chr9", "chr22")
        first, second = 12_000 + 900 * number, 11_000 + 950 * number
        invented.finding("severus", "genome", "Rearrangements", "rearrangement", f"A junction joins {contig}:{first:,} and {other}:{second:,}. {number % 9 + 3} reads show it.", [(contig, first, first + 1), (other, second, second + 1)], points=1,
                         limitations=["Severus has no answer about the number of copies.", "In a sample without a tumor most of them are errors."])
    chance = random.Random(3)
    for number, length in enumerate((60, 6000, 40_000)):
        invented.variant(f"sv_INS_{number}", "chr2", 210_000 + 9000 * number, "INS:" + "".join(chance.choices("ACGT", k=length)), of_gene("SCN1A", ["frameshift_variant", "splice_region_variant"], hpo=()), points=12, genotype="0/1",
                         reasons=[reason("consequence", 8, "It is a frameshift_variant of SCN1A", "vep", "SCN1A")], parents=None)
    invented.variant("long_" + "x" * 200, "chr2", 240_000, "A>" + "ACGT" * 20, of_gene("VERY_LONG_NAME_" + "OF_A_GENE_" * 12, ["inframe_insertion"], "c.100_101ins" + "ACGT" * 60, "p.Ala34_Gly35ins" + "AlaGlySer" * 30, exon="2/9"), points=13, parents=None,
                     clinvar=[{"id": "1", "classification": "Conflicting classifications of pathogenicity", "conflicting": "Pathogenic(1), Benign(4)", "review": "criteria provided, conflicting classifications",
                               "conditions": [f"Syndrome with a very long name, type {number}" for number in range(30)], "rule": "similar"}])
    return invented


def hostile():
    """Text from outside that wants to be markup, a formula, a path, or a control character."""
    invented = Invented()
    nasty = "</pre></td><script>alert(1)</script>\u202e\x07&amp;"
    invented.variant("=HYPERLINK(1)", "chr20", 100_123, "A>G", of_gene("<b>GENE</b>", ["missense_variant"], "c.1A>G<img src=x>", "@SUM(1)", hpo=(), panel=None), points=3, parents=None,
                     reasons=[reason("consequence", 5, nasty)], frequencies=[database(state="not_found", text=nasty)],
                     clinvar=[{"id": "../../etc/passwd", "classification": "+1+1", "conflicting": nasty, "review": nasty, "conditions": [nasty], "rule": "same_alleles"}])
    invented.finding("repeats", "HTT", "<html><i>Repeat</i>", "repeat_length", nasty.replace("\x07", "\t"), [("chr1", 303_000, 303_120)], points=1, limitations=[nasty])
    return invented


def ranking(invented, **changes):
    """ranking.json for these candidates."""
    kinds = [candidate["kind"] for candidate in invented.candidates]
    gap = {"question": "small", "answered_share": 0.982, "reasons": ["low_quality"]}
    looks = {"KCNQ2": [], "ALDH7A1": [], "TBC1D24": [gap | {"answered_share": 0.71, "reasons": ["no_usable_reads", "low_quality"]}, {"question": "structural", "answered_share": 0.8, "reasons": ["no_usable_reads"]}]}
    named = {gene["gene_name"] for candidate in invented.candidates for gene in candidate["genes"]}
    return {
        "schema_version": 2, "sample": "S1", "records": len(invented.records) + 4_000_000, "candidates": {"variant": kinds.count("variant"), "finding": kinds.count("finding")},
        "not_ranked": {"no_effect": 3_100_000, "no_gene": 899_990, "effect_unknown": 10},
        "tools": [{"tool": "vep", "ran": True, "why_not": None, "version": "115.2", "given": 100, "annotated": 90, "nothing": 10, "left_out": [], "limitations": ["It judges each variant alone."]},
                  {"tool": "annotsv", "ran": False, "why_not": "The reference bundle has no annotsv_annotations.", "version": None, "given": None, "annotated": None, "nothing": None, "left_out": [], "limitations": []}],
        "databases": [{"name": "clinvar_vcf", "used_by": "known_variants", "version": "2026-11-30", "used": True, "clinical_use": None, "note": None},
                      {"name": "colorsdb_small_vcf", "used_by": "known_variants", "version": "1.2.0", "used": True, "clinical_use": None, "note": "Aggregate of long-read genomes"},
                      {"name": "hpo_genes", "used_by": "candidate_ranking", "version": "2026-10-08", "used": True, "clinical_use": "unclear", "note": "The license has terms that a lawyer has to read"},
                      {"name": "annotsv_annotations", "used_by": "annotsv", "version": None, "used": False, "clinical_use": None, "note": "The reference bundle does not have it."}],
        "hpo_terms": [{"given": "HP:0001250", "used": "HP:0001250", "name": "Seizure", "genes": 1893, "genes_not_found": ["GENE_LOST"], "problem": None},
                      {"given": "HP:0001263", "used": "HP:0001263", "name": "Global developmental delay", "genes": 2410, "genes_not_found": [], "problem": None}],
        "gene_panel": {"name": "epilepsy", "used": True, "problem": None, "genes_not_found": ["ARX"], "genes": [
            {"given": name, "gene_id": f"ENSG_{name}.1", "gene_name": name, "candidates": int(name in named), "looked_at": not looks.get(name, [gap]), "not_looked_at": looks.get(name, [gap])} for name in PANEL]},
        "parents": None, "genes_not_found": [],
        "not_used": [{"what": "tool", "name": "annotsv", "text": "The reference bundle has no annotsv_annotations."}, {"what": "tool", "name": "exomiser", "text": "The laboratory has not settled the license of its data."},
                     {"what": "genes", "name": None, "text": "HPO names 1 gene that the annotation does not have."}],
        "rules": [], "limits": {}, "limitations": ["The points and the limits are provisional. The laboratory has not validated them, so the rank is an order for reading and no classification.",
                                                   "No tool here judges a change of the splicing deep in an intron."]} | changes


def findings(invented, copies=None, **changes):
    numbers = {"chr1": 2, "chr2": 2, "chr9": 2, "chr20": 2, "chr22": 2, "chrX": 2, "chrY": 0, "pseudoautosomal": 2} | (copies or {})
    return {"schema_version": 1, "sample": "S1.A3", "karyotype": "46,XX", "sex_chromosomes": "XX", "copies": [{"name": name, "copies": number} for name, number in numbers.items()],
            "callers_not_run": [{"caller": "qdnaseq", "reason": "The reference bundle has no qdnaseq_bins."}],
            "confirmation_rules": [{"name": "not_validated", "reason": "The laboratory has not validated this pipeline, so another method has to confirm everything that is reported.", "records": 0, "findings": 1},
                                   {"name": "one_error_mode", "reason": "Only one independent kind of evidence shows it.", "records": 5, "findings": 0}],
            "modules": [{"module": name, "loci": [*module["loci"].values()], "measurements": [], "limitations": module["limitations"]} for name, module in invented.modules.items()],
            "limitations": ["A change of the DNA in only a few cells is missed.", "Nothing here says whether the sample belongs to the patient."]} | changes


UNANSWERED = [("chr1", 0, 10_000, "small", "no_sequence", "deepvariant", "The reference has no known bases there"), ("chr1", 30_000, 30_500, "small", "low_quality", "deepvariant", GAP),
              ("chr1", 30_200, 31_000, "small", "no_usable_reads", "deepvariant", "DeepVariant has no read there that it can use"), ("chr20", 0, 300_000, "copy_number", "not_judged", "read_depth", "No caller judged it. QDNAseq did not run, because the reference bundle has no qdnaseq_bins."),
              ("chrY", 0, 60_000, "small", "no_copy", "karyotype", "The karyotype has no copy of this chromosome"), ("chrM", 0, 16_569, "copy_number", "no_caller", "read_depth", "No caller that looks for such variants works on this contig"),
              ("chrUn_1", 0, 5000, "structural", "no_caller", "sv", "No caller that looks for such variants works on this contig")]


def unanswered(lines=UNANSWERED):
    order = [*LENGTHS]
    lines = sorted(lines, key=lambda line: (order.index(line[0]), line[1]))
    return compressed("#contig\tstart\tend\tquestion\treason\tsource\ttext\n" + "".join("\t".join(map(str, line)) + "\n" for line in lines))


def check(metric, outcome="pass", value=1, threshold=None, provisional=False, reason=None, action=None):
    return {"metric": metric, "value": value, "threshold": threshold or {"stop_below": 0}, "provisional": provisional, "outcome": outcome, "reason": reason, "action": action}


def verdict(*checks, outcome="pass", information=(), limitations=()):
    return {"schema_version": 1, "sample": "S1", "gate": "alignment", "outcome": outcome, "checks": list(checks) or [check("read_n50", value=9000)], "information": list(information), "limitations": list(limitations)}


FLAGGED = verdict(check("mean_depth", value=38.2, threshold={"stop_below": 25}), check("read_n50", value=11_800, threshold={"stop_below": 7600}, provisional=True),
                  check("contamination", "not_assessed", None, reason="The reference bundle has no contamination_panel.", action="Supply the panel, or rule out a contamination in another way."), outcome="flag",
                  information=[{"metric": "yield_bases", "value": 118_000_000_000, "reason": None}], limitations=["Nobody compared the sample with its relatives, so a mix-up of samples is not noticed."])


def gene_table(**changes):
    """genes.tsv, with a gap in an exon of TBC1D24, and in introns of the others."""
    gap = {"small": "partly", "small_share": "0.982", "small_reasons": "low_quality"}
    changes = dict.fromkeys(["POLG", "SCN1A", "CDKL5", "GRIN2A", "NRXN1"], gap) | {"TBC1D24": {"small": "partly", "small_share": "0.71", "small_exon_share": "0.88", "small_reasons": "no_usable_reads,low_quality"}} | changes
    return genes([(contig, start, end, name) for name, (contig, start, end, _) in GENES.items()], **changes)


def results(invented, *, judged=FLAGGED, ranked=None, found=None, places=UNANSWERED, more=None):
    """The files of the results that the review reads, by their names, besides the alignment."""
    ranked, found = ranked or ranking(invented), found or findings(invented)
    lines = "".join(json.dumps(candidate, ensure_ascii=False) + "\n" for candidate in invented.ranked())
    header = "".join(f'##CONFIRM=<ID={rule["name"]},Description="{rule["reason"]}">\n' for rule in found["confirmation_rules"]).encode()
    vcf = gzip.decompress(callset(invented.records, LENGTHS)).replace(b"##FILTER", header + b"##FILTER", 1)
    documents = {"align/verdict": judged, "integration/findings": found, "annotation/ranking": ranked, "integration/versions": {"python": "3.12.12", "htslib": "1.25"}, "calls/deepvariant_versions": {"deepvariant": "1.10.0"},
                 "align/versions": {"minimap2": "2.30", "samtools": "1.25"}} | (more or {})
    return {name: json.dumps(document).encode() if not isinstance(document, bytes) else document for name, document in documents.items()} | {
        "integration/genes": gene_table().encode(), "integration/unanswered": unanswered(places), "annotation/candidates": lines.encode(), "annotation/variants": compressed(vcf.decode())}


def reads(sequences, places, spacing=700, length=6000, name="S1"):
    """SAM text with reads of both copies around some places. A place is (contig, position, base) with the base of the second copy, or without a base."""
    order, lines = [*sequences], []
    for contig, position, *base in places:
        for number, start in enumerate(range(max(position - 5000, 0), position + 4000, spacing)):
            text = sequences[contig][start:start + length]
            if not text or "N" in text:
                continue
            haplotype = number % 2 + 1
            if base and haplotype == 2 and start < position <= start + len(text):
                text = text[:position - start - 1] + base[0] + text[position - start:]
            lines.append((order.index(contig), start, f"{name}_{contig}_{position}_{number}\t0\t{contig}\t{start + 1}\t60\t{len(text)}M\t*\t0\t0\t{text}\t{'5' * len(text)}\tRG:Z:R1\tHP:i:{haplotype}\tPS:i:{position}\n"))
    header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{contig}\tLN:{len(sequence)}\n" for contig, sequence in sequences.items()) + f"@RG\tID:R1\tSM:{name}\n"
    return header + "".join(line for *_, line in sorted(lines))


# The parents


def family(state="compared", **changes):
    """family.json of a sample with both parents."""
    if state == "withheld":
        return {"schema_version": 1, "sample": "S1", "state": "withheld", "text": "The comparison is not shown, because the laboratory has to settle a question about the samples first.", "secret": "NEVER SHOW THIS"}
    return {
        "schema_version": 1, "family": "F1", "sample": "S1", "state": "compared", "text": "Both parents were compared with the sample.",
        "parents": [{"parent": "mother", "compared": True, "reason": None, "consent": {"secondary_findings": False}}, {"parent": "father", "compared": True, "reason": None, "consent": {"secondary_findings": True}}],
        "origins": [{"class": "small", "tier": "PASS", "origin": "new", "records": 41}], "new_variants": {"text": "41 variants can be new, and most of them are errors of the reads.", "groups": [
            {"kind": "snv", "origin": "new", "tier": "PASS", "repeat": False, "records": 38}, {"kind": "indel", "origin": "new", "tier": "check", "repeat": True, "records": 3}],
            "expected": [{"kinds": ["snv"], "text": "60 to 80 in each child", "source": "PMID 28959963"}]},
        "segments": [], "findings": [], "limitations": ["A parent can have a variant in only a part of the cells, and the reads then miss it."]} | changes


NEW_COLUMNS = ("id", "contig", "position", "reference", "alternative", "kind", "tier", "why_check", "zygosity", "origin", "mother", "father", "parent_notes",
               *(f"{person}_reads_{what}" for person in ("child", "mother", "father") for what in ("with", "reference", "other")))
JOINT_COLUMNS = ("id", "contig", "position", "end", "type", "length", "filter", *(f"{person}_{what}" for person in ("child", "mother", "father") for what in ("genotype", "reads_with", "reads_without")), "records")


def new_variants(number=41):
    rows = [("small_1" if at == 0 else f"new_{at}", "chr20" if at == 0 else "chr9", 100_123 if at == 0 else 5000 + 700 * at, "A", "G", "snv", "PASS", ".", "heterozygous", "new", "absent", "absent", ".", 17, 19, 0, 0, 33, 1, 0, 35, 14 if at == 3 else 0)
            for at in range(number)]
    return "".join("\t".join(map(str, row)) + "\n" for row in (NEW_COLUMNS, *rows)).encode()


def joint_calls():
    rows = [("joint_1", "chr1", 700_000, 700_900, "DEL", 900, "PASS", "0/1", 6, 20, "0/0", 0, 30, "0/0", 0, 31, "."), ("joint_2", "chr2", 510_000, 522_300, "DEL", 12_300, "PASS", "0/1", 15, 14, "0/0", 0, 30, "0/1", 16, 15, "sv_DEL_1")]
    return "".join("\t".join(map(str, row)) + "\n" for row in (JOINT_COLUMNS, *rows)).encode()


def family_results(**changes):
    return {"family/family": family(**changes), "family/new_variants": new_variants(), "family/joint_calls": joint_calls()}
