"""Everything that the review of one invented sample reads: results, a referral, and the files of a small genome.

Nothing here is real, also where a gene has a real name. But the rules, the limitations, and the reasons are those of the packages, so that the documents are read with the texts that they will have.
"""

import ast
import gzip
import json
import random
import runpy
from dataclasses import asdict
from importlib.resources import files

from evidence_files import compressed
from gwflow_ont_backbone import rules as backbone_rules
from gwflow_ont_gated_alignment import GateParameters
from gwflow_ont_gated_alignment import rules as alignment
from gwflow_ont_gated_calls import GateParameters as CallGateParameters
from gwflow_ont_gated_calls import rules as calls
from gwflow_ont_homozygosity import homozygosity_loci
from gwflow_ont_integrated_callset import FINDINGS_SCHEMA, QUESTIONS, REASONS, WHY_CHECK, ZYGOSITIES
from gwflow_ont_samples import schema_problems
from gwflow_ont_science_profile import provisional_parameters, science_parameters
from gwflow_ont_severus import rearrangement_loci
from gwflow_ont_targeted_modules import MODULES, never_assessed_loci
from gwflow_ont_targeted_modules.loci import NEVER_ASSESSED, NO_PANEL, NO_REGIONS
from integrated_files import callset, genes, record

# The names of the contracts that the documents explain, by the table in wording.py with the words for them
EXPLAINED = {"ZYGOSITY": ZYGOSITIES, "WHY_CHECK": WHY_CHECK, "REASONS": REASONS, "QUESTIONS": QUESTIONS}
LENGTHS = {"chr1": 1_600_000, "chr2": 900_000, "chr4": 1_400_000, "chr5": 100_000, "chr9": 400_000, "chr15": 60_000, "chr16": 200_000, "chr20": 300_000, "chr22": 300_000, "chrX": 300_000, "chrY": 60_000,
           "chrM": 16_569, "chrUn_1": 5_000}
DOMINANT, RECESSIVE = ["Autosomal dominant inheritance"], ["Autosomal recessive inheritance"]
GENES = {  # The chromosome and the strand are the real ones. The place is not, because the genome is small.
    "KCNQ2": ("chr20", 90_000, 130_000, DOMINANT, "-"), "ALDH7A1": ("chr5", 40_000, 90_000, RECESSIVE, "-"), "POLG": ("chr15", 20_000, 40_000, RECESSIVE, "-"),
    "SCN1A": ("chr2", 200_000, 280_000, DOMINANT, "-"), "NRXN1": ("chr2", 400_000, 800_000, DOMINANT, "-"), "CDKL5": ("chrX", 100_000, 180_000, ["X-linked dominant inheritance"], "+"),
    "GRIN2A": ("chr16", 100_000, 180_000, DOMINANT, "-"), "TBC1D24": ("chr16", 20_000, 40_000, RECESSIVE, "+"), "BCR": ("chr22", 100_000, 160_000, None, "+"), "ABL1": ("chr9", 250_000, 330_000, None, "+"),
    "HTT": ("chr4", 300_000, 420_000, DOMINANT, "+"), "FMR1": ("chrX", 200_000, 240_000, ["X-linked inheritance"], "+"), "MT-ND4": ("chrM", 10_759, 12_137, None, "+"),
}
PANEL = ["KCNQ2", "ALDH7A1", "POLG", "SCN1A", "CDKL5", "GRIN2A", "TBC1D24", "NRXN1"]
SYMPTOMS = {"HP:0001250": ("KCNQ2", "ALDH7A1", "SCN1A"), "HP:0001263": ("KCNQ2", "FMR1")}  # The genes with a link to each term
REFERRAL = {"hpo_terms": [*SYMPTOMS], "gene_panel": "epilepsy", "specimen_type": "blood", "consent": {"secondary_findings": False, "reanalysis": True, "data_reuse": False}}
TITLES = {name: module.title for name, module in MODULES.items()} | {"never_assessed": "Genes that this pipeline cannot judge in any sample"}
OTHER_RECORDS = 4_000_000  # The records of the callset that are no candidates. Only their number is here.
LIMITS = {"best": 30, "of_group": 10, "new_variants": 20, "flank_bases": 500, "whole_bases": 5000}


def constant(package, program, name):
    """A constant of a program that a Task carries as text. Importing it would run it."""
    known = {}
    for line in ast.parse(files(package).joinpath(program).read_text()).body:
        if isinstance(line, ast.Assign) and isinstance(line.targets[0], ast.Name):
            try:
                known[line.targets[0].id] = eval(compile(ast.Expression(line.value), program, "eval"), {"__builtins__": {}}, known)
            except (NameError, AttributeError, TypeError):
                continue  # It needs an import, so it is none of the texts.
    return known[name]


LIMITS_OF_CALLSET = constant("gwflow_ont_integration", "integrate.py", "LIMITATIONS")
LIMITS_OF_MODULES = {name: constant(f"gwflow_ont_{name}", program, "LIMITATIONS") for name, program in (
    ("repeats", "measure.py"), ("severus", "rearrangements.py"), ("homozygosity", "homozygosity.py"), ("locityper", "genotype.py"), ("modkit", "measure.py"), ("parakit", "parakit.py"), ("mitoscope", "mitoscope.py"))}
LIMITS_OF_RANKING = constant("gwflow_ont_candidate_ranking", "rank.py", "LIMITATIONS")
CONFIRM = {rule["name"]: rule for rule in science_parameters("integration")["confirm"]}


def genome(records=(), seed=1):
    """The sequence of each contig, with a stretch without known bases, and with the reference alleles of the small variants among `records`."""
    chance = random.Random(seed)
    sequences = {contig: "".join(chance.choices("ACGT", k=length)) for contig, length in LENGTHS.items()}
    sequences["chr1"] = "N" * 10_000 + sequences["chr1"][10_000:]
    for contig, position, _, ref, *_ in records:
        if set(ref) <= set("ACGT"):
            sequences[contig] = sequences[contig][:position - 1] + ref + sequences[contig][position - 1 + len(ref):]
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
    for name, (contig, start, end, _, strand) in GENES.items():
        shared = f"gene_id=ENSG_{name}.1;gene_name={name}"
        lines += [f"{contig}\tHAVANA\tgene\t{start + 1}\t{end}\t.\t{strand}\t.\tID=ENSG_{name}.1;{shared}\n",
                  f"{contig}\tHAVANA\ttranscript\t{start + 1}\t{end}\t.\t{strand}\t.\tID=ENST_{name}.1;Parent=ENSG_{name}.1;{shared};transcript_id=ENST_{name}.1\n",
                  *(f"{contig}\tHAVANA\texon\t{at + 1}\t{at + 300}\t.\t{strand}\t.\tID=exon:{name}:{at};Parent=ENST_{name}.1;{shared}\n" for at in range(start, end, 5000))]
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


def of_gene(name, consequences=(), hgvsc=None, hgvsp=None, exon=None, intron=None, partners=(), same_codon=(), one_hit=None, left_out=(), panel=PANEL, more=(), reasons=(),
            phase_weakest_link="18"):
    transcripts = [{"transcript_id": f"ENST_{name}.1", "choice": "mane_select", "consequences": [*consequences], "hgvsc": hgvsc, "hgvsp": hgvsp, "hgvs_offset": 0, "exon": exon, "intron": intron,
                    "protein_position": None}] if consequences else []
    return {"gene_id": f"ENSG_{name}.1", "gene_name": name, "points": sum(one["points"] for one in reasons), "reasons": [*reasons], "in_panel": None if panel is None else name in panel,
            "hpo_terms": [term for term, of_term in SYMPTOMS.items() if name in of_term], "inheritance": GENES.get(name, (None,) * 4)[3], "transcripts": transcripts + [*more], "same_codon": [*same_codon], "partners": [*partners],
            "partners_left_out": [*left_out], "one_hit": one_hit, "other_calls": {"calls": 4, "not_frequent": 1},
            "looked_at": {"small": "partly", "structural": "yes", "copy_number": "yes", "phase": "complete", "phase_weakest_link": phase_weakest_link}}


def confirm_rules(tier):
    """The rules of the science profile by which another method has to confirm a variant with this filter."""
    return [name for name, rule in CONFIRM.items() if "tiers" not in rule or {*tier.split(";")} & {*rule["tiers"]}]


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
        fields, length, end = {"CONFIRM": confirm_rules(tier)} | info, None, position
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

    def finding(self, module, locus, title, kind, summary, regions, *of_genes, points=0, records=(), confirm=("not_validated",), limitations=None):
        places = [dict(zip(("chromosome", "start", "end"), region)) for region in regions]
        limitations = limitations or LIMITS_OF_MODULES[module]
        self.locus(module, locus, title, of_genes=[gene["gene_name"] for gene in of_genes], regions=places, limitations=limitations)
        found = self.modules[module]["loci"][locus]
        found["state"] = "finding"
        name = f"{module}/{locus}/{len(found['findings'] or []) + 1}"
        found["findings"] = found["findings"] or []
        found["findings"].append({"id": name, "kind": kind, "summary": summary, "regions": places, "details": {}, "records": [*records], "confirm": [*confirm]})
        self.candidates.append({
            "id": name, "kind": "finding", "rank": 0, "points": points, "gene": of_genes[0]["gene_id"] if of_genes else None, "reasons": [reason("module_finding", points, f"{title}: {summary}", module)], "variant": None,
            "finding": {"module": module, "locus": locus, "title": title, "kind": kind, "summary": summary, "regions": places, "confirm": [*confirm], "limitations": [*limitations]}, "parents": None,
            "genes": [*of_genes], "frequencies": [], "clinvar": [], "tools": []})

    def locus(self, module, name, title, *, of_genes=(), regions=(), not_assessed=None, limitations=None):
        """A locus without a finding, or with `not_assessed` as (cause, reason) one that nobody judged."""
        entry = self.modules.setdefault(module, {"loci": {}, "limitations": [*(limitations or LIMITS_OF_MODULES.get(module, []))]})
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


HTT, FMR1 = "repeats/HD_HTT/1", "repeats/FXS_FMR1/1"


def repeat(gene, unit, shorter, longer, disease, ranges, evidence="definitive"):
    """The summary of a repeat, as the module writes it."""
    lengths = " and ".join(f"{units} ({where} range)" for units, where in (shorter, longer))
    return (f"Units of {unit} in {gene}: STRdust finds {lengths}, and LongTR finds {lengths}. The ranges of STRchive v2.10.0 for {disease}: {ranges}. Evidence for this disease: {evidence}. "
            "31 reads cross the repeat.")


def add_findings(invented):
    """What each module says, with a finding about the question of the referral, and one beside it."""
    invented.finding("repeats", "FXS_FMR1", "Length of the repeat in FMR1 (FXS_FMR1 in STRchive v2.10.0)", "repeat_length",
                     repeat("FMR1", "CGG", (30, "benign"), (260, "pathogenic"), "Fragile X syndrome", "benign 5 to 44, intermediate 45 to 200, pathogenic from 201"), [("chrX", 201_000, 201_060)], of_gene("FMR1"), points=6)
    invented.finding("repeats", "HD_HTT", "Length of the repeat in HTT (HD_HTT in STRchive v2.10.0)", "repeat_length",
                     repeat("HTT", "CAG", (17, "benign"), (45, "pathogenic"), "Huntington disease", "benign 6 to 26, intermediate 27 to 35, pathogenic from 36"), [("chr4", 303_000, 303_057)], of_gene("HTT"), points=4)
    invented.locus("repeats", "DRPLA_ATN1", "Length of the repeat in ATN1 (DRPLA_ATN1 in STRchive v2.10.0)", of_genes=["ATN1"])
    add_quiet_modules(invented)


def add_quiet_modules(invented):
    """The modules without a finding, and those that did not run."""
    for module, loci in ("homozygosity", homozygosity_loci(LENGTHS)), ("severus", rearrangement_loci(LENGTHS)):
        for locus in loci:
            invented.locus(module, locus.name, locus.title)
    for module in "parakit", "mitoscope":
        invented.locus(module, "all", MODULES[module].title, not_assessed=("switched_off", f"The reference bundle has no {MODULES[module].files[0]}."))
    invented.locus("locityper", NO_PANEL.name, NO_PANEL.title, not_assessed=("switched_off", "The reference bundle has no locityper_loci."))
    invented.locus("modkit", NO_REGIONS.name, NO_REGIONS.title,
                   not_assessed=("switched_off", f"The science profile of this pipeline switches this module off. {MODULES['modkit'].why_off}"))
    for locus in never_assessed_loci():
        invented.locus("never_assessed", locus.name, locus.title, of_genes=locus.genes, not_assessed=("always", NEVER_ASSESSED))


def on_both(first, second, block):
    """The pair text of two phased variants, as the ranking writes it."""
    return f"Both are in the phase set {block}, as {first} and {second}."


def normal(with_parents=True, others=300):
    """An ordinary sample: some variants that matter, one of each kind without a genotype, and many that mean nothing."""
    invented = Invented()
    parents = parents_say if with_parents else lambda *_, **__: None
    say = lambda name: name if with_parents else None  # noqa: E731
    by_parents = lambda text: text if with_parents else ""  # noqa: E731

    def consequence(gene, what, points=5):
        return reason("consequence", points, f"It is a {what} of {gene}", "vep", gene)

    invented.variant("small_1", "chr20", 100_123, "G>A", of_gene("KCNQ2", ["missense_variant"], "c.821C>T", "p.Thr274Met", exon="5/17", reasons=[reason("panel_gene", 3, "KCNQ2 is in the gene panel of the referral", "gene_panels", "KCNQ2")]),
                     points=22, reasons=[reason("clinvar_pathogenic", 10, "ClinVar has it as Pathogenic", "clinvar"), consequence("KCNQ2", "missense_variant")] + ([reason("new", 4, "No parent has it", "inheritance")] if with_parents else []),
                     clinvar=[{"id": "21778", "classification": "Pathogenic", "conflicting": None, "review": "criteria provided, multiple submitters, no conflicts", "conditions": ["Developmental and epileptic encephalopathy 7"], "rule": "same_alleles"}],
                     frequencies=[database(), database("gnomad_vcf", reads="short", state="not_judged", text="The reference bundle has no gnomad_vcf.")], parents=parents())
    # The gene is on the other strand, so what comes later in the gene is in front of it on the chromosome.
    settled = by_parents(" By the parents, {} is on the copy from the {}, and {} is on the copy from the {}.")
    invented.variant("small_2", "chr5", 61_700, "C>T", of_gene("ALDH7A1", ["splice_donor_variant"], "c.834+1G>A", None, intron="9/17", partners=[
                         pair("small_3", "other_copy", on_both("0|1", "1|0", 50100) + settled.format("small_2", "mother", "small_3", "father"), parents_say=say("other_copy"))]),
                     genotype="0|1:50100", points=17, reasons=[consequence("ALDH7A1", "splice_donor_variant", 8), reason("other_copy", 5, "The other copy of ALDH7A1 has small_3", "integration", "ALDH7A1")],
                     frequencies=[database(count=3, number=2000)], parents=parents("mother", "some_copies", copy="mother", copy_by="genotypes"))
    invented.variant("small_3", "chr5", 50_200, "C>G", of_gene("ALDH7A1", ["missense_variant"], "c.1279G>C", "p.Glu427Gln", exon="14/18", partners=[
                         pair("small_2", "other_copy", on_both("1|0", "0|1", 50100) + settled.format("small_3", "father", "small_2", "mother"), parents_say=say("other_copy"))]),
                     genotype="1|0:50100", tier="check", WHY_CHECK=["one_error_mode"], points=15, reasons=[consequence("ALDH7A1", "missense_variant"), reason("check", -1, "The callset is not sure about it", "integration")],
                     frequencies=[database(count=4, number=2000)], parents=parents("father", "absent", "some_copies", copy="father", copy_by="genotypes"))
    disagree = by_parents("The reads and the parents contradict each other. ")
    both = by_parents(" By the parents, {} is on the copy from the mother, and {} is on the copy from the mother.")
    apart = {"reads_say": "other_copy", "parents_say": "same_copy"} if with_parents else {}
    for name, other, position, alleles, effect, exon, sides, copy_by, count in (
            ("small_4", "small_5", 36_400, "C>T", ("c.1399G>A", "p.Ala467Thr"), "7/23", ("0|1", "1|0"), "genotypes", 11), ("small_5", "small_4", 25_010, "C>G", ("c.2243G>C", "p.Trp748Ser"), "13/23", ("1|0", "0|1"), "phase", 9)):
        invented.variant(name, "chr15", position, alleles, of_gene("POLG", ["missense_variant"], *effect, exon=exon, phase_weakest_link="1", partners=[
                             pair(other, "unknown" if with_parents else "other_copy", disagree + on_both(*sides, 21000) + both.format(name, other), **apart)]),
                         genotype=f"{sides[0]}:21000", points=11, reasons=[consequence("POLG", "missense_variant")], frequencies=[database(count=count, number=2000)], parents=parents("mother", "some_copies", copy="mother", copy_by=copy_by))
    invented.variant("small_6", "chr16", 31_000, "AGT>A", of_gene("TBC1D24", ["frameshift_variant"], "c.969_970del", "p.Ser324ThrfsTer3", exon="4/8", one_hit=(
                         "A disease of TBC1D24 is recessive, and no other candidate can be on the other copy. 4 more calls in the gene are no candidates, and 1 of them is not frequent. "
                         "Nobody could judge 29% of its bases for small variants, and 20% for structural variants.")),
                     points=10, reasons=[consequence("TBC1D24", "frameshift_variant", 8)], parents=parents("not_known", "not_known", "absent", ["mother/not_callable"]))
    checked = {"tier": "check", "genotype": "./.", "zygosity": "unknown"}
    touched = [reason("structural_in_gene", 4, "It touches the gene", "integration")]
    invented.variant("sv_DEL_1", "chr2", 510_000, "DEL:522300", of_gene("NRXN1"), points=9, reasons=touched, genotype="0/1", frequencies=[database("colorsdb_sv_vcf", count=1, number=1900)], parents=parents("father", "absent", "some_copies", copy="father", copy_by="genotypes"))
    invented.variant("sv_INV_1", "chr4", 400_000, "INV:1300000", of_gene("HTT"), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **checked, parents=parents("not_known", "not_known", "not_known", ["mother/no_method", "father/no_method"]))
    invented.variant("sv_BND_1", "chr22", 120_500, "BND:chr9:280100", of_gene("BCR"), of_gene("ABL1"), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf", state="not_judged", text="The database has no junctions.")], **checked, parents=None)
    invented.variant("sv_DUP_1", "chrX", 150_000, "DUP:162000", of_gene("CDKL5"), points=5, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **checked, parents=None)
    invented.variant("depth_DEL_chr1_600000_1200000", "chr1", 600_000, "DEL:1200000", points=4, reasons=touched, frequencies=[database("colorsdb_sv_vcf")], **(checked | {"CLASS": "copy_number"}), parents=parents("not_known", "not_judged", "not_known"))
    invented.variant("mito_1", "chrM", 11_778, "G>A", of_gene("MT-ND4", ["missense_variant"], "c.1019G>A", "p.Arg340His"), points=8, zygosity="mitochondrial", copies="many", SHARE="0.31",
                     reasons=[reason("clinvar_pathogenic", 10, "ClinVar has it as Pathogenic", "clinvar")], parents=parents("not_known", "not_known", "no_copy"))
    invented.variant("mosaic_1", "chr20", 100_123, "G>A", genotype="0/1", tier="MOSAIC;check", zygosity="mosaic", WHY_CHECK=["mosaic"], points=1, reasons=[reason("effect_unknown", 0, "VEP did not judge it")], parents=None)
    add_findings(invented)
    add_others(invented, others, parents)
    invented.variant("quiet_1", "chr9", 5000, "A>G", candidate=False)
    return invented


def add_others(invented, number_of_them, parents):
    """Candidates that mean nothing, as most of them do."""
    chance = random.Random(2)
    contigs = [name for name, length in LENGTHS.items() if length >= 300_000]
    for number in range(number_of_them):
        contig, position, name = chance.choice(contigs), chance.randrange(12_000, 290_000), f"GENE{number % 97}"
        invented.variant(f"other_{number}", contig, position, "C>T", of_gene(name, ["missense_variant"], f"c.{3 * number + 2}C>T", f"p.Ala{number + 1}Val", exon="2/9"), points=chance.randrange(-6, 3),
                         tier="PASS" if number % 4 else "check", reasons=[reason("consequence", 5, f"It is a missense_variant of {name}", "vep", name)], frequencies=[database(count=number % 40 + 1)],
                         parents=parents("mother", "some_copies"))


def nothing():
    """A sample without a candidate. Every module that ran found nothing."""
    invented = Invented()
    for name, disease in ("FXS_FMR1", "FMR1"), ("HD_HTT", "HTT"):
        invented.locus("repeats", name, f"Length of the repeat in {disease} ({name} in STRchive v2.10.0)", of_genes=[disease])
    add_quiet_modules(invented)
    invented.variant("quiet_1", "chr9", 5000, "A>G", candidate=False)
    return invented


def hard():
    """300 rearrangements, long insertions, long names, and as many modules and genes as a sample can have."""
    invented = normal()
    for number in range(300):
        contig, other = ("chr1", "chr2") if number % 2 else ("chr9", "chr22")
        first, second = 12_000 + 900 * number, 11_000 + 950 * number
        invented.finding("severus", "translocations", "Translocations: pieces of two chromosomes that are joined", "translocation",
                         f"Severus finds one junction: {contig}:{first} to {other}:{second} (BND, {number % 9 + 3} reads with it, and {number % 7 + 20} without it). The merged callset has nothing like it.",
                         [(contig, first, first + 1), (other, second, second + 1)], points=1)
    chance = random.Random(3)
    for number, length in enumerate((60, 6000, 40_000)):
        invented.variant(f"sv_INS_{number}", "chr2", 210_000 + 9000 * number, "INS:" + "".join(chance.choices("ACGT", k=length)), of_gene("SCN1A", ["frameshift_variant", "splice_region_variant"]), points=12, genotype="0/1",
                         reasons=[reason("consequence", 8, "It is a frameshift_variant of SCN1A", "vep", "SCN1A")], parents=None)
    invented.variant("long_" + "x" * 200, "chr2", 240_000, "A>" + "ACGT" * 20, of_gene("VERY_LONG_NAME_" + "OF_A_GENE_" * 12, ["inframe_insertion"], "c.100_101ins" + "ACGT" * 60, "p.Ala34_Gly35ins" + "AlaGlySer" * 30, exon="2/9"), points=13, parents=None,
                     clinvar=[{"id": "1", "classification": "Conflicting classifications of pathogenicity", "conflicting": "Pathogenic(1), Benign(4)", "review": "criteria provided, conflicting classifications",
                               "conditions": [f"Syndrome with a very long name, type {number}" for number in range(30)], "rule": "similar"}])
    return invented


def hostile():
    """Text from outside that wants to be markup, a formula, a path, or a control character."""
    invented = Invented()
    nasty = "</pre></td><script>alert(1)</script>\u202e\x07&amp;"
    invented.variant("=HYPERLINK(1)", "chr20", 100_123, "A>G", of_gene("<b>GENE</b>", ["missense_variant"], "c.1A>G<img src=x>", "@SUM(1)", panel=None), points=3, parents=None,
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
        "schema_version": 2, "sample": "S1", "records": len(invented.records) + OTHER_RECORDS, "candidates": {"variant": kinds.count("variant"), "finding": kinds.count("finding")},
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
        "not_used": [{"what": "hpo_terms", "name": None, "text": "The annotation does not know these genes of the HPO terms, so no candidate has points for them: GENE_LOST."},
                     {"what": "gene_panel", "name": None, "text": "The annotation does not have these genes of the panel, so nobody looked for candidates there: ARX."},
                     *([] if changes.get("parents") else [{"what": "parents", "name": None, "text": "The family has no mother in the run manifest. The family has no father in the run manifest."}]),
                     {"what": "tool", "name": "annotsv", "text": "The reference bundle has no annotsv_annotations."}, {"what": "tool", "name": "exomiser", "text": "The science profile switches it off."}],
        "rules": [], "limits": {}, "limitations": [text for text in LIMITS_OF_RANKING if not (changes.get("parents") and "does not know the parents" in text)]} | changes


def findings(invented, copies=None, **changes):
    numbers = {name: 2 for name in LENGTHS if name not in ("chrY", "chrM", "chrUn_1")} | {"chrY": 0, "pseudoautosomal": 2} | (copies or {})
    checked = sum("check" in line[7]["CONFIRM"] for line in invented.records)
    counts = {"not_validated": (len(invented.records) + OTHER_RECORDS, sum(candidate["kind"] == "finding" for candidate in invented.candidates)), "check": (checked, 0)}
    return {"schema_version": 1, "sample": "S1.A3", "karyotype": "46,XX", "sex_chromosomes": "XX", "copies": [{"name": name, "copies": number} for name, number in numbers.items()],
            "callers_not_run": [{"caller": caller, "reason": why} for caller, why in NOT_RUN.items()],
            "confirmation_rules": [{"name": name, "reason": rule["reason"], "records": counts[name][0], "findings": counts[name][1]} for name, rule in CONFIRM.items()],
            "modules": [{"module": name, "loci": [*module["loci"].values()], "measurements": [], "limitations": module["limitations"]} for name, module in invented.modules.items()],
            "limitations": LIMITS_OF_CALLSET} | changes


def misfits(invented):
    """How the files of an invented sample break the schemas of the real ones."""
    return schema_problems(json.loads(json.dumps(findings(invented))), FINDINGS_SCHEMA)


NOT_RUN = {"qdnaseq": "The reference bundle has no qdnaseq_bins.", "spectre": "Spectre is switched off. Its license is not cleared for clinical use."}
NO_DEPTH = " ".join([f"{REASONS['not_judged']}.", *(f"{caller}: {why}" for caller, why in NOT_RUN.items())])
UNANSWERED = [(contig, start, end, question, why, source, REASONS[why] if why != "not_judged" else NO_DEPTH) for contig, start, end, question, why, source in (
    ("chr1", 0, 10_000, "small", "no_sequence", "deepvariant"), ("chr15", 30_000, 30_500, "small", "low_quality", "deepvariant"), ("chr15", 30_200, 31_000, "small", "no_usable_reads", "deepvariant"),
    ("chr20", 0, 300_000, "copy_number", "not_judged", "read_depth"), ("chrY", 0, 60_000, "small", "no_copy", "karyotype"), ("chrM", 0, 16_569, "copy_number", "no_caller", "read_depth"),
    ("chrUn_1", 0, 5000, "structural", "no_caller", "sv"))]


def unanswered(lines=UNANSWERED):
    order = [*LENGTHS]
    lines = sorted(lines, key=lambda line: (order.index(line[0]), line[1]))
    return compressed("#contig\tstart\tend\tquestion\treason\tsource\ttext\n" + "".join("\t".join(map(str, line)) + "\n" for line in lines))


JUDGE = runpy.run_path(files("gwflow_ont_quality_gate").joinpath("verdict.py"))
NO_PANEL_OF_PEOPLE = (None, "The reference bundle has no contamination_ud, contamination_mu, contamination_bed.")


def judged(gate, rules, limitations, measured):
    """The verdict of a gate, from its own rules and by its own program. A value without a measurement is a pair of None and the reason."""
    values = {metric: value if isinstance(value, tuple) else (value, None) for metric, value in measured.items()}
    checks = [JUDGE["judge"](metric, asdict(rule), *values[metric]) for metric, rule in rules.items()]
    return {"schema_version": 1, "sample": "S1", "gate": gate, "outcome": JUDGE["overall"](checks), "checks": json.loads(json.dumps(checks)),
            "information": [{"metric": metric, "value": value, "reason": why} for metric, (value, why) in values.items() if metric not in rules], "limitations": [*limitations]}


def alignment_verdict(**measured):
    """The first gate. The mean depth is only information, because the pipeline sets no limit for it."""
    values = {"read_n50": 11_800, "median_read_quality": 21, "yield_bases": 118_000_000_000, "reads": 10_400_000, "aligned_reads": 10_398_112, "missing_reads": 0, "contamination": 0.0004, "mean_depth": 38.21, "karyotype": "46,XX"}
    limits = GateParameters(**science_parameters("alignment_gate"), provisional=provisional_parameters("alignment_gate"))
    return judged("alignment", alignment.alignment_rules(limits), alignment.LIMITATIONS, values | measured)


def verdicts(**measured):
    """The verdicts of all gates by the names of their results. `measured` changes what the first one measured. Without it, the check of the contamination is open."""
    limits = CallGateParameters(**science_parameters("calls_gate"), provisional=provisional_parameters("calls_gate"))
    called = {"snvs": 4_412_000, "small_insertions": 402_000, "small_deletions": 431_000, "autosomes_without_snvs": 0, "ti_tv_ratio": 1.81, "het_hom_ratio": 1.52, "callable_fraction": 0.9412, "longcalld_autosomes_without_snvs": 0,
              "mosaic_variants": 812, "chrx_relative_heterozygosity": 0.93, "chrx_difference_from_karyotype": 0.07}
    return {"align/verdict": alignment_verdict(**(measured or {"contamination": NO_PANEL_OF_PEOPLE})),
            "calls/verdict": judged("variant calling", calls.call_rules(limits), calls.LIMITATIONS, called),
            "backbone/verdict": judged("second look", backbone_rules.RULES, backbone_rules.LIMITATIONS, {"second_look_regions_above_cap": 0, "second_look_calls_without_graph": 0, "second_look_regions": 412})}


def gene_table(**changes):
    """genes.tsv, with a gap in an exon of TBC1D24, and in introns of the others."""
    gap = {"small": "partly", "small_share": "0.982", "small_reasons": "low_quality"}
    changes = dict.fromkeys(["POLG", "SCN1A", "CDKL5", "GRIN2A", "NRXN1"], gap) | {"TBC1D24": {"small": "partly", "small_share": "0.71", "small_exon_share": "0.88", "small_reasons": "no_usable_reads,low_quality"}} | changes
    return genes([(contig, start, end, name) for name, (contig, start, end, *_) in GENES.items()], **changes)


def results(invented, *, judged=None, ranked=None, found=None, places=UNANSWERED, more=None):
    """The files of the results that the review reads, by their names, besides the alignment."""
    ranked, found = ranked or ranking(invented), found or findings(invented)
    lines = "".join(json.dumps(candidate, ensure_ascii=False) + "\n" for candidate in invented.ranked())
    header = "".join(f'##CONFIRM=<ID={rule["name"]},Description="{rule["reason"]}">\n' for rule in found["confirmation_rules"]).encode()
    vcf = gzip.decompress(callset(invented.records, LENGTHS)).replace(b"##FILTER", header + b"##FILTER", 1)
    documents = (judged or verdicts()) | {"integration/findings": found, "annotation/ranking": ranked, "integration/versions": {"python": "3.12.12", "htslib": "1.25"}, "calls/deepvariant_versions": {"deepvariant": "1.10.0"},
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


TOO_MANY = ("Most of the others are errors of the reads or of the callers in the sample, or variants that the callers missed in a parent. No limit removes them, because nobody can tell them apart from real ones. "
            "The best candidates are first in the file.")
SEGMENT = ("The sample has two copies here, and both seem to be from the mother. This is called uniparental disomy. It can matter in a region where only the copy of one parent is active, "
           "and a harmful variant of the mother can be on both copies.")
LIMITS_OF_FAMILY = [
    "Nothing here changes how sure a variant is. A variant that seems to be new is a candidate, and another method has to confirm it in the sample and in both parents.",
    "A parent can have a variant in a part of the cells, also in the germ cells alone. The reads can miss it, so another child can still get a variant that seems to be new.",
    "Few reads can miss a variant of a parent. The numbers of reads and the chance that it was missed are beside each candidate.",
    "The same wrong call in the sample and in a parent looks inherited.",
    "If a duplication was not found, or if both copies of a short part are from one parent, two variants with the same COPY can be on different copies.",
    "Two copies from one parent are seen only over a large part of a chromosome.",
    "The number of repeats and other findings of modules are only compared by whether the parent has a finding too. The length can differ much between a parent and a child.",
    "Whatever a report says about a parent needs the consent of that parent.",
]


def family(state="compared", **changes):
    """family.json of a sample with both parents."""
    if state == "withheld":
        return {"schema_version": 1, "sample": "S1", "state": "withheld", "text": "The comparison is not shown, because the laboratory has to settle a question about the samples first.", "secret": "NEVER SHOW THIS"}
    return {
        "schema_version": 1, "family": "F1", "sample": "S1", "state": "compared", "text": "Both parents were compared with the sample.",
        "parents": [{"parent": "mother", "compared": True, "reason": None, "consent": {"secondary_findings": False}}, {"parent": "father", "compared": True, "reason": None, "consent": {"secondary_findings": True}}],
        "origins": [{"class": "small", "tier": "PASS", "origin": "new", "records": 41}], "new_variants": {"text": TOO_MANY, "groups": [
            {"kind": "snv", "origin": "new", "tier": "PASS", "repeat": False, "records": 38}, {"kind": "indel", "origin": "new", "tier": "check", "repeat": True, "records": 3}],
            "expected": [{"kinds": ["snv"], "text": "A child has about 75 new single-base variants. The number grows with the age of the father.", "source": "Porubsky et al. 2025, https://doi.org/10.1038/s41586-025-08922-2"}]},
        "segments": [{"id": "chr9:0-400000", "chromosome": "chr9", "start": 0, "end": 400_000, "missing": "father", "kind": "one_parent", "share_of_chromosome": 1.0, "informative": 412, "not_shared": 409, "text": SEGMENT}],
        "findings": [{"finding": FMR1, "mother": "finding", "father": "no_finding"}, {"finding": HTT, "mother": "no_finding", "father": "finding"}], "limitations": LIMITS_OF_FAMILY} | changes


NEW_COLUMNS = ("id", "contig", "position", "reference", "alternative", "kind", "tier", "why_check", "zygosity", "origin", "mother", "father", "parent_notes",
               *(f"{person}_{what}" for person in ("child", "mother", "father") for what in ("reads_with", "reads_reference", "reads_other", *(["chance_missed"] if person != "child" else []))),
               "run", "repeat", "copy", "copy_by", "copy_votes", "joint")
JOINT_COLUMNS = ("id", "contig", "position", "end", "type", "length", "filter", *(f"{person}_{what}" for person in ("child", "mother", "father") for what in ("genotype", "reads_with", "reads_without")), "records")


def new_variants(number=41):
    rows = [("small_1" if at == 0 else f"new_{at}", "chr20" if at == 0 else "chr9", 100_123 if at == 0 else 5000 + 700 * at, "G", "A", "snv", "PASS", ".", "heterozygous", "new", "absent", "absent", ".", 17, 19, 0, 0, 33, 1, "1.2e-10", 0, 35, 14 if at == 3 else 0, "2.9e-11", 1, "no", ".", ".", ".", ".")
            for at in range(number)]
    return "".join("\t".join(map(str, row)) + "\n" for row in (NEW_COLUMNS, *(dict(zip(NEW_COLUMNS, row, strict=True)).values() for row in rows))).encode()


def joint_calls():
    rows = [("joint_1", "chr1", 700_000, 700_900, "DEL", 900, "PASS", "0/1", 6, 20, "0/0", 0, 30, "0/0", 0, 31, "."), ("joint_2", "chr2", 510_000, 522_300, "DEL", 12_300, "PASS", "0/1", 15, 14, "0/0", 0, 30, "0/1", 16, 15, "sv_DEL_1")]
    return "".join("\t".join(map(str, row)) + "\n" for row in (JOINT_COLUMNS, *rows)).encode()


def family_results(**changes):
    return {"family/family": family(**changes), "family/new_variants": new_variants(), "family/joint_calls": joint_calls()}
