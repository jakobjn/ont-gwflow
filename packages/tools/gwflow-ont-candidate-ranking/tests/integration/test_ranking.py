"""The place of each candidate with its reasons, and what a reader is told about everything that has no place."""

import gzip
import json
from pathlib import Path

import integrated_files as files
import pytest
from evidence_files import CONTIGS, compressed
from family_files import family_files
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_integrated_callset import FINDINGS_SCHEMA
from gwflow_ont_ranked_candidates import CANDIDATE_SCHEMA, INFO, RANKING_SCHEMA, RULES
from gwflow_ont_samples import schema_problems
from integrated_files import deletion, depth_deletion, module, record, second_copy

PARAMETERS = {
    "points": {"effect_unknown": 1, "structural_in_gene": 0, "clinvar_pathogenic": 6, "clinvar_conflicting": 2, "clinvar_benign": -4, "panel_gene": 3, "hpo_gene": 4, "never_seen": 1, "frequent": -3,
               "common": -8, "every_copy": 2, "other_copy": 3, "maybe_other_copy": 1, "new": 4, "check": -1, "same_codon": 1, "annotsv_pathogenic": 5, "annotsv_benign": -2, "exomiser_top": 2, "svanna_top": 2},
    "consequences": {"transcript_ablation": 5, "stop_gained": 5, "missense_variant": 3, "splice_region_variant": 1}, "findings": {"pathogenic_motif": 5, "same_copies": 0, "other": 1},
    "frequent_share": 0.01, "common_share": 0.05, "min_number": 200, "top_places": 10}
DATABASES = [{"name": "colorsdb_small_vcf", "used_by": "known_variants", "version": "v1.2.0"}, {"name": "gnomad_small_vcf", "used_by": "known_variants"},
             {"name": "hpo_genes", "used_by": "candidate_ranking", "version": "2026-12-09", "note": "Uses the Human Phenotype Ontology."}]
NOTHING = {"specimen_type": "blood", "hpo_terms": [], "gene_panel": None}


def effect(gene, *consequences, transcript=None, choice="mane_select", hgvsc=None, hgvsp=None, offset=0, protein=None, version=1):
    return {"gene_id": f"ENSG_{gene}.{version}", "gene_name": gene, "transcript_id": transcript or f"ENST_{gene}.1", "choice": choice, "consequences": [*consequences], "hgvsc": hgvsc, "hgvsp": hgvsp,
            "hgvs_offset": offset, "exon": None, "intron": None, "protein_position": protein}


def frequency(database, state, count=None, number=None, reads="long", **options):
    return {"database": database, "reads": reads, "state": state, "count": count, "number": number, "unit": "alleles" if count is not None else None, "share": count / number if number else None,
            "homozygous": None, "hemizygous": None, "match": None, "text": "As the test says."} | options


def clinvar(classification, conflicting=None, review="criteria_provided,_single_submitter"):
    return [{"id": "77", "classification": classification, "conflicting": conflicting, "review": review, "conditions": [], "rule": "same_alleles"}]


UNLESS_STATED = {"small": [frequency("colorsdb_small_vcf", "not_found"), frequency("gnomad_small_vcf", "not_used", reads="short")], "structural": [frequency("colorsdb_sv_vcf", "not_found")],
                 "copy_number": [frequency("colorsdb_sv_vcf", "not_judged")]}


def says(tool, lines, records, left_out=(), **options):
    """The two files of a tool that got `records` records, apart from those that it was not given."""
    summary = {"schema_version": 1, "tool": tool, "version": "1.0", "databases": [], "reads_genotypes": False, "unless_stated": {}, "limitations": [], "left_out": [*left_out], "annotated": len(lines)} | options
    not_given, no_answer = (sum(entry["records"] for entry in left_out if entry["state"] == state) for state in ("not_given", "no_answer"))
    summary |= {"records": records, "given": records - not_given, "nothing": records - not_given - no_answer - len(lines)}
    assert schema_problems(summary, ANNOTATION_SCHEMA) == [] and [problem for line in lines for problem in schema_problems(line, LINE_SCHEMA)] == []
    return {f"{tool}.json": summary, f"{tool}.jsonl.gz": compressed("".join(json.dumps(line) + "\n" for line in lines))}


class Result:
    def __init__(self, directory):
        self.candidates = files.json_lines(directory / "candidates.jsonl")
        self.by_id = {candidate["id"]: candidate for candidate in self.candidates}
        self.ranking = json.loads((directory / "ranking.json").read_text())
        self.records = files.annotated_records(directory / "annotated.vcf.gz")

    def order(self):
        return [(candidate["id"], candidate["rank"], candidate["points"]) for candidate in self.candidates]

    def why(self, name):
        return {reason["rule"]: reason["points"] for reason in self.by_id[name]["reasons"]}


def check(result, given):
    """What holds for every sample."""
    assert schema_problems(result.ranking, RANKING_SCHEMA) == []
    for candidate in result.candidates:
        assert schema_problems(candidate, CANDIDATE_SCHEMA) == []
        assert candidate["points"] == sum(reason["points"] for reason in candidate["reasons"])
        assert candidate["rank"] == 1 + sum(other["points"] > candidate["points"] for other in result.candidates)
        assert {reason["rule"] for reason in candidate["reasons"]} <= {*RULES}
        assert (candidate["kind"] == "variant") == (candidate["id"] in result.records)
    # Every record is still there, in its order and with its fields, and says what became of it.
    before = [line.split("\t") for line in gzip.decompress(given).decode().splitlines() if not line.startswith("#")]
    after = [record["line"] for record in result.records.values()]
    assert [(row[:7], row[8:]) for row in before] == [(row[:7], row[8:]) for row in after] and all(new[7].startswith(old[7] + ";") for old, new in zip(before, after, strict=True))
    for name, fields in result.records.items():
        assert {*fields} & {*INFO} and ("RANK" in fields) != ("NOT_RANKED" in fields)
        if name in result.by_id:
            assert (int(fields["RANK"]), int(fields["POINTS"])) == (result.by_id[name]["rank"], result.by_id[name]["points"])
    counted = result.ranking["candidates"]["variant"] + sum(result.ranking["not_ranked"].values())
    assert result.ranking["records"] == len(before) == counted


@pytest.fixture
def rank(run_directory, runtime_image):
    """Rank samples. Each has the files of the callset, and can have the files of tools, a referral, and files of the bundle."""
    def rank(wait=True, bundle={}, parameters=PARAMETERS, databases=DATABASES, **samples):
        given = {f"bundle/{name}": content for name, content in bundle.items()}
        request = {"parameters": parameters, "databases": databases, "samples": {}}
        for sample, parts in samples.items():
            assert schema_problems(parts["findings"], FINDINGS_SCHEMA) == []
            tools, family = parts.get("tools", {}), parts.get("family", {})
            request["samples"][sample] = {"tools": [name.removesuffix(".json") for name in tools if name.endswith(".json")], "knowledge": [*bundle], "family": [*family]}
            given |= {f"{sample}/{name}": content for name, content in {"integrated.vcf.gz": parts["vcf"], "findings.json": parts["findings"], "genes.tsv": parts["genes"], "unused": "unused",
                                                                        "referral.json": NOTHING | parts.get("referral", {}), **tools, **family}.items()}
        given["samples.json"] = request
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-candidate-ranking")}, cores=2, memory="16g")
        run.run()
        if not wait:
            return run
        try:
            run.wait()
        except AssertionError as error:  # The messages of the program are only in the work directory.
            raise AssertionError("\n".join([str(error), *(path.read_text() for path in run.path.rglob("rank.log"))])) from None
        found = {sample: Result(run.results / sample) for sample in samples}
        for sample, result in found.items():
            check(result, samples[sample]["vcf"])
        return run, found
    return rank


def test_without_any_tool_the_callset_and_its_findings_are_still_there(rank):
    records = [record("chr1", 5000), record("chr1", 12_000, tier="check"), deletion("chr1", 15_000, 16_000), deletion("chr1", 30_000, 31_000), depth_deletion("chr1", 45_000, 49_000),
               record("chrM", 300, zygosity="mitochondrial", copies="many", genotype="./.", tier="check", WHY_CHECK="module_only", FINDINGS="mitoscope/small_variants/1", SHARE="0.2")]
    modules = [module("mitoscope", "small_variants", ("mitochondrial_variant", "20% of the molecules have it.", "vM_300")),
               module("repeats", "GENE_B", ("pathogenic_motif", "Both tools find the motif.",), genes=["GENE_B"], regions=[("chr1", 41_000, 41_100)]),
               module("homozygosity", "chr1", ("same_copies", "Both copies are the same.",))]
    _, found = rank(S1=files.files(records, *modules))
    result = found["S1"]
    # Nobody knows the effect of a deletion, so each one in a gene is a candidate, and could be on the other copy than the repeat.
    assert result.order() == [("repeats/GENE_B/1", 1, 6), ("sv1_15000", 2, 1), ("depth_DEL_chr1_45000_49000", 2, 1), ("homozygosity/chr1/1", 4, 0), ("vM_300", 4, 0)]
    assert result.why("sv1_15000") == {"effect_unknown": 1, "structural_in_gene": 0}
    assert result.why("depth_DEL_chr1_45000_49000") == {"effect_unknown": 1, "maybe_other_copy": 1, "structural_in_gene": 0, "check": -1}
    assert {name: fields.get("NOT_RANKED") for name, fields in result.records.items() if "RANK" not in fields} == {"v1_5000": "effect_unknown", "v1_12000": "effect_unknown", "sv1_30000": "no_gene"}
    # A finding with a record is there once, and one without a record keeps its limitations.
    assert result.by_id["vM_300"]["variant"]["findings"] == ["mitoscope/small_variants/1"] and result.why("vM_300") == {"module_finding": 1, "check": -1}
    assert result.by_id["repeats/GENE_B/1"]["finding"]["limitations"] == ["It is only an example."]
    assert [gene["gene_name"] for gene in result.by_id["repeats/GENE_B/1"]["genes"]] == ["GENE_B"]
    assert {(entry["what"], entry["name"]) for entry in result.ranking["not_used"]} == {
        ("hpo_terms", None), ("gene_panel", None), *(("tool", name) for name in ("vep", "known_variants", "annotsv", "exomiser", "svanna"))}
    assert [(database["name"], database["used"], database["version"]) for database in result.ranking["databases"]] == [
        ("colorsdb_small_vcf", False, None), ("gnomad_small_vcf", False, None), ("hpo_genes", True, "2026-12-09")]


def genes_of(*numbers, **changes):
    """A gene G1, G2, and so on in each stretch of 1000 bases of chr1, so that a variant is alone in its gene."""
    places = [("chr1", number * 1000, number * 1000 + 1000, f"G{number}") for number in numbers] + [("chrX", 20_000, 30_000, "GX")]
    return files.genes(places, **changes)


def test_a_structural_variant_touches_a_gene_with_any_of_its_bases_or_ends(rank):
    """Without VEP, only the places of the genes are known. GENE_A has the bases 10,001 to 20,000 of chr1, and GENE_B those from 40,001 to 50,000."""
    touches = {
        "ends_at_first": (deletion("chr1", 9000, 10_001, name="ends_at_first"), ["GENE_A"]), "ends_before": (deletion("chr1", 9000, 10_000, name="ends_before"), []),
        "starts_at_last": (deletion("chr1", 19_999, 21_000, name="starts_at_last"), ["GENE_A"]), "starts_after": (deletion("chr1", 20_000, 21_000, name="starts_after"), []),
        "both": (deletion("chr1", 5000, 60_000, name="both"), ["GENE_A", "GENE_B"]),
        "insertion": (record("chr1", 45_000, "A>A" + "ACGT" * 40, name="insertion", SVTYPE="INS", END=45_000, SVLEN=160), ["GENE_B"]),
        "beside": (record("chr1", 35_000, "A>A" + "ACGT" * 40, name="beside", SVTYPE="INS", END=35_000, SVLEN=160), []),
        "mate": (record("chr1", 30_000, "N>N[chrX:25000[", name="mate", SVTYPE="BND"), ["GENE_X"]), "no_mate": (record("chr1", 30_001, "N>N[chrX:35000[", name="no_mate", SVTYPE="BND"), []),
    }
    touches["long"] = record("chr1", 46_000, "ACGT" * 40 + ">A", name="long", SVTYPE="DEL", END=46_159, SVLEN=-159), ["GENE_B"]
    _, found = rank(S1=files.files([entry for entry, _ in touches.values()]))
    result = found["S1"]
    assert {name: sorted(gene["gene_name"] for gene in result.by_id[name]["genes"]) if name in result.by_id else [] for name in touches} == {name: genes for name, (_, genes) in touches.items()}
    # A long allele is only in the callset, and the candidate says how long it is.
    alleles = {name: tuple(result.by_id[name]["variant"][field] for field in ("reference", "alternative", "length")) for name in ("insertion", "long")}
    assert alleles == {"insertion": ("A", None, 160), "long": (None, "A", 159)} and result.by_id["mate"]["variant"]["alternative"] == "N[chrX:25000["


def test_the_tools_decide_the_order_and_a_frequent_variant_only_moves_down(rank):
    small = {name: record("chr1", number * 1000 + 500, name=name, **options) for number, (name, options) in enumerate({
        "stop": {}, "frequent": {}, "common": {}, "few_people": {}, "doubtful": {}, "known": {}, "deep": {}, "unsure": {"tier": "check", "WHY_CHECK": "one_error_mode,a_new_reason"}, "benign": {},
        "conflict": {}, "other_conflict": {}, "left_out": {}, "missed": {}}.items(), 1)}
    outside = [record("chr1", 30_000, name="outside"), deletion("chr1", 14_100, 14_900, name="long"), deletion("chr1", 15_100, 15_900, name="intron_only"), depth_deletion("chr1", 33_000, 39_000)]
    terms = {"stop": "stop_gained", "known": "intron_variant", "deep": "intron_variant", "benign": "intron_variant", "other_conflict": "intron_variant", "intron_only": "intron_variant"}
    numbers = {name: int(record[1]) // 1000 for name, record in small.items()} | {"intron_only": 15}
    lines = [{"id": name, "transcripts": [effect(f"G{numbers[name]}", terms.get(name, "missense_variant"), hgvsc=f"c.{numbers[name]}A>G", hgvsp="p.(=)")]} for name in numbers if name not in ("left_out", "missed")]
    left_out = [{"state": "no_answer", "reason": "VEP does not say why.", "class": None, "records": 2, "ids": ["left_out", "missed"]},
                {"state": "not_given", "reason": "It is too long for VEP.", "class": None, "records": 1, "ids": ["long"]}]
    counts = {"frequent": ("found", 30, 2854), "common": ("found", 500, 2854), "few_people": ("found", 50, 100), "doubtful": ("doubtful", 500, 2854), "known": ("found", 1, 2854)}

    known = {name: {"frequencies": [frequency("colorsdb_small_vcf", *count)]} for name, count in counts.items()}
    known["doubtful"]["frequencies"].append(frequency("ont1000g_small_vcf", "not_found"))  # Nobody can say that it was never seen.
    known["known"]["clinvar"] = clinvar("Pathogenic/Likely_pathogenic")
    known |= {"benign": {"clinvar": clinvar("Benign")}, "conflict": {"clinvar": clinvar("Conflicting_classifications_of_pathogenicity", "Likely_pathogenic(1)|Uncertain_significance(3)")},
              "other_conflict": {"clinvar": clinvar("Conflicting_classifications_of_pathogenicity", "Benign(1)|Uncertain_significance(3)")}}
    records = [*small.values(), *outside]
    tools = says("vep", lines, len(records), left_out) | says("known_variants", [{"id": name} | known[name] for name in small if name in known], len(records), unless_stated=UNLESS_STATED)
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 16)), "tools": tools})
    result = found["S1"]
    assert result.order() == [
        ("stop", 1, 6), ("known", 1, 6), ("conflict", 1, 6), ("few_people", 4, 3), ("doubtful", 4, 3), ("unsure", 4, 3), ("left_out", 7, 2), ("missed", 7, 2), ("long", 7, 2), ("intron_only", 10, 1),
        ("frequent", 11, 0), ("common", 12, -5)]
    assert {name: fields["NOT_RANKED"] for name, fields in result.records.items() if "NOT_RANKED" in fields} == {
        "deep": "no_effect", "benign": "no_effect", "other_conflict": "no_effect", "outside": "no_gene", "depth_DEL_chr1_33000_39000": "no_gene"}
    assert result.why("frequent") == {"consequence": 3, "frequent": -3} and result.why("common") == {"consequence": 3, "common": -8} and result.why("doubtful") == {"consequence": 3}
    assert result.why("long") == {"effect_unknown": 1, "never_seen": 1, "structural_in_gene": 0} and result.why("unsure") == {"consequence": 3, "never_seen": 1, "check": -1}
    text = {name: " ".join(reason["text"] for reason in result.by_id[name]["reasons"]) for name in result.by_id}
    assert "colorsdb_small_vcf (long reads) has it in 30 of 2,854 alleles (1.05%)" in text["frequent"] and "It is too long for VEP." in text["long"]
    # A reason that this version does not know is still told.
    assert "only one independent kind of evidence; a_new_reason, which this version cannot explain" in text["unsure"]
    # Each database has an answer for every candidate, also the one that the bundle does not have.
    assert [(entry["database"], entry["state"]) for entry in result.by_id["stop"]["frequencies"]] == [("colorsdb_small_vcf", "not_found"), ("gnomad_small_vcf", "not_used")]
    assert {entry["tool"]: (entry["state"], entry["reason"]) for entry in result.by_id["long"]["tools"]} == {
        "vep": ("not_given", "It is too long for VEP."), "known_variants": ("nothing", None), **{name: ("not_run", f"The test does not run {name}.") for name in ("annotsv", "exomiser", "svanna")}}
    fields = result.records["known"]
    assert (fields["GENE"], fields["CONSEQUENCE"], fields["HGVS"], fields["CLINVAR"]) == ("G6", "intron_variant", "G6/ENST_G6.1:c.6A>G/p.(%3D)", "77/Pathogenic/Likely_pathogenic")
    assert fields["FREQUENCIES"] == "colorsdb_small_vcf/found/1/2854,gnomad_small_vcf/not_used/./." and result.records["missed"]["NOT_LOOKED_AT"].split(",")[0] == "vep/no_answer"
    vep = result.ranking["tools"][0]
    assert (vep["given"], vep["annotated"], vep["nothing"]) == (16, 12, 2) and [(entry["state"], entry["records"]) for entry in vep["left_out"]] == [("no_answer", 2), ("not_given", 1)]


def test_each_name_of_a_change_says_its_transcript_and_a_worse_effect_elsewhere_is_shown(rank):
    transcripts = {
        "worse_elsewhere": [("stop_gained", "T1.1", None), ("missense_variant", "T2.1", "mane_select"), ("intron_variant", "T3.1", None), ("missense_variant", "T4.1", "mane_plus_clinical")],
        "mane_is_worst": [("stop_gained", "T2.1", "mane_select"), ("missense_variant", "T1.1", None)],
        "no_mane": [("missense_variant", "T1.1", None), ("splice_region_variant", "T2.1", "canonical")],
        "nothing_chosen": [("intron_variant", "T1.1", None), ("missense_variant", "T2.1", None)]}
    records = [record("chr1", number * 1000 + 500, name=name) for number, name in enumerate([*transcripts, "two_genes"], 1)]
    lines = [{"id": name, "transcripts": [effect(f"G{number}", term, transcript=transcript, choice=choice, hgvsc=f"c.{transcript[1]}del", offset=3) for term, transcript, choice in given]}
             for number, (name, given) in enumerate(transcripts.items(), 1)]
    lines.append({"id": "two_genes", "transcripts": [effect("G5", "splice_region_variant"), effect("G6", "stop_gained")]})
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 7)), "tools": says("vep", lines, 5)})
    result = found["S1"]
    shown = {name: [(entry["transcript_id"], entry["choice"]) for entry in result.by_id[name]["genes"][0]["transcripts"]] for name in transcripts}
    assert shown == {"worse_elsewhere": [("T2.1", "mane_select"), ("T4.1", "mane_plus_clinical"), ("T1.1", "most_severe")], "mane_is_worst": [("T2.1", "mane_select")],
                     "no_mane": [("T2.1", "canonical"), ("T1.1", "most_severe")], "nothing_chosen": [("T2.1", "most_severe")]}
    # The points of two genes are not added up, or a long deletion would always be the first one.
    two = result.by_id["two_genes"]
    assert (two["gene"], two["points"], [(gene["gene_name"], gene["points"]) for gene in two["genes"]]) == ("ENSG_G6.1", 5, [("G6", 5), ("G5", 1)])
    assert result.why("worse_elsewhere") == {"consequence": 5} and result.by_id["worse_elsewhere"]["genes"][0]["transcripts"][0]["hgvs_offset"] == 3
    assert {name: result.records[name]["HGVS"] for name in transcripts} == {"worse_elsewhere": "G1/T2.1:c.2del/.", "mane_is_worst": "G2/T2.1:c.2del/.", "no_mane": "G3/T2.1:c.2del/.", "nothing_chosen": "G4/T2.1:c.2del/."}


def test_two_hits_in_one_gene_count_if_they_are_on_different_copies(rank):
    pairs = {
        # The phase says that these two are on different copies, and these two on the same one.
        1: [record("chr1", 1100, name="a1", genotype="0|1:900"), record("chr1", 1200, name="a2", genotype="1|0:900")],
        2: [record("chr1", 2100, name="b1", genotype="0|1:900"), record("chr1", 2200, name="b2", genotype="0|1:900")],
        # Different phase sets, and no phase at all
        3: [record("chr1", 3100, name="c1", genotype="0|1:900"), record("chr1", 3200, name="c2", genotype="1|0:3150")],
        4: [record("chr1", 4100, name="d1", genotype="0|1:900"), record("chr1", 4200, name="d2")],
        # A variant inside of a deletion is on the other copy. The read depth shows the same deletion once more.
        5: [deletion("chr1", 5100, 5900, name="e_del", SAME_EVENT="e_depth"), record("chr1", 5500, name="e_in", genotype="1/1", zygosity="hemizygous", IN_DELETION="e_del,e_depth"),
            record("chr1", 5100, "N><DEL>", name="e_depth", genotype="./.", CLASS="copy_number", SVTYPE="DEL", END=5900, SVLEN=-800, SAME_EVENT="e_del")],
        # One on every copy needs no second one.
        6: [record("chr1", 6100, name="f1", genotype="1/1"), record("chr1", 6200, name="f2")],
        # A frequent one is no second hit, and neither is one without an effect.
        7: [record("chr1", 7100, name="g1"), record("chr1", 7200, name="g_frequent"), record("chr1", 7300, name="g_intron")],
        8: [record("chr1", 8100, name="h1")],
        # The reads show nothing else there, but nobody knows on how many copies that is.
        9: [record("chr1", 9100, name="i1", genotype="1/1", copies="unclear", zygosity="no_other_allele")],
        # A caller wrote both alleles into one genotype, 1/2. That holds without a phase, and it is more than a phase if the two contradict each other.
        10: [record("chr1", 10_100, name="j1", genotype="./1", OTHER_COPY="j2"), record("chr1", 10_100, "A>T", name="j2", genotype="./1", OTHER_COPY="j1")],
        11: [record("chr1", 11_100, name="k1", genotype="0|1:900", OTHER_COPY="k2"), record("chr1", 11_100, "A>T", name="k2", genotype="0|1:900", OTHER_COPY="k1")],
    }
    man = [record("chrX", 21_000 + place, name=name, copies="1", **options) for place, (name, options) in enumerate({
        "x1": {"genotype": "1", "zygosity": "hemizygous"}, "x2": {"genotype": "1", "zygosity": "hemizygous"}, "x3": {"zygosity": "contradiction"}, "x4": {"zygosity": "contradiction"}}.items())]
    records = [*(entry for pair in pairs.values() for entry in pair), *man]
    genes = {entry[2]: f"G{number}" for number, pair in pairs.items() for entry in pair} | dict.fromkeys(("x1", "x2", "x3", "x4"), "GX")
    terms = {"e_del": "coding_sequence_variant", "e_depth": "coding_sequence_variant", "g_intron": "intron_variant"}
    lines = [{"id": entry[2], "transcripts": [effect(genes[entry[2]], terms.get(entry[2], "missense_variant"))]} for entry in sorted(records, key=lambda entry: (entry[0], entry[1]))]
    parameters = PARAMETERS | {"consequences": PARAMETERS["consequences"] | {"coding_sequence_variant": 4}}
    known = [{"id": "g_frequent", "frequencies": [frequency("colorsdb_small_vcf", "found", 100, 2854)]}, {"id": "g_intron", "clinvar": [
        {"id": "78", "classification": "Pathogenic", "conflicting": None, "review": "practice_guideline", "conditions": [], "rule": "same_alleles"}]}]
    tools = says("vep", lines, len(records)) | says("known_variants", known, len(records), unless_stated={})
    repeat = module("repeats", "G8", ("pathogenic_motif", "Both tools find the motif."), genes=["G8"], regions=[("chr1", 8500, 8600)])
    _, found = rank(parameters=parameters, S1={"vcf": files.callset(records), "findings": files.findings(repeat), "genes": genes_of(*pairs), "tools": tools})
    result = found["S1"]
    partners = {name: {partner["id"]: partner["phase"] for gene in candidate["genes"] for partner in gene["partners"]} for name, candidate in result.by_id.items()}
    assert {name: found for name, found in partners.items() if found} == {
        "a1": {"a2": "other_copy"}, "a2": {"a1": "other_copy"}, "b1": {"b2": "same_copy"}, "b2": {"b1": "same_copy"}, "c1": {"c2": "unknown"}, "c2": {"c1": "unknown"},
        "d1": {"d2": "unknown"}, "d2": {"d1": "unknown"}, "e_del": {"e_in": "other_copy"}, "e_depth": {"e_in": "other_copy"}, "e_in": {"e_del": "other_copy", "e_depth": "other_copy"},
        "g1": {"g_intron": "unknown"}, "g_intron": {"g1": "unknown"}, "h1": {"repeats/G8/1": "unknown"}, "repeats/G8/1": {"h1": "unknown"},
        "j1": {"j2": "other_copy"}, "j2": {"j1": "other_copy"}, "k1": {"k2": "unknown"}, "k2": {"k1": "unknown"}}
    # The same evidence never counts twice: the variant in the deletion is on every copy only because the deletion is on the other one.
    assert result.why("a1") == {"consequence": 3, "other_copy": 3} and result.why("b1") == {"consequence": 3} and result.why("c1") == {"consequence": 3, "maybe_other_copy": 1}
    assert result.why("e_in") == {"consequence": 3, "other_copy": 3} and result.why("f1") == {"consequence": 3, "every_copy": 2} and result.why("f2") == {"consequence": 3}
    assert result.why("i1") == {"consequence": 3} and result.by_id["i1"]["variant"]["zygosity"] == "no_other_allele"
    assert result.why("x1") == {"consequence": 3, "every_copy": 2} and result.why("g_intron") == {"clinvar_pathogenic": 6, "maybe_other_copy": 1}
    texts = {name: result.by_id[name]["genes"][0]["partners"][0]["text"] for name in ("a1", "c1", "d2", "e_del", "h1")}
    assert texts == {"a1": "Both are in the phase set 900, as 0|1 and 1|0.", "c1": "They are in different phase sets, 900 and 3150.", "d2": "d2 has no phase.",
                     "e_del": "e_in is seen inside of the deletion e_del, so it is on the copy without the deletion.", "h1": "repeats/G8/1 is a finding, and nothing says on which copy it is."}
    assert result.by_id["a1"]["genes"][0]["looked_at"]["phase_weakest_link"] == "42"


def test_a_junction_is_a_second_hit_whichever_of_its_sides_the_callset_has(rank):
    """A junction is one record, at the side that comes first in the reference. The gene that it breaks can be at the other side."""
    places = [("chr1", 25_000, 35_000, "G1"), ("chr2", 20_000, 30_000, "G2"), ("chrX", 20_000, 30_000, "GX")]
    recessive = "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n" + "".join(f"HP:0000007\tAutosomal recessive inheritance\t{number}\t{name}\tOMIM:1\n" for number, (*_, name) in enumerate(places))
    stops = [record("chr2", 22_000, name="stop", genotype="0|1:900"), record("chrX", 22_000, name="stop_X", genotype="1", zygosity="hemizygous", copies="1")]
    # The side of a man's only chrX has one copy, and the gene on chr2 has two.
    written = {
        "from_chr1": record("chr1", 30_000, "N>N[chr2:25000[", name="junction", SVTYPE="BND"), "from_chr2": record("chr2", 25_000, "N>]chr1:30000]N", name="junction", SVTYPE="BND"),
        "X_from_chr2": record("chr2", 25_000, "N>N[chrX:25000[", name="junction", SVTYPE="BND"),
        "X_from_chrX": record("chrX", 25_000, "N>]chr2:25000]N", name="junction", SVTYPE="BND", genotype="1", zygosity="hemizygous", copies="1")}
    samples = {}
    for sample, junction in written.items():
        records = [junction, *stops]
        genes = {"stop": ["G2"], "stop_X": ["GX"], "junction": ["GX" if sample.startswith("X") else "G1", "G2"]}
        order = sorted(records, key=lambda entry: ([*CONTIGS].index(entry[0]), entry[1]))
        tools = says("vep", [{"id": entry[2], "transcripts": [effect(gene, "stop_gained") for gene in genes[entry[2]]]} for entry in order], len(records))
        given = {"vcf": files.callset(records), "findings": files.findings(), "genes": files.genes(places, GX={"copies": "1"}), "tools": tools}
        samples |= {sample: given, f"{sample}_family": given | {"family": family_of(records, {"stop": copy_of("mother"), "junction": copy_of("father", "reads")})}}
        twice = record("chr2", 24_000, SVTYPE="DUP", END=26_000, SVLEN=2000, name="twice")
        samples[f"{sample}_twice"] = given | {"vcf": files.callset([*records, twice]), "tools": says("vep", [json.loads(line) for line in gzip.decompress(tools["vep.jsonl.gz"]).splitlines()], 4)}
    _, found = rank(bundle={"hpo_genes": recessive}, **samples)

    def about(sample, name):
        """What the page has about G2 and about GX."""
        genes = {gene["gene_name"]: gene for gene in found[sample].by_id[name]["genes"]}
        reasons = {name: [(reason["rule"], reason["text"]) for reason in gene["reasons"]] for name, gene in genes.items()}
        return {name: (gene["partners"], gene["one_hit"], reasons[name]) for name, gene in genes.items() if name != "G1"}

    for ways in ("from_chr1", "from_chr2"), ("X_from_chr2", "X_from_chrX"):
        for beside in ("", "_family", "_twice"):
            assert about(ways[0] + beside, "stop") == about(ways[1] + beside, "stop") and about(ways[0] + beside, "junction") == about(ways[1] + beside, "junction"), beside
    (partner,), one_hit, reasons = about("from_chr1", "stop")["G2"]
    assert (partner["id"], partner["phase"], partner["text"]) == ("junction", "unknown", "junction has no phase.") and one_hit is None and "maybe_other_copy" in dict(reasons)
    (partner,), _, reasons = about("from_chr1_family", "stop")["G2"]
    assert (partner["phase"], partner["parents_say"]) == ("other_copy", "other_copy") and "other_copy" in dict(reasons)
    assert "A duplication has a part of them (twice)" in about("from_chr1_twice", "stop")["G2"][0][0]["text"]
    # The only copy of a gene on chrX has no other one, whatever the side on chr2 has.
    assert about("X_from_chr2", "stop_X")["GX"][0] == [] == about("X_from_chrX", "stop_X")["GX"][0]
    assert "every_copy" not in dict(about("X_from_chrX", "junction")["G2"][2])


def test_what_clinvar_or_a_module_says_counts_more_than_the_frequency(rank):
    """A recessive disease can come from a rare severe variant and a frequent weak one. So the frequency alone may only leave out a variant about which nobody says anything."""
    says_so = {
        1: {"clinvar": clinvar("Pathogenic", review="reviewed_by_expert_panel")}, 2: {"clinvar": clinvar("Pathogenic", review="no_assertion_criteria_provided")},
        3: {"clinvar": clinvar("Conflicting_classifications_of_pathogenicity", "Pathogenic(1)|Benign(2)")}, 4: {"clinvar": clinvar("Pathogenic,_low_penetrance|risk_factor")},
        5: {"clinvar": clinvar("Established_risk_allele")}, 6: {}, 7: {"clinvar": clinvar("Uncertain_significance")}, 8: {}}
    records = [entry for number in says_so for entry in (
        record("chr1", number * 1000 + 100, name=f"rare_{number}", genotype="0|1:900"),
        record("chr1", number * 1000 + 200, name=f"weak_{number}", genotype="1|0:900", **({"FINDINGS": "parakit/G8/1"} if number == 8 else {})))]
    lines = [{"id": entry[2], "transcripts": [effect(f"G{entry[2][-1]}", "stop_gained" if entry[2].startswith("rare") else "missense_variant")]} for entry in records]
    known = [{"id": f"weak_{number}", "frequencies": [frequency("gnomad_small_vcf", "found", 6000, 100_000, reads="short")], **said} for number, said in says_so.items()]
    parakit = module("parakit", "G8", ("known_variant", "It is a known variant of the gene.", "weak_8"), genes=["G8"], regions=[("chr1", 8000, 9000)])
    tools = says("vep", lines, len(records)) | says("known_variants", known, len(records))
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(parakit), "genes": genes_of(*says_so), "tools": tools})
    result = found["S1"]
    gene = {name: candidate["genes"][0] for name, candidate in result.by_id.items()}
    partners = {number: [partner["phase"] for partner in gene[f"rare_{number}"]["partners"]] for number in says_so}
    assert partners == {1: ["other_copy"], 2: ["other_copy"], 3: ["other_copy"], 4: ["other_copy"], 5: ["other_copy"], 6: [], 7: [], 8: ["other_copy"]}
    assert all([partner["id"] for partner in gene[f"weak_{number}"]["partners"]] == [f"rare_{number}"] * len(phases) for number, phases in partners.items())
    # Whoever was left out is named on both sides.
    assert {name: entry["partners_left_out"] for name, entry in gene.items() if entry["partners_left_out"]} == {"rare_6": ["weak_6"], "weak_6": ["rare_6"], "rare_7": ["weak_7"], "weak_7": ["rare_7"]}
    # A frequent variant with a stated reason to call it pathogenic keeps its points. Old entries without criteria do not.
    assert {number: (result.why(f"weak_{number}")["common"], result.by_id[f"weak_{number}"]["points"]) for number in says_so} == {
        1: (0, 12), 2: (-8, 4), 3: (-8, 0), 4: (0, 12), 5: (0, 12), 6: (-8, -5), 7: (-8, -5), 8: (-8, -1)}
    text, = (reason["text"] for reason in result.by_id["weak_1"]["reasons"] if reason["rule"] == "common")
    assert text == "gnomad_small_vcf (short reads) has it in 6,000 of 100,000 alleles (6.00%). It takes no points, because ClinVar has criteria for calling it pathogenic"


def test_where_there_is_no_other_copy_nobody_speaks_of_one(rank):
    """A man has one copy of a gene on chrX, and a variant on every copy needs no second hit. That also holds beside a finding, whose copy nobody knows."""
    records = [record("chrX", 25_000, name="man", genotype="1", zygosity="hemizygous", copies="1"), record("chrX", 25_100, name="mosaic", zygosity="mosaic", copies="1"),
               record("chr1", 1100, name="both", genotype="1/1"), record("chr1", 2100, name="one")]
    lines = [{"id": name, "transcripts": [effect(gene, "missense_variant")]} for name, gene in (("both", "G1"), ("one", "G2"), ("man", "GX"), ("mosaic", "GX"))]
    repeats = [module("repeats", gene, ("pathogenic_motif", "It is long."), genes=[gene], regions=[region]) | {"module": f"repeats_{gene.lower()}"}
               for gene, region in (("GX", ("chrX", 21_000, 21_100)), ("G1", ("chr1", 1500, 1600)), ("G2", ("chr1", 2500, 2600)))]
    # Two findings in one gene are not two hits either. The length of the repeat in FMR1 and its methylation are an example.
    repeats.append(module("modkit", "GX", ("methylation", "It is methylated."), genes=["GX"], regions=[("chrX", 21_000, 21_500)]))
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(*repeats), "genes": genes_of(1, 2, GX={"copies": "1"}), "tools": says("vep", lines, 4)})
    partners = {name: [partner["id"] for partner in candidate["genes"][0]["partners"]] for name, candidate in found["S1"].by_id.items()}
    assert partners == {"man": [], "mosaic": [], "both": [], "one": ["repeats/G2/1"], "repeats/GX/1": [], "modkit/GX/1": [], "repeats/G1/1": [], "repeats/G2/1": ["one"]}
    assert "maybe_other_copy" not in found["S1"].why("man") and found["S1"].why("one") == {"consequence": 3, "maybe_other_copy": 1}


def test_with_more_copies_than_the_phase_expects_nobody_says_that_two_variants_are_on_the_same_one(rank):
    """A phase knows two sides. With a third copy, two variants on one side can still be on different copies, so `same_copy` could hide a pair."""
    def pair(contig, start, name, sides=("0|1:900", "0|1:900"), **options):
        return [record(contig, start + 100 * number, name=f"{name}{number}", genotype=side, **options) for number, side in enumerate(sides, 1)]

    triple = {"sides": ("0/1/.", "0/1/."), "copies": "3"}
    pairs = {
        "G1": pair("chr1", 1000, "a"), "G2": pair("chr1", 2000, "b", ("0|1:900", "1|0:900")),  # Each in a duplication, one of them of the tier check
        "G3": [deletion("chr1", 3100, 3500, name="c1", genotype="0|1:900"), record("chr1", 3800, name="c2", genotype="0|1:900")],  # Only a part of the deletion is in one.
        "G4": pair("chr1", 4000, "d"), "G5": pair("chr1", 5000, "e", **triple), "G6": pair("chr1", 6000, "f", ("0/1", "0/1"), copies="unclear"),
        "G7": [record("chr1", 7100, SVTYPE="DUP", END=7400, SVLEN=300, name="g1", genotype="0|1:900"), record("chr1", 7800, name="g2", genotype="0|1:900")],  # The duplication itself, and a variant outside of it
        "GX": pair("chrX", 21_000, "x", ("0/1", "0/1"), copies="1", zygosity="contradiction"), "GY": pair("chrX", 24_000, "y", ("0/1", "0/1"), copies="1", zygosity="contradiction"),
        "GM": pair("chrM", 200, "m", ("0/1", "0/1"), copies="many", zygosity="mitochondrial")}
    twice = [record("chr1", 1050, SVTYPE="DUP", END=1900, SVLEN=850, name="dup_a", tier="check"), record("chr1", 2150, SVTYPE="DUP", END=2900, SVLEN=750, name="dup_b"),
             record("chr1", 3400, SVTYPE="DUP", END=3700, SVLEN=300, name="depth_c", CLASS="copy_number", genotype="./.", tier="check"), record("chrX", 21_150, SVTYPE="DUP", END=21_900, SVLEN=750, name="dup_x", copies="1", genotype="1", zygosity="hemizygous")]
    gene_of = {entry[2]: gene for gene, entries in pairs.items() for entry in entries}
    lines = [{"id": name, "transcripts": [effect(gene, "missense_variant", protein="7" if gene == "G2" else None)]} for name, gene in gene_of.items()]
    records = [*(entry for entries in pairs.values() for entry in entries), *twice]
    places = [("chr1", number * 1000, number * 1000 + 1000, f"G{number}") for number in range(1, 8)] + [("chrX", 20_000, 23_000, "GX"), ("chrX", 23_000, 26_000, "GY"), ("chrM", 100, 1000, "GM")]
    rows = files.genes(places, G5={"copies": "3"}, G6={"copies": "unclear"}, GX={"copies": "1"}, GY={"copies": "1"}, GM={"copies": "many"})
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": rows, "tools": says("vep", lines, len(records))})
    genes = {name: candidate["genes"][0] for name, candidate in found["S1"].by_id.items() if name in gene_of}
    phases = {name: [(partner["id"], partner["phase"]) for partner in gene["partners"]] for name, gene in genes.items()}
    unknown = {"a", "b", "c", "e", "f", "x"}
    assert phases == {f"{name}{number}": [(f"{name}{3 - number}", "unknown")] for name in unknown for number in (1, 2)} | {f"{name}{number}": [(f"{name}{3 - number}", "same_copy")] for name in "dg" for number in (1, 2)} | {"y1": [], "y2": [], "m1": [], "m2": []}
    assert genes["a1"]["partners"][0]["text"] == "A duplication has a part of them (dup_a), so there can be more copies than the phase expects."
    assert [(entry["id"], entry["phase"]) for entry in genes["b1"]["same_codon"]] == [("b2", "unknown")]


def test_an_insertion_that_is_a_second_copy_of_the_bases_beside_it_is_a_duplication_of_them(rank):
    """Its own place is in front of the gene, or in an intron, and says nothing about what it does."""
    copy = second_copy("chr1", 9500, 12_000, at=9500, name="copy", genotype="0|1:900")
    new = record("chr1", 9400, "A>A" + "ACGT" * 625, SVTYPE="INS", END=9400, SVLEN=2500, name="new")
    variants = [record("chr1", position, genotype=genotype, name=name) for position, genotype, name in ((11_000, "1|0:900", "twice"), (15_000, "0|1:900", "once"), (16_000, "1|0:900", "other"))]
    tools = says("vep", [{"id": name, "transcripts": [effect("GENE_A", "missense_variant")]} for name in ("twice", "once", "other")], 5)
    _, found = rank(S1=files.files([new, copy, *variants]) | {"tools": tools})
    result = found["S1"]
    assert "new" not in result.by_id and result.records["new"]["NOT_RANKED"] == "no_gene"
    assert result.records["copy"]["line"][:5] == [str(field) for field in copy[:5]]  # The callset keeps the insertion.
    described = result.by_id["copy"]["variant"]
    assert {name: described[name] for name in ("contig", "position", "end", "length", "type", "duplicated")} == {
        "contig": "chr1", "position": 9500, "end": 9500, "length": 2500, "type": "INS", "duplicated": [9501, 12_000]}
    assert result.by_id["once"]["variant"]["duplicated"] is None
    assert [gene["gene_name"] for gene in result.by_id["copy"]["genes"]] == ["GENE_A"]
    # A variant in the bases that are there twice can be on either of both, so the phase says nothing.
    phases = {(name, other["id"]): other["phase"] for name in ("twice", "once") for gene in result.by_id[name]["genes"] for other in gene["partners"]}
    assert phases["twice", "other"] == phases["twice", "once"] == "unknown" and phases["once", "other"] == "other_copy"


def test_a_place_that_is_hard_to_judge_gets_no_points_for_being_in_no_database(rank):
    """A file of variants does not say where its makers could look. The callset knows some of the places where nobody can."""
    reasons = {"plain": "one_error_mode", "hard": "never_assessed", "module": "one_error_mode,module"}
    records = [record("chr1", number * 1000 + 500, name=name, tier="check", WHY_CHECK=why) for number, (name, why) in enumerate(reasons.items(), 1)]
    lines = [{"id": name, "transcripts": [effect(f"G{number}", "missense_variant")]} for number, name in enumerate(reasons, 1)]
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(1, 2, 3), "tools": says("vep", lines, 3) | says("known_variants", [], 3, unless_stated=UNLESS_STATED)})
    result = found["S1"]
    assert {name: result.why(name).get("never_seen") for name in reasons} == {"plain": 1, "hard": None, "module": None}
    text, = (reason["text"] for reason in result.by_id["plain"]["reasons"] if reason["rule"] == "never_seen")
    assert text == "colorsdb_small_vcf does not have it. Nobody says whether it could look at this place"


def test_two_variants_in_one_codon_are_told_because_vep_judges_each_alone(rank):
    pairs = {
        "G1": [("a1", "synonymous_variant", "0|1:900", "34"), ("a2", "synonymous_variant", "0|1:900", "34")],  # Together they can be a stop.
        "G2": [("b1", "missense_variant", "0|1:900", "34"), ("b2", "synonymous_variant", "1|0:900", "34")],  # On different copies
        "G3": [("c1", "stop_gained", "0|1:900", "34"), ("c2", "missense_variant", "0/1", "33-34")],
        "G4": [("d1", "synonymous_variant", "0|1:900", "34"), ("d2", "synonymous_variant", "0|1:900", "35")],  # In the codon beside it
        "G5": [("e1", "synonymous_variant", "1/1", "34"), ("e2", "synonymous_variant", "0/1", "34")],
        "G6": [("f1", "missense_variant", "0|1:900", "?-3"), ("f2", "intron_variant", "0|1:900", None)]}
    records = [record("chr1", number * 1000 + 100 + place, name=name, genotype=genotype) for number, pair in enumerate(pairs.values(), 1) for place, (name, _, genotype, _) in enumerate(pair)]
    lines = [{"id": name, "transcripts": [effect(gene, term, protein=protein), effect(gene, term, transcript=f"ENST_{gene}_other.1", choice=None, protein=protein)]} for gene, pair in pairs.items() for name, term, _, protein in pair]
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 7)), "tools": says("vep", lines, len(records))})
    result = found["S1"]
    assert {name: [(other["id"], other["phase"]) for other in candidate["genes"][0]["same_codon"]] for name, candidate in result.by_id.items()} == {
        "a1": [("a2", "same_copy")], "a2": [("a1", "same_copy")], "b1": [], "c1": [("c2", "unknown")], "c2": [("c1", "unknown")], "e1": [("e2", "same_copy")], "e2": [("e1", "same_copy")], "f1": []}
    assert result.why("a1") == {"same_codon": 1} and result.why("c1") == {"consequence": 5, "same_codon": 1, "maybe_other_copy": 1}
    assert {name for name, fields in result.records.items() if fields.get("NOT_RANKED") == "no_effect"} == {"b2", "d1", "d2", "f2"}
    assert result.by_id["c2"]["genes"][0]["transcripts"][0]["protein_position"] == "33-34"
    text, = (reason["text"] for reason in result.by_id["a1"]["reasons"])
    assert text == "a2 changes the same codon of G1. VEP judged each of them alone, and together they can have another effect"


def test_a_single_hit_in_a_recessive_gene_says_where_the_second_one_could_be(rank):
    recessive = "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n" + "".join(
        f"HP:0000007\t{kind} inheritance\t{number}\tG{number}\tOMIM:{number}\n" for number, kind in ((1, "Autosomal recessive"), (2, "Autosomal dominant"), (3, "Autosomal recessive"), (4, "Autosomal recessive"), (5, "Autosomal recessive")))
    records = [record("chr1", number * 1000 + 100, name=f"hit_{number}", genotype="1/1" if number == 3 else "0/1") for number in (1, 2, 3, 4)]
    records += [record("chr1", 1200 + place, name=f"deep_{place}") for place in range(4)] + [record("chr1", 4200, name="second")]
    lines = [{"id": entry[2], "transcripts": [effect(f"G{entry[1] // 1000}", "intron_variant" if entry[2].startswith("deep") else "missense_variant")]} for entry in sorted(records, key=lambda entry: entry[1])]
    known = [{"id": "deep_0", "frequencies": [frequency("colorsdb_small_vcf", "found", 1000, 2854)]}, {"id": "deep_1", "frequencies": [frequency("colorsdb_small_vcf", "found", 2, 2854)]}]
    gaps = {"G1": {"small": "partly", "small_share": "0.875", "copy_number": "no", "copy_number_share": "0"}}
    repeat = module("repeats", "G5", ("pathogenic_motif", "It is long."), genes=["G5"], regions=[("chr1", 5500, 5600)])
    sample = {"vcf": files.callset(records), "findings": files.findings(repeat), "genes": genes_of(1, 2, 3, 4, 5, **gaps)}
    _, found = rank(bundle={"hpo_genes": recessive}, S1=sample | {"tools": says("vep", lines, 9) | says("known_variants", known, 9, unless_stated=UNLESS_STATED)}, S2=sample | {"tools": says("vep", lines, 9)}, S3=sample)
    genes = {name: candidate["genes"][0] for name, candidate in found["S1"].by_id.items()}
    assert genes["hit_1"]["other_calls"] == {"calls": 4, "not_frequent": 3} and genes["hit_2"]["other_calls"] == {"calls": 0, "not_frequent": 0}
    assert {name: gene["one_hit"] for name, gene in genes.items()} == {
        "hit_1": "A disease of G1 is recessive, and no other candidate can be on the other copy. 4 more calls in the gene are no candidates, and 3 of them are not frequent. "
                 "Nobody could judge 12.5% of its bases for small variants, and 100% for copy-number variants.",
        "repeats/G5/1": "A disease of G5 is recessive, and no other candidate can be on the other copy. No other call is in the gene. All of its bases were judged.",
        "hit_2": None, "hit_3": None, "hit_4": None, "second": None}
    # Without a database nobody knows what is frequent, and without VEP nobody knows which small variants are in the gene.
    assert found["S2"].by_id["hit_1"]["genes"][0]["other_calls"] == {"calls": 4, "not_frequent": None} and found["S3"].by_id["repeats/G5/1"]["genes"][0]["other_calls"] is None
    assert "Nobody knows which other calls are in the gene" in found["S3"].by_id["repeats/G5/1"]["genes"][0]["one_hit"]


OBO = """format-version: 1.2

[Term]
id: HP:0001250
name: Seizure
alt_id: HP:0002125

[Term]
id: HP:0000057
name: obsolete Clitoromegaly
is_obsolete: true
replaced_by: HP:0008665

[Term]
id: HP:0008665
name: Clitoral hypertrophy

[Term]
id: HP:0000999
name: obsolete Something
is_obsolete: true

[Term]
id: HP:0000111
name: A rare sign

[Typedef]
id: has_part
name: has part
"""
LINKS = """hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id
HP:0001250\tSeizure\t1\tG1\tOMIM:1
HP:0001250\tSeizure\t1\tG1\tOMIM:2
HP:0001250\tSeizure\t2\tG2\tOMIM:3
HP:0008665\tClitoral hypertrophy\t1\tG1\tOMIM:1
HP:0000007\tAutosomal recessive inheritance\t1\tG1\tOMIM:1
HP:0000006\tAutosomal dominant inheritance\t1\tG1\tOMIM:2
HP:0000005\tMode of inheritance\t1\tG1\tOMIM:1
"""
PANELS = "panel\tgene\nepilepsy 3.1\tG2\nepilepsy 3.1\tENSG_G3\nepilepsy 3.1\tG4\nepilepsy 3.1\tOLD_NAME\nepilepsy 3\tG1\n"
BUNDLE = {"hpo_terms": OBO, "hpo_genes": LINKS, "gene_panels": PANELS}


def referred(referral, tools=True, **changes):
    """Five genes with a missense variant in each of the first two, and with a variant that has no effect in the third one."""
    records = [record("chr1", number * 1000 + 500, name=f"in_G{number}") for number in (1, 2, 3)]
    lines = [{"id": f"in_G{number}", "transcripts": [effect(f"G{number}", "intron_variant" if number == 3 else "missense_variant")]} for number in (1, 2, 3)]
    return {"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 6), **changes), "tools": says("vep", lines, 3), "referral": referral}


def test_the_terms_and_the_panel_of_the_referral_count_and_what_they_cannot_do_is_told(rank):
    gaps = {"G4": {"small": "partly", "small_share": "0.4", "small_reasons": "module_not_assessed,low_quality", "copy_number": "no", "copy_number_share": "0", "copy_number_reasons": "not_judged"}}
    terms = ["HP:0002125", "HP:0000057", "HP:0000111", "HP:0000999", "HP:0009999"]
    _, found = rank(bundle=BUNDLE, S1=referred({"hpo_terms": terms, "gene_panel": "epilepsy 3.1"}, **gaps), S2=referred({}), S3=referred({"hpo_terms": ["HP:0000111"], "gene_panel": "epilepsy"}))
    result = found["S1"]
    # Two of the five terms can be used. G1 has both of them, and G2 has one, and is in the panel.
    assert result.order() == [("in_G2", 1, 8), ("in_G1", 2, 7)] and result.why("in_G2") == {"consequence": 3, "panel_gene": 3, "hpo_gene": 2} and result.why("in_G1") == {"consequence": 3, "hpo_gene": 4}
    gene = result.by_id["in_G1"]["genes"][0]
    assert (gene["in_panel"], gene["hpo_terms"], gene["inheritance"]) == (False, ["HP:0001250", "HP:0008665"], ["Autosomal dominant", "Autosomal recessive"])
    assert [(term["given"], term["used"], term["name"], term["genes"], bool(term["problem"])) for term in result.ranking["hpo_terms"]] == [
        ("HP:0002125", "HP:0001250", "Seizure", 2, False), ("HP:0000057", "HP:0008665", "Clitoral hypertrophy", 1, False), ("HP:0000111", None, "A rare sign", 0, True),
        ("HP:0000999", None, None, 0, True), ("HP:0009999", None, None, 0, True)]
    panel = result.ranking["gene_panel"]
    assert (panel["name"], panel["used"], panel["genes_not_found"]) == ("epilepsy 3.1", True, ["OLD_NAME"])
    assert [(gene["gene_name"], gene["candidates"], gene["looked_at"]) for gene in panel["genes"]] == [("G2", 1, True), ("G3", 0, True), ("G4", 0, False)]
    assert panel["genes"][2]["not_looked_at"] == [{"question": "small", "answered_share": 0.4, "reasons": ["module_not_assessed", "low_quality"]},
                                                  {"question": "copy_number", "answered_share": 0.0, "reasons": ["not_judged"]}]
    assert [entry["what"] for entry in result.ranking["not_used"] if entry["what"] in ("hpo_terms", "gene_panel")] == ["hpo_terms", "gene_panel"]
    # A referral with nothing in it, or with nothing that can be used, still has every candidate.
    for sample, what in (("S2", ["The referral has no HPO terms", "The referral names no gene panel"]), ("S3", ["HP:0000111: No gene has a known link", "has no panel with this name"])):
        result = found[sample]
        assert result.order() == [("in_G1", 1, 3), ("in_G2", 1, 3)] and result.by_id["in_G1"]["genes"][0]["hpo_terms"] is None and result.by_id["in_G1"]["genes"][0]["in_panel"] is None
        told = [entry["text"] for entry in result.ranking["not_used"] if entry["what"] in ("hpo_terms", "gene_panel")]
        assert len(told) == 2 and all(part in text for part, text in zip(what, told)), told


QUIET = {"non_coding_transcript_exon_variant": 2, "mature_miRNA_variant": 2, "5_prime_UTR_variant": 1, "3_prime_UTR_variant": 1}


def test_a_rare_change_of_an_rna_or_beside_the_coding_part_counts_only_in_a_gene_of_the_question(rank):
    """RNU4-2 makes an RNA and no protein, and is a common cause of a developmental disorder. A genome has too many such changes to show all of them."""
    exon = "non_coding_transcript_exon_variant"
    changes = {  # The gene, and what VEP says. G1 is linked to a term, G2 is in the panel, and G5 is neither.
        "rna_linked": ("G1", [exon]), "rna_in_panel": ("G2", ["mature_miRNA_variant"]), "rna_frequent": ("G2", [exon]), "rna_known": ("G2", [exon]), "rna_elsewhere": ("G5", [exon]),
        "rna_intron": ("G1", ["intron_variant", "non_coding_transcript_variant"]), "utr_in_panel": ("G4", ["5_prime_UTR_variant"]), "utr_elsewhere": ("G6", ["3_prime_UTR_variant"])}
    records = [record("chr1", int(gene[1:]) * 1000 + 100 * number, name=name) for number, (name, (gene, _)) in enumerate(changes.items(), start=1)] + [record("chr1", 4950, name="side_transcript")]
    said = {name: [effect(gene, *terms)] for name, (gene, terms) in changes.items()}
    # G4 has a protein, and one of its other transcripts has none. VEP uses the same word for that one.
    said["side_transcript"] = [effect("G4", "intron_variant"), effect("G4", exon, transcript="ENST_G4.9", choice=None)]
    lines = [{"id": entry[2], "transcripts": said[entry[2]]} for entry in sorted(records, key=lambda entry: entry[1])]
    seen = [{"id": "rna_frequent", "frequencies": [frequency("colorsdb_small_vcf", "found", 500, 2854)]},
            {"id": "rna_known", "frequencies": [frequency("colorsdb_small_vcf", "found", 500, 2854)], "clinvar": clinvar("Pathogenic")}]
    without_protein = {name: {"gene_type": "snRNA"} for name in ("G1", "G2", "G5")}
    sample = {"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 7), **without_protein),
              "tools": says("vep", lines, len(records)) | says("known_variants", sorted(seen, key=lambda line: [entry["id"] for entry in lines].index(line["id"])), len(records), unless_stated={}),
              "referral": {"hpo_terms": ["HP:0002125"], "gene_panel": "epilepsy 3.1"}}
    family = family_of(records, {"rna_linked": {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "absent"}})
    _, found = rank(bundle=BUNDLE, parameters=PARAMETERS | {"consequences": PARAMETERS["consequences"] | QUIET}, S1=sample, S2=sample | {"family": family}, S3=sample | {"referral": {}})
    result = found["S1"]
    assert result.why("rna_linked") == {"consequence": 2, "hpo_gene": 4} and result.why("rna_in_panel")["consequence"] == 2 and result.why("utr_in_panel") == {"consequence": 1, "panel_gene": 3}
    assert {*result.by_id} == {"rna_linked", "rna_in_panel", "rna_known", "utr_in_panel"} and "consequence" not in result.why("rna_known")
    # The family evidence adds four points. This ties the other RNA change, below the known pathogenic variant.
    assert found["S2"].why("rna_linked") == {"consequence": 2, "hpo_gene": 4, "new": 4}
    assert found["S2"].by_id["rna_linked"]["rank"] == found["S2"].by_id["rna_in_panel"]["rank"] == 2
    assert found["S2"].by_id["rna_known"]["rank"] == 1
    assert {*found["S3"].by_id} == {"rna_known"}
    # Whoever finds nothing has to know what stays out.
    assert any("gene without a protein" in text and "annotated.vcf.gz" in text for text in result.ranking["limitations"])


NAMES = """hgnc_id\tsymbol\tprev_symbol\tentrez_id\tensembl_gene_id
HGNC:1\tNEW_1\tG1\t1\tENSG_G1
HGNC:2\tG2\t"VERY_OLD|OLD_2"\t2\tENSG_G2
HGNC:3\tG3\tTWICE\t3\tENSG_G3
HGNC:4\tG4\tTWICE\t4\tENSG_G4
HGNC:9\tLOST\tOLD_LOST\t9\t
"""


def test_a_gene_is_found_by_its_id_and_by_an_earlier_name(rank):
    """The annotation, VEP, HPO, and the panel are of different dates. A gene that one of them names in another way must not lose its points in silence."""
    links = "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n" + "".join(f"HP:0001250\tSeizure\t{number}\t{name}\tOMIM:{number}\n" for number, name in ((1, "NEW_1"), (2, "G2"), (3, "NEWER_THAN_HGNC"), (9, "LOST"), (77, "NOWHERE")))
    panels = "panel\tgene\nP\tOLD_2\nP\tNEW_1\nP\tTWICE\nP\tENSG_G3.7\nP\tG5_PAR\n"
    records = [record("chr1", number * 1000 + 500, name=f"in_G{number}") for number in (1, 2, 3, 4)] + [record("chrX", 21_000, name="in_par"), record("chrX", 22_000, name="deep")]
    lines = [{"id": f"in_G{number}", "transcripts": [effect(f"G{number}", "missense_variant", version=2)]} for number in (1, 2, 3)]
    lines += [{"id": "in_G4", "transcripts": [effect("ELSEWHERE", "missense_variant")]}, {"id": "in_par", "transcripts": [effect("G5", "missense_variant")]}, {"id": "deep", "transcripts": [effect("OTHER", "intron_variant")]}]
    places = [("chr1", number * 1000, number * 1000 + 1000, f"G{number}") for number in (1, 2, 3, 4)] + [("chrX", 20_000, 30_000, "G5"), ("chrY", 20_000, 30_000, "G5")]
    genes = files.genes(places).replace("chrY\t20000\t30000\tENSG_G5.1\tG5", "chrY\t20000\t30000\tENSG_G5.1_PAR_Y\tG5")
    sample = {"vcf": files.callset(records), "findings": files.findings(), "genes": genes, "tools": says("vep", lines, 6), "referral": {"hpo_terms": ["HP:0001250"], "gene_panel": "P"}}
    _, found = rank(bundle={"hpo_genes": links, "gene_panels": panels, "gene_names": NAMES}, S1=sample)
    result = found["S1"]
    genes = {name: candidate["genes"][0] for name, candidate in result.by_id.items()}
    # The ID in the result is that of the annotation of the callset, whatever version VEP has.
    assert {name: (gene["gene_id"], gene["in_panel"], bool(gene["hpo_terms"]), bool(gene["looked_at"])) for name, gene in genes.items()} == {
        "in_G1": ("ENSG_G1.1", True, True, True), "in_G2": ("ENSG_G2.1", True, True, True), "in_G3": ("ENSG_G3.1", True, True, True), "in_G4": ("ENSG_ELSEWHERE.1", False, False, False),
        "in_par": ("ENSG_G5.1", False, False, True)}
    panel = result.ranking["gene_panel"]
    assert [(gene["given"], gene["gene_name"]) for gene in panel["genes"]] == [("NEW_1", "G1"), ("OLD_2", "G2"), ("ENSG_G3.7", "G3")] and panel["genes_not_found"] == ["G5_PAR", "TWICE"]
    term, = result.ranking["hpo_terms"]
    assert (term["genes"], term["genes_not_found"]) == (3, ["LOST", "NOWHERE"])
    assert result.ranking["genes_not_found"] == [{"gene_id": "ENSG_ELSEWHERE.1", "gene_name": "ELSEWHERE"}, {"gene_id": "ENSG_OTHER.1", "gene_name": "OTHER"}]
    told = {entry["what"]: entry["text"] for entry in result.ranking["not_used"] if entry["what"] != "tool" and entry["what"] != "database"}
    assert {*told} == {"hpo_terms", "gene_panel", "genes"} and "LOST, NOWHERE" in told["hpo_terms"] and "G5_PAR, TWICE" in told["gene_panel"] and "ELSEWHERE, OTHER" in told["genes"]


def test_the_opinions_of_the_other_tools_count_by_their_class_or_their_place(rank):
    records = [record("chr1", 1500, name="first"), record("chr1", 2500, name="far"), deletion("chr1", 3100, 3900, name="class_5"), deletion("chr1", 4100, 4900, name="class_1"), deletion("chr1", 5100, 5900, name="class_3"),
               record("chr1", 6500, name="deep")]
    vep = says("vep", [{"id": name, "transcripts": [effect(f"G{number}", term)]} for number, (name, term) in enumerate(
        {"first": "missense_variant", "far": "missense_variant", "class_5": "stop_gained", "class_1": "stop_gained", "class_3": "stop_gained", "deep": "intron_variant"}.items(), 1)], 6)

    def opinion(record, name, value, gene=None):
        return {"id": record, "statements": [{"name": name, "gene_name": gene, "value": value, "text": f"It says {value}."}]}

    exomiser = says("exomiser", [opinion("first", "place", 1, "G1"), opinion("far", "place", 11, "G2"), opinion("deep", "place", 10, "G6")], 6, reads_genotypes=True)
    annotsv = says("annotsv", [opinion("class_5", "acmg_class", 5), opinion("class_1", "acmg_class", 1), opinion("class_3", "acmg_class", 3)], 6,
                   [{"state": "not_given", "reason": "AnnotSV reads no small variants.", "class": "small", "records": 3, "ids": None}])
    svanna = says("svanna", [opinion("class_3", "place", 2)], 6)
    _, found = rank(S1={"vcf": files.callset(records), "findings": files.findings(), "genes": genes_of(*range(1, 7)), "tools": vep | exomiser | annotsv | svanna})
    result = found["S1"]
    assert result.order() == [("class_5", 1, 10), ("class_3", 2, 7), ("first", 3, 5), ("far", 4, 3), ("class_1", 4, 3), ("deep", 6, 2)]
    assert result.why("class_5") == {"consequence": 5, "annotsv_pathogenic": 5} and result.why("class_1") == {"consequence": 5, "annotsv_benign": -2}
    assert result.why("deep") == {"exomiser_top": 2} and result.why("class_3") == {"consequence": 5, "svanna_top": 2}
    tools = {entry["tool"]: entry for entry in result.by_id["first"]["tools"]}
    assert (tools["exomiser"]["genotype"], tools["exomiser"]["genotype_is_assumed"]) == ("0/1", False) and tools["annotsv"]["state"] == "not_given" and tools["annotsv"]["reason"] == "AnnotSV reads no small variants."


def test_a_wrong_result_of_a_tool_stops_the_ranking_and_the_job_log_names_nobody(rank):
    """A tool that answers about other records must not look like one that has nothing to say."""
    sample = referred({"hpo_terms": ["HP:0001250"], "gene_panel": "epilepsy 3.1"})
    line = {"id": "in_G9", "transcripts": [effect("G1", "stop_gained")]}
    turned = [{"id": name, "transcripts": [effect("G1", "stop_gained")]} for name in ("in_G2", "in_G1")]
    records = [record("chr1", number * 1000 + 500, name=f"in_G{number}") for number in (1, 2, 3)]
    others = {"family": family_of(records[:2], {})}, {"family": family_of([*records, record("chr1", 9000, name="in_G9")], {})}, {"family": family_of([records[0], record("chr1", 2400, name="in_G9"), records[2]], {})}
    broken = LINKS.replace("hpo_id\thpo_name", "gene\tterm")
    for change, bundle, reason in (({"tools": says("vep", [line], 3)}, BUNDLE, "The result of vep has records that the callset does not have, or has them in another order"),
                                   ({"tools": says("vep", turned, 3)}, BUNDLE, "The result of vep has records"),
                                   *((other, BUNDLE, "The result about the parents has other records than the callset") for other in others),
                                   ({"vcf": sample["vcf"][:-28]}, BUNDLE, "integrated.vcf.gz is incomplete: it has no end marker"),
                                   ({"referral": {"hpo_terms": 7}}, BUNDLE, "A file could not be read. The messages are in rank.log"),
                                   ({}, BUNDLE | {"hpo_genes": broken}, "phenotype_to_genes.txt has other columns than expected")):
        run = rank(wait=False, bundle=bundle, S1=sample | change)
        with pytest.raises(AssertionError):
            run.wait()
        log = run.failure_logs()
        assert reason in log and not any(name in log for name in ("in_G", "HP:0", "epilepsy", "Seizure")), log
        assert not (run.results / "S1/candidates.jsonl").exists()


def test_other_users_can_read_neither_the_files_nor_the_referral_in_the_command(rank):
    run, _ = rank(bundle=BUNDLE, S1=referred({"hpo_terms": ["HP:0001250"], "gene_panel": "epilepsy 3.1"}))
    assert {secret: files.open_to_others(run, secret) for secret in ("HP:0001250", "epilepsy", "in_G1")} == {"HP:0001250": [], "epilepsy": [], "in_G1": []}
    commands = [path.read_text() for path in run.path.glob(".gwf*/**/*") if path.is_file() and b"\0" not in path.read_bytes()[:1000] and "rank.log" in path.read_text()]
    assert commands and not any(text in command for command in commands for text in ("HP:0001250", "epilepsy", "in_G1"))


def family_of(records, says, state="compared"):
    """The two files of the family result that the ranking reads. Unless `says` has another answer for a record, both parents have it, and nobody knows on which copy it is."""
    order = [*CONTIGS]
    rows = [(contig, position, name, ref, alt, tier, info["CLASS"], info["ZYGOSITY"], {"ORIGIN": "inherited", "MOTHER": "some_copies", "FATHER": "some_copies"} | says.get(name, {}))
            for contig, position, name, ref, alt, _, tier, info, *_ in sorted(records, key=lambda record: (order.index(record[0]), record[1]))]
    content = family_files(state, records=rows, joint=[])
    return {name: json.loads(content[name]) if name == "family.json" else content[name] for name in ("family.json", "origins.vcf.gz") if name in content}


def copy_of(parent, by="genotypes"):
    return {"COPY": parent, "COPY_BY": by}


def test_the_parents_say_what_the_reads_leave_open_and_both_are_shown(rank):
    pairs = {  # The genotype with its phase set, and the parent who gave the copy
        "G1": [("a1", "0|1:900", "mother"), ("a2", "1|0:1150", "father")], "G2": [("b1", "0|1:900", "mother"), ("b2", "1|0:2150", "mother")],
        "G3": [("c1", "0|1:900", None), ("c2", "0/1", "father")], "G4": [("d1", "0|1:900", "mother"), ("d2", "1|0:900", "mother")], "G5": [("e1", "0|1:900", "mother"), ("e2", "1|0:900", "father")]}
    records = [record("chr1", int(gene[1:]) * 1000 + 100 * place, name=name, genotype=genotype) for gene, pair in pairs.items() for place, (name, genotype, _) in enumerate(pair, 1)]
    records += [deletion("chr1", 6100, 6900, name="f_del"), record("chr1", 6500, name="f_in", genotype="1/1", zygosity="hemizygous", IN_DELETION="f_del"), record("chr1", 7100, name="g1")]
    copies = {name: parent for pair in pairs.values() for name, _, parent in pair} | {"f_del": "father", "f_in": "mother", "g1": "mother"}
    genes = {name: gene for gene, pair in pairs.items() for name, _, _ in pair} | {"f_del": "G6", "f_in": "G6", "g1": "G7"}
    lines = [{"id": name, "transcripts": [effect(gene, "missense_variant", protein="7" if gene in ("G1", "G2") else None)]} for name, gene in genes.items()]
    repeat = module("repeats", "G7", ("pathogenic_motif", "It is long."), genes=["G7"], regions=[("chr1", 7500, 7600)])
    alone = {"vcf": files.callset(records), "findings": files.findings(repeat), "genes": genes_of(*range(1, 8)), "tools": says("vep", lines, len(records))}
    answers = {name: copy_of(parent) for name, parent in copies.items() if parent}
    states = {"S1": "compared", "S3": "withheld", "S4": "not_compared"}
    _, found = rank(S2=alone, **{sample: alone | {"family": family_of(records, answers, state)} for sample, state in states.items()})

    def partners(sample):
        return {name: [(partner["phase"], partner["reads_say"], partner["parents_say"]) for partner in candidate["genes"][0]["partners"]] for name, candidate in found[sample].by_id.items()}

    expected = {"a": ("other_copy", "unknown", "other_copy"), "b": ("same_copy", "unknown", "same_copy"), "c": ("unknown", "unknown", "unknown"), "d": ("unknown", "other_copy", "same_copy"),
                "e": ("other_copy", "other_copy", "other_copy")}
    expected = {f"{name}{number}": [says] for name, says in expected.items() for number in (1, 2)} | {
        "f_del": [("other_copy", "other_copy", "other_copy")], "f_in": [("other_copy", "other_copy", "other_copy")], "g1": [("unknown", "unknown", "unknown")], "repeats/G7/1": [("unknown", "unknown", "unknown")]}
    assert partners("S1") == expected
    text = {name: found["S1"].by_id[name]["genes"][0]["partners"][0]["text"] for name in ("a1", "b1", "c1", "d1")}
    assert text == {
        "a1": "They are in different phase sets, 900 and 1150. By the parents, a1 is on the copy from the mother, and a2 is on the copy from the father.",
        "b1": "They are in different phase sets, 900 and 2150. By the parents, b1 is on the copy from the mother, and b2 is on the copy from the mother.", "c1": "c2 has no phase.",
        "d1": "The reads and the parents contradict each other. Both are in the phase set 900, as 0|1 and 1|0. By the parents, d1 is on the copy from the mother, and d2 is on the copy from the mother."}
    # Whoever says that there is a second hit is named as the source.
    reasons = {name: {reason["rule"]: reason["source"] for reason in found["S1"].by_id[name]["reasons"] if "copy" in reason["rule"]} for name in ("a1", "b1", "c1", "d1", "e1")}
    assert reasons == {"a1": {"other_copy": "inheritance"}, "b1": {}, "c1": {"maybe_other_copy": "integration"}, "d1": {"maybe_other_copy": "integration"}, "e1": {"other_copy": "integration"}}
    # Two changes of one codon on different copies have no effect together.
    codons = {name: [(entry["id"], entry["phase"], entry["parents_say"]) for entry in found["S1"].by_id[name]["genes"][0]["same_codon"]] for name in ("a1", "b1")}
    assert codons == {"a1": [], "b1": [("b2", "same_copy", "same_copy")]}

    # Without the parents, only the reads speak. A result that the laboratory withholds looks like that of a sample whose parents were not compared.
    assert partners("S2") == {name: [(reads, reads, None)] for name, [(_, reads, _)] in expected.items()}
    for sample in ("S3", "S4"):
        assert found[sample].candidates == found["S2"].candidates and found[sample].records == found["S2"].records
    without = {sample: found[sample].ranking | {"not_used": [entry for entry in found[sample].ranking["not_used"] if entry["what"] != "parents"], "sample": None} for sample in ("S2", "S3", "S4")}
    assert without["S2"] == without["S3"] == without["S4"]
    told = {sample: [entry["text"] for entry in found[sample].ranking["not_used"] if entry["what"] == "parents"] for sample in found}
    assert told == {"S1": [], "S2": [], "S3": ["The comparison is not shown, because the laboratory has to settle a question about the samples first."],
                    "S4": ["A quality gate stopped the sample of the mother. The family has no father in the run manifest."]}


def test_a_variant_that_can_be_new_has_points_and_never_becomes_a_candidate_for_that_alone(rank):
    answers = {
        "new": {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "absent", "MOTHER_READS": "0,20,1", "FATHER_READS": "0,1,0", "PARENT_NOTES": "mother/deletion"} | copy_of("father", "reads"),
        "maybe": {"ORIGIN": "maybe_parent", "MOTHER": "reads", "FATHER": "absent", "MOTHER_READS": "1,20,0", "FATHER_READS": "0,18,0"},
        "nobody": {"ORIGIN": "not_known", "MOTHER": "not_known", "FATHER": "absent"}, "deep": {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "absent"},
        "on_X": {"ORIGIN": "new", "MOTHER": "absent", "FATHER": "no_copy"} | copy_of("mother", "karyotype")}
    records = [record("chr1", number * 1000 + 500, name=name) for number, name in enumerate(("new", "maybe", "nobody", "deep"), 1)] + [record("chrX", 25_000, name="on_X", genotype="1", zygosity="hemizygous", copies="1")]
    lines = [{"id": name, "transcripts": [effect(gene, "intron_variant" if name == "deep" else "missense_variant")]} for name, gene in (("new", "G1"), ("maybe", "G2"), ("nobody", "G3"), ("deep", "G4"), ("on_X", "GX"))]
    sample = {"vcf": files.callset(records), "findings": files.findings(module("homozygosity", "chr1", ("same_copies", "Both copies are the same."))), "genes": genes_of(1, 2, 3, 4), "tools": says("vep", lines, 5)}
    family = family_of(records, answers)
    one_parent = json.loads(json.dumps(family["family.json"]))
    one_parent["parents"][1] |= {"compared": False, "consent": None, "reason": {"cause": "closed", "text": "The sample of the father is closed in the run manifest, so it was not compared."}}
    _, found = rank(S1=sample | {"family": family}, S2=sample | {"family": family | {"family.json": one_parent}}, S3=sample)
    result = found["S1"]
    assert result.why("new") == {"consequence": 3, "new": 4} and result.why("on_X") == {"consequence": 3, "every_copy": 2, "new": 4} and result.why("maybe") == result.why("nobody") == {"consequence": 3}
    assert result.records["deep"]["NOT_RANKED"] == "no_effect"
    texts = {name: (reason["source"], reason["text"]) for name in ("new", "on_X") for reason in result.by_id[name]["reasons"] if reason["rule"] == "new"}
    assert texts == {
        "new": ("inheritance", "It can be new: the mother has 20 reads like the reference and none that shows it, and the father has 1 read like the reference and none that shows it. This is no proof"),
        "on_X": ("inheritance", "It can be new: the mother does not have it, and the father gives no copy of this place. This is no proof")}
    assert result.by_id["new"]["parents"] == {"origin": "new", "mother": "absent", "father": "absent", "notes": ["mother/deletion"], "copy": "father", "copy_by": "reads"}
    assert result.by_id["nobody"]["parents"] == {"origin": "not_known", "mother": "not_known", "father": "absent", "notes": [], "copy": None, "copy_by": None}
    assert result.by_id["homozygosity/chr1/1"]["parents"] is None and all(candidate["parents"] is None for candidate in found["S3"].candidates)
    # Whoever reads this has to know what the comparison cannot tell, and which parent is missing.
    assert result.ranking["parents"] == {"compared": ["mother", "father"], "limitations": family["family.json"]["limitations"]} and found["S3"].ranking["parents"] is None
    assert found["S2"].ranking["parents"]["compared"] == ["mother"]
    assert [entry["text"] for entry in found["S2"].ranking["not_used"] if entry["what"] == "parents"] == ["The sample of the father is closed in the run manifest, so it was not compared."]
    assert {sample: any("does not know the parents" in text for text in found[sample].ranking["limitations"]) for sample in found} == {"S1": False, "S2": False, "S3": True}
