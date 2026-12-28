"""Run the pipeline with the real science profile, on invented samples: from `validate` to the callers.

The tools are the real ones, except for DeepVariant, whose image is too large.
"""

import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

import pytest
import synthetic_reads
from containers import recording
from gwflow_ont_science_profile import provisional_values
from gwflow_ont_targeted_modules import MODULES
from in_image import in_image
from review_documents import SIGNATURES, Page
from synthetic_sample import MALE, Genome, Person, delivery

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
FIXTURE = json.loads((Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json").read_text())
IMAGES = {"align": "minimap2", "read_qc": "read-qc", "contamination": "verifybamid2", "depth": "mosdepth",
          "karyotype": "karyotype", "verdict": "quality-gate", "gate": "quality-gate"}
SV_IMAGES = {"sniffles2": "sniffles2", "cutesv": "cutesv", "svpg": "svpg", "consensus": "sv-consensus"}
CNV_IMAGES = {"qdnaseq": "qdnaseq", "cnvpytor": "cnvpytor", "merge": "cnv-merge"}
CALL_IMAGES = {"counts": "call-qc", "verdict": "quality-gate", "gate": "quality-gate"}
BACKBONE_IMAGES = {"merge": "aardvark", "tiers": "support-tiers", "windows": "graph-genotype", "graph": "graph-genotype", "resolve": "support-tiers",
                   "verdict": "quality-gate"}
MODULE_IMAGES = {child: child for child in ("locityper", "parakit", "mitoscope", "homozygosity", "repeats", "severus", "modkit", "unassessed")}
# The science profile switches the other three off, so their images are not needed.
ANNOTATION_IMAGES = {"vep": "vep", "known_variants": "known-variants", "candidate_ranking": "candidate-ranking"}
STAGE_IMAGES = {"intake": "read-intake", "longcalld": "longcalld", "phase": "longphase", "haplotag": "longphase", "integration": "integration", "review": "clinical-report", "report": "clinical-report"}
GENOME = Genome.invent(3, length=20000, spacing=300)
# The reads of a good sample, of one with a finding, and of one whose reads do not fit the reference. The depth is that of each copy.
# The first sample has only 10x, because the pipeline sets no minimum.
SAMPLES = {"S1": Person(GENOME, "a", MALE).reads(depth=5, length=8000),
           "S2": Person(GENOME, "b", MALE | {"chr21": 3}).reads(depth=16, length=8000),
           "S3": Person(Genome.invent(4, length=20000), "c", MALE).reads(depth=2, length=8000)}


def sha256(content):
    return hashlib.sha256(content).hexdigest()


def write_bundle(directory, runtime_image):
    """A reference bundle with files for every check of the gate, and for every caller but QDNAseq. It has none for Locityper, Parakit, MitoScope, the repeats, and modkit, and no database for the annotation."""
    files = {"fasta": ("genome.fa", GENOME.fasta()), "fai": ("genome.fa.fai", GENOME.fai()),
             "depth_regions": ("windows.bed", GENOME.windows(8000, 12000, 1000)), "par_regions": ("par.bed", "chrX\t0\t1000\nchrY\t0\t1000\n"),
             "tandem_repeats_bed": ("repeats.bed", "chr1\t5000\t5100\n"), "minigraph_gfa": ("graph.gfa", GENOME.graph())} | {
        f"contamination_{suffix.lower()}": (f"panel.{suffix}", text) for suffix, text in GENOME.panel().items()}
    for name, text in files.values():
        (directory / name).write_text(text)
    (directory / "genes.gff3.gz").write_bytes(gzip.compress(genes().encode()))
    in_image(runtime_image("gwflow-ont-minimap2"), directory, "minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    (directory / "pangenome.gfa").write_text(GENOME.pangenome())
    in_image(runtime_image("gwflow-ont-graph-genotype"), directory, """{ vg gbwt --gbz-format --graph-name pangenome.gbz --gfa-input pangenome.gfa
vg autoindex --threads 2 --workflow lr-giraffe --gbz pangenome.gbz --prefix pangenome
vg chunk --threads 1 --xg-name pangenome.gbz --gbz --prefix part
for part in part_*.gbz; do
    chromosome=$(vg paths --list --sample GRCh38 --xg "$part" | cut -d'#' -f3 | cut -d'[' -f1)
    mv "$part" "graph.$chromosome.gbz"
done; } 2> /dev/null""")
    paths = {name: path for name, (path, _) in files.items()} | {
        "minimap2_index": "genome.mmi", "vg_graph": "pangenome.gbz", "vg_distances": "pangenome.dist", "vg_minimizers": "pangenome.longread.withzip.min",
        "vg_zipcodes": "pangenome.longread.zipcodes", "genes_gff3": "genes.gff3.gz"}
    paths.update({f"vg_graph_{name}": f"graph.{name}.gbz" for name, _ in GENOME.lengths})
    origin = {name: {"built_by": FIXTURE["files"][name]["built_by"]} if name == "minimap2_index" else
              {"source": FIXTURE["files"]["fasta"]["source"]} for name in paths}
    entries = {name: {"path": path, "size": (directory / path).stat().st_size, "sha256": sha256((directory / path).read_bytes())} | origin[name]
               for name, path in paths.items()}
    (directory / "bundle.json").write_text(json.dumps(FIXTURE | {"files": entries}))


def genes():
    """One gene in the middle of each chromosome, with the name of its chromosome. Its only transcript codes for a protein from the first base to the last one but one."""
    lines = ["##gff-version 3"]
    for name, _ in GENOME.lengths:
        gene, transcript = f"gene_id={name};gene_type=protein_coding;gene_name={name}", f"transcript_id=T{name};transcript_type=protein_coding;protein_id=P{name};tag=basic,Ensembl_canonical"
        lines += [f"{name}\tinvented\t{kind}\t5001\t{end}\t.\t+\t{phase}\t{identity};{gene}" for kind, end, phase, identity in (
            ("gene", 15000, ".", f"ID={name}"), ("transcript", 15000, ".", f"ID=T{name};Parent={name};{transcript}"), ("exon", 15000, ".", f"ID=E{name};Parent=T{name};{transcript}"),
            ("CDS", 14999, "0", f"ID=C{name};Parent=T{name};{transcript}"))]
    return "".join(f"{line}\n" for line in lines)


@pytest.fixture
def start(run_directory, runtime_image, stand_in, tmp_path):
    """Run the pipeline on some of the samples, after `validate` accepted them. The arguments of the containers are in `run.containers`."""
    def start(*keys):
        run = prepare(keys, run_directory, runtime_image, stand_in, tmp_path)
        run.run()
        return run
    return start


def prepare(keys, run_directory, runtime_image, stand_in, tmp_path):
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    write_bundle(bundle, runtime_image)
    files, samples = {}, []
    for key in keys:
        number = int(key[1:])
        delivered, _ = delivery(SAMPLES[key], run=number, laboratory_id=f"LAB-{number}")
        files[f"reads/{key}.bam"] = delivered
        samples.append({
            "key": key, "sample_id": f"LAB-{number}",
            "referral": {"specimen_type": "blood", "hpo_terms": [], "gene_panel": None,
                         "consent": dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], False)},
            "runs": [{"key": "R1", "run_id": synthetic_reads.run_id(number), "sequencer_software": "MinKNOW 25.09.16",
                      "basecall_model": synthetic_reads.MODEL, "modified_base_model": synthetic_reads.MODIFIED,
                      "files": [{"path": f"reads/{key}.bam", "format": "uBAM", "sha256": sha256(delivered)}]}]})
    # The example is for full-size samples, and more than the local workers of a test have.
    site = (EXAMPLE / "site.toml").read_text()
    for pattern, small in ((r"^bundle = .*$", f'bundle = "{bundle}/bundle.json"'), (r"^(map_|methylation_|)cores = .*$", r"\1cores = 1"),
                           (r"^(map_|methylation_|small_|)memory = .*$", r'\1memory = "700m"')):
        site = re.sub(pattern, small, site, flags=re.MULTILINE)
    deepvariant, needed = stand_in("gwflow-ont-deepvariant")
    site += f'\n[images]\ndeepvariant = "{deepvariant}"\n'
    for heading, names in {"": STAGE_IMAGES, "[images.align]\n": IMAGES, "[images.sv]\n": SV_IMAGES, "[images.cnv]\n": CNV_IMAGES,
                           "[images.calls]\n": CALL_IMAGES, "[images.backbone]\n": BACKBONE_IMAGES, "[images.modules]\n": MODULE_IMAGES,
                           "[images.annotation]\n": ANNOTATION_IMAGES}.items():
        site += heading + "".join(f'{child} = "{runtime_image(f"gwflow-ont-{name}")}"\n' for child, name in names.items())
    path, containers = recording(tmp_path)
    run = run_directory(EXAMPLE, env={"PATH": path} | needed, cores=3, memory="3g",
                        files=files | {"site.toml": site, "delivery.json": {"schema_version": 1, "samples": samples}})
    run.command("gwflow-ont-production", "validate", "delivery.json", "--bundle", bundle / "bundle.json")
    run.containers = containers
    return run


# Each test plans two samples, because gwflow checks everything before a Task again for each command and each job, so a longer plan is far slower.
def test_a_sample_without_a_finding_is_called_beside_one_that_stops(start):
    run = start("S1", "S3")
    assert_the_third_sample_stops(run)
    assert_the_sample_is_called(run, "S1", outcome="pass")
    run.wait("review__S1.A3", timeout=300)
    assert not (run.results / "S1/A3/report").exists()
    assert_no_sample_id_is_readable(run)


def test_a_flagged_sample_gets_its_report_after_two_signatures(start):
    run = start("S2", "S3")
    assert_the_third_sample_stops(run)
    verdict = assert_the_sample_is_called(run, "S2", outcome="flag")
    assert [check["metric"] for check in verdict["checks"] if check["outcome"] != "pass"] == ["karyotype"]

    # The third chr21 fits no phase of two copies.
    phased = records(run.results / "S2/A3/phase/phased.vcf.gz")
    assert {fields(record)["UNPHASED"] for record in phased if record[0] == "chr21" and record[6] == "PASS" and genotype(record)["GT"] == "0/1"} == {"copies"}
    # One other base on one copy, that DeepVariant and longcallD both found. The entry for the review record is written by hand, because it can be no candidate.
    confirmed = next(record for record in records(run.results / "S2/A3/integration/integrated.vcf.gz")
                     if fields(record).get("ERROR_MODES") == "pileup,phased_consensus" and "|" in genotype(record)["GT"] and record[6] == "PASS" and len(record[3]) == len(record[4]) == 1)
    chromosome, position, name, reference, alternative = confirmed[:5]
    position = int(position)
    report = report_after_two_signatures(run, "S2", closed="S3", variant={
        "id": name, "chromosome": chromosome, "position": position, "end": position, "mate": None, "type": None, "duplicated": None, "length": 1, "reference": reference, "alternative": alternative,
        "decision": "report", "comment": "Chosen by the test.", "about_question": True, "name_parents": None}, findings=[{
        "id": "karyotype", "summary": "The depth of the reads fits the karyotype 47,XY,+21.", "decision": "report", "comment": "It explains the symptoms.", "about_question": True, "name_parents": None}])
    assert report.title == "Not validated for clinical use. Report on sample LAB-2" and "Nothing here explains a symptom." in report.sections["Question and answer"]
    card, = (text for text in report.text_of("div") if text.partition("\n")[0].endswith(f"{chromosome}:{position:,}"))
    for text in ("Chosen by the test.", f"{reference} > {alternative}", "(heterozygous)", "PASS: at least two independent kinds of evidence"):
        assert text in card, (text, card)
    assert all("Not validated for clinical use" in text for text in report.sections.values()), report.sections.keys()
    for section, texts in {
            "Question and answer": ("does not verify the identity of the sample", "The laboratory has set no minimum", "Not everything ran."),
            "What was found": ("The laboratory has not validated this pipeline for any kind of result yet.", "The depth of the reads fits the karyotype 47,XY,+21.", "It explains the symptoms."),
            "What was not looked at, and what can be missed": (
                "The referral names no gene panel", "The reference bundle has no mitoscope_fasta.", "The reference bundle has no strchive_loci.", "The license of modkit allows its use for research only.",
                "SMN1 and SMN2", "The check of ti tv ratio was not assessed.", "Where a sample has only one copy of a chromosome", "The caller “qdnaseq”", "The tool “annotsv”"),
            "Quality of the sample": ("Checks after the variant calling", "sets no minimum depth", "These checks use provisional limits")}.items():
        for text in texts:
            assert text in report.sections[section], (section, text)
    assert not (run.results / "S3/A3/report").exists()
    assert_only_settings_in_use_are_listed(report, planned=run.plan())
    assert_no_sample_id_is_readable(run)


def read_verdict(run, key, stage="."):
    return json.loads((run.results / f"{key}/A3" / stage / "verdict/verdict.json").read_text())


def assert_the_third_sample_stops(run):
    """Its reads do not fit the reference. Nothing after the first gate runs for it."""
    with pytest.raises(AssertionError, match="QUALITY STOP: Sample S3 did not pass the alignment gate"):
        run.wait("align__S3.A3", timeout=300)
    verdict = read_verdict(run, "S3")
    assert verdict["outcome"] == "stop"
    assert [check["metric"] for check in verdict["checks"] if check["outcome"] == "stop"] == ["aligned_reads"]


def assert_the_sample_is_called(run, key, outcome):
    """Every caller of a usable sample has a result, and the merged callset holds all of them. The stopped sample has none, and does not get in the way."""
    run.wait(f"annotation__{key}.A3", timeout=900)
    results = run.results / f"{key}/A3"
    verdict = read_verdict(run, key)
    assert verdict["outcome"] == outcome
    # A sample without a flag must not look as if its identity had been checked.
    assert all("does not verify the identity of the sample" in " ".join(judged["limitations"]) for judged in (verdict, read_verdict(run, "S3")))

    # The people have too few variants for a ratio. The second gate says so, and stops nobody for it.
    judged = read_verdict(run, key, "calls")
    outcomes = {check["metric"]: check["outcome"] for check in judged["checks"]}
    assert (judged["outcome"], judged["gate"], outcomes) == ("flag", "variant calling", {
        "snvs": "pass", "autosomes_without_snvs": "pass", "longcalld_autosomes_without_snvs": "pass",
        "ti_tv_ratio": "not_assessed", "het_hom_ratio": "not_assessed", "chrx_difference_from_karyotype": "not_assessed"}), judged

    for name in ("deepvariant/calls.vcf.gz", "longcalld/small.vcf.gz"):
        calls = gzip.decompress((results / name).read_bytes()).decode().splitlines()
        assert f"\tFORMAT\t{key}" in next(line for line in calls if line.startswith("#CHROM")) and not calls[-1].startswith("#")

    # The people have no structural variants. Every caller must say so with a valid callset, and the consensus must work with four of them.
    for path in ("sniffles2/sv.vcf.gz", "cutesv/sv.vcf.gz", "svpg/sv.vcf.gz", "consensus/consensus.vcf.gz"):
        *_, last = gzip.decompress((results / "sv" / path).read_bytes()).decode().splitlines()
        assert last.startswith("#CHROM") and last.endswith(f"\tFORMAT\t{key}"), (path, last)

    # The bundle has no bins for QDNAseq, and the invented chromosomes are shorter than a few bins.
    callset = json.loads((results / "cnv/merge/cnvs.json").read_text())
    assert [entry["caller"] for entry in callset["not_assessed"]] == ["qdnaseq", "spectre"] and callset["cnvs"] == [], callset
    assert [(region["chromosome"], region["expected_copies"]) for region in callset["regions"]] == [("chrX", 2), ("chrX", 1), ("chrY", 1)], callset

    assert_every_call_is_in_the_merged_callset(results)
    # The graph has all chromosomes, and the people have few calls.
    judged = read_verdict(run, key, "backbone")
    assert (judged["gate"], judged["outcome"], len(judged["checks"])) == ("second look", "pass", 2), judged
    assert "No local assembly" in judged["limitations"][0]

    assert_the_merged_callset_is_phased(results)
    assert_every_module_has_a_result(results, key)
    assert_the_last_callset_has_everything(results, key)
    assert_the_candidates_are_ranked(results, key)
    for stage in ("calls", "deepvariant", "longcalld", "sv", "cnv", "backbone", "phase", "haplotag", "modules", "integration", "annotation"):
        assert not (run.results / "S3/A3" / stage).exists(), stage
    return verdict


def assert_no_sample_id_is_readable(run):
    """The sample IDs are in no argument, and in no file that every user can read, such as a job log."""
    arguments = run.containers.read_text()
    assert "minimap2 " in arguments and "LAB-" not in arguments
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
                if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    assert any(path.is_relative_to(run.path / ".gwf/logs") for path in readable)
    assert not [path for path in readable if b"LAB-" in path.read_bytes()]


def records(path):
    return [line.split("\t") for line in gzip.decompress(path.read_bytes()).decode().splitlines() if not line.startswith("#")]


def fields(record):
    return dict(field.partition("=")[::2] for field in record[7].split(";"))


def genotype(record):
    return dict(zip(record[8].split(":"), record[9].split(":")))


def assert_the_merged_callset_is_phased(results):
    """The phased callset is the merged one. A variant on one of two copies is in a phase block, or says why not. The reads have the haplotypes of the blocks."""
    phased = records(results / "phase/phased.vcf.gz")
    assert [record[:7] for record in phased] == [record[:7] for record in records(results / "backbone/resolve/backbone.vcf.gz")]
    blocks = set()
    for record in phased:
        call = genotype(record)
        assert ("|" in call["GT"]) == (call["PS"] != "."), record
        assert "|" in call["GT"] or call["GT"] != "0/1" or "UNPHASED" in fields(record), record
        blocks.add((record[0], call["PS"]))
    assert len({name for name, block in blocks if block != "."}) > 11, "The reads of most of the 22 autosomes cover several variants"

    with (results / "phase/genes.tsv").open() as lines:
        states = {gene["gene_name"]: gene["state"] for gene in csv.DictReader(lines, delimiter="\t")}
    assert states.keys() == {name for name, _ in GENOME.lengths} and {states["chrX"], states["chrY"]} == {"not_two_copies"}
    assert {"complete", "partial"} & set(states.values()), states
    alignments = json.loads((results / "haplotag/metrics.json").read_text())["alignments"]
    assert alignments["tagged"] > alignments["untagged"] > 0, "Only the reads of chrX, chrY, and a third copy have no variant with a phase"


def assert_every_module_has_a_result(results, key):
    """Homozygosity runs, but the invented chromosomes have too few variants to judge. Severus uses only the middle of these short chromosomes, where the first sample has too few reads.

    Locityper, Parakit, MitoScope, and the repeats lack their files, and modkit is off.
    """
    documents = [json.loads((results / "modules" / path).read_text())
                 for path in ("homozygosity/result.json", "severus/result.json",
                              *(f"unassessed/{name}.json" for name in ("locityper", "parakit", "mitoscope", "repeats", "modkit", "never_assessed")))]
    causes = {document["module"]: {(locus["not_assessed"] or {}).get("cause") for locus in document["loci"]} for document in documents}
    off = dict.fromkeys(("locityper", "parakit", "mitoscope", "repeats", "modkit"), {"switched_off"})
    severus = {"S1": {"gate_failed"}, "S2": {None}}[key]
    assert causes == off | {"homozygosity": {"gate_failed"}, "severus": severus, "never_assessed": {"always"}}, causes
    assert {document["sample"] for document in documents} == {key}


def assert_the_last_callset_has_everything(results, key):
    """The integrated callset has every variant with the number of copies of its chromosome, and the table of the genes has every gene. The integration can only lower a tier."""
    found = records(results / "integration/integrated.vcf.gz")
    before = {record[2]: record for path in ("phase/phased.vcf.gz", "backbone/resolve/mosaic.vcf.gz") for record in records(results / path)}
    only_in_modules = {record[2] for record in found if fields(record).get("WHY_CHECK") == "module_only"}
    assert {record[2] for record in found} == before.keys() | only_in_modules and len(found) == len(before) + len(only_in_modules)
    copies = {"chrX": "1", "chrY": "1"} | ({"chr21": "3"} if key == "S2" else {})
    for record in found:
        info, call = fields(record), genotype(record)
        assert record[2] in only_in_modules or record[6] == before[record[2]][6] or record[6] == "check", record
        assert (record[6] == "PASS") == ("WHY_CHECK" not in info) and "not_validated" in info["CONFIRM"].split(","), record
        shared = record[0] in ("chrX", "chrY") and int(record[1]) <= 1000  # The part that these two have in common
        if record[0] in copies and not shared:
            assert info["EXPECTED_COPIES"] == copies[record[0]] and call.get("PS", ".") == ".", record
            assert record[6] != "PASS" or len(call["GT"].split("/")) == int(copies[record[0]]), record
        else:
            assert info["EXPECTED_COPIES"] == "2", record
    if key == "S2":
        assert {genotype(record)["GT"] for record in found if record[0] == "chr21" and record[6] == "PASS"} >= {"0/1/."}
    findings = json.loads((results / "integration/findings.json").read_text())
    assert {module["module"] for module in findings["modules"]} == {*MODULES, "never_assessed"} and [entry["caller"] for entry in findings["callers_not_run"]] == ["qdnaseq", "spectre"]
    with (results / "integration/genes.tsv").open() as lines:
        looked_at = {gene["gene_name"]: gene for gene in csv.DictReader(lines, delimiter="\t")}
    assert looked_at.keys() == {name for name, _ in GENOME.lengths} and all(gene["copies"] == copies.get(name, "2") for name, gene in looked_at.items()), looked_at
    # The only caller of copy-number variants with its files judges chrX and chrY alone, because the invented chromosomes are short.
    assert looked_at["chr1"]["copy_number"] == "no" and looked_at["chr1"]["copy_number_reasons"] == "not_judged", looked_at["chr1"]


def assert_the_candidates_are_ranked(results, key):
    """Every record of the last callset is a candidate, or says why it is none. The result names what the ranking could not use."""
    ranking = json.loads((results / "annotation/candidate_ranking/ranking.json").read_text())
    candidates = [json.loads(line) for line in (results / "annotation/candidate_ranking/candidates.jsonl").read_text().splitlines()]
    annotated = records(results / "annotation/candidate_ranking/annotated.vcf.gz")
    integrated = records(results / "integration/integrated.vcf.gz")
    assert [record[:7] for record in annotated] == [record[:7] for record in integrated] and ranking["records"] == len(integrated)
    assert {record[2] for record in annotated if "NOT_RANKED" not in fields(record)} == {candidate["id"] for candidate in candidates if candidate["kind"] == "variant"}
    assert ranking["sample"] == key and [candidate["points"] for candidate in candidates] == sorted((candidate["points"] for candidate in candidates), reverse=True)
    # The coding sequence is random, so most variants in the middle of a chromosome change an amino acid.
    said = {reason["rule"] for candidate in candidates for reason in candidate["reasons"]}
    assert "consequence" in said and not said & {"never_seen", "frequent", "panel_gene", "hpo_gene"}, said
    tools = {tool["tool"]: tool["why_not"] for tool in ranking["tools"]}
    assert tools["vep"] is None and tools["known_variants"].startswith("The reference bundle has none of the collections of variants")
    assert all(tools[tool].startswith("The science profile of this pipeline switches this tool off.") for tool in ("annotsv", "exomiser", "svanna")), tools
    # The result has the version of each file that a tool used, from the reference bundle.
    version = FIXTURE["files"]["fasta"]["source"]["version"]
    assert {entry["name"]: entry["version"] for entry in ranking["databases"] if entry["used"]} == {"fasta": version, "genes_gff3": version}
    assert ranking["hpo_terms"] == [] and ranking["gene_panel"] is None
    assert {(entry["what"], entry["name"]) for entry in ranking["not_used"]} >= {("tool", tool) for tool, why in tools.items() if why}


def assert_every_call_is_in_the_merged_callset(results):
    """The merge has a line for each allele of each caller, and each variant that it kept has a tier."""
    names, *rows = [line.split("\t") for line in gzip.decompress((results / "backbone/merge/calls.tsv.gz").read_bytes()).decode().splitlines()]
    assert names[:3] + names[-2:] == ["callset", "contig", "position", "status", "record"]
    for name, path in (("deepvariant", "deepvariant/calls"), ("longcalld", "longcalld/small"), ("longcalld_sv", "longcalld/sv"),
                       ("longcalld_mosaic", "longcalld/mosaic"), ("consensus", "sv/consensus/consensus")):
        found = sorted((record[0], record[1]) for record in records(results / f"{path}.vcf.gz") for _ in record[4].split(","))
        assert sorted((row[1], row[2]) for row in rows if row[0] == name) == found, name
    kept = {name for row in rows for name in row[-1].split(",")} - {"."}
    for step in ("tiers", "resolve"):
        merged = [record for name in ("backbone", "mosaic") for record in records(results / f"backbone/{step}/{name}.vcf.gz")]
        assert {record[2] for record in merged} == kept and len(merged) == len(kept) > 0
        for record in merged:
            info = fields(record)
            kinds = info["ERROR_MODES"].split(",")
            assert ("graph_genotyping" in kinds) == (info.get("GRAPH") == "supports") and (step == "resolve" or "GRAPH" not in info), record
            # A conflict can also pass, if the graph settles it.
            if len(kinds) == 1 or info["MERGE"] in ("agree", "one_callset", "one_caller"):
                assert record[6].split(";")[-1] == ("PASS" if len(kinds) > 1 else "check"), record


def assert_only_settings_in_use_are_listed(report, planned):
    """A caller that is switched off, or that lacks its files, has no Task. Its settings made no result."""
    rows = {tuple(row) for row in report.rows}
    assert {("longcalld", "min base quality", "10"), ("cnv/cnvpytor", "bin size", "10,000"), ("cnv/merge", "min overlap", "0.5"),
            ("backbone/tiers", "min depth overlap", "0.5"), ("backbone/windows", "max regions", "10,000"), ("backbone/graph", "min reads", "10"),
            ("phase", "tiers", "PASS"), ("phase", "max sv length", "10,000"), ("modules/homozygosity", "min snvs", "1,000"),
            ("integration", "max distance", "500"), ("integration", "min calls against", "3"), ("annotation/vep", "distance", "0"), ("annotation/candidate ranking", "common share", "0.05"), ("review", "best", "30")} <= rows
    children = {(stage, name) for stage, table in provisional_values().items() for name, value in table.items() if isinstance(value, dict)}
    listed = {row[0].replace(" ", "_") for row in rows if row}
    assert {child for child in children if "/".join(child) in listed} == {
        (stage, name) for stage, name in children if {f"calls__S2.A3/{stage}/{name}", f"{stage}__S2.A3/{name}"} & set(planned)}
    assert "{" not in "".join(cell for row in rows for cell in row), "A table of settings was written as text"


def report_after_two_signatures(run, key, closed, variant, findings):
    """Close a stopped sample, sign the review of another one with a variant to report, and run the pipeline again. Only the report may run."""
    run.wait(f"review__{key}.A3", timeout=900)
    manifest = json.loads((run.path / "run.json").read_text())
    for sample in manifest["samples"]:
        sample["closed"] = sample["key"] == closed
    run.write("run.json", manifest)
    record = json.loads((run.results / f"{key}/A3/review/unsigned.json").read_text())
    # The two people sign for the callset, its order, the findings of all modules, the reads, and the verdict of each gate.
    assert record["results"].keys() >= {"annotation/variants", "annotation/candidates", "annotation/ranking", "integration/findings", "haplotag/bam", "align/verdict", "calls/verdict", "backbone/verdict"}
    # Whoever reviews the sample reads the flags of both gates in the record, before any variant.
    assert {gate["gate"]: [check["metric"] for check in gate["not_passed"]] for gate in record["quality"]} == {
        "alignment": ["karyotype"], "variant calling": ["ti_tv_ratio", "het_hom_ratio", "chrx_difference_from_karyotype"], "second look": []}
    run.write(f"reviews/{key}.json", record | {"sample_id": f"LAB-{key[1:]}", "conclusion": ["Nothing here explains a symptom."], "signatures": SIGNATURES, "variants": [variant], "findings": findings})
    assert {name for name, action in run.plan().items() if action != "reuse"} == {f"report__{key}.A3"}
    run.run()
    run.wait(f"report__{key}.A3", timeout=900)
    return Page((run.results / f"{key}/A3/report/report.html").read_text())
