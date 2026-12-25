"""Run the pipeline with the real science profile, on invented samples: from `validate` to the callers.

The tools are the real ones, except for DeepVariant, whose image is too large.
"""

import gzip
import hashlib
import json
import re
from pathlib import Path

import pytest
import synthetic_reads
from containers import recording
from in_image import in_image
from synthetic_sample import MALE, Genome, Person, delivery

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
FIXTURE = json.loads((Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json").read_text())
IMAGES = {"align": "minimap2", "read_qc": "read-qc", "identity": "somalier", "contamination": "verifybamid2", "depth": "mosdepth",
          "karyotype": "karyotype", "verdict": "quality-gate", "gate": "quality-gate"}
STAGE_IMAGES = {"intake": "read-intake", "longcalld": "longcalld", "review": "clinical-report", "report": "clinical-report"}
GENOME = Genome.invent(3, length=20000, spacing=300)
PEOPLE = {"S1": Person(GENOME, "a", MALE), "S2": Person(GENOME, "b", MALE)}


def sha256(content):
    return hashlib.sha256(content).hexdigest()


def write_bundle(directory, runtime_image):
    """A reference bundle with files for every check of the gate."""
    files = {"fasta": ("genome.fa", GENOME.fasta()), "fai": ("genome.fa.fai", GENOME.fai()), "identity_sites": ("sites.vcf", GENOME.vcf()),
             "depth_regions": ("windows.bed", GENOME.windows(8000, 12000, 1000)), "par_regions": ("par.bed", "chrX\t0\t1000\nchrY\t0\t1000\n")} | {
        f"contamination_{suffix.lower()}": (f"panel.{suffix}", text) for suffix, text in GENOME.panel().items()}
    for name, text in files.values():
        (directory / name).write_text(text)
    in_image(runtime_image("gwflow-ont-somalier"), directory, "bgzip sites.vcf")
    in_image(runtime_image("gwflow-ont-minimap2"), directory, "minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    paths = {name: path for name, (path, _) in files.items()} | {"identity_sites": "sites.vcf.gz", "minimap2_index": "genome.mmi"}
    origin = {name: {"built_by": FIXTURE["files"][name]["built_by"]} if name == "minimap2_index" else
              {"source": FIXTURE["files"]["fasta"]["source"]} for name in paths}
    entries = {name: {"path": path, "size": (directory / path).stat().st_size, "sha256": sha256((directory / path).read_bytes())} | origin[name]
               for name, path in paths.items()}
    (directory / "bundle.json").write_text(json.dumps(FIXTURE | {"files": entries}))


@pytest.fixture
def run(run_directory, runtime_image, stand_in, tmp_path):
    """A run directory with two good samples that `validate` accepted, and the arguments of the containers in `run.containers`."""
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    write_bundle(bundle, runtime_image)
    files, samples = {}, []
    for number, (key, person) in enumerate(PEOPLE.items(), start=1):
        reads, _ = delivery(person.reads(depth=16, length=8000), run=number, laboratory_id=f"LAB-{number}")
        genotype = GENOME.vcf(person, f"GENOTYPE-{number}").encode()
        files |= {f"reads/{key}.bam": reads, f"genotypes/LAB-{number}.vcf": genotype}
        samples.append({
            "key": key, "sample_id": f"LAB-{number}", "genotype": {"path": f"genotypes/LAB-{number}.vcf", "sha256": sha256(genotype)},
            "referral": {"specimen_type": "blood", "sex": "male", "affected": True, "hpo_terms": [], "gene_panel": None,
                         "consent": dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], False)},
            "runs": [{"key": "R1", "run_id": synthetic_reads.run_id(number), "sequencer_software": "MinKNOW 25.09.16",
                      "basecall_model": synthetic_reads.MODEL, "modified_base_model": synthetic_reads.MODIFIED,
                      "files": [{"path": f"reads/{key}.bam", "format": "uBAM", "sha256": sha256(reads)}]}]})
    # The example is for full-size samples, and more than the local workers of a test have.
    site = (EXAMPLE / "site.toml").read_text()
    for pattern, small in ((r"^bundle = .*$", f'bundle = "{bundle}/bundle.json"'), (r"^cores = .*$", "cores = 1"), (r"^memory = .*$", 'memory = "700m"')):
        site = re.sub(pattern, small, site, flags=re.MULTILINE)
    by_stage, by_child = ("".join(f'{stage} = "{runtime_image(f"gwflow-ont-{name}")}"\n' for stage, name in names.items())
                          for names in (STAGE_IMAGES, IMAGES))
    deepvariant, needed = stand_in("gwflow-ont-deepvariant")
    site += f'\n[images]\ndeepvariant = "{deepvariant}"\n{by_stage}[images.align]\n{by_child}'
    path, containers = recording(tmp_path)
    run = run_directory(EXAMPLE, env={"PATH": path} | needed, cores=3, memory="3g",
                        files=files | {"site.toml": site, "delivery.json": {"schema_version": 1, "samples": samples}})
    run.command("gwflow-ont-production", "validate", "delivery.json", "--bundle", bundle / "bundle.json")
    run.containers = containers
    return run


def test_a_genotype_that_changes_after_validation_fails_its_sample_as_a_technical_error(run):
    """The new file fits the sample as well, so only the checksum in the manifest can tell."""
    changed = run.path / "genotypes/LAB-1.vcf"
    run.write(changed, changed.read_bytes().replace(b"##fileformat=VCFv4.2\n", b"##fileformat=VCFv4.2\n##note=changed\n"))
    run.run()
    with pytest.raises(AssertionError, match="The genotype file is not the one that was approved") as failure:
        run.wait("align__S1.A3", timeout=300)
    assert "QUALITY STOP" not in str(failure.value) and not (run.results / "S1/A3/verdict").exists()

    run.wait("align__S2.A3", timeout=300)
    verdict = json.loads((run.results / "S2/A3/verdict/verdict.json").read_text())
    assert verdict["outcome"] == "pass", verdict
    run.wait("deepvariant__S2.A3", "longcalld__S2.A3", timeout=300)
    for name in ("deepvariant/calls.vcf.gz", "longcalld/small.vcf.gz"):
        calls = gzip.decompress((run.results / "S2/A3" / name).read_bytes()).decode().splitlines()
        assert "\tFORMAT\tS2" in next(line for line in calls if line.startswith("#CHROM")) and not calls[-1].startswith("#")
        assert not (run.results / "S1/A3" / name).parent.exists()
    report = report_after_two_signatures(run, "S2", closed="S1")
    assert "LAB-2" in report and "Not validated for clinical use" in report
    assert_the_names_of_the_laboratory_stay_private(run, str(failure.value))


def report_after_two_signatures(run, key, closed):
    """Close a stopped sample, sign the review of another one, and run the pipeline again. Only the report may run."""
    run.wait(f"review__{key}.A3", timeout=300)
    manifest = json.loads((run.path / "run.json").read_text())
    for sample in manifest["samples"]:
        sample["closed"] = sample["key"] == closed
    run.write("run.json", manifest)
    record = json.loads((run.results / f"{key}/A3/review/unsigned.json").read_text())
    signatures = [{"name": name, "staff_id": name, "signed_on": "2026-12-20", "comment": ""} for name in ("Ada", "Bo")]
    run.write(f"reviews/{key}.json", record | {"sample_id": f"LAB-{key[1:]}", "signatures": signatures})
    assert {name for name, action in run.plan().items() if action != "reuse"} == {f"report__{key}.A3"}
    run.run()
    run.wait(f"report__{key}.A3")
    return (run.results / f"{key}/A3/report/report.html").read_text()


def assert_the_names_of_the_laboratory_stay_private(run, logs):
    """The sample IDs, also as part of the name of a genotype file, are in no log, no argument, and no file that every user can read."""
    arguments = run.containers.read_text()
    assert "somalier extract" in arguments
    readable = [path.read_bytes().decode(errors="replace") for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
                if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    for text in (logs, arguments, *readable):
        assert "LAB-" not in text and "GENOTYPE-" not in text
