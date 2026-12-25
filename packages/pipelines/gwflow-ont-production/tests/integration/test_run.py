"""Run the pipeline with the real tools and the real science profile, on invented samples: from `validate` to the gate."""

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
IMAGES = {"align": "minimap2", "read_qc": "read-qc", "contamination": "verifybamid2", "depth": "mosdepth",
          "karyotype": "karyotype", "verdict": "quality-gate", "gate": "quality-gate"}
GENOME = Genome.invent(3, length=20000, spacing=300)
PEOPLE = {"S1": Person(GENOME, "a", MALE), "S2": Person(GENOME, "b", MALE | {"chr21": 3})}


def sha256(content):
    return hashlib.sha256(content).hexdigest()


def write_bundle(directory, runtime_image):
    """A reference bundle with files for every check of the gate."""
    files = {"fasta": ("genome.fa", GENOME.fasta()), "fai": ("genome.fa.fai", GENOME.fai()),
             "depth_regions": ("windows.bed", GENOME.windows(8000, 12000, 1000))} | {
        f"contamination_{suffix.lower()}": (f"panel.{suffix}", text) for suffix, text in GENOME.panel().items()}
    for name, text in files.values():
        (directory / name).write_text(text)
    in_image(runtime_image("gwflow-ont-minimap2"), directory, "minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    paths = {name: path for name, (path, _) in files.items()} | {"minimap2_index": "genome.mmi"}
    origin = {name: {"built_by": FIXTURE["files"][name]["built_by"]} if name == "minimap2_index" else
              {"source": FIXTURE["files"]["fasta"]["source"]} for name in paths}
    entries = {name: {"path": path, "size": (directory / path).stat().st_size, "sha256": sha256((directory / path).read_bytes())} | origin[name]
               for name, path in paths.items()}
    (directory / "bundle.json").write_text(json.dumps(FIXTURE | {"files": entries}))


@pytest.fixture
def run(run_directory, runtime_image, tmp_path):
    """A run directory with the two samples that `validate` accepted, and the arguments of the containers in `run.containers`."""
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    write_bundle(bundle, runtime_image)
    files, samples = {}, []
    for number, (key, person) in enumerate(PEOPLE.items(), start=1):
        reads, _ = delivery(person.reads(depth=16, length=8000), run=number, laboratory_id=f"LAB-{number}")
        files[f"reads/{key}.bam"] = reads
        samples.append({
            "key": key, "sample_id": f"LAB-{number}",
            "referral": {"specimen_type": "blood", "hpo_terms": [], "gene_panel": None,
                         "consent": dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], False)},
            "runs": [{"key": "R1", "run_id": synthetic_reads.run_id(number), "sequencer_software": "MinKNOW 25.09.16",
                      "basecall_model": synthetic_reads.MODEL, "modified_base_model": synthetic_reads.MODIFIED,
                      "files": [{"path": f"reads/{key}.bam", "format": "uBAM", "sha256": sha256(reads)}]}]})
    # The example is for full-size samples, and more than the local workers of a test have.
    site = (EXAMPLE / "site.toml").read_text()
    for pattern, small in ((r"^bundle = .*$", f'bundle = "{bundle}/bundle.json"'), (r"^cores = .*$", "cores = 1"), (r"^memory = .*$", 'memory = "700m"')):
        site = re.sub(pattern, small, site, flags=re.MULTILINE)
    site += f'\n[images]\nintake = "{runtime_image("gwflow-ont-read-intake")}"\n[images.align]\n' + "".join(
        f'{child} = "{runtime_image(f"gwflow-ont-{name}")}"\n' for child, name in IMAGES.items())
    path, containers = recording(tmp_path)
    run = run_directory(EXAMPLE, env={"PATH": path}, cores=3, memory="3g",
                        files=files | {"site.toml": site, "delivery.json": {"schema_version": 1, "samples": samples}})
    run.command("gwflow-ont-production", "validate", "delivery.json", "--bundle", bundle / "bundle.json")
    run.containers = containers
    return run


def test_the_gate_judges_every_sample_and_the_sample_ids_stay_private(run):
    run.run()
    run.wait(timeout=300)
    verdicts = [json.loads((run.results / f"{key}/A3/verdict/verdict.json").read_text()) for key in PEOPLE]
    assert [verdict["outcome"] for verdict in verdicts] == ["pass", "flag"], verdicts
    assert [check["metric"] for check in verdicts[1]["checks"] if check["outcome"] != "pass"] == ["karyotype"]
    # A sample without a flag must not look as if its identity had been checked.
    assert all("does not verify the identity of the sample" in " ".join(verdict["limitations"]) for verdict in verdicts)

    # The sample IDs are in no argument, and in no file that every user can read, such as a job log.
    arguments = run.containers.read_text()
    assert "minimap2 " in arguments and "LAB-" not in arguments
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
                if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    assert any(path.is_relative_to(run.path / ".gwf/logs") for path in readable)
    assert not [path for path in readable if b"LAB-" in path.read_bytes()]
