"""What the gate does with invented samples and the real tools: good, unusable, and special ones."""

import hashlib
import json
from pathlib import Path

import pytest
from in_image import in_image
from synthetic_sample import FEMALE, MALE, Genome, Person, delivery

ENTRY = Path(__file__).with_name("samples.py")
PROFILE = Path(__file__).resolve().parents[2] / "example/profile.toml"
IMAGES = {"align": "minimap2", "read_qc": "read-qc", "identity": "somalier", "contamination": "verifybamid2", "depth": "mosdepth",
          "karyotype": "karyotype", "verdict": "quality-gate", "gate": "quality-gate"}
GENOME = Genome.invent(1)
MAN, WOMAN = Person(GENOME, "a", MALE), Person(GENOME, "b", FEMALE)
MAN_WITH_TRISOMY = Person(GENOME, "c", MALE | {"chr21": 3})
REFERENCES = {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai(), "windows.bed": GENOME.windows()} | {
    f"panel.{suffix}": text for suffix, text in GENOME.panel().items()}


@pytest.fixture
def register(run_directory, runtime_image, tmp_path):
    """A run directory with samples, each given by its reads, its stated sex, and the person of its genotype."""
    def register(samples, *, all_references=True):
        (tmp_path / "sites.vcf").write_text(GENOME.vcf())
        in_image(runtime_image("gwflow-ont-somalier"), tmp_path, "bgzip --force sites.vcf")
        files = REFERENCES | {"profile.toml": PROFILE, "sites.vcf.gz": tmp_path / "sites.vcf.gz"}
        described = {}
        for number, (key, (reads, sex, person)) in enumerate(samples.items()):
            files[f"{key}.bam"], files[f"{key}.json"] = delivery(reads, run=number, laboratory_id=f"LAB-{number}")
            path, content = f"genotypes/LAB-{number}.vcf", GENOME.vcf(person, f"GENOTYPE-{number}")
            files[path] = content
            described[key] = {"sex": sex, "all_references": all_references,
                              "genotype": {"path": path, "sha256": hashlib.sha256(content.encode()).hexdigest()}}
        files["samples.json"] = described
        run = run_directory(ENTRY, files=files, cores=3, memory="3g")
        run.write("images.json", {child: str(runtime_image(f"gwflow-ont-{name}")) for child, name in IMAGES.items()})
        return run
    return register


def verdict(run, key):
    """The outcome of a sample, and its checks that did not pass."""
    document = json.loads((run.results / f"{key}/A3/verdict/verdict.json").read_text())
    return document["outcome"], {check["metric"]: (check["outcome"], check["value"]) for check in document["checks"]
                                 if check["outcome"] != "pass"}


def test_only_the_unusable_samples_stop(register):
    run = register({
        "good": (MAN.reads(), "male", MAN),
        "trisomy": (MAN_WITH_TRISOMY.reads(), "male", MAN_WITH_TRISOMY),
        "empty": ([], "female", WOMAN),
        "swapped": (WOMAN.reads(), "male", MAN),
    })
    run.run()
    for key in ("empty", "swapped"):
        with pytest.raises(AssertionError, match=f"QUALITY STOP: Sample {key} did not pass the alignment gate"):
            run.wait(f"align__{key}.A3")
    run.wait("use__good", "use__trisomy", timeout=300)

    assert verdict(run, "good") == ("pass", {})
    assert verdict(run, "trisomy") == ("flag", {"karyotype": ("flag", "47,XY,+21")})
    outcome, checks = verdict(run, "empty")
    assert outcome == "stop" and {name: check for name, check in checks.items() if check[0] == "stop"} == {
        "aligned_reads": ("stop", 0), "read_n50": ("stop", 0), "mean_depth": ("stop", 0)}
    assert {name for name, check in checks.items() if check == ("not_assessed", None)} == {
        "contamination", "identity_concordance", "karyotype", "sex"}
    outcome, checks = verdict(run, "swapped")
    assert outcome == "stop" and checks == {"identity_concordance": ("stop", checks["identity_concordance"][1]), "sex": ("stop", "female")}

    assert [key for key in ("good", "trisomy", "empty", "swapped") if (run.results / key / "use/used.txt").exists()] == ["good", "trisomy"]
    assert_nothing_private_is_readable(run)


def assert_nothing_private_is_readable(run):
    """No file that every user can read holds reads, a finding, or an ID of the laboratory, whatever directory it is in."""
    private = [b"47,XY,+21", b'"sex": "male"', b"Intended Sample", b"relatedness\t", b"LAB-", b"GENOTYPE-"]
    written = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink()
               and path.relative_to(run.path).parts[0] in (".gwf", "work", "results")]
    readable = [path for path in written if path.stat().st_mode & 0o004]
    assert any(b"QUALITY STOP" in path.read_bytes() for path in readable), "The job logs are closed, so this test shows nothing"
    leaks = [str(path.relative_to(run.path)) for path in readable
             if path.suffix == ".bam" or any(text in path.read_bytes() for text in private)]
    assert leaks == []


def test_a_genotype_that_changed_after_its_approval_is_a_technical_failure(register):
    """The file is changed to one that fits the sample, so only the checksum can tell."""
    run = register({"swapped": (WOMAN.reads(), "male", MAN)})
    run.write("genotypes/LAB-0.vcf", GENOME.vcf(WOMAN, "GENOTYPE-0"))
    run.run()
    with pytest.raises(AssertionError, match="The genotype file is not the one that was approved") as failure:
        run.wait("align__swapped.A3")
    assert "QUALITY STOP" not in str(failure.value)
    assert not (run.results / "swapped/A3/verdict").exists() and not (run.results / "swapped/use").exists()


def test_checks_without_reference_files_are_not_assessed(register):
    run = register({"S1": (MAN.reads(), "male", MAN)}, all_references=False)
    run.run()
    run.wait("use__S1", timeout=300)
    assert verdict(run, "S1") == ("flag", dict.fromkeys(["mean_depth", "contamination", "identity_concordance", "karyotype", "sex"],
                                                       ("not_assessed", None)))
    document = json.loads((run.results / "S1/A3/karyotype/karyotype.json").read_text())
    assert (document["karyotype"], document["reason"]) == ("not_confident", "The reference bundle has no depth_regions.")


def test_every_check_is_a_task_of_its_own_and_a_later_task_needs_the_whole_composite(register):
    run = register({"S1": (MAN.reads(), "male", MAN)})
    children = {f"align__S1.A3/{child}" for child in IMAGES}
    assert run.plan() == dict.fromkeys({"index", "align__S1.A3", "use__S1"} | children, "run")
    dependencies = run.dependencies()
    # `use` reads only the BAM file, but gets it from the composite, which is complete only after the gate.
    assert dependencies["use__S1"] == {"align__S1.A3"}
    assert dependencies["align__S1.A3"] == children | {"index"}
    checks = {f"align__S1.A3/{child}" for child in ("read_qc", "identity", "contamination", "depth", "karyotype")}
    assert dependencies["align__S1.A3/verdict"] == checks and dependencies["align__S1.A3/gate"] == {"align__S1.A3/verdict"}
