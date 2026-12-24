"""What the real somalier says about invented people."""

import json
from pathlib import Path

import pytest
from in_image import alignment, in_image
from synthetic_sample import FEMALE, MALE, Genome, Person, aligned

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
GENOME = Genome.invent(1)
PERSON, OTHER = Person(GENOME, "a", MALE), Person(GENOME, "b", FEMALE)
LABORATORY_NAME = "LAB-2026-0001"


@pytest.fixture
def identity(run_directory, runtime_image, tmp_path):
    """Run the Task on some reads and an optional genotype file. Return the metrics by name, and the finished run directory."""
    def identity(reads, genotype=None):
        bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, aligned(reads), GENOME.lengths)
        (tmp_path / "sites.vcf").write_text(GENOME.vcf())
        in_image(runtime_image("gwflow-ont-somalier"), tmp_path, "bgzip --force sites.vcf")
        files = {"alignment.bam": bam, "alignment.bam.bai": bai, "sites.vcf.gz": tmp_path / "sites.vcf.gz",
                 "genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai()}
        if genotype is not None:
            files["genotype.vcf"] = genotype
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-somalier")}, files=files)
        if genotype is None:
            (run.path / "genotype.vcf").unlink()
        run.run()
        run.wait()
        results = run.results / "S1/A3/identity"
        assert (results / "sample.somalier").stat().st_size
        metrics = json.loads((results / "metrics.json").read_text())["metrics"]
        return {entry["metric"]: (entry["value"], entry["reason"]) for entry in metrics}, run
    return identity


def test_the_same_person_agrees_and_another_does_not(identity):
    same, run = identity(PERSON.reads(), GENOME.vcf(PERSON, LABORATORY_NAME))
    assert same["identity_concordance"][0] > 0.99 and same["relatedness"][0] > 0.99
    assert same["identity_sites"][0] > 500
    for path in run.path.rglob("*"):
        if path.is_file() and not path.is_symlink() and path != run.path / "genotype.vcf":
            assert LABORATORY_NAME.encode() not in path.read_bytes(), path
            # Every file that somalier wrote is closed to other users, and its messages are not in a job log.
            assert not (path.name.endswith((".somalier", ".tsv", ".html", "relate.log")) and path.stat().st_mode & 0o007), path
            assert not (path.suffix in (".stdout", ".stderr") and b"relatedness" in path.read_bytes()), path
    other, _ = identity(PERSON.reads(), GENOME.vcf(OTHER, LABORATORY_NAME))
    assert other["identity_concordance"][0] < 0.4 and other["relatedness"][0] < 0.1


@pytest.mark.parametrize("relative", ["sibling", "parent"])
def test_a_relative_is_not_taken_for_the_same_person(identity, relative):
    """Samples of one family are the most likely ones to be swapped."""
    child = Person.child(1, PERSON, OTHER)
    genotype = GENOME.vcf(Person.child(2, PERSON, OTHER) if relative == "sibling" else OTHER)
    found, _ = identity(child.reads(), genotype)
    print(relative, found)
    assert found["identity_concordance"][0] < 0.9 and 0.3 < found["relatedness"][0] < 0.7


def test_without_a_genotype_the_reason_says_so(identity):
    metrics, _ = identity(PERSON.reads())
    assert metrics == {"identity_concordance": (None, "No independent genotype was delivered for this sample.")}


@pytest.mark.parametrize("reads, genotype", [
    ([], GENOME.vcf(PERSON)),
    (PERSON.reads(), GENOME.vcf(PERSON).replace("\tPASS", "\tLowQual")),
], ids=["alignment without reads", "genotype without good calls"])
def test_too_few_sites_give_a_reason_and_not_a_low_concordance(identity, reads, genotype):
    metrics, _ = identity(reads, genotype)
    reason = "Only 0 sites could be compared, and at least 100 are needed."
    assert metrics == {"identity_concordance": (None, reason), "relatedness": (None, reason), "identity_sites": (0, None)}


def test_a_genotype_file_with_two_samples_is_refused_without_their_names(identity):
    two = "".join(f"{line}\t{'LAB-2' if line.startswith('#CHROM') else '0/1'}\n" if not line.startswith("##") else f"{line}\n"
                  for line in GENOME.vcf(PERSON, LABORATORY_NAME).splitlines())
    with pytest.raises(AssertionError, match="The genotype file has 2 samples, not 1") as failure:
        identity(PERSON.reads(), two)
    assert "LAB-2" not in str(failure.value)
