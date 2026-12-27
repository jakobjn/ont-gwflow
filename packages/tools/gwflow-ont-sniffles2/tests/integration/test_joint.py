"""What the joint call of a family has, and what it cannot show."""

import gzip
from pathlib import Path

import pytest
import synthetic_svs as synthetic

CHILD, NORMAL = synthetic.PERSON, synthetic.REFERENCE
# The mother has one copy of chr1 with a deletion, an insertion, and a duplication. The father has the one with the inversion and a translocation.
MOTHER, FATHER = [CHILD[0], NORMAL[0], NORMAL[1], NORMAL[1]], [CHILD[1], CHILD[2], NORMAL[0], NORMAL[1]]


@pytest.fixture
def joint(run_directory, runtime_image, tmp_path):
    """Call people together. Each is given by the reads. `replaced` names a file for a person instead of the candidates."""
    def joint(people, replaced={}, files={}):
        given = {"family.json": {"people": [*people], "replaced": replaced}, "repeats.bed": "chr1\t30000\t30010\n"} | files
        for person, reads in people.items():
            paths = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path / person, reads, sample=person)
            given |= {f"{person}/{name}": path for name, path in paths.items() if name.startswith("alignment")} | {name: path for name, path in paths.items() if name.startswith("genome")}
        run = run_directory(Path(__file__).with_name("family.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-sniffles2")})
        run.run()
        return run
    return joint


def calls(run):
    """The genotype, and the reads without and with the variant, of each person by the place and the type."""
    run.wait()
    lines = gzip.open(run.results / "F1/joint.vcf.gz", "rt").read().splitlines()
    people = next(line for line in lines if line.startswith("#CHROM")).split("\t")[9:]
    records = [line.split("\t") for line in lines if line[0] != "#"]
    assert not any(line.startswith("##fileDate") for line in lines)
    found = {}
    for contig, position, _, reference, alternative, *_, values in (fields[:8] + [fields[9:]] for fields in records):
        kind = alternative
        if alternative.isalpha():
            kind = "DEL" if len(reference) > len(alternative) else "INS"
        genotypes = [value.split(":") for value in values]
        found[contig, int(position), kind] = {person: (genotype, int(without), int(shows)) for person, (genotype, _, without, shows, *_) in zip(people, genotypes, strict=True)}
    return found


def test_a_family_is_called_together(joint):
    found = calls(joint({"S1": synthetic.reads(CHILD), "S2": synthetic.reads(MOTHER), "S3": synthetic.reads(FATHER)}))
    assert {place: tuple(says[person][0] for person in ("S1", "S2", "S3")) for place, says in found.items() if place[0] == "chr1"} == {
        ("chr1", 4000, "DEL"): ("0/1", "0/1", "0/0"), ("chr1", 7500, "INS"): ("1/1", "0/1", "0/1"), ("chr1", 11000, "<DUP>"): ("0/1", "0/1", "0/0"), ("chr1", 16006, "<INV>"): ("0/1", "0/0", "0/1")}
    # Sniffles2 2.8.1 loses every breakend here, although it calls them in one person alone.
    assert not any("[" in kind or "]" in kind for _, _, kind in found)


def test_what_the_joint_call_cannot_show(joint):
    """A parent with few reads that show a variant looks like one without any. So nobody may take 0 reads of the joint call for a proof."""
    normal = [(f"n{name}", bases) for name, bases in synthetic.reads([*NORMAL, *NORMAL])]
    variant = [(f"v{name}", bases) for name, bases in synthetic.reads(MOTHER) if name.startswith("0.")]
    across = [variant[12], variant[13]]  # They start at 1500 and 2000, and go across the deletion at 4000.
    found = calls(joint({"S1": synthetic.reads(CHILD), "S2": [*normal, *across[:1]], "S3": [*normal, *across[:2]]}))
    says = found["chr1", 4000, "DEL"]
    assert says["S1"][0] == "0/1" and says["S3"][2] == 2, says
    # One read is not enough for a candidate. Without any candidate in the same 100 kb, Sniffles2 does not even say how many reads there are.
    assert says["S2"] == ("./.", 0, 0), says


def test_a_damaged_file_of_candidates_fails_the_job(joint, tmp_path):
    """Sniffles2 reports success if it cannot read one chromosome, and leaves out its variants."""
    people = {"S1": [*synthetic.reads(CHILD)], "S2": [*synthetic.reads(MOTHER)]}
    whole = joint(people)
    calls(whole)
    content = (whole.results / "S2/sv.snf").read_bytes()
    run = joint(people, {"S2": "cut.snf"}, {"cut.snf": content[:-300]})
    with pytest.raises(AssertionError, match="Sniffles2 failed, or could not read all candidates") as failure:
        run.wait()
    assert "Traceback" not in str(failure.value) and not (run.results / "F1").exists()
