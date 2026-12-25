"""What the gate does with invented samples and the real callers. Only DeepVariant has a stand-in, because its image is too large."""

import json
from pathlib import Path

import pytest
from in_image import alignment
from synthetic_sample import Genome, Person, aligned

ENTRY = Path(__file__).with_name("samples.py")
PROFILE = Path(__file__).resolve().parents[2] / "example/profile.toml"
# The package that has the image of each child, except for that of DeepVariant
IMAGES = {
    "longcalld": "longcalld", "counts": "call-qc", "verdict": "quality-gate", "gate": "quality-gate",
    "sv": {"sniffles2": "sniffles2", "cutesv": "cutesv", "svpg": "svpg", "consensus": "sv-consensus"},
    "cnv": {"cnvpytor": "cnvpytor", "merge": "cnv-merge"},
}
GENOME = Genome.invent(5, length=30000, spacing=150, chromosomes=("chr1", "chr2", "chrX", "chrY"), varied=("chr1", "chr2", "chrX"))
MALE = {"chr1": 2, "chr2": 2, "chrX": 1, "chrY": 1}
MAN = Person(GENOME, "man", MALE)
# The same man, but the callers find nothing on chr2, as after a loss of data
LOST = Person(Genome(GENOME.sequences, [variant for variant in GENOME.variants if variant.chromosome != "chr2"]), "man", MALE)
FILES = {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai(), "graph.gfa": GENOME.graph(), "repeats.bed": "chr1\t5000\t5100\n",
         "par.bed": "chrX\t0\t1000\nchrY\t0\t1000\n", "profile.toml": PROFILE}
RAW = ["deepvariant/calls.vcf.gz", "deepvariant/calls.g.vcf.gz", "longcalld/small.vcf.gz", "longcalld/sv.vcf.gz", "longcalld/mosaic.vcf.gz",
       "sv/sniffles2/sv.vcf.gz", "sv/cutesv/sv.vcf.gz", "sv/svpg/sv.vcf.gz", "sv/consensus/consensus.vcf.gz", "sv/consensus/raw_calls.tsv",
       "cnv/cnvpytor/calls.json", "cnv/merge/cnvs.json"]


@pytest.fixture
def register(run_directory, runtime_image, stand_in, tmp_path):
    """A run directory with samples, each given by a person and the sex chromosomes in the karyotype document."""
    def register(samples):
        files = dict(FILES)
        for key, (person, sex_chromosomes) in samples.items():
            (tmp_path / key).mkdir()
            records = aligned(person.reads(depth=8, length=8000))
            bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path / key, records, GENOME.lengths, read_groups=(f"@RG\tID:R1\tSM:{key}",))
            files |= {f"{key}/a.bam": bam, f"{key}/a.bam.bai": bai, f"{key}/karyotype.json": {
                "schema_version": 1, "karyotype": f"46,{sex_chromosomes}", "sex_chromosomes": sex_chromosomes, "reason": None,
                "autosome_depth": 16, "chromosomes": []}}
        image, needed = stand_in("gwflow-ont-deepvariant")
        run = run_directory(ENTRY, files=files | {"samples.json": [*samples]}, env=needed, cores=4, memory="3g")
        run.write("images.json", {"deepvariant": str(image)} | {
            child: {name: str(runtime_image(f"gwflow-ont-{tool}")) for name, tool in packages.items()} if isinstance(packages, dict)
            else str(runtime_image(f"gwflow-ont-{packages}")) for child, packages in IMAGES.items()})
        return run
    return register


def verdict(run, key):
    """The outcome of a sample, its checks that did not pass, and its other metrics."""
    document = json.loads((run.results / f"{key}/A3/calls/verdict/verdict.json").read_text())
    assert "cannot rule out DNA of another person" in " ".join(document["limitations"])
    return document["outcome"], {check["metric"]: check["outcome"] for check in document["checks"] if check["outcome"] != "pass"}, {
        metric["metric"]: metric["value"] for metric in document["information"]}


def gate_log(run, key):
    """What the job log of a gate says, without the messages of gwflow. It must not depend on the outcome of a sample that may continue."""
    name = f"calls__{key}.A3"
    logs = run.gwflow("logs", "--no-pager", f"child_{len(name)}_{name}_4_gate__gate").stdout
    return [line for line in logs.splitlines() if "verdict" in line or "check" in line or "flag" in line]


def test_a_stop_blocks_its_own_sample_only_and_keeps_every_callset(register):
    run = register({"man": (MAN, "XY"), "wrong": (MAN, "XX"), "lost": (LOST, "XY")})
    run.run()
    with pytest.raises(AssertionError, match="QUALITY STOP: Sample lost did not pass the variant calling gate"):
        run.wait("calls__lost.A3", timeout=600)
    run.wait("use__man", "use__wrong", timeout=600)

    outcome, checks, information = verdict(run, "man")
    assert (outcome, checks) == ("pass", {})
    assert information["chrx_relative_heterozygosity"] == 0 and information["longcalld_snvs"] > 100
    # DeepVariant believes the karyotype. The check does not, because the calls of longcallD do not depend on it.
    assert verdict(run, "wrong")[:2] == ("flag", {"chrx_difference_from_karyotype": "flag"})
    # Every other check passes, so only this one can see that a chromosome is missing.
    assert verdict(run, "lost")[:2] == ("stop", {"autosomes_without_snvs": "stop", "longcalld_autosomes_without_snvs": "stop"})

    def kept():
        return {key: {str(path.relative_to(run.results / key)) for path in (run.results / key).rglob("*") if path.is_file()}
                for key in ("man", "lost")}

    before = kept()
    assert {f"A3/{path}" for path in RAW} <= before["lost"]
    assert before["man"] - before["lost"] == {"A3/calls/gate/versions.json", "use/used.txt"} and not before["lost"] - before["man"]
    run.gwflow("clean", "--delete")
    assert kept() == before, "A clean-up removed results of a child, because the composite does not retain them"
    assert not (run.results / "lost/use").exists()

    # A flag is a finding too, so the job log is the same for a sample with one and a sample without.
    assert gate_log(run, "man") and gate_log(run, "man") == gate_log(run, "wrong")
    written = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004
               and path.relative_to(run.path).parts[0] in (".gwf", "work", "results")]
    assert any(b"QUALITY STOP" in path.read_bytes() for path in written), "The job logs are closed, so this test shows nothing"
    assert [path for path in written if path.name in ("verdict.json", "metrics.json") or path.name.startswith("calls.")] == []


def test_a_later_task_waits_for_the_gate_and_the_judgment_for_every_caller(run_directory):
    run = run_directory(ENTRY, files=FILES | {"samples.json": ["S1"], "S1/a.bam": "", "S1/a.bam.bai": "", "S1/karyotype.json": {}})
    image = str(run.placeholder_image())
    run.write("images.json", {child: dict.fromkeys(packages, image) if isinstance(packages, dict) else image
                              for child, packages in (IMAGES | {"deepvariant": "deepvariant"}).items()})
    dependencies = run.dependencies()
    gated = "calls__S1.A3"
    children = {f"{gated}/{child}" for child in ("deepvariant", "longcalld", "sv", "cnv", "counts", "verdict", "gate")}
    # `use` reads a callset of DeepVariant, but gets it only from the composite, which is complete after the gate.
    assert dependencies["use__S1"] == {gated}
    assert children <= dependencies[gated]
    assert dependencies[f"{gated}/gate"] == {f"{gated}/verdict"} and dependencies[f"{gated}/verdict"] == {f"{gated}/counts"}
    assert dependencies[f"{gated}/counts"] == {f"{gated}/{caller}" for caller in ("deepvariant", "longcalld", "sv", "cnv")}
    # The judgment waits for the composites, and so for each of their children.
    for composite, last in (("sv", "consensus"), ("cnv", "merge")):
        assert f"{gated}/{composite}/{last}" in dependencies[f"{gated}/{composite}"]
