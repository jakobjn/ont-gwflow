"""Which calls the graph is asked about, and what it answers. The sample is invented, so the right answers are known."""

import csv
import gzip
import json
import subprocess
from pathlib import Path

import pytest
import small_graph
from in_image import in_image
from small_callsets import KARYOTYPES, at, compress, deletion, insertion, reference, small, snv, vcf

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PACKAGE = "gwflow-ont-graph-genotype"
COLUMNS = "contig", "start", "end", "region", "reason", "records", "callers", "other"


def call(name, place, **options):
    """A record that does not pass."""
    fields = small("deepvariant", place, status="check", **options).split("\t")
    return "\t".join([*fields[:2], name, *fields[3:]])


def region(*records, reason="one_caller", other="."):
    """The line of the region with these calls in the list of `support_tiers`."""
    fields = [record.split("\t") for record in records]
    start, end = min(int(row[1]) for row in fields) - 1, max(int(row[1]) - 1 + len(row[3]) for row in fields)
    return [fields[0][0], str(start), str(end), f"r_{fields[0][2]}", reason, ",".join(row[2] for row in fields), "deepvariant", other]


def inputs(image, regions, calls, karyotype="XY"):
    lines = ["#" + "\t".join(COLUMNS), *("\t".join(row) for row in regions)]
    return compress(image, {"calls.vcf": vcf(*calls)}) | reference() | {
        "unresolved.bed.gz": gzip.compress("".join(f"{line}\n" for line in lines).encode()), "karyotype.json": KARYOTYPES[karyotype]}


def rows(path):
    with open(path, newline="") as lines:
        return {row["record"]: row for row in csv.DictReader(lines, delimiter="\t")}


def metrics(path):
    return {row["metric"]: row["value"] for row in json.loads(path.read_text())["metrics"]}


RUN = next(position for position in range(17000, 27000) if len({*at("chr1", position, 5)}) == 1 and at("chr1", position - 1) != at("chr1", position))
INSERTED = "".join("ACGT"[(number * number + number // 3) % 4] for number in range(120))
# The changes that the graph has, and those of both copies of the sample
SNV = {name: snv(position) for name, position in (("het", 1000), ("hom", 2200), ("absent", 3400), ("unknown", 4600), ("beside", 15400),
                                                    ("run", RUN - 2), ("deep", 28000))}
ONE_UNIT, TWO_UNITS = deletion(5000, 3), deletion(5000, 6)
LONG_DELETION, LONG_INSERTION = deletion(9000, 300), insertion(11000, INSERTED)
SIMILAR_INSERTION = insertion(11000, INSERTED[:60] + INSERTED[61:])
NEW_DELETION, INSIDE_IT, KNOWN_DELETION = deletion(13000, 300), deletion(13140, 12), deletion(15000, 700)
ON_X, ON_CHR2 = snv(2500, "chrX"), snv(1500, "chr2")
GRAPH = [SNV["het"], SNV["hom"], SNV["absent"], ONE_UNIT, LONG_DELETION, SIMILAR_INSERTION, INSIDE_IT, SNV["beside"],
         KNOWN_DELETION, SNV["run"], ON_X, SNV["deep"]]
FIRST = [SNV["het"], SNV["hom"], SNV["unknown"], TWO_UNITS, LONG_DELETION, NEW_DELETION, KNOWN_DELETION, SNV["run"], deletion(RUN - 1, 1), ON_CHR2]
SECOND = [SNV["hom"], LONG_INSERTION, NEW_DELETION, SNV["beside"]]
SAMPLE = {"chr1": [FIRST, SECOND], "chr2": [FIRST, SECOND], "chrX": [[ON_X]], "chrY": [[]]}


@pytest.fixture(scope="module")
def sample(runtime_image, tmp_path_factory):
    """The graph, its indexes, and the alignment of the sample. One place has far more reads than the others."""
    bases = small_graph.GENOME["chr1"][27000:29000]
    extra = [(f"extra{number}", 0, "chr1", 27001, 60, f"{len(bases)}M", "*", 0, 0, bases, "I" * len(bases)) for number in range(70)]
    return small_graph.files(runtime_image(PACKAGE), tmp_path_factory.mktemp("sample"), GRAPH, SAMPLE, extra=extra)


@pytest.fixture
def start(run_directory, runtime_image, sample):
    """Run the Tasks, or those that are selected. `changed` replaces settings in the profile."""
    def start(regions, calls, selector=(), changed=(), graph=None, **options):
        image, profile = runtime_image(PACKAGE), (EXAMPLE / "profile.toml").read_text()
        for before, after in changed:
            assert before in profile
            profile = profile.replace(before, after)
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": image}, cores=4, memory="4g",
                            files=inputs(image, regions, calls, **options) | sample | {"profile.toml": profile} | ({"graph.gbz": graph} if graph else {}))
        run.run(*selector)
        return run
    return start


@pytest.fixture
def ask(start):
    def ask(regions, calls, selector=(), **options):
        run = start(regions, calls, selector, **options)
        run.wait(*selector)
        return run.results / "S1/A3"
    return ask


def test_the_answers(ask):
    calls = [call("het", SNV["het"]), call("hom", SNV["hom"]), call("absent", SNV["absent"]), call("unknown", SNV["unknown"]), call("repeat", ONE_UNIT),
             call("inside", INSIDE_IT), call("beside", SNV["beside"]), call("deletion", LONG_DELETION), call("insertion", LONG_INSERTION), call("run", SNV["run"]), call("deep", SNV["deep"]), call("x", ON_X), call("chr2", ON_CHR2)]
    results = ask([region(record) for record in calls], calls)
    answers = {name: (row["status"], row["copies"]) for name, row in rows(results / "graph/answers.tsv").items()}
    assert answers == {
        "het": ("judged", "1"), "hom": ("judged", "2"), "absent": ("judged", "0"),
        # vg call gives such a call the genotype of the reference, or of the allele that is nearest to it.
        "unknown": ("not_in_graph", "."), "repeat": ("poor_fit", "."),
        # The sample has a longer deletion around the first one, which the graph lacks. The place of the second one is on one copy alone.
        # By their paths alone, all reads would have both of them.
        "inside": ("poor_fit", "."), "beside": ("unclear", "."),
        # The graph has the insertion without one of its 120 bases.
        "deletion": ("judged", "1"), "insertion": ("judged", "1"),
        # A run of one base beside this one is shorter in all of its reads, which is a frequent mistake, and says nothing about the call.
        "run": ("judged", "1"),
        "deep": ("too_many_reads", "."), "x": ("judged", "1"), "chr2": ("no_graph", ".")}
    # The sample is a man, so the call on chrX is on the only copy.
    ploidy = {name: row["ploidy"] for name, row in rows(results / "graph/answers.tsv").items() if row["status"] == "judged"}
    assert ploidy == dict.fromkeys(("het", "hom", "absent", "deletion", "insertion", "run"), "2") | {"x": "1"}
    assert metrics(results / "graph/metrics.json") == {"second_look_calls_without_graph": 1}


def test_the_same_calls_in_a_sample_with_two_copies_of_x(ask):
    """The reads are of one copy, but nothing says so. A call outside the graph's contigs, and a chromosome without calls, change no job."""
    calls = [call("x", ON_X)]
    results = ask([region(record) for record in calls], calls, karyotype="XX")
    assert {name: (row["status"], row["copies"]) for name, row in rows(results / "graph/answers.tsv").items()} == {"x": ("judged", "2")}


def test_the_graph_is_asked_also_when_the_list_of_calls_is_long(ask):
    """A real sample has far more calls that are not examined than others. The first call is examined, and the column alone is larger than the buffer of a pipe."""
    length = len(small_graph.GENOME["chr1"])
    symbolic = [call(f"cnv{number}", ("chr1", position := 6000 + number % (length - 6000), at("chr1", position), "<DEL>")) for number in range(20000)]
    calls = [call("het", SNV["het"]), *sorted(symbolic, key=lambda record: int(record.split("\t")[1]))]
    results = ask([region(record) for record in calls], calls)
    status = [row["status"] for row in rows(results / "windows/windows.tsv").values()]
    assert status[0] == "examine" and set(status[1:]) == {"no_sequence"} and len("\n".join(status)) > 3 * 65536
    answer = rows(results / "graph/answers.tsv")["het"]
    assert (answer["status"], answer["copies"]) == ("judged", "1")
    assert metrics(results / "graph/metrics.json") == {"second_look_calls_without_graph": 0}


@pytest.mark.parametrize("paths, reason", [
    # The graph of another assembly has no path of GRCh38 at all.
    ({"GRCh38": "GRCh37"}, "The graph has none of the chromosomes"),
    ({"GRCh38\t0\tchrY\t0\t3000": "GRCh38\t0\tchrX\t50000\t53000"}, "The graph has chrX in several parts that are not joined"),
], ids=["no chromosome", "several parts"])
def test_a_graph_that_cannot_be_split_stops_the_sample(start, runtime_image, tmp_path, paths, reason):
    """Otherwise its calls would look like calls on a chromosome that the graph does not have."""
    text = small_graph.gfa(GRAPH, ("chr1", "chrX", "chrY"))
    for name, other in paths.items():
        assert name in text
        text = text.replace(name, other)
    (tmp_path / "graph.gfa").write_text(text)
    in_image(runtime_image(PACKAGE), tmp_path, "vg gbwt --gbz-format --graph-name graph.gbz --gfa-input graph.gfa", stderr=subprocess.DEVNULL)
    run = start([region(call("x", ON_X))], [call("x", ON_X)], graph=tmp_path / "graph.gbz")
    assert run.gwflow("wait", "--interval", "1", check=False).returncode
    assert reason in run.failure_logs()


def choices(results):
    return {name: row["status"] for name, row in rows(results / "windows/windows.tsv").items()}


ONLY_WINDOWS = "windows__S1.A3",


def test_calls_that_the_graph_cannot_judge_are_listed_with_the_reason(ask):
    symbolic = call("cnv", ("chr1", 6000, at("chr1", 6000), "<DEL>"))
    calls = [call("snv", SNV["het"]), symbolic, call("open", insertion(7000, "ACGN" * 20)), call("long", deletion(8000, 10001)),
             call("run", deletion(RUN - 1, 1)), call("decoy", SNV["hom"])]
    results = ask([region(record) for record in calls], calls, ONLY_WINDOWS)
    assert choices(results) == {"snv": "examine", "cnv": "no_sequence", "open": "no_sequence", "long": "too_long", "run": "homopolymer", "decoy": "examine"}
    assert metrics(results / "windows/metrics.json") == {
        "second_look_regions": 2, "second_look_regions_above_cap": 0, "second_look_regions_not_examinable": 4}


def test_a_conflict_needs_every_call_of_its_region(ask):
    """One call that the graph cannot judge leaves the other side of the conflict open. With one caller, each call stands for itself."""
    pairs = [[call(f"{name}_snv", snv(position)), call(f"{name}_symbolic", ("chr1", position + 10, at("chr1", position + 10), "<DEL>"))]
             for name, position in (("conflict", 1000), ("alone", 2000))]
    similar = call("similar", LONG_INSERTION)
    regions = [region(*pairs[0], reason="conflict"), region(*pairs[1]), region(similar, reason="conflict", other="deepvariant:chr1_11001_INS_119")]
    assert choices(ask(regions, [*pairs[0], *pairs[1], similar], ONLY_WINDOWS)) == {
        "conflict_snv": "incomplete_region", "conflict_symbolic": "no_sequence", "alone_snv": "examine", "alone_symbolic": "no_sequence", "similar": "similar_call"}


def test_the_cap_holds_for_the_whole_sample_and_conflicts_come_first(ask):
    """What is above the cap is listed. A region that the graph cannot judge takes no place."""
    reasons = {1000: "one_caller", 2000: "one_caller", 3000: "one_error_mode", 4000: "conflict", 5500: "not_compared"}
    calls = {reason_at: call(f"v{reason_at}", snv(reason_at)) for reason_at in reasons}
    symbolic = call("cnv", ("chr1", 6000, at("chr1", 6000), "<DEL>"))
    results = ask([*(region(calls[position], reason=reason) for position, reason in reasons.items()), region(symbolic, reason="conflict")],
                  [*calls.values(), symbolic], ONLY_WINDOWS, changed=[("max_regions = 100", "max_regions = 3")])
    assert choices(results) == {"v1000": "above_cap", "v2000": "above_cap", "v3000": "examine", "v4000": "examine", "v5500": "examine", "cnv": "no_sequence"}
    assert metrics(results / "windows/metrics.json") == {
        "second_look_regions": 3, "second_look_regions_above_cap": 2, "second_look_regions_not_examinable": 1}


def test_a_sample_without_anything_to_examine(ask):
    """Every job still writes its output. The answers say why no call was examined."""
    results = ask([region(call("het", SNV["het"]))], [call("het", SNV["het"])], changed=[("max_regions = 100", "max_regions = 0")])
    assert [list(row.values()) for row in rows(results / "graph/answers.tsv").values()] == [["het", "above_cap", ".", ".", ".", ".", "."]]


def test_a_missing_call_stops_the_sample_without_naming_it(start):
    run = start([region(call("het", SNV["het"]))], [call("another", SNV["hom"])], ONLY_WINDOWS)
    assert run.gwflow("wait", *ONLY_WINDOWS, "--interval", "1", check=False).returncode
    logs = run.failure_logs()
    assert "The callset does not have all calls of the list of regions" in logs and "het" not in logs
