"""How a release keeps the benchmark samples out of the files that a benchmark reads."""

import gzip
import hashlib
import io
import json
import subprocess
import tarfile
from pathlib import Path

import pytest
import synthetic_graph as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
SOURCE = {"version": "1", "license": "MIT", "note": "Made up"}
GRAPH = SOURCE | {"file": "tiny.gbz", "checksum": "md5:" + "01234567" * 4}
LOO_GRAPH = SOURCE | {"file": "tiny-eval.gbz", "checksum": "md5:" + "76543210" * 4}


@pytest.fixture
def problems(run_directory):
    """What gwflow says about a definition with these leave-one-out sources and samples."""
    def report(sources, samples=None):
        section = {} if samples is None else {"leave_one_out": {"samples": samples}}
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | section | {"sources": DEFINITION["sources"] | sources}})
        result = run.gwflow("status", check=False)
        assert result.returncode
        return result.stderr
    return report


@pytest.mark.parametrize("sample, reason", [
    ("HG002", "a benchmark sample of GIAB"),
    ("NA24385", "HG002, a benchmark sample of GIAB"),
    ("GM24385", "HG002, a benchmark sample of GIAB"),
    ("hg002.1", "a benchmark sample of GIAB"),
    ("HG003", "a benchmark sample of GIAB, and the father of HG002"),
    ("NA24695", "HG007, a benchmark sample of GIAB, and the mother of HG005"),
    ("NA12892", "the mother of HG001"),
    ("NA12882", "a child of HG001"),
    ("NA19238", "the mother of NA19240"),
    ("NA18913", "a child of NA19238, the mother of NA19240"),
])
def test_a_benchmark_sample_or_a_relative_is_refused(problems, sample, reason):
    message = problems({"loo_vg_graph": LOO_GRAPH}, ["GRCh38", "HG00097", sample])
    assert f"leave_one_out.samples: {sample} is {reason}" in message
    assert "HG00097" not in message


def test_leave_one_out_files_need_their_samples_and_the_reverse(problems):
    assert "sources.loo_vg_graph: needs the section leave_one_out" in problems({"loo_vg_graph": LOO_GRAPH})
    assert "leave_one_out: needs a source" in problems({"vg_graph": GRAPH}, ["HG00097"])


def test_the_same_file_cannot_serve_production_and_the_benchmark(problems):
    message = problems({"vg_graph": GRAPH, "loo_vg_graph": GRAPH | {"file": "copy.gbz"}}, ["HG00097"])
    assert "sources.loo_vg_graph: is the same file as vg_graph" in message


def test_an_unknown_leave_one_out_name_is_refused(problems):
    """Otherwise nothing would check the samples in the file."""
    assert "sources.loo_graph: the names with loo_ are" in problems({"loo_graph": LOO_GRAPH}, ["HG00097"])


def pangenome(*samples):
    """The SV graph, the graph with every haplotype, and the variants of some samples of the synthetic pangenome, as text."""
    genome = synthetic.GENOME
    contig, position, _, _ = synthetic.INSERTION
    sv_graph = [f"S\ts1\t{genome[contig][:position]}\tSN:Z:GRCh38#0#{contig}\tSO:i:0\tSR:i:0",
                f"S\ts2\t{genome[contig][position:]}\tSN:Z:GRCh38#0#{contig}\tSO:i:{position}\tSR:i:0",
                f"S\ts3\t{'ACGT' * 25}\tSN:Z:{samples[0]}#1#{contig}\tSO:i:{position}\tSR:i:1",
                "L\ts1\t+\ts2\t+\t0M", "L\ts1\t+\ts3\t+\t0M", "L\ts3\t+\ts2\t+\t0M", ""]
    graph = [line for line in synthetic.gfa().splitlines(keepends=True)
             if not line.startswith("W") or line.split("\t")[1] in ("GRCh38", *samples)]
    rows = [line.split("\t") for line in synthetic.vcf().splitlines()]
    header = next(row for row in rows if row[0] == "#CHROM")
    columns = [*range(9), *map(header.index, samples)]
    variants = ["\t".join(row if len(row) == 1 else [row[column] for column in columns]) + "\n" for row in rows]
    return "\n".join(sv_graph), "".join(graph), "".join(variants)


@pytest.fixture
def release(run_directory, runtime_image, tmp_path):
    """The example with the real images and the synthetic genome. Each argument is a source with its content."""
    packages = {"fetch": "reference-fetch", "minimap2": "minimap2", "minigraph": "minigraph", "vg": "vg-giraffe", "vg_split": "graph-genotype", "locityper": "locityper"}
    images = {stage: runtime_image(f"gwflow-ont-{package}") for stage, package in packages.items()}

    def tool(stage, *command, **options):
        prefix = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{tmp_path}:/data", images[stage],
                  "micromamba", "run", "-p", "/opt/conda/envs/runtime"]
        return subprocess.run([*prefix, *command], check=True, stdout=subprocess.PIPE, **options).stdout

    def files(prefix, *samples):
        sv_graph, graph, variants = pangenome(*samples)
        (tmp_path / "graph.gfa").write_text(graph)
        tool("vg", "vg", "gbwt", "-G", "/data/graph.gfa", "-g", "/data/graph.gbz")
        return {f"{prefix}minigraph_gfa": sv_graph.encode(), f"{prefix}vg_graph": (tmp_path / "graph.gbz").read_bytes(),
                f"{prefix}pangenome_vcf": tool("locityper", "bgzip", input=variants.encode())}

    def create(sources, samples):
        contents = {"fasta": synthetic.fasta().encode()} | sources
        entries = {name: {"file": f"{name}.gz" if name.endswith("vcf") else name, "version": "1", "license": "CC0", "note": "Synthetic",
                          "checksum": f"sha256:{hashlib.sha256(content).hexdigest()}"} for name, content in contents.items()}
        definition = DEFINITION | {"sources": entries, "minigraph": {"contig_prefix": "GRCh38#0#"}, "leave_one_out": {"samples": samples}}
        run = run_directory(EXAMPLE, cores=4, memory="4g", files={
            "reference.json": definition, **{f"downloads/{entries[name]['file']}": content for name, content in contents.items()}})
        with (run.path / "site.toml").open("a") as site:
            for stage in ("minigraph", "vg", "vg_split", "locityper"):
                site.write(f'[resources.{stage}]\ncores = 1\nmemory = "1g"\nwalltime = "00:10:00"\n')
            site.write("[images]\n" + "".join(f'{stage} = "{image}"\n' for stage, image in images.items()))
        return run

    create.files = files
    return create


def test_a_release_has_the_same_files_with_and_without_the_benchmark_sample(release):
    loci = {"locityper_loci": b"chr1\t6250\t11250\tINSERTION\n"}
    run = release(release.files("", "A", "B", "C") | release.files("loo_", "B", "C") | loci, ["GRCh38", "B", "C"])
    run.run()
    run.wait()
    assert "files match the manifest" in run.command("ont-reference", "verify", "results/bundles/tiny_1/bundle.json").stdout
    bundle = run.results / "bundles/tiny_1/bundle.json"
    files = json.loads(bundle.read_text())["files"]

    left_out = {name.removeprefix("loo_") for name in files if name.startswith("loo_")} - {"samples"}
    assert left_out == {"minigraph_gfa", "minigraph_xg", "minigraph_segments", "minigraph_contigs", "vg_graph", "vg_haplotypes",
                        "vg_samples", "vg_distances", "vg_minimizers", "vg_zipcodes", "pangenome_vcf", "locityper_db",
                        *(f"vg_graph_chr{number}" for number in [*range(1, 23), "X", "Y"])}
    for name in left_out:
        production, benchmark = files[name], files[f"loo_{name}"]
        assert production["path"] != benchmark["path"]
        if "built_by" in production:
            same = ("tool", "version", "parameters")
            assert [production["built_by"][key] for key in same] == [benchmark["built_by"][key] for key in same]

    def content(name):
        return (bundle.parent / files[name]["path"]).read_bytes()

    for prefix in ("", "loo_"):
        assert content(prefix + "vg_graph_chrX") == b"The graph does not have this chromosome\n"
        assert len(content(prefix + "vg_graph_chr1")) > 100
        assert files[prefix + "vg_graph_chr1"]["built_by"]["from"] == [prefix + "vg_graph", "fai"]
    assert json.loads(content("loo_samples")) == {"loo_vg_graph": ["B", "C", "GRCh38"], "loo_minigraph_gfa": ["B", "GRCh38"],
                                                  "loo_pangenome_vcf": ["B", "C"]}
    for name, samples in (("locityper_db", {"A", "B", "C", "GRCh38"}), ("loo_locityper_db", {"B", "C", "GRCh38"})):
        with tarfile.open(fileobj=io.BytesIO(content(name))) as panel:
            haplotypes = gzip.decompress(panel.extractfile("database/loci/INSERTION/haplotypes.fa.gz").read()).decode()
        assert {line[1:].split(".")[0] for line in haplotypes.splitlines() if line.startswith(">")} == samples


def test_a_graph_with_a_sample_outside_the_list_gives_no_release(release):
    """For example, the production graph under the name of the leave-one-out graph."""
    graph = release.files("loo_", "A", "B", "C")["loo_vg_graph"]
    run = release({"loo_vg_graph": graph, "loo_minigraph_gfa": pangenome("B")[0].encode()}, ["GRCh38", "B", "C"])
    run.run()
    with pytest.raises(AssertionError, match="loo_vg_graph holds A, which is not in the list of its samples"):
        run.wait()
    assert not (run.results / "bundles").exists()
