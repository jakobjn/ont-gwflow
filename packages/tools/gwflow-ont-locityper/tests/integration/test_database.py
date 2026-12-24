"""What Locityper makes of a synthetic pangenome, and what it must not pass over in silence."""

import gzip
import io
import json
import tarfile
from pathlib import Path

import pytest
import synthetic_graph as graph

EXAMPLE = Path(__file__).resolve().parents[2] / "example"


@pytest.fixture
def example(run_directory, runtime_image):
    image = runtime_image("gwflow-ont-locityper")
    return lambda **files: run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})


def database(run):
    """The final region of each locus, and its haplotypes by name."""
    with tarfile.open(run.results / "database/database.tar") as archive:
        files = {name: archive.extractfile(name).read() for name in archive.getnames() if archive.getmember(name).isfile()}
    loci = {}
    for name, content in files.items():
        if name.endswith("/haplotypes.fa.gz"):
            directory = name.rpartition("/")[0]
            contig, start, stop, locus = files[f"{directory}/ref.bed"].decode().split()
            records = gzip.open(io.BytesIO(content), "rt").read()[1:].split("\n>")
            haplotypes = {title: "".join(bases) for title, *bases in map(str.split, records)}
            loci[locus] = (contig, int(start), int(stop)), haplotypes
    return loci


def test_a_locus_holds_the_haplotypes_of_every_sample(example):
    run = example()
    run.run()
    run.wait()
    loci = database(run)
    assert {locus: region for locus, (region, _) in loci.items()} == {"INSERTION": ("chr1", 6250, 11250),
                                                                      "DELETION": ("chr1", 15250, 18250)}
    for region, haplotypes in loci.values():
        contig, start, stop = region
        assert haplotypes == {"GRCh38": graph.GENOME[contig][start:stop]} | {
            f"{sample}.{number}": graph.haplotype(sample, number, *region) for sample, number in graph.SAMPLES}
    assert json.loads((run.results / "database/versions.json").read_text()) == {"locityper": "1.8.2", "tabix": "1.25"}
    assert json.loads((run.results / "count/versions.json").read_text()) == {"jellyfish": "2.3.1"}


def test_a_locus_that_locityper_leaves_out_fails_the_task(example):
    """Locityper itself ends without an error. There is no variant on chrEBV."""
    run = example(**{"loci.bed": "chr1\t6250\t11250\tINSERTION\nchrEBV\t100\t1500\tEMPTY\n"})
    run.run()
    with pytest.raises(AssertionError, match="Locityper could not add these loci: EMPTY"):
        run.wait()
    assert not (run.results / "database").exists()
