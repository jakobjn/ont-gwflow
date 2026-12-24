import unittest

from gwflow_ont_minigraph import (
    AlignParameters, GraphIndex, IndexParameters, Resources, gaf_projection, minigraph_align, minigraph_index,
)
from gwflow_ont_samples import SampleReads

IMAGE = {"image": "/local/example.sif"}
READS = SampleReads("S1", {"R1": "/reads/R1/reads.bam", "R2": "/reads/R2/reads.bam"})
INDEX = GraphIndex(xg="/graph/a.xg", segments="/graph/a.tsv", contigs="/graph/b.tsv")


def index(contig_prefix="GRCh38#0#", **options):
    return minigraph_index(gfa="/graph/hprc.gfa.gz", fai="/bundle/genome.fa.fai", parameters=IndexParameters(contig_prefix),
                           **IMAGE | options)


def align(preset="lr", reads=READS, **options):
    return minigraph_align(reads=reads, gfa="/graph/hprc.gfa.gz", parameters=AlignParameters(preset), **IMAGE | options)


def project(reads=READS, **options):
    return gaf_projection(reads=reads, gaf="/arm/graph.gaf.gz", index=INDEX, fai="/bundle/genome.fa.fai", **IMAGE | options)


class ArmTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: align("lr -N 5"), lambda: align(""), lambda: Resources(0, "1g", "1:00:00"),
                              lambda: index(image="relative.sif"), lambda: GraphIndex("a.xg", None, "b.tsv")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: IndexParameters(None), lambda: align(reads={"R1": "reads.bam"}),
                              lambda: project(reads=["reads.bam"]), lambda: project(resources={"cores": 1})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_staged_inputs_and_results(self):
        runs = {"R1.bam": "/reads/R1/reads.bam", "R2.bam": "/reads/R2/reads.bam"}
        for task, target, staged, retained in (
            (index(), "index", {"graph.gfa": "/graph/hprc.gfa.gz", "genome.fa.fai": "/bundle/genome.fa.fai"},
             {"xg", "segments", "contigs", "versions"}),
            (align(), "align", runs | {"graph.gfa": "/graph/hprc.gfa.gz"}, {"gaf", "metrics", "versions"}),
            (project(), "project", runs | {"graph.gaf.gz": "/arm/graph.gaf.gz", "graph.xg": "/graph/a.xg",
                                           "graph.segments.tsv": "/graph/a.tsv", "graph.contigs.tsv": "/graph/b.tsv",
                                           "genome.fa.fai": "/bundle/genome.fa.fai"}, {"bam", "bai", "metrics", "versions"}),
        ):
            with self.subTest(target):
                self.assertEqual(set(task.targets), {target})
                self.assertEqual(str(task.targets[target].image), "/local/example.sif")
                self.assertEqual(task.targets[target].stage_as, staged)
                self.assertEqual(set(task.retained), retained)

    def test_analysis_and_cores_change_the_command(self):
        def command(task):
            target, = task.targets.values()
            return target.spec

        self.assertNotEqual(command(index()), command(index("")))
        self.assertNotEqual(command(project()), command(project(reads=SampleReads("S2", READS.runs))))
        for build in (index, align, project):
            with self.subTest(build.__name__):
                commands = [command(build(resources=Resources(*options)))
                            for options in ((4, "8g", "1:00:00"), (4, "9g", "2:00:00"), (8, "8g", "1:00:00"))]
                self.assertEqual(commands[0], commands[1])
                self.assertNotEqual(commands[0], commands[2])
