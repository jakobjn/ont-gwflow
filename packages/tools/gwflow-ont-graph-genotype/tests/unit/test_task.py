import tempfile
import unittest
from pathlib import Path

from gwflow_ont_graph_genotype import (
    GenotypeParameters, GenotypeReference, GenotypeResources, OpenCalls, PangenomeIndex, WindowParameters, WindowResources, choose_windows, graph_genotypes,
)
from gwflow_ont_samples import AlignedSample, Callset

WINDOWS = {"max_regions": 10000, "max_allele_length": 10000, "min_homopolymer_length": 7}
GENOTYPES = {"min_genotype_quality": 20, "min_reads": 10, "max_window_reads": 200, "min_sequence_similarity": 0.95, "min_homopolymer_length": 7}
CONTIGS = {"chr1": 1000, "chr2": 900, "chrX": 800, "chrY": 700, "chrM": 100, "chrUn_KN707606v1_decoy": 90}
IMAGE = "/local/example.sif"


def reference(contigs=CONTIGS, par_regions="/bundle/par.bed"):
    return GenotypeReference("/bundle/genome.fa", "/bundle/genome.fa.fai", contigs, par_regions)


def windows(calls=OpenCalls(Callset("S1.A3", "/tiers/calls.vcf.gz", "/tiers/calls.vcf.gz.tbi"), "/tiers/unresolved.bed.gz"), resources=WindowResources(), image=IMAGE,
            **changed):
    return choose_windows(calls=calls, reference=reference(), parameters=WindowParameters(**WINDOWS | changed), resources=resources, image=image)


def genotypes(chosen="/windows/windows.tsv", reference=reference(), resources=GenotypeResources(), image=IMAGE, parts=None, **changed):
    return graph_genotypes(
        windows=chosen, callset="/tiers/calls.vcf.gz", alignment=AlignedSample("S1.A3", "/align/a.bam", "/align/a.bam.bai"), karyotype="/align/karyotype.json",
        reference=reference, graph=PangenomeIndex("/bundle/graph.gbz", "/bundle/graph.dist", "/bundle/graph.min", "/bundle/graph.zipcodes",
                                                   {name: f"/bundle/{name}.gbz" for name in reference.chromosomes} if parts is None else parts),
        parameters=GenotypeParameters(**GENOTYPES | changed), resources=resources, image=image)


class GraphTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
                lambda: windows(max_regions=-1), lambda: windows(max_allele_length=0), lambda: windows(min_homopolymer_length=7.5), lambda: windows(image="relative.sif"),
                lambda: OpenCalls(Callset("S1.A3", "a", "b"), None), lambda: genotypes(chosen=None), lambda: genotypes(parts={"chr1": "/chr1.gbz"}), lambda: genotypes(min_genotype_quality=0),
                lambda: genotypes(min_sequence_similarity=95), lambda: genotypes(image="relative.sif"), lambda: reference(par_regions=None),
                lambda: reference({"chrM": 100}), lambda: PangenomeIndex("/bundle/graph.gbz", None, "/bundle/graph.min", "/bundle/graph.zipcodes", {}),
                lambda: GenotypeResources(map_cores=0)):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: windows(resources={"memory": "1g"}), lambda: genotypes(resources=WindowResources()), lambda: OpenCalls("/tiers/calls.vcf.gz", "b")):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_one_job_for_each_chromosome_of_the_reference(self):
        """The contigs of the FASTA index decide which jobs there are, and nothing else does."""
        with tempfile.TemporaryDirectory() as directory:
            fai = Path(directory, "genome.fa.fai")
            fai.write_text("".join(f"{name}\t{length}\t6\t{length}\t{length + 1}\n" for name, length in CONTIGS.items()))
            task = genotypes(reference=GenotypeReference.from_index("/bundle/genome.fa", fai, "/bundle/par.bed"))
        self.assertEqual(set(task.targets), {"map", "genotype_chr1", "genotype_chr2", "genotype_chrX", "genotype_chrY", "gather"})
        human = genotypes(reference=reference({f"chr{name}": 1000 for name in [*range(1, 23), "X", "Y"]}))
        self.assertEqual(sum(name.startswith("genotype_") for name in human.targets), 24)

    def test_retained_results(self):
        self.assertEqual(set(windows().retained), {"windows", "metrics", "versions"})
        self.assertEqual(set(genotypes().retained), {"answers", "metrics", "versions"})

    def test_every_parameter_changes_a_command(self):
        def commands(build, **options):
            return tuple(target.spec for target in build(**options).targets.values())

        for build, values, resources in ((windows, WINDOWS, WindowResources(memory="8g")), (genotypes, GENOTYPES, GenotypeResources(memory="64g"))):
            changed = {name: value / 2 if isinstance(value, float) else value + 1 for name, value in values.items()}
            with self.subTest(build=build.__name__):
                self.assertEqual(len({commands(build), *(commands(build, **{name: value}) for name, value in changed.items())}), len(values) + 1)
                self.assertEqual(commands(build), commands(build, resources=resources))

    def test_the_command_line_names_no_sample(self):
        for task in (windows(), genotypes()):
            for name, target in task.targets.items():
                with self.subTest(target=name):
                    self.assertNotIn("S1", target.spec)
