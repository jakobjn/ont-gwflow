import json
import re
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, Resources, deepvariant
from gwflow_ont_samples import AlignedSample

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
# The first contigs in the index of GRCh38-GIABv3, and two of the others.
GRCH38 = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259, "chr6": 170805979, "chr7": 159345973,
    "chr8": 145138636, "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309, "chr13": 114364328, "chr14": 107043718,
    "chr15": 101991189, "chr16": 90338345, "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
    "chr22": 50818468, "chrX": 156040895, "chrY": 57227415, "chrM": 16569, "chr1_KI270706v1_random": 175055, "chrEBV": 171823,
}


def reference(contigs=GRCH38, par_regions="/bundle/par.bed"):
    return CallingReference("/bundle/genome.fa", "/bundle/genome.fa.fai", contigs, par_regions)


def build(contigs=GRCH38, shards=14, model="ONT_R104", **options):
    return deepvariant(**{"alignment": ALIGNMENT, "reference": reference(contigs), "karyotype": "/align/karyotype.json",
                          "parameters": DeepVariantParameters(model, shards), "image": "/local/example.sif"} | options)


def regions(task):
    """The contigs that each job calls, by the name of the job."""
    return {name: re.search(r"--regions[= ]\W*(chr[\w ]+)", target.spec)[1].split()
            for name, target in task.targets.items() if name != "gather"}


class ShardTests(unittest.TestCase):
    def test_the_human_genome_has_shards_of_similar_length_in_the_order_of_the_reference(self):
        found = regions(build())
        self.assertEqual([*found], [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9_to_chr10", "chr11_to_chr12", "chr13_to_chr14",
            "chr15_to_chr17", "chr18_to_chr21", "chr22_to_chrY"])
        self.assertEqual(found["chr18_to_chr21"], ["chr18", "chr19", "chr20", "chr21"])
        called = [contig for contigs in found.values() for contig in contigs]
        self.assertEqual(called, [f"chr{number}" for number in range(1, 23)] + ["chrX", "chrY"])

    def test_every_number_of_shards_covers_each_contig_once(self):
        for shards in range(1, 30):
            with self.subTest(shards=shards):
                found = regions(build(shards=shards))
                self.assertLessEqual(len(found), shards)
                self.assertEqual([contig for contigs in found.values() for contig in contigs], [*GRCH38][:24])

    def test_a_small_reference_has_fewer_shards(self):
        self.assertEqual(regions(build({"chr20": 200000, "chrM": 16569}, reference=reference({"chr20": 200000, "chrM": 16569}, None))),
                         {"chr20": ["chr20"]})


class DefinitionTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid, reason in (
            (lambda: build(shards=0), "shards must be"),
            (lambda: build(shards=True), "shards must be"),
            (lambda: build(model="ONT_R9"), "model must be one of"),
            (lambda: build(karyotype=None), "karyotype"),
            (lambda: reference({"chrM": 16569}), "none of chr1 to chr22, chrX, and chrY"),
            (lambda: reference({"X": 156040895}), "none of chr1 to chr22, chrX, and chrY"),
            (lambda: reference({"chr1": 0}), "length"),
            (lambda: reference(par_regions=None), "chrX and chrY need par_regions"),
            (lambda: CallingReference("", "/bundle/genome.fa.fai", {"chr1": 1000}), "FASTA"),
            (lambda: Resources(cores=0), "cores"),
            (lambda: build(image="relative.sif"), "absolute"),
        ):
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_only_the_jobs_with_chrx_or_chry_read_the_karyotype(self):
        targets = build().targets
        readers = {name for name, target in targets.items() if "/align/karyotype.json" in target.inputs}
        self.assertEqual(readers, {"chr22_to_chrY"})
        self.assertEqual({name for name, target in targets.items() if "/bundle/par.bed" in target.inputs}, readers)

    def test_the_jobs_and_their_commands_are_the_same_for_every_karyotype(self):
        plans = []
        with tempfile.TemporaryDirectory() as directory:
            document = Path(directory, "karyotype.json")
            for sex_chromosomes in ("XY", "XX", "XXY", "not_confident"):
                document.write_text(json.dumps({"schema_version": 1, "sex_chromosomes": sex_chromosomes}))
                plans.append({name: target.spec for name, target in build(karyotype=str(document)).targets.items()})
        self.assertTrue(all(plan == plans[0] for plan in plans))

    def test_results(self):
        self.assertEqual(set(build().retained), {"vcf", "tbi", "gvcf", "gvcf_tbi", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        def commands(**options):
            return json.dumps({name: target.spec for name, target in build(**options).targets.items()})

        self.assertNotEqual(commands(), commands(shards=13))
        self.assertNotEqual(commands(), commands(model="PACBIO"))
        self.assertNotEqual(commands(), commands(resources=Resources(cores=8)))
        self.assertNotEqual(commands(), commands(alignment=AlignedSample("S2.A3", ALIGNMENT.bam, ALIGNMENT.bai)))
        self.assertEqual(commands(), commands(resources=Resources(memory="8g", walltime="12:00:00", gather_memory="8g")))
