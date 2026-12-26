import tempfile
import unittest
from pathlib import Path

from gwflow_ont_modkit import ImprintedRegions, ModkitParameters, Reference, Resources, methylation_loci, modkit
from gwflow_ont_samples import AlignedSample

# The format of the published list
REGIONS = """Chromosome\tStart\tEnd\tMethylated_allele\tName\tReference
chr11\t1997582\t2003557\tPaternal\tH19,H19/IGF2\tAda,Ben,Cy
chr15\t23857016\t23861887\tMaternal\tRP11-484P15.1\tAda,Ben,Ben
chr15\t25038500\t25057251\tPaternal\tSNORD116Cluster,SNHG14\tAda,Ben,Cy
chr20\t58887966\t58890443\tMaternal\tGNAS_Ex1A,GNAS\tAda,Ben,Cy,Dee
"""
VALUES = {"min_studies": 3, "min_mapping_quality": 10, "unsure_calls": 0.1}


class ModkitTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name, "regions.tsv")
        self.path.write_text(REGIONS)

    def build(self, version="PatMat v1.0.0", resources=Resources(), karyotype="/align/karyotype.json", image="/local/example.sif", alignment=None, **values):
        return modkit(alignment=alignment or AlignedSample("S1.A3", "/reads.bam", "/reads.bam.bai"), karyotype=karyotype, reference=Reference("/genome.fa", "/genome.fa.fai"),
                      regions=ImprintedRegions(self.path, version), parameters=ModkitParameters(**VALUES | values), resources=resources, image=image)

    def test_the_loci_are_the_regions_that_enough_studies_found(self):
        loci = methylation_loci(ImprintedRegions(self.path, "PatMat v1.0.0"), 3)
        self.assertEqual([(locus.name, locus.genes) for locus in loci],
                         [("H19_chr11_1997583", ["H19", "IGF2"]), ("SNHG14_chr15_25038501", ["SNHG14"]), ("GNAS_chr20_58887967", ["GNAS"])])
        self.assertEqual(loci[0].regions, [("chr11", 1997582, 2003557)])
        self.assertIn("PatMat v1.0.0", loci[0].title)
        self.assertIn("father", loci[0].title)

    def test_validate_before_submission(self):
        for options in ({"min_studies": 0}, {"min_studies": 6}, {"min_mapping_quality": -1}, {"unsure_calls": 1}, {"version": ""}, {"karyotype": None}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.build(**options)
        for options in ({"alignment": "/reads.bam"}, {"resources": {"memory": "1g"}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                self.build(**options)
        self.path.write_text("chr11\t1997582\t2003557\n")
        with self.assertRaisesRegex(ValueError, "no column"):
            self.build()

    def test_everything_that_can_change_the_result_changes_the_command(self):
        def command(**options):
            return self.build(**options).targets["measure"].spec

        changes = {"min_studies": 4, "min_mapping_quality": 1, "unsure_calls": 0.2, "version": "PatMat v2.0.0", "resources": Resources(cores=3)}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
        self.assertEqual(set(self.build().retained), {"result", "methylation", "versions"})
