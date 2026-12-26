import tempfile
import unittest
from pathlib import Path

from gwflow_ont_locityper import GenotypeParameters, Panel, Pangenome, Resources, kmer_counts, locus_database, locus_genotypes, panel_loci
from gwflow_ont_module_result import Locus
from gwflow_ont_samples import AlignedSample

PANGENOME = Pangenome("p.vcf.gz", "g.fa", "g.fa.fai", "c.jf")


def database(**options):
    return locus_database(pangenome=PANGENOME, loci="l.bed", **({"image": "/local/example.sif"} | options))


def genotypes(**options):
    return locus_genotypes(**{"sample": AlignedSample("S1.A3", "a.bam", "a.bam.bai"), "karyotype": "k.json", "panel": Panel("g.fa", "g.fa.fai", "c.jf", "d.tar"),
                              "loci": [Locus("HLA-A", "HLA-A", regions=[("chr6", 100, 200)], decides=())], "parameters": GenotypeParameters("chr17:72062001-76562000"),
                              "image": "/local/example.sif"} | options)


class LocityperTests(unittest.TestCase):
    def test_validate_before_submission(self):
        with self.assertRaises(ValueError):
            database(image="relative.sif")
        with self.assertRaises(TypeError):
            locus_database(pangenome="p.vcf.gz", loci="l.bed", image="/local/example.sif")
        with self.assertRaises(ValueError):
            Resources(0, "1g", "1:00:00")

    def test_staged_inputs_and_results(self):
        target = database().targets["database"]
        self.assertEqual(target.stage_as, {"pangenome.vcf.gz": "p.vcf.gz", "genome.fa": "g.fa", "genome.fa.fai": "g.fa.fai",
                                           "counts.jf": "c.jf", "loci.bed": "l.bed"})
        self.assertEqual(set(database().retained), {"database", "versions"})
        self.assertEqual(set(kmer_counts(fasta="g.fa", image="/local/example.sif").retained), {"counts", "versions"})

    def test_memory_and_time_do_not_change_the_command(self):
        spec = database(resources=Resources(8, "40g", "12:00:00")).targets["database"].spec
        self.assertEqual(spec, database(resources=Resources(8, "50g", "10:00:00")).targets["database"].spec)

    def test_validate_the_genotyping_before_submission(self):
        for options in ({"loci": []}, {"karyotype": None}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                genotypes(**options)
        for options in ({"panel": "d.tar"}, {"sample": "a.bam"}, {"parameters": {}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                genotypes(**options)
        for region in ("chr17", "", None):
            with self.subTest(region=region), self.assertRaises(ValueError):
                GenotypeParameters(region)
        with self.assertRaises(ValueError):
            Panel("g.fa", "g.fa.fai", None, "d.tar")

    def test_only_what_matters_changes_the_command_of_the_genotyping(self):
        spec = genotypes().targets["genotype"].spec
        self.assertNotEqual(spec, genotypes(parameters=GenotypeParameters("chr1:1-2")).targets["genotype"].spec)
        self.assertNotEqual(spec, genotypes(loci=[Locus("HLA-B", "HLA-B", regions=[("chr6", 300, 400)], decides=())]).targets["genotype"].spec)
        self.assertEqual(spec, genotypes(resources=Resources(8, "50g", "10:00:00")).targets["genotype"].spec)

    def test_the_loci_of_a_panel_come_from_its_bed_file(self):
        with tempfile.TemporaryDirectory() as directory:
            bed = Path(directory, "loci.bed")
            bed.write_text("# The loci of the laboratory\nchr6\t29941259\t29949572\tHLA-A\nchr19\t100\t200\tKIR\textra\n")
            self.assertEqual([(locus.name, locus.regions) for locus in panel_loci(bed)], [("HLA-A", [("chr6", 29941259, 29949572)]), ("KIR", [("chr19", 100, 200)])])
            bed.write_text("# none\n")
            with self.assertRaises(ValueError):
                panel_loci(bed)
