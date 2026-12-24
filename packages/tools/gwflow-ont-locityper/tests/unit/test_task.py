import unittest

from gwflow_ont_locityper import Pangenome, Resources, kmer_counts, locus_database

PANGENOME = Pangenome("p.vcf.gz", "g.fa", "g.fa.fai", "c.jf")


def database(**options):
    return locus_database(pangenome=PANGENOME, loci="l.bed", **({"image": "/local/example.sif"} | options))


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
