import unittest

from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_severus import Resources, SeverusParameters, rearrangement_loci, severus

VALUES = {"min_share": 0.05, "min_mapping_quality": 10, "min_sv_length": 50, "max_junction_distance": 50, "max_distance": 500}
CONTIGS = {"chr1": 1000, "chrX": 500, "chrM": 16569, "chr1_KI270706v1_random": 800}


def build(alignment=AlignedSample("S1.A3", "/reads.bam", "/reads.bam.bai"), callset=Callset("S1.A3", "/calls.vcf.gz", "/calls.vcf.gz.tbi"), tandem_repeats="/repeats.bed",
          contigs=CONTIGS, resources=Resources(), image="/local/example.sif", **values):
    return severus(alignment=alignment, callset=callset, tandem_repeats=tandem_repeats, contigs=contigs, parameters=SeverusParameters(**VALUES | values),
                   resources=resources, image=image)


class SeverusTests(unittest.TestCase):
    def test_the_loci_cover_the_main_chromosomes(self):
        loci = rearrangement_loci(CONTIGS)
        self.assertEqual([locus.name for locus in loci], ["inversions", "translocations", "complex"])
        self.assertEqual({tuple(locus.regions) for locus in loci}, {(("chr1", 0, 1000), ("chrX", 0, 500))})

    def test_validate_before_submission(self):
        for options in ({"min_share": 0}, {"min_share": 1.5}, {"min_mapping_quality": -1}, {"min_sv_length": 0}, {"max_distance": 1.5}, {"max_junction_distance": 0},
                        {"tandem_repeats": None}, {"contigs": {"scaffold": 5}}, {"image": "relative.sif"}, {"callset": Callset("S2.A3", "/calls.vcf.gz", "/calls.vcf.gz.tbi")}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for options in ({"alignment": "/reads.bam"}, {"callset": "/calls.vcf.gz"}, {"resources": {"memory": "1g"}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                build(**options)

    def test_everything_that_can_change_the_result_changes_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        changes = {name: 0.1 if name == "min_share" else 7 for name in VALUES} | {"contigs": {"chr1": 1000}, "resources": Resources(cores=3)}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
        self.assertEqual(set(build().retained), {"result", "calls", "clusters", "versions"})
