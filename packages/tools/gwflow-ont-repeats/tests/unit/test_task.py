import json
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_repeats import Reference, RepeatCatalogue, RepeatParameters, Resources, repeat_loci, repeats
from gwflow_ont_samples import AlignedSample

ENTRIES = [{"id": name, "gene": gene, "chrom": "chr4", "start_hg38": start, "stop_hg38": start + 57} for name, gene, start in (("HD_HTT", "HTT", 3074876), ("CANVAS_RFC1", "RFC1", 39348424))]
VALUES = {"loci": ["HD_HTT"], "min_reads": 3, "min_mapping_quality": 10, "min_base_quality": 0}


class RepeatTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name, "catalogue.json")
        self.path.write_text(json.dumps(ENTRIES))

    def build(self, version="STRchive v1.0.0", resources=Resources(), karyotype="/align/karyotype.json", image="/local/example.sif", alignment=None, **values):
        return repeats(alignment=alignment or AlignedSample("S1.A3", "/reads.bam", "/reads.bam.bai"), karyotype=karyotype, reference=Reference("/genome.fa", "/genome.fa.fai"),
                       catalogue=RepeatCatalogue(self.path, version), parameters=RepeatParameters(**VALUES | values), resources=resources, image=image)

    def test_the_loci_are_those_that_were_chosen_and_name_the_catalogue(self):
        locus, = repeat_loci(RepeatCatalogue(self.path, "STRchive v1.0.0"), ["CANVAS_RFC1"])
        self.assertEqual((locus.name, locus.genes, locus.regions), ("CANVAS_RFC1", ["RFC1"], [("chr4", 39348424, 39348481)]))
        self.assertIn("STRchive v1.0.0", locus.title)

    def test_validate_before_submission(self):
        for options in ({"loci": []}, {"loci": "HD_HTT"}, {"loci": ["HD_HTT", "HD_HTT"]}, {"loci": ["NONE_X"]}, {"min_reads": 0}, {"min_mapping_quality": -1},
                        {"min_base_quality": 1.5}, {"version": ""}, {"karyotype": None}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.build(**options)
        for options in ({"alignment": "/reads.bam"}, {"resources": {"memory": "1g"}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                self.build(**options)

    def test_everything_that_can_change_the_result_changes_the_command(self):
        def command(**options):
            return self.build(**options).targets["measure"].spec

        changes = {"loci": ["CANVAS_RFC1"], "min_reads": 4, "min_mapping_quality": 1, "min_base_quality": 1, "version": "STRchive v2.0.0", "resources": Resources(cores=3)}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
        self.assertEqual(set(self.build().retained), {"result", "alleles", "longtr", "strdust", "versions"})
