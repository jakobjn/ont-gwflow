import unittest

from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences, cnv_evidence
from gwflow_ont_samples import AlignedSample, Callset

ALIGNMENT = AlignedSample("S1.A3", "/align/a.bam", "/align/a.bam.bai")
VARIANTS = Callset("S1.A3", "/small/calls.vcf.gz", "/small/calls.vcf.gz.tbi")
REFERENCES = {"fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai", "qdnaseq_bins": "/bundle/bins.rda", "par_regions": "/bundle/par.bed"}
TABLE = {
    "coverage": {"min_mapping_quality": 20}, "spectre": {"bin_size": 1000, "min_length": 100_000},
    "qdnaseq": {"min_mapping_quality": 37, "min_reads_per_bin": 5, "segment_alpha": 1e-10, "segment_undo_sd": 1, "loss_below": 1.5, "gain_above": 2.5},
    "cnvpytor": {"bin_size": 5000, "min_reads_per_bin": 5, "max_p_value": 0.001, "max_low_mapq_fraction": 0.5, "max_gap_fraction": 0.5},
    "merge": {"min_overlap": 0.5},
}
ONE = {"memory": "8g", "walltime": "01:00:00"}
CHILDREN = "coverage", "spectre", "qdnaseq", "cnvpytor", "merge"
MERGED = {"cnvs", "vcf", "tbi", "merge_versions"}
QDNASEQ = {"qdnaseq_calls", "qdnaseq_bins", "qdnaseq_versions"}
CNVPYTOR = {"cnvpytor_calls", "cnvpytor_table", "cnvpytor_versions"}
SPECTRE = {"coverage_bins", "coverage_summary", "coverage_versions", "spectre_calls", "spectre_vcf", "spectre_bed", "spectre_versions"}


def build(with_spectre=True, references=REFERENCES, resources=dict.fromkeys(CHILDREN, ONE), images=dict.fromkeys(CHILDREN, "/local/a.sif"), **options):
    options = {"alignment": ALIGNMENT, "karyotype": "/align/karyotype.json", "small_variants": VARIANTS} | options
    return cnv_evidence(references=CnvReferences(**references), parameters=CnvParameters.from_profile(TABLE | {"with_spectre": with_spectre}),
                        resources=resources, images=images, **options)


def without(mapping, *names):
    return {name: value for name, value in mapping.items() if name not in names}


class EvidenceTests(unittest.TestCase):
    def test_validate_before_submission(self):
        everything = dict.fromkeys(CHILDREN, ONE)
        for build_invalid in (
            lambda: build(small_variants=None), lambda: build(karyotype=None), lambda: CnvReferences("genome.fa", None),
            lambda: build(resources=without(everything, "coverage")), lambda: build(resources=everything | {"call": ONE}),
            lambda: build(images={"mosdepth": "/local/a.sif"}),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build(with_spectre="off"), lambda: build(alignment="a.bam"), lambda: CnvParameters.from_profile(TABLE),
                              lambda: build(resources=everything | {"merge": ONE | {"partition": "gpu"}})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_every_output_of_every_child_is_retained(self):
        self.assertEqual(set(build().retained), MERGED | QDNASEQ | CNVPYTOR | SPECTRE)

    def test_without_spectre_nothing_needs_small_variants_or_its_resources(self):
        for variants in (VARIANTS, None):
            evidence = build(False, resources=dict.fromkeys(["qdnaseq", "cnvpytor", "merge"], ONE), small_variants=variants)
            self.assertEqual(set(evidence.retained), MERGED | QDNASEQ | CNVPYTOR)
            self.assertEqual(evidence.inputs, ["/align/a.bam", "/align/a.bam.bai", "/align/karyotype.json", *REFERENCES.values()])

    def test_a_caller_without_its_reference_file_does_not_run(self):
        self.assertEqual(set(build(False, without(REFERENCES, "qdnaseq_bins")).retained), MERGED | CNVPYTOR)
        self.assertEqual(set(build(False, without(REFERENCES, "par_regions")).retained), MERGED | QDNASEQ)
