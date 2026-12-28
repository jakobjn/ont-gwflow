import unittest

from gwflow_ont_score_svs import (
    Benchmark, DepthCalls, GenomeReference, OverlapParameters, Resources, TruvariParameters, VariantCalls, overlap_scores, truvari_scores)
from gwflow_ont_scores import Origin, SequencedRun, TruthSet

ORIGIN = Origin(30, 1, [SequencedRun("R1", "sup@v5.2.0", "5mC@v2")], "1.0.0", "0" * 64, "1" * 64)
CALLS = VariantCalls("HG002.A3.sniffles2", "/calls/a.vcf.gz", ORIGIN)
DEPTH = DepthCalls("HG002.A3.qdnaseq", "/calls/cnvs.json", ORIGIN, caller="qdnaseq")


def benchmark(genome="HG002", strata=("MHC", "segdups")):
    truth = TruthSet(genome, "v5.0q", "/bundle/truth.vcf.gz", "/bundle/truth.vcf.gz.tbi", "/bundle/truth.bed")
    return Benchmark(truth, {name: f"/bundle/{name}.bed.gz" for name in strata})


def score(template, calls=CALLS, parameters=None, image="/local/example.sif", **options):
    parameters = parameters or (TruvariParameters(50) if template is truvari_scores else OverlapParameters(10_000))
    return template(calls=calls, benchmark=benchmark(), reference=GenomeReference("/bundle/genome.fa", "/bundle/genome.fa.fai"),
                    parameters=parameters, image=image, **options)


class ScoreTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: VariantCalls("", "/calls/a.vcf.gz", ORIGIN), lambda: VariantCalls("HG002.A3.sniffles2", None, ORIGIN), lambda: VariantCalls("a", "b", ORIGIN, filters=()), lambda: VariantCalls("a", "b", ORIGIN, filters="PASS"),
            lambda: VariantCalls("a", "b", None),
            lambda: DepthCalls("a", None, ORIGIN), lambda: DepthCalls("a", "b", None), lambda: benchmark(genome="S1"), lambda: benchmark(strata=["all"]), lambda: benchmark(strata=["low complexity"]),
            lambda: TruvariParameters(10), lambda: TruvariParameters("50"), lambda: TruvariParameters(50, max_distance=0),
            lambda: TruvariParameters(50, min_base_similarity=0), lambda: TruvariParameters(50, min_length_similarity=1.1),
            lambda: OverlapParameters(49), lambda: OverlapParameters(10_000, min_overlap=0), lambda: Resources(cores=0),
            lambda: score(truvari_scores, image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for wrong_type in (TruvariParameters, OverlapParameters, lambda: score(truvari_scores, calls=DEPTH),
                           lambda: score(overlap_scores, parameters=TruvariParameters(50))):
            with self.subTest(), self.assertRaises(TypeError):
                wrong_type()

    def test_staged_files_and_results(self):
        for template, calls, staged in ((truvari_scores, CALLS, {"calls.vcf.gz": "/calls/a.vcf.gz"}), (overlap_scores, CALLS, {"calls.vcf.gz": "/calls/a.vcf.gz"}),
                                        (overlap_scores, DEPTH, {"cnvs.json": "/calls/cnvs.json"})):
            with self.subTest(template=template, calls=calls):
                task = score(template, calls)
                self.assertLessEqual((staged | {"strata/MHC": "/bundle/MHC.bed.gz", "strata/segdups": "/bundle/segdups.bed.gz"}).items(),
                                     task.targets["score"].stage_as.items())
                self.assertEqual(set(task.retained), {"scores", "events", "versions"})

    def test_what_changes_the_scores_changes_the_command(self):
        def command(*args, **options):
            return score(*args, **options).targets["score"].spec
        for template, parameters in ((truvari_scores, TruvariParameters(30)), (truvari_scores, TruvariParameters(50, max_distance=500)),
                                     (overlap_scores, OverlapParameters(20_000)), (overlap_scores, OverlapParameters(10_000, min_overlap=.8))):
            with self.subTest(parameters=parameters):
                self.assertNotEqual(command(template), command(template, parameters=parameters))
        self.assertNotEqual(command(truvari_scores), command(truvari_scores, VariantCalls(CALLS.callset, CALLS.vcf, ORIGIN, filters=("check",))))
        self.assertNotEqual(command(overlap_scores, DEPTH), command(overlap_scores, DepthCalls(DEPTH.callset, DEPTH.cnvs, ORIGIN)))
