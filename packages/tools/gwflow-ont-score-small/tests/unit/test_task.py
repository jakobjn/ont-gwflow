import unittest

from gwflow_ont_samples import Callset
from gwflow_ont_score_small import GenomeReference, PreparedCallset, Resources, Scored, SizeLimit, happy_scores, phase_errors, prepared_callset, vcfdist_scores
from gwflow_ont_scores import Origin, SequencedRun, TruthSet

REFERENCE = GenomeReference("/bundle/genome.fa", "/bundle/genome.fa.fai")
IMAGE = "/local/example.sif"
ORIGIN = Origin(30, 1, [SequencedRun("R1", "sup@v5.2.0", "5mC@v2")], "1.0.0", "0" * 64, "1" * 64)


def scored(genome="HG002", callset="HG002.A3.deepvariant", strata=("MHC", "segdups")):
    truth = TruthSet(genome, "v5.0q", "/bundle/truth.vcf.gz", "/bundle/truth.vcf.gz.tbi", "/bundle/truth.bed")
    return Scored(callset, PreparedCallset("/calls/s.vcf.gz", "/calls/s.vcf.gz.tbi", "/calls/counts.json"), truth,
                  PreparedCallset("/truth/s.vcf.gz", "/truth/s.vcf.gz.tbi", "/truth/counts.json"), ORIGIN, {name: f"/bundle/{name}.bed.gz" for name in strata})


def prepare(role="calls", limit=50, image=IMAGE, **options):
    return prepared_callset(callset=Callset("HG002.A3.deepvariant", "/calls/a.vcf.gz", "/calls/a.vcf.gz.tbi"), role=role, reference=REFERENCE, parameters=SizeLimit(limit), image=image, **options)


def score(template, item=None, limit=50, **options):
    return template(scored=item or scored(), reference=REFERENCE, parameters=SizeLimit(limit), image=IMAGE, **options)


class ScoreTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: prepare(role="query"), lambda: prepare(image="relative.sif"), lambda: prepare(filters="PASS"), lambda: prepare(filters=[]), lambda: SizeLimit(1), lambda: SizeLimit("50"), lambda: Resources(cores=0),
            lambda: Resources(memory="4000m"), lambda: GenomeReference("/bundle/genome.fa", None), lambda: scored(genome="S1"), lambda: scored(callset=""),
            lambda: scored(strata=["all"]), lambda: scored(strata=["TS_contained"]), lambda: scored(strata=["low complexity"]),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            SizeLimit()

    def test_staged_strata_and_results(self):
        for template, more in ((happy_scores, {"errors"}), (vcfdist_scores, set())):
            with self.subTest(template=template):
                task = score(template)
                self.assertLessEqual({"strata/MHC": "/bundle/MHC.bed.gz", "strata/segdups": "/bundle/segdups.bed.gz"}.items(),
                                     task.targets["score"].stage_as.items())
                self.assertEqual(set(task.retained), {"scores", "counts", "annotated_vcf", "annotated_tbi", "versions"} | more)

    def test_the_phase_errors_do_not_depend_on_the_strata(self):
        with_strata, without = (score(phase_errors, scored(strata=strata)) for strata in (("MHC", "segdups"), ()))
        self.assertEqual(with_strata.targets["score"].spec, without.targets["score"].spec)
        self.assertEqual(with_strata.inputs, without.inputs)

    def test_a_scorer_gets_half_of_the_memory_and_all_cores(self):
        resources = Resources(cores=3, memory="40g")
        self.assertIn("RTG_MEM=20g", score(happy_scores, resources=resources).targets["score"].spec)
        for template in (vcfdist_scores, phase_errors):
            self.assertIn("--max-threads 3 --max-ram 20", score(template, resources=resources).targets["score"].spec)

    def test_the_filters_change_the_command(self):
        default, chosen = (prepare(filters=filters).targets["prepare"].spec for filters in (None, ("PASS", ".")))
        self.assertNotEqual(default, chosen)
        self.assertEqual(default, prepare(filters=["PASS"]).targets["prepare"].spec)

    def test_the_size_limit_changes_every_task(self):
        for build in (prepare, lambda limit=50: score(happy_scores, limit=limit), lambda limit=50: score(vcfdist_scores, limit=limit), lambda limit=50: score(phase_errors, limit=limit)):
            with self.subTest():
                self.assertNotEqual(*({name: target.spec for name, target in build(limit=limit).targets.items()} for limit in (50, 30)))
