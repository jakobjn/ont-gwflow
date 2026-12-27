"""A workflow entry file from the reads of a family to the review and the report of the child, with the values of the science profile.

The callsets of the callers are given, because the callers have tests of their own. Everything that reads or writes a haplotype, and everything after it, runs with the real tools.
"""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotation import AnnotationParameters, AnnotationReferences, annotation
from gwflow_ont_clinical_report import Genome, PageLimits, Release, ReportParameters, ReviewParameters
from gwflow_ont_clinical_report import Resources as ReportResources
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_inheritance import Person, Reference
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_integration import Evidence, IntegrationParameters, integration
from gwflow_ont_integration import Reference as Genes
from gwflow_ont_longphase import Annotation, HaplotagResources, PhaseParameters, PhaseResources, longphase_haplotag, longphase_phase
from gwflow_ont_longphase import Reference as PhaseReference
from gwflow_ont_minimap2 import AlignParameters, AlignResources, ReferenceIndex, minimap2_align
from gwflow_ont_production.families import Families, FinishedSample, reads_of_parents
from gwflow_ont_production.review import TITLES, Reviews
from gwflow_ont_samples import AlignedSample, Callset, Consent, Family, Records, Referral, Run, Sample, SampleReads
from gwflow_ont_science_profile import profile_version, science_parameters
from gwflow_ont_sniffles2 import CallParameters, Resources, sniffles2_call
from gwflow_ont_sniffles2 import Reference as CallReference

images = json.loads(os.environ["IMAGES"])
SMALL = {"cores": 1, "memory": "1g", "walltime": "00:10:00"}
FILES = "vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes"
gwf = Workflow(defaults=SMALL)
results = {}


def finish(sample):
    """The steps of production between the reads and the comparison of the family."""
    key, folder = f"{sample}.A3", f"{sample}/A3"
    aligned = gwf.task(minimap2_align(reads=SampleReads(sample, {"R1": f"{sample}/reads.bam"}), index=ReferenceIndex("genome.mmi", "lr:hq"), parameters=AlignParameters(**science_parameters("align")),
                                      resources=AlignResources(**SMALL), image=images["minimap2"]), alias="align", key=key, result_dir=f"{folder}/align").outputs
    alignment = AlignedSample(key, aligned["bam"], aligned["bai"])
    called = gwf.task(sniffles2_call(alignment=alignment, reference=CallReference("genome.fa", "genome.fa.fai", "repeats.bed"), parameters=CallParameters(**science_parameters("sv")["sniffles2"]),
                                     resources=Resources(**SMALL), image=images["sniffles2"]), alias="sniffles2", key=key, result_dir=f"{folder}/sniffles2").outputs
    reference, karyotype = PhaseReference("genome.fa", "genome.fa.fai"), f"{sample}/karyotype.json"
    phased = gwf.task(longphase_phase(callset=Callset(key, f"{sample}/merged.vcf.gz", f"{sample}/merged.vcf.gz.tbi"), alignment=alignment, karyotype=karyotype, reference=reference,
                                      annotation=Annotation("genes.gff3.gz", "par.bed"), parameters=PhaseParameters(**science_parameters("phase")),
                                      resources=PhaseResources(**SMALL, methylation_cores=1, methylation_memory="1g", methylation_walltime="00:10:00"), image=images["longphase"]),
                      alias="phase", key=key, result_dir=f"{folder}/phase").outputs
    callset = Callset(key, phased["vcf"], phased["tbi"])
    tagged = gwf.task(longphase_haplotag(callset=callset, alignment=alignment, reference=reference, resources=HaplotagResources(**SMALL), image=images["longphase"]),
                      alias="haplotag", key=key, result_dir=f"{folder}/haplotag").outputs
    evidence = Evidence(phased=callset, mosaic=Callset(key, f"{sample}/mosaic.vcf.gz", f"{sample}/mosaic.vcf.gz.tbi"), gvcf=f"{sample}/calls.g.vcf.gz", cnvs=f"{sample}/cnvs.json", karyotype=karyotype,
                        phase_blocks=phased["blocks"], phase_genes=phased["genes"], modules={"never_assessed": f"{sample}/never_assessed.json"})
    integrated = gwf.task(integration(evidence=evidence, reference=Genes("genes.gff3.gz", "par.bed"), parameters=IntegrationParameters(20, **science_parameters("integration")), image=images["integration"]),
                          alias="integration", key=key, result_dir=f"{folder}/integration").outputs
    results[sample] = {"align/verdict": f"{sample}/verdict.json"} | {f"haplotag/{name}": output for name, output in tagged.items()} | {f"integration/{name}": output for name, output in integrated.items()}
    return FinishedSample(Person(IntegratedCallset(key, **{name: integrated[name] for name in FILES}), AlignedSample(key, tagged["bam"], tagged["bai"])), called["snf"])


RUN = Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "sup", "5mCG_5hmCG", (), Records(1, 1, "0" * 64))
samples = {key: Sample(key, f"LAB-{key[1:]}", Referral("blood", (), None, Consent(key == "S2", False, False)), runs=(RUN,)) for key in ("S1", "S2", "S3")}
families = Families.prepare(
    Path("referrals").absolute(), reference=Reference("genome.fa", "genome.fa.fai", "repeats.bed", "par.bed"), min_genotype_quality=20, parameters=science_parameters("family"),
    resources={"joint": SMALL, "check": {"memory": "1g"}, "compare": SMALL}, images={"joint": images["sniffles2"], "check": images["inheritance"], "compare": images["inheritance"]})
finished = {sample: finish(sample) for sample in samples}
family = Family("F1", "S1", "S2", "S3")
compared = families.register(gwf, family, "A3", samples, finished)
# Without the files of a bundle, no other tool of the annotation runs, and the ranking only has the large variants in genes.
ranked = gwf.task(annotation(callset=finished["S1"].person.calls, referral="referral.json", references=AnnotationReferences("genome.fa", "genome.fa.fai"),
                             parameters=AnnotationParameters.from_profile(science_parameters("annotation")), resources={"candidate_ranking": {"memory": "1g", "walltime": "00:10:00"}},
                             family=FamilyResult("S1.A3", **{name: output for name, output in compared.items() if name != "versions"}), images={"candidate_ranking": images["candidate-ranking"]}),
                  alias="annotation", key="S1.A3", result_dir="S1/A3/annotation").outputs
for stage, outputs in ("family", compared), ("annotation", ranked):
    results["S1"] |= {f"{stage}/{name}": output for name, output in outputs.items()}
release, stages = Release("0.1.0", profile_version(), "invented"), ("review", "report")
reviews = Reviews(Path("reviews").absolute(), Path("referrals").absolute(), Genome("genome.fa", "genome.fa.fai", "genes.gff3.gz"), ReviewParameters(release, PageLimits(**science_parameters("review")), TITLES),
                  ReportParameters(release), dict.fromkeys(stages, ReportResources("1g", "00:10:00")), dict.fromkeys(stages, images["clinical-report"]))
reviews.register(gwf, samples["S1"], "A3", results["S1"], reads_of_parents(family, finished))
