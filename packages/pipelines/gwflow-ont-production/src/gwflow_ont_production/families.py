"""Compare the proband of each family with its parents, once all of them are finished."""

from dataclasses import dataclass
from pathlib import Path

from gwflow_ont_clinical_report import Alignment
from gwflow_ont_inheritance import CheckParameters, CheckResources, ComparisonParameters, Person, Reference, Resources, family_check, inheritance
from gwflow_ont_samples import Callset
from gwflow_ont_sniffles2 import JointResources, sniffles2_joint
from gwflow_ont_sniffles2 import Reference as JointReference

from .manifest import parents_file
from .review import tell, was_stopped

PARENTS = "mother", "father"
TASKS = "joint", "check", "compare"  # The Tasks of the stage `family`


@dataclass(frozen=True)
class FinishedSample:
    """What the comparison of a family reads of one sample. `candidates` is the file of Sniffles2 for the joint call."""

    person: Person
    candidates: object


@dataclass(frozen=True)
class Families:
    """What the comparisons of all families have in common. `directory` gets one file for each proband, with what the run manifest says about the parents."""

    directory: Path
    reference: Reference
    check: CheckParameters
    comparison: ComparisonParameters
    resources: dict
    images: dict

    @classmethod
    def prepare(cls, directory, *, reference, min_genotype_quality, parameters, resources, images):
        """Take the table `family` of the science profile, and the settings of the three Tasks by name."""
        if resources.keys() != set(TASKS):
            raise ValueError(f"The stage family needs resources for exactly {', '.join(TASKS)}, not {', '.join(resources)}")
        return cls(directory, reference, CheckParameters(min_genotype_quality, **parameters["check"]), ComparisonParameters(**parameters["compare"]),
                   {"joint": JointResources(**resources["joint"]), "check": CheckResources(**resources["check"]), "compare": Resources(**resources["compare"])},
                   {task: images.get(task) for task in TASKS})

    def register(self, workflow, family, arm, samples, finished):
        """Register the Tasks of one family, and return the results for the reviewers of its proband.

        `samples` has every sample of the run manifest by its key, and `finished` a FinishedSample for each open one. A parent who is closed is not compared. A parent who is open has to
        finish first, so nobody can take a comparison that is still missing for one that found nothing.
        """
        results = Path(workflow.working_dir, workflow.results_root)
        compared, says = {}, {}
        for role in PARENTS:
            parent = getattr(family, role)
            if parent in finished:
                compared[role] = parent
                says[role] = {"secondary_findings": samples[parent].referral.consent.secondary_findings}
            elif parent is None:
                says[role] = {"cause": "not_listed"}
            else:
                says[role] = {"cause": "stopped" if is_stopped(results / parent / arm) else "closed"}
        tell_who_waits(results, arm, family.proband, compared.values())

        joint = check = None
        if compared:
            joint, check = self.register_joint_and_check(workflow, family, arm, compared, finished)
        # The key is that of the proband, because a results directory always belongs to the same Task, and a family can get another key.
        return workflow.task(
            inheritance(family=family.key, child=finished[family.proband].person, **{role: finished[parent].person for role, parent in compared.items()},
                        parents=parents_file(self.directory, family.proband, says), check=check, joint=joint, reference=self.reference, parameters=self.comparison,
                        resources=self.resources["compare"], image=self.images["compare"]),
            alias="family_compare", key=f"{family.proband}.{arm}", result_dir=f"{family.proband}/{arm}/family").outputs

    def register_joint_and_check(self, workflow, family, arm, compared, finished):
        """Register the two Tasks whose results are not for the reviewers. The joint call has variants that only a parent has, and only the laboratory may see the check."""
        key, folder = f"{family.key}.{arm}", f"families/{family.key}/{arm}"
        people = {"child": family.proband, **compared}
        joint = workflow.task(
            sniffles2_joint(candidates={sample: finished[sample].candidates for sample in people.values()},
                            reference=JointReference(self.reference.fasta, self.reference.fai, self.reference.tandem_repeats), resources=self.resources["joint"], image=self.images["joint"]),
            alias="family_joint", key=key, result_dir=f"{folder}/joint").outputs
        check = workflow.task(
            family_check(family=family.key, **{role: finished[sample].person.calls for role, sample in people.items()}, parameters=self.check, resources=self.resources["check"], image=self.images["check"]),
            alias="family_check", key=key, result_dir=f"{folder}/check").outputs["check"]
        return Callset(key, joint["vcf"], joint["tbi"]), check


def reads_of_parents(family, finished):
    """The reads of each parent who is compared, with their haplotypes, for the reviewers of the proband."""
    parents = {role: finished[getattr(family, role)].person.alignment for role in PARENTS if getattr(family, role) in finished}
    return {role: Alignment(alignment.bam, alignment.bai) for role, alignment in parents.items()}


def is_stopped(written):
    """Whether a quality gate stopped the sample whose results are in this directory. A verdict that cannot be read must not stop the other samples."""
    try:
        return was_stopped(written)
    except (OSError, ValueError, KeyError):
        return False


def tell_who_waits(results, arm, proband, parents):
    """Tell the operator why a sample gets no review. The message says nothing else about the family, and nothing about the comparison."""
    if is_stopped(results / proband / arm):
        return
    for parent in parents:
        if is_stopped(results / parent / arm):
            tell(f"{proband}.{arm} waits for {parent}.{arm}: stopped by a quality gate")
        elif is_integrated(results / proband / arm) and not is_integrated(results / parent / arm):
            tell(f"{proband}.{arm} waits for {parent}.{arm}: not finished")


def is_integrated(written):
    return (written / "integration/integrated.vcf.gz").exists()
