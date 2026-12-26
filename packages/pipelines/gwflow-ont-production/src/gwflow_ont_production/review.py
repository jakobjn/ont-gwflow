"""Plan the review of each sample, and its report once a signed record fits the current results."""

import hashlib
import json
import sys
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from gwflow_ont_clinical_report import Acceptance, ReportParameters, Resources, ReviewedCallset, SignedReview, clinical_report, unsigned_review
from gwflow_ont_samples import review_problems
from gwflow_ont_science_profile import provisional_values
from gwflow_ont_targeted_modules import MODULES, never_assessed_loci

from .release import current_release, expected_release, read_acceptance

# The callsets from which the reviewers can report a variant, and how the report describes them. A callset of one caller does not belong here, because
# its filter says PASS for a variant that no other caller has. A new caller goes into the stage `backbone`, or into the list below. The first callset has
# every record of `backbone/resolve_vcf`, the last step of that stage, with the phase. A mosaic variant has none, so that callset comes from the step itself.
CALLSETS = {
    "phase/vcf": "Small and structural variants of all callers, merged into one callset and phased",
    "backbone/resolve_mosaic_vcf": "Mosaic variants from longcallD, which only some of the cells have",
}
# The results that the reviewers see but that the report cannot show, and the kind of variant in each. The report says so, and names the result.
# The variants of every stage are in the merged callset, or the stage has a name in this list.
NOT_SHOWN = {
    # Their callers did look for them. But the report needs a genotype, and alleles such as <INV> do not say where a variant ends.
    "sv/consensus_raw_calls": "Structural variants without a genotype that shows at least one copy (every inversion and translocation, most "
                              "duplications, and some deletions and insertions)",
    "cnv/cnvs": "Large copy-number variants",
}


@dataclass(frozen=True)
class Reviews:
    """What the reviews of all samples have in common. `directory` holds the signed records, each with the name of its sample."""

    directory: Path
    parameters: ReportParameters
    resources: dict
    images: dict

    @classmethod
    def prepare(cls, directory, manifest, *, bundle, release_manifest, resources, images, skipped_modules):
        """Take the settings of the stages `review` and `report`, and tell the operator about problems that concern no single sample.

        `skipped_modules` has the reason for each module that does not run.
        """
        release = current_release(bundle)
        found = read_acceptance(expected_release(release_manifest, bundle), release, local_images=bool(images))
        if isinstance(found, Acceptance):
            acceptance = {"acceptance": found}
        else:
            acceptance = {"not_accepted": found}
            if release_manifest:
                tell(f"Reports say that they are not validated for clinical use. {found}")
        known = {f"{sample.key}.json" for sample in manifest.samples}
        for path in sorted(directory.glob("*.json")):
            if path.name not in known:
                tell(f"{directory.name}/{path.name} fits no sample of the run manifest")
        stages = "review", "report"
        modules = {f"modules/{name}_result": module.title for name, module in MODULES.items() if name not in skipped_modules}
        skipped = [f"{MODULES[name].title}. {reason}" for name, reason in skipped_modules.items()]
        return cls(directory, ReportParameters(release, **acceptance, not_shown=NOT_SHOWN | modules, not_assessed=[never_assessed(), *skipped]),
                   {stage: Resources(**resources[stage]) for stage in stages}, {stage: images.get(stage) for stage in stages})

    def register(self, workflow, sample, arm, results):
        """Register the unsigned review of a sample, and its report if two people signed the record.

        `results` has the outputs of all Tasks by stage and name, as in align/verdict.
        """
        key, folder = f"{sample.key}.{arm}", f"{sample.key}/{arm}"
        verdicts = {name: output for name, output in results.items() if name.endswith("/verdict")}
        runs = {run.key: checksum(json.dumps(run.identity, sort_keys=True, separators=(",", ":")).encode()) for run in sample.runs}
        review = workflow.task(
            unsigned_review(sample=sample.key, runs=runs, release=self.parameters.release, results=results, verdicts=[*verdicts],
                            resources=self.resources["review"], image=self.images["review"]),
            alias="review", key=key, result_dir=f"{folder}/review",
        )
        path = self.directory / f"{sample.key}.json"
        signed = self.valid_record(path, sample, runs, Path(workflow.working_dir, workflow.results_root, folder))
        if signed is None:
            return
        workflow.task(
            clinical_report(
                review=SignedReview(path, checksum(signed), sample.sample_id, sample.runs), unsigned=review.outputs["unsigned"],
                verdicts=verdicts,
                callsets={name: ReviewedCallset(results[name], title) for name, title in CALLSETS.items()},
                parameters=replace(self.parameters, provisional=settings_in_use(results)), resources=self.resources["report"],
                image=self.images["report"],
            ),
            alias="report", key=key, result_dir=f"{folder}/report",
        )

    def valid_record(self, path, sample, runs, written):
        """The content of a signed record, or None. The operator learns every reason why a record does not count for the results in `written`."""
        try:
            content = path.read_bytes()
        except FileNotFoundError:
            return None  # Nobody has signed yet, so there is nothing to say.
        except OSError as error:
            problems = [f"it cannot be read: {error.strerror}"]
        else:
            problems = misfits(content, sample, runs, self.parameters.release, written)
        if not problems:
            return content
        for problem in problems:
            tell(f"No report for {sample.key}: {self.directory.name}/{path.name}: {problem}")
        report = written / "report/report.html"
        if report.exists():
            tell(f"{report} was made from an earlier review. Do not use it.")
        return None


def never_assessed():
    """What the report says about the genes that no module judges, although the callers report variants in them."""
    loci = never_assessed_loci()
    genes = ", ".join(gene for locus in loci for gene in locus.genes)
    return (f"{', '.join(locus.title for locus in loci)}. The genome has nearly the same copy of these genes at another place. So neither a variant that this report "
            f"shows in one of the following genes nor its absence can be trusted: {genes}.")


def settings_in_use(results):
    """The values without validation, by stage or as in cnv/merge by a child of a Composite Task. `results` has the results of a sample by name.

    A child that is switched off, or that lacks its files, is not planned, so its values are left out. Each child that is planned says which
    versions it used, as in cnv/merge_versions.
    """
    used = {}
    for stage, table in provisional_values().items():
        for name, value in table.items():
            if not isinstance(value, dict):
                used.setdefault(stage, {})[name] = value
            elif f"{stage}/{name}_versions" in results:
                used[f"{stage}/{name}"] = value
    return used


def checksum(content):
    return hashlib.sha256(content).hexdigest()


def tell(message):
    """Write to the operator, but not to the standard output, which can be a JSON document. A record can hold any text, also control characters."""
    print("".join(character if character.isprintable() else "?" for character in message), file=sys.stderr)


def misfits(content, sample, runs, release, written):
    """Every reason why a signed record does not count for the current results of a sample, which are in the directory `written`."""
    try:
        record = json.loads(content)
    except (ValueError, RecursionError) as error:
        return [f"it is not valid JSON: {error}"]
    return review_problems(record) or list(_differences(record, sample, runs, release, written))


def _differences(record, sample, runs, release, written):
    if record["sample"] != sample.key:
        yield "it is the review of another sample"
    if record["sample_id"] != sample.sample_id:
        yield "its sample ID is not the one in the run manifest"
    if other := changed(record["runs"], runs):
        yield f"these sequencing runs were added, removed, or changed after the review: {other}"
    for number, candidate in enumerate(record["candidates"], start=1):
        if candidate["callset"] not in CALLSETS:
            yield f"candidate {number} is from the callset {candidate['callset']}, but the callsets are {', '.join(CALLSETS)}"
    for name, current in asdict(release).items():
        if record["release"].get(name) != current:
            yield f"it was signed for the {name.replace('_', ' ')} {record['release'].get(name)}, and the current one is {current}"
    try:
        if any(json.loads(path.read_text())["outcome"] == "stop" for path in written.rglob("verdict.json")):
            yield "a quality gate stopped the sample"
            return
        unsigned = json.loads((written / "review/unsigned.json").read_text())
    except FileNotFoundError:
        yield "the pipeline has not finished the results of the sample"
        return
    except (OSError, ValueError, KeyError) as error:
        yield f"the results of the sample cannot be read: {error}"
        return
    if other := changed(record["results"], unsigned["results"]):
        yield f"these results changed after the review: {other}"
    if record["quality"] != unsigned.get("quality"):
        yield "its part `quality` is not what the pipeline wrote"


def changed(before, after):
    """The names whose values differ, or that only one of two mappings has."""
    return ", ".join(sorted(name for name in before.keys() | after.keys() if before.get(name) != after.get(name)))
