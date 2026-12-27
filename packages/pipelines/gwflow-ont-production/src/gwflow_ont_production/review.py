"""Plan the review of each sample, and its report once a signed record fits the current results."""

import hashlib
import json
import sys
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from gwflow_ont_clinical_report import Acceptance, Genome, PageLimits, ReportParameters, Resources, ReviewParameters, SignedReview, clinical_report, review_bundle
from gwflow_ont_samples import review_problems
from gwflow_ont_science_profile import provisional_values, science_parameters
from gwflow_ont_targeted_modules import MODULES

from .manifest import review_file
from .release import current_release, expected_release, read_acceptance

TITLES = {name: module.title for name, module in MODULES.items()}  # How the documents call each special analysis
STAGES = "review", "report"


@dataclass(frozen=True)
class Reviews:
    """What the reviews of all samples have in common. `directory` holds the signed records, each with the name of its sample, and `referrals` gets one file for each sample with its referral."""

    directory: Path
    referrals: Path
    genome: Genome
    bundle: ReviewParameters
    report: ReportParameters
    resources: dict
    images: dict

    @classmethod
    def prepare(cls, directory, referrals, manifest, *, bundle, release_manifest, resources, images):
        """Take the settings of the stages `review` and `report`, and tell the operator about problems that concern no single sample."""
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
        return cls(directory, referrals, Genome(*(bundle.path(name) for name in ("fasta", "fai", "genes_gff3"))),
                   ReviewParameters(release, PageLimits(**science_parameters("review")), TITLES, **acceptance), ReportParameters(release, **acceptance),
                   {stage: Resources(**resources[stage]) for stage in STAGES}, {stage: images.get(stage) for stage in STAGES})

    def register(self, workflow, sample, arm, results, parents=None):
        """Register the review of a sample, and its report if two people signed the record.

        `results` has the outputs of all Tasks by stage and name, as in align/verdict. The reviewers sign for all of them. `parents` has the reads of each parent who is compared, as an Alignment.
        """
        key, folder = f"{sample.key}.{arm}", f"{sample.key}/{arm}"
        verdicts = [name for name in results if name.endswith("/verdict")]
        runs = {run.key: checksum(json.dumps(run.identity, sort_keys=True, separators=(",", ":")).encode()) for run in sample.runs}
        review = workflow.task(
            review_bundle(sample=sample.key, runs=runs, results=results, verdicts=verdicts, referral=review_file(self.referrals, sample), genome=self.genome, parameters=self.bundle,
                          parents=parents, resources=self.resources["review"], image=self.images["review"]),
            alias="review", key=key, result_dir=f"{folder}/review",
        )
        path = self.directory / f"{sample.key}.json"
        signed = self.valid_record(path, sample, runs, results, Path(workflow.working_dir, workflow.results_root, folder))
        if signed is None:
            return
        workflow.task(
            clinical_report(
                review=SignedReview(path, checksum(signed), sample.sample_id, sample.runs), unsigned=review.outputs["unsigned"], facts=review.outputs["facts"], results=results, verdicts=verdicts,
                parameters=replace(self.report, provisional=settings_in_use(results)), resources=self.resources["report"], image=self.images["report"],
            ),
            alias="report", key=key, result_dir=f"{folder}/report",
        )

    def valid_record(self, path, sample, runs, results, written):
        """The content of a signed record, or None. The operator learns every reason why a record does not count for the current `results`, whose files are in `written`."""
        try:
            content = path.read_bytes()
        except FileNotFoundError:
            return None  # Nobody has signed yet, so there is nothing to say.
        except OSError as error:
            problems = [f"it cannot be read: {error.strerror}"]
        else:
            problems = misfits(content, sample, runs, results, self.report.release, written)
        if not problems:
            return content
        for problem in problems:
            tell(f"No report for {sample.key}: {self.directory.name}/{path.name}: {problem}")
        report = written / "report/report.html"
        if report.exists():
            tell(f"{report} was made from an earlier review. Do not use it.")
        return None


def settings_in_use(results):
    """The values without validation, by stage or as in cnv/merge by a child of a Composite Task. `results` has the results of a sample by name.

    A child that is switched off, or that lacks its files, is not planned, so its values are left out. Each child that is planned says which
    versions it used, as in cnv/merge_versions. The comparison with the parents says it for all children of the stage `family`.
    """
    used, has_family = {}, "family/versions" in results
    for stage, table in provisional_values().items():
        for name, value in table.items():
            if not isinstance(value, dict):
                used.setdefault(stage, {})[name] = value
            elif f"{stage}/{name}_versions" in results or (stage == "family" and has_family):
                used[f"{stage}/{name}"] = value
    return used


def checksum(content):
    return hashlib.sha256(content).hexdigest()


def tell(message):
    """Write to the operator, but not to the standard output, which can be a JSON document. A record can hold any text, also control characters."""
    print("".join(character if character.isprintable() else "?" for character in message), file=sys.stderr)


def misfits(content, sample, runs, results, release, written):
    """Every reason why a signed record does not count for the current results of a sample. `results` has their names, and `written` is the directory with the files."""
    try:
        record = json.loads(content)
    except (ValueError, RecursionError) as error:
        return [f"it is not valid JSON: {error}"]
    return review_problems(record) or list(_differences(record, sample, runs, results, release, written))


def _differences(record, sample, runs, results, release, written):
    if record["sample"] != sample.key:
        yield "it is the review of another sample"
    if record["sample_id"] != sample.sample_id:
        yield "its sample ID is not the one in the run manifest"
    if other := changed(record["runs"], runs):
        yield f"these sequencing runs were added, removed, or changed after the review: {other}"
    # The page says what the patient agreed to. A consent that is taken back counts at once, also before the pipeline writes another page.
    if record["page"]["secondary_findings"] != sample.referral.consent.secondary_findings:
        yield "the consent of the patient to other findings changed after the review"
    for name, current in asdict(release).items():
        if record["release"].get(name) != current:
            yield f"it was signed for the {name.replace('_', ' ')} {record['release'].get(name)}, and the current one is {current}"
    try:
        if quality_stop(written):
            yield "a quality gate stopped the sample"
            return
        unsigned = json.loads((written / "review/unsigned.json").read_text())
    except FileNotFoundError:
        yield "the pipeline has not finished the results of the sample"
        return
    except (OSError, ValueError, KeyError) as error:
        yield f"the results of the sample cannot be read: {error}"
        return
    # A family that was listed or removed after the review changes which results there are, before anything runs.
    if other := changed(record["results"], {name: unsigned["results"].get(name, "not there yet") for name in results}):
        yield f"these results changed after the review: {other}"
    for part in "quality", "page":
        if record[part] != unsigned.get(part):
            yield f"its part `{part}` is not what the pipeline wrote"


def quality_stop(written):
    """The verdict of the first quality gate that stopped the sample whose results are in the directory `written`, or None. The results of a later gate can be there from an earlier run."""
    stops = [path for path in written.rglob("verdict.json") if json.loads(path.read_text())["outcome"] == "stop"]
    return min(stops, key=lambda path: len(path.parts), default=None)


def readable_quality_stop(written):
    """The same for a plan of several samples. A verdict that cannot be read must not stop the other samples."""
    try:
        return quality_stop(written)
    except (OSError, ValueError, KeyError):
        return None


def tell_who_is_stopped(samples, arm, results):
    """Tell the operator which open samples a gate has stopped. In the next run their gate fails again, and gwflow stops submitting if that happens too early."""
    for sample in samples:
        if verdict := readable_quality_stop(results / sample.key / arm):
            tell(f"A quality gate stopped {sample.key}.{arm}, and it is still open. Read {verdict}. Close the sample in run.json, or add a run to it. "
                 "Otherwise, the next `gwflow run` can end early for every sample.")


def changed(before, after):
    """The names whose values differ, or that only one of two mappings has."""
    return ", ".join(sorted(name for name in before.keys() | after.keys() if before.get(name) != after.get(name)))
