"""Judge for each class of variants whether the evidence supports the claim. The Task carries this text in its command.

Usage: evaluate.py REQUEST, where REQUEST is a JSON object. scores/0.json and so on are the documents of scores that it names, and campaigns/0.json and so on their campaigns.
"""

import hashlib
import json
import sys
from dataclasses import dataclass
from decimal import ROUND_FLOOR, Decimal
from html import escape
from pathlib import Path

from scipy.stats import binomtest

CONFIDENCE = 0.95
METHOD = ("The exact (Clopper-Pearson) one-sided 95% lower bound must reach the target. What was used to choose a rule of the pipeline never counts. Only a genome "
          "that was kept back, or variants that another method confirmed in patients, can show how good the rules are.")
LIMITATIONS = [
    "The bound takes every variant for independent of the others. Variants of one person are not, and one genome does not show how the release works on "
    "other people. So read the number of people beside it.",
    "The bound is only right if the number of variants was fixed before the first result. Variants that are added to a failed validation until it passes "
    "show nothing.",
    "This judges the sensitivity and the precision only. The agreement of repeated runs, the lowest depth that is enough, and each type of specimen need their "
    "own studies.",
    "A person stated which release made the evidence, which basecall model the reads of the confirmed variants have, and that none of these variants helped to choose a rule. "
    "Nothing checks this. The scores state their reads and their science profile themselves.",
    "A claim that rests on scores is about the regions, chromosomes, and lengths that they cover, at the depth of their reads. Nobody checks whether a variant of a patient lies in "
    "such a region.",
]
STYLE = """
@page { size: A4 landscape; margin: 14mm; }
body { margin: 0 auto; max-width: 75rem; padding: 1rem; font: 15px/1.5 "Segoe UI", "Liberation Sans", Arial, sans-serif; color: #1a1a1a; background: #fff; }
table { border-collapse: collapse; width: 100%; margin: .5rem 0 1rem; font-size: .9rem; }
th, td { border: 1px solid #b5b5b5; padding: .3rem .5rem; text-align: left; vertical-align: top; overflow-wrap: break-word; }
th { background: #efefef; }
tr { break-inside: avoid; }
"""
# What each measure counts, and what a right one is called.
WORDS = {"sensitivity": ("known variants", "found"), "precision": ("checked calls", "true")}


@dataclass
class Counts:
    right: int
    wrong: int
    no_call: int = 0

    @property
    def total(self):
        return self.right + self.wrong


@dataclass
class Source:
    """One piece of evidence for one class. `problem` says why it does not count."""
    kind: str
    name: str
    basecall_models: list[str]
    samples: int
    sensitivity: Counts | None
    precision: Counts | None
    problem: str | None
    limitations: list[str]
    scope: dict | None = None  # What the scores cover. Nobody states that for confirmed variants.


def main():
    request = json.loads(sys.argv[1])
    criteria, evidence = request["criteria"], request["evidence"]
    limitations, campaigns = LIMITATIONS.copy(), []
    sources = {entry["key"]: [] for entry in criteria["classes"]}
    for key, source in *scored(evidence["scores"], criteria["classes"], request, campaigns), *confirmed(evidence["confirmed"]):
        judge_model(source, request["basecall_models"], criteria["other_basecall_models"])
        sources[key].append(source)
        if not source.problem:
            limitations += source.limitations

    evaluation = {
        "schema_version": 2, "release": request["release"], "manifest_sha256": request["manifest_sha256"],
        "criteria": {name: criteria[name] for name in ("name", "fixed_on")}, "first_result_on": evidence["first_result_on"], "method": METHOD, "campaigns": campaigns,
        "classes": [judge(entry, sources[entry["key"]]) for entry in criteria["classes"]], "limitations": list(dict.fromkeys(limitations))}
    Path("evaluation.json").write_text(json.dumps(evaluation, indent=2, ensure_ascii=False) + "\n")
    Path("evaluation.html").write_text(page(evaluation), encoding="utf-8")


def scored(items, classes, request, campaigns):
    """Yield the key of each class that names scores, with these scores. Add the campaign of each document to `campaigns`."""
    for number, item in enumerate(items):
        document = read_scores(number, item["file"], request)
        campaign, delivered = read_campaign(number, item, document)
        if campaign not in campaigns:
            campaigns.append(campaign)
        name = f"{document['callset']} from {document['scorer']}"
        problem = None
        if document["purpose"] != "test":
            problem = f"{document['genome']} was used to choose the rules of the pipeline, so its scores cannot show that these rules are good."
        elif not delivered:
            problem = "This campaign includes a published alignment. Only runs sequenced by the laboratory can support a report."
        for key, row in rows(document, name, classes):
            yield key, Source("scores", name, sorted({run["basecall_model"] for run in campaign["runs"]}), 1, Counts(row["truth_tp"], row["truth_fn"]),
                              Counts(row["calls_tp"], row["calls_fp"]), problem, [f"{name}: {text}" for text in document["limitations"]], scope(document, row, campaign))


def scope(document, row, campaign):
    """What a row of scores is about. Without this, a claim for one kind of regions would look like one for all of them."""
    shortest, longest = lengths(document, row)
    return {"genome": document["genome"], "callset": document["callset"], "scorer": document["scorer"], "truth": document["truth"], "chromosomes": document["truth_chromosomes"],
            "stratum": row["stratum"], "type": row["type"], "shortest": shortest, "longest": longest, "campaign_sha256": campaign["sha256"], "limitations": document["limitations"]}


def lengths(document, row):
    """The shortest and the longest variant of a row, whose size is such as all, 100-999, or 100000+. None says that there is no limit."""
    if row["type"] == "SNP":
        return None, None
    if "size" not in row:
        return 1, document["min_sv_length"] - 1
    if row["size"] == "all":
        return document["min_length"], None
    first, _, last = row["size"].rstrip("+").partition("-")
    return int(first), int(last) if last else None


def confirmed(items):
    """Yield the key of a class, with the variants of patients that another method confirmed."""
    for item in items:
        known, calls = item["known_variants"], item["calls"]
        problem = None
        if item["purpose"] != "test":
            problem = "These variants were used to choose the rules of the pipeline, so they cannot show that these rules are good."
        yield item["class"], Source("confirmed", item["record"], [item["basecall_model"]], item["samples"],
                                    known and Counts(known["found"], known["missed"], known["no_call"]),
                                    calls and Counts(calls["confirmed"], calls["refuted"]), problem, [])


def judge_model(source, accepted, decision):
    """Whether reads of a basecall model count that the release does not accept is a decision of the laboratory. The reader always sees the model."""
    others = [model for model in source.basecall_models if model not in accepted]
    if source.problem or not others:
        return
    text = f"reads have the basecall model {' and '.join(others)}, which the release does not accept for patients."
    if decision == "do_not_count":
        source.problem = f"Its {text}"
    else:
        source.limitations.append(f"{source.name} counts, although its {text}")


def read_scores(number, file, request):
    """A document of scores. One that says of a genome for fitting that it was a test would turn the rules into their own proof."""
    document = json.loads(Path(f"scores/{number}.json").read_text())
    genomes, fields = request["genomes"], {"genome", "purpose", "origin", "callset", "truth", "truth_chromosomes", "scorer", "rows", "limitations"}
    if not isinstance(document, dict) or document.get("schema_version") != 2 or not fields <= document.keys():
        sys.exit(f"{file} is not a document of scores that this program knows.")
    genome = document["genome"]
    if genome not in genomes:
        sys.exit(f"{file}: {genome} is not a benchmark genome.")
    if document["purpose"] == "test" and genomes[genome] != "test":
        sys.exit(f"{file}: {genome} is a genome to choose rules on, but its scores say that it is a test.")
    if not request["benchmark_version"] or document["origin"]["pipeline"] != request["benchmark_version"]:
        sys.exit(f"{file}: these scores were made with another version of the benchmark than the release specifies.")
    if document["origin"]["science_profile_sha256"] != request["science_profile_sha256"]:
        sys.exit(f"{file}: these scores were made with another science profile than that of the release, so they say nothing about it.")
    return document


def read_campaign(number, item, document):
    """What the campaign of the scores says about their reads. Scores of other reads would give a claim for a depth that nobody measured."""
    content = Path(f"campaigns/{number}.json").read_bytes()
    origin = document["origin"]
    try:
        campaign = json.loads(content)
        genomes = {genome["key"]: genome["runs"] for genome in campaign["genomes"]}
        runs = genomes.get(document["genome"], [])
        stated = {name: campaign[name] for name in ("purpose", "depth", "seed")}
        stated["runs"] = [{name: run.get(name) for name in ("run_id", "basecall_model", "modified_base_model")} for run in runs]
    except (ValueError, KeyError, TypeError, AttributeError):
        sys.exit(f"{item['campaign']} is not a campaign that `gwflow-ont-benchmark validate` wrote.")
    found = {"purpose": document["purpose"]} | {name: origin[name] for name in ("depth", "seed", "runs")}
    if differing := [name for name in stated if stated[name] != found[name]]:
        sys.exit(f"{item['file']} is not from the campaign {item['campaign']}, because these differ for {document['genome']}: {', '.join(differing)}.")
    checksum = hashlib.sha256(content).hexdigest()
    if origin.get("campaign_sha256") != checksum:
        sys.exit(f"{item['file']}: the campaign checksum differs from that of {item['campaign']}. Supply the original validated campaign.")
    summary = {"sha256": checksum, "genome": document["genome"], **{name: origin[name] for name in ("depth", "seed", "runs", "pipeline")}}
    delivered = bool(runs) and all(run.get("files") and "path" not in run for run in runs)
    return summary, delivered


def rows(document, name, classes):
    """Yield the key of each class that names these scores, with the row that it names."""
    found = False
    for entry in classes:
        wanted = entry["scores"]
        if not wanted or (document["callset"], document["scorer"]) != (f"{document['genome']}.{wanted['callset']}", wanted["scorer"]):
            continue
        found = True
        fitting = [row for row in document["rows"] if all(row.get(field) == wanted[field] for field in ("stratum", "type", "size"))]
        if len(fitting) != 1:
            sys.exit(f"{name} has {len(fitting)} rows for the class {entry['key']}, and not one: {json.dumps(wanted)}")
        yield entry["key"], fitting[0]
    if not found:
        sys.exit(f"The evidence has {name}, which no class of the criteria names.")


def judge(entry, sources):
    measures = {name: entry[name] and measure(entry, name, sources) for name in WORDS}
    targets = [found for found in measures.values() if found]
    kinds = {found["shown_by"] for found in targets}
    not_counted = [source for source in sources if source.problem or source.kind not in kinds]
    covered = next((source.scope for source in sources if source not in not_counted and source.scope), None)
    return {"key": entry["key"], "title": entry["title"], "claimable": all(found["shown"] for found in targets), **measures, "scope": covered,
            "not_counted": [describe(source) for source in not_counted]}


def describe(source):
    """Evidence that does not count, with its numbers and the reason."""
    described = {"source": source.name, "reason": source.problem or "The criteria name the other kind of evidence for this class."}
    for name in WORDS:
        counts = getattr(source, name)
        described[name] = counts and {"right": counts.right, "total": counts.total}
    return described


def measure(entry, name, sources):
    """Whether the evidence that the criteria name shows the target, and if not, why, and how much is missing."""
    target, kind = entry[name]["target"], entry[name]["shown_by"]
    named = [source for source in sources if source.kind == kind and getattr(source, name)]
    counted = [source for source in named if not source.problem]
    if len(counted) > 1:
        sys.exit(f"For the class {entry['key']}, more than one genome or document counts: {', '.join(source.name for source in counted)}. "
                 "Give one of them, because the same variants must not count twice.")
    source = counted[0] if counted else None
    counts = getattr(source, name) if source else Counts(0, 0)
    bound = lower_bound(counts.right, counts.total)
    missing, reason = 0, None
    if bound < target:
        missing = enough(counts.wrong, target) - counts.total
        things, right = WORDS[name]
        if not counts.total:
            reason = " ".join([f"No evidence counts for the {name}.", *(f"{source.name}: {source.problem}" for source in named if source.problem),
                               f"{missing:,} {things} are needed, if all of them are {right}."])
        elif counts.right / counts.total < target and counts.total >= enough(0, target):
            missing = None
            reason = (f"Of the {things}, {percent(counts.right / counts.total)} were {right}, which is below the target itself, so more of the same would "
                      "not show it.")
        else:
            reason = (f"The {counts.total:,} {things} are too few to show the target. {missing:,} more {'is' if missing == 1 else 'are'} needed, if all of "
                      f"them are {right}.")
    return {"target": target, "shown_by": kind, "source": source and source.name, "samples": source.samples if source else 0, "right": counts.right,
            "total": counts.total, "no_call": counts.no_call, "lower_bound": bound,
            "lower_bound_with_no_calls": lower_bound(counts.right, counts.total + counts.no_call), "shown": bound >= target,
            "still_needed": missing, "reason": reason}


def lower_bound(right, total):
    """The exact (Clopper-Pearson) one-sided lower bound: with this confidence, the true share is not below it."""
    if not right:
        return 0.0  # SciPy refuses an empty sample.
    return binomtest(right, total, alternative="greater").proportion_ci(CONFIDENCE, "exact").low


def enough(wrong, target):
    """The smallest total that shows a target although this number is wrong, if all others are right."""
    low, high = wrong, 2 * wrong + 1  # The total `low` never shows it.
    while lower_bound(high - wrong, high) < target:
        low, high = high, 2 * high
    while high - low > 1:
        middle = (low + high) // 2
        if lower_bound(middle - wrong, middle) < target:
            low = middle
        else:
            high = middle
    return high


def percent(share):
    """A share with two decimals, never rounded up, because 98.999% must not look like 99%."""
    return f"{(Decimal(repr(share)) * 100).quantize(Decimal('0.01'), ROUND_FLOOR)}%"


def page(evaluation):
    """The evaluation for a person, as one HTML file that loads nothing."""
    classes, release = evaluation["classes"], evaluation["release"]
    claimable = sum(entry["claimable"] for entry in classes)
    not_counted = [[entry["title"], shown["source"], *(shares(shown[name], name) for name in WORDS), shown["reason"]]
                   for entry in classes for shown in entry["not_counted"]]
    title = f"Evidence for the release {release['pipeline']}"
    return "".join([
        '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">',
        """<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">""",
        f"<title>{escape(title)}</title><style>{STYLE}</style></head><body><h1>{escape(title)}</h1>",
        paragraph(f"{claimable} of {len(classes)} classes can be claimed. This page accepts nothing. A person does that, with the command gwflow-ont-acceptance attach."),
        table(["Class of variants", "Claim", "Sensitivity", "Precision", "What it covers"], [
            [entry["title"], "Can be claimed" if entry["claimable"] else "Cannot be claimed", *(described(entry[name], name) for name in WORDS), covers(entry["scope"])]
            for entry in classes]),
        paragraph(evaluation["method"]),
        "<h2>Evidence that does not count</h2>" + table(["Class of variants", "Evidence", "Sensitivity", "Precision", "Why it does not count"], not_counted)
        if not_counted else "",
        "<h2>What the evidence cannot show</h2><ul>", *(f"<li>{escape(text)}</li>" for text in evaluation["limitations"]), "</ul>",
        "<h2>The reads behind the scores</h2>" + table(["Genome", "Depth", "Seed", "Run ID", "Basecall model", "Modified-base model", "Checksum of campaign.json"], [
            [campaign["genome"], f"{campaign['depth']:g}", str(campaign["seed"]), run["run_id"], run["basecall_model"], run["modified_base_model"], campaign["sha256"]]
            for campaign in evaluation["campaigns"] for run in campaign["runs"]]) if evaluation["campaigns"] else "",
        "<h2>What was judged</h2>", table(["Item", "Value"], [
            ["Pipeline release", release["pipeline"]], ["Science profile", f"version {release['science_profile']}"],
            ["Reference bundle", release["reference_bundle"]], ["Checksum of the release manifest", evaluation["manifest_sha256"]],
            ["Criteria", f"{evaluation['criteria']['name']}, fixed on {evaluation['criteria']['fixed_on']}"]]),
        "</body></html>\n"])


def covers(scope):
    """The scope of the scores that count, for a person."""
    if not scope:
        return "Nobody states the regions and the lengths of confirmed variants."
    bases = {(True, True): "", (False, True): f", from {scope['shortest']} bases", (False, False): f", from {scope['shortest']} to {scope['longest']} bases"}
    return (f"{scope['type']}{bases[scope['shortest'] is None, scope['longest'] is None]}, in the stratum {scope['stratum']} of the truth {scope['truth']} of {scope['genome']}, "
            f"on {', '.join(scope['chromosomes'])}")


def described(found, name):
    """The target, whether it is shown, and the counts behind the answer."""
    if not found:
        return "No target was set"
    text = f"{'Shown' if found['shown'] else 'Not shown'}. The target is {float(100 * Decimal(repr(found['target']))):g}%."
    if found["source"]:
        text += (f" {shares(found, name)}, in {found['samples']:,} {'person' if found['samples'] == 1 else 'people'}. "
                 f"This shows at least {percent(found['lower_bound'])}. Source: {found['source']}.")
    if found["no_call"]:
        text += (f" Apart from these, {found['no_call']:,} without a result. If they counted as missed, it would be at least "
                 f"{percent(found['lower_bound_with_no_calls'])}.")
    return f"{text} {found['reason']}" if found["reason"] else text


def shares(counts, name):
    things, right = WORDS[name]
    return f"{counts['right']:,} of {counts['total']:,} {things} {right}" if counts else "Not measured"


def paragraph(text):
    return f"<p>{escape(text)}</p>"


def table(heads, lines):
    head = "".join(f'<th scope="col">{escape(text)}</th>' for text in heads)
    body = "".join(f"<tr>{''.join(f'<td>{escape(text)}</td>' for text in line)}</tr>" for line in lines)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


if __name__ == "__main__":
    main()
