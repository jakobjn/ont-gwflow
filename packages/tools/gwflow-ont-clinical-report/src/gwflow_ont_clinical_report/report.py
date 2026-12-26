"""Write the report on one sample. The Task carries this text in its command, so it uses only the standard library.

Usage: report.py REQUEST, where REQUEST is a JSON object. Everything that people wrote comes from files: review.json names the signed record.
Other users can often read arguments and job logs, so no message shows a name or a finding.
"""

import gzip
import hashlib
import json
import re
import sys
import unicodedata
import xml.etree.ElementTree as ET
from decimal import ROUND_FLOOR, Decimal
from pathlib import Path

MARK = "Not validated for clinical use"
BLOCK = "phase block"
# The outcomes of a check in a sample that gets a report. A check that was not assessed must never look like a passed one.
OUTCOMES = {"flag": "Flag", "not_assessed": "Not assessed", "pass": "Passed"}
STYLE = """
@page { size: A4; margin: 14mm; }
body { margin: 0 auto; max-width: 62rem; padding: 1rem; font: 15px/1.5 "Segoe UI", "Liberation Sans", Arial, sans-serif; color: #1a1a1a; background: #fff; }
h1 { font-size: 1.6rem; margin: 1rem 0 .5rem; }
h2 { font-size: 1.2rem; margin: 0 0 .5rem; }
h3 { font-size: 1rem; margin: 1rem 0 .25rem; }
section { border-top: 2px solid #1a1a1a; margin-top: 1.5rem; padding-top: .75rem; }
.pages, .pages > * > tr > td { width: 100%; border: 0; padding: 0; }
table { border-collapse: collapse; }
section table { width: 100%; margin: .5rem 0 1rem; font-size: .9rem; }
section th, section td { border: 1px solid #b5b5b5; padding: .3rem .5rem; text-align: left; vertical-align: top; overflow-wrap: anywhere; }
section td { min-width: 6.5em; }
section th { background: #efefef; white-space: nowrap; }
section tr { break-inside: avoid; }
h2, h3 { break-after: avoid; }
.mark { margin: 0 0 .5rem; padding: .25rem .5rem; border: 2px solid #9b1c1c; color: #9b1c1c; font-weight: 700; }
.flag, .not_assessed { font-weight: 700; }
.flag { background: #fdecc8; }
.not_assessed { background: #e4e4e4; }
"""


def main():
    request = json.loads(sys.argv[1])
    review = read("review.json")
    stated = review["identity"]
    content = Path(review["files"]["record"]).read_bytes()
    if hashlib.sha256(content).hexdigest() != stated["record_sha256"]:
        sys.exit("The review record changed after this report was planned. Run gwflow again, which checks the new record.")
    record = json.loads(content)
    check_results(record, read("unsigned.json"), [*request["verdicts"], *request["callsets"]])
    verdicts = [read(f"results/{name}") for name in request["verdicts"]]
    if any(judged["outcome"] not in OUTCOMES for verdict in verdicts for judged in (verdict, *verdict["checks"])):
        sys.exit("A quality gate stopped this sample, so it gets no report.")
    reported = [(candidate, call) for number, candidate in enumerate(record["candidates"], start=1) if candidate["decision"] == "report"
                for call in look_up(candidate, number, request["callsets"])]
    signed_on = max(signature["signed_on"] for signature in record["signatures"])
    page = Page(f"Report on sample {stated['sample_id']}", f"Signed on {signed_on}", *mark(request))
    write_variants(page, record, reported, request)
    write_quality(page, verdicts)
    write_limits(page, verdicts, request)
    write_origin(page, record, stated["runs"], request)
    write_review(page, record["signatures"])
    Path("report.html").write_text(page.html(), encoding="utf-8")


def mark(request):
    """The mark, and its reason. An accepted release has it only for the classes of variants that the evidence does not support."""
    if not request["acceptance"]:
        return MARK, request["not_accepted"]
    if titles := [entry["title"] for entry in request["acceptance"]["classes"] if not entry["claimable"]]:
        return f"{MARK}: {'; '.join(titles)}", "The acceptance record covers only other classes."
    return None, None


def read(path):
    return json.loads(Path(path).read_text())


def check_results(record, unsigned, names):
    """The signatures count only for the results that the reviewers saw. Compare them with the current ones, and with the files at hand."""
    signed, current = record["results"], dict(unsigned["results"])
    for name in names:
        with Path("results", name).open("rb") as stream:
            current[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    if changed := sorted(name for name in signed.keys() | current.keys() if signed.get(name) != current.get(name)):
        sys.exit(f"The review record was signed for other results. These are not the ones that were reviewed: {', '.join(changed)}. "
                 "Review the sample again.")
    if record["quality"] != unsigned["quality"]:
        sys.exit("The part `quality` of the review record is not what the pipeline wrote. Review the sample again.")
    if any(record[field] != unsigned[field] for field in ("sample", "runs", "release")):
        sys.exit("The review record was signed for another sample, other sequencing runs, or another release. Review the sample again.")


def look_up(candidate, number, callsets):
    """What the callset says of a variant, once for each of its records. So the report does not rest on what someone typed."""
    if candidate["callset"] not in callsets:
        sys.exit(f"Candidate {number} of the review record is from {candidate['callset']}, but the callsets are {', '.join(callsets)}.")
    start = [candidate["chromosome"], str(candidate["position"])]
    problem = f"is not a variant of this sample in {candidate['callset']}. Compare its position and alleles with the callset."
    rules, found = {}, []  # The reason of each rule in the header, and the records
    with gzip.open(Path("results", candidate["callset"]), "rt") as lines:
        for line in lines:
            if rule := re.fullmatch('##CONFIRM=<ID=([^,]+),Description="(.*)">\n', line):
                rules[rule[1]] = rule[2]
            if line.split("\t", 2)[:2] != start:
                if found:  # The records of one place are together.
                    break
                continue
            _, _, _, reference, alternatives, _, passed, info, names, values = line.rstrip("\n").split("\t")[:10]
            call = dict(zip(names.split(":"), values.split(":")))
            codes = {bases: str(code) for code, bases in enumerate(alternatives.split(","), start=1)}
            called = re.split("[/|]", call["GT"])
            if reference != candidate["reference"] or candidate["alternative"] not in codes:
                continue
            if codes[candidate["alternative"]] in called:
                found.append(described(call, passed, info) | {"rules": rules})
            elif set(called) == {"."}:
                problem = f"has no genotype in {candidate['callset']}, so this report cannot show it. Its decision can only be leave_out."
    if not found:
        sys.exit(f"Candidate {number} of the review record {problem}")
    return found


def described(call, passed, info):
    """The genotype of a record, its filter, and the words in those of its fields that the report shows."""
    fields = dict(field.partition("=")[::2] for field in info.split(";"))
    # The order of the copies means something only within one block.
    block = f", {BLOCK} {call['PS']}" if "|" in call["GT"] and call.get("PS", ".") != "." else ""
    return {"genotype": f"GT {call['GT']}{block}", "filter": passed} | {
        name: fields[name].split(",") if name in fields else [] for name in ("ZYGOSITY", "WHY_CHECK", "CALLERS", "ERROR_MODES", "CONFIRM")}


class Page:
    """An HTML document. Its text is escaped when it is written, so no text can change the structure.

    A mark is in the title, in every section with its reason, and on every printed page. A new section gets it by itself.
    """

    def __init__(self, title, date, mark, reason):
        self.mark = mark and f"{mark}. {reason}"
        self.root = ET.Element("html", lang="en")
        head = add(self.root, "head")
        add(head, "meta", charset="utf-8")
        # Nothing may be loaded or run, even if a mistake here lets a text through.
        add(head, "meta", http_equiv="Content-Security-Policy", content="default-src 'none'; style-src 'unsafe-inline'")
        add(head, "meta", name="viewport", content="width=device-width")
        add(head, "title", f"{mark}. {title}" if mark else title)
        ET.SubElement(head, "style").text = STYLE
        pages = add(add(self.root, "body"), "table", class_="pages", role="presentation")
        if mark:
            # Browsers print the head of a table again on every page.
            add(add(add(add(pages, "thead"), "tr"), "td"), "p", mark, class_="mark")
        self.content = add(add(add(pages, "tbody"), "tr"), "td")
        add(self.content, "h1", title)
        add(self.content, "p", date)

    def section(self, title):
        section = add(self.content, "section")
        add(section, "h2", title)
        if self.mark:
            add(section, "p", self.mark, class_="mark")
        return section

    def html(self):
        return f"<!DOCTYPE html>\n{ET.tostring(self.root, encoding='unicode', method='html')}\n"


def add(parent, tag, text=None, **attributes):
    child = ET.SubElement(parent, tag, {name.rstrip("_").replace("_", "-"): value for name, value in attributes.items()})
    if text is not None:
        child.text = "".join(map(visible, str(text)))
    return child


def visible(character):
    """Show a character that is not text, or that changes the direction of the text around it, as a question mark in a box."""
    control = unicodedata.category(character) in ("Cc", "Cs") or unicodedata.bidirectional(character) in (
        "LRE", "RLE", "LRO", "RLO", "PDF", "LRI", "RLI", "FSI", "PDI")
    return "\N{REPLACEMENT CHARACTER}" if control else character


def add_table(section, heads, rows, outcomes=None):
    """Add a table. `outcomes` gives the outcome of each row, which decides how its first cell looks."""
    table = add(section, "table")
    head = add(add(table, "thead"), "tr")
    for text in heads:
        add(head, "th", text, scope="col")
    body = add(table, "tbody")
    for number, row in enumerate(rows):
        line = add(body, "tr")
        for column, text in enumerate(row):
            style = {"class_": outcomes[number]} if outcomes and column == 0 else {}
            add(line, "td", text, **style)


def write_variants(page, record, reported, request):
    section, callsets = page.section("Reported variants"), request["callsets"]
    if request["acceptance"]:
        validated = [entry["title"] for entry in request["acceptance"]["classes"] if entry["claimable"]]
        add(section, "p", f"This release was validated for these classes of variants: {'; '.join(validated)}. "
                          "Nothing shows how well it finds any other kind, also if this report has a variant of it.")
    if reported:
        add_table(section, ["Variant", "Copies", "Filter", "Callers", "Kinds of evidence", "Confirm with another method", "Callset", "Comment of the reviewers"], [
            [f"{candidate['chromosome']}:{candidate['position']} {allele(candidate['reference'])} > {allele(candidate['alternative'])}",
             f"{words(call['ZYGOSITY'])} ({call['genotype']})", f"{call['filter']}: {words(call['WHY_CHECK'])}" if call["WHY_CHECK"] else call["filter"],
             words(call["CALLERS"]), words(call["ERROR_MODES"]), words(call["CONFIRM"], "No rule applies"), callsets[candidate["callset"]], candidate["comment"]]
            for candidate, call in reported])
        for title, meanings in explained([call for _, call in reported], request["meanings"]):
            add(section, "p", f"{title}:")
            items = add(section, "ul")
            for word, meaning in meanings.items():
                add(items, "li", f"{spaced(word)}: {meaning.rstrip('.')}.")
        add(section, "p", "Callers with the same kind of evidence can make the same mistake. So the number of kinds counts, and not the number of callers. "
                          "The filter check marks a variant that is not sure.")
        if any(BLOCK in call["genotype"] for _, call in reported):
            add(section, "p", f"Two variants in the same {BLOCK} are on the same copy of the chromosome if their GT is the same, and on different copies if it is not. "
                              "Nothing is known about the copies of two variants in different blocks. A phase is a conclusion from the reads, and it can be wrong.")
    else:
        add(section, "p", "The reviewers reported no variant from the callsets that this report can show.")
    if left_out := sum(candidate["decision"] != "report" for candidate in record["candidates"]):
        add(section, "p", f"Other variants that they looked at and left out: {left_out}.")
    add(section, "p", "A variant that is missing here is not excluded. The section on the limits says what this report cannot show, and what was not assessed.")


def words(names, nothing="Not stated"):
    return ", ".join(map(spaced, names)) or nothing


def explained(calls, meanings):
    """The words that the table uses, with what each one means."""
    for name, title in ("ZYGOSITY", "Copies"), ("WHY_CHECK", "Reasons for the filter check"):
        if used := {word: meanings[name].get(word, "Not stated") for call in calls for word in call[name]}:
            yield title, used
    if used := {rule: call["rules"].get(rule, "Not stated") for call in calls for rule in call["CONFIRM"]}:
        yield "Rules of the laboratory by which another method has to confirm a variant", used


def allele(bases):
    return bases if len(bases) <= 50 else f"{bases[:20]}… ({len(bases):,} characters)"


def write_quality(page, verdicts):
    section = page.section("Quality of the sample")
    for verdict in verdicts:
        add(section, "h3", f"Checks after the {spaced(verdict['gate'])}")
        open_checks = [check for check in verdict["checks"] if check["outcome"] != "pass"]
        add(section, "p", "The sample is flagged: the first checks in this table did not pass, or could not be made. Read the results with that in mind."
            if open_checks else "Every check passed.")
        checks = open_checks + [check for check in verdict["checks"] if check["outcome"] == "pass"]
        add_table(section, ["Outcome", "Check", "Value", "Limits", "Reason", "What to do"], [
            [OUTCOMES[check["outcome"]], spaced(check["metric"]), shown(check["value"]), limits(check), reason(check), check["action"] or ""]
            for check in checks], [check["outcome"] for check in checks])
        if verdict["information"]:
            add(section, "p", "These values were measured, but nothing judges them:")
            add_table(section, ["Measurement", "Value"], [[spaced(entry["metric"]), shown(entry["value"], entry["reason"])]
                                                          for entry in verdict["information"]])


def spaced(name):
    return name.replace("_", " ").replace("n50", "N50")


def shown(value, reason=None):
    if value is None:
        return f"Not measured. {reason}" if reason else "Not measured"
    if isinstance(value, list):
        return ", ".join(map(shown, value))
    if isinstance(value, dict):
        return "; ".join(f"{spaced(name)}: {shown(entry)}" for name, entry in value.items())
    return f"{value:,}" if type(value) in (int, float) else str(value)


def limits(check):
    threshold = check["threshold"]
    texts = [f"{spaced(name)} {shown(threshold[name])}" for name in ("stop_below", "flag_below", "flag_above", "stop_above") if name in threshold]
    if "expected" in threshold:
        texts.append(f"expected {' or '.join(threshold['expected'])}")
    return "; ".join(texts) + (" (not validated)" if check["provisional"] else "")


def reason(check):
    if check["reason"] or check["outcome"] == "pass":
        return check["reason"] or ""
    return "The value is not an expected one." if "expected" in check["threshold"] else "The value is outside the limits."


def write_limits(page, verdicts, request):
    section = page.section("What was not assessed, and the limits of this report")
    checks = [check for verdict in verdicts for check in verdict["checks"]]
    # The gates say what they never check, such as the identity of the sample. So this text changes with the gates.
    texts = list(dict.fromkeys(text for verdict in verdicts for text in verdict["limitations"]))
    texts += [f"The check of {spaced(check['metric'])} was not assessed. {check['reason']}" for check in checks if check["outcome"] == "not_assessed"]
    if provisional := [spaced(check["metric"]) for check in checks if check["provisional"]]:
        texts.append(f"These checks use provisional limits, which have not been validated: {', '.join(provisional)}.")
    not_shown = request["not_shown"]
    texts += [f"{kind}: this report cannot show them. It does not say whether any were found, or what their callers could not assess. "
              f"Read the result {name}." for name, kind in not_shown.items()]
    called = "the callsets in the next section" + (", and for the results that this report cannot show" if not_shown else "")
    texts.append(f"Variants were called only for {called}. Every other kind of variant was not assessed.")
    texts += [f"Not assessed: {text}" for text in request["not_assessed"]]
    items = add(section, "ul")
    for text in texts:
        add(items, "li", text)


def write_origin(page, record, runs, request):
    section = page.section("How the results were made")
    release, acceptance = request["release"], request["acceptance"]
    add_table(section, ["Item", "Value"], [
        ["Sample", record["sample"]],
        ["Pipeline release", release["pipeline"]],
        ["Science profile", f"version {release['science_profile']}"],
        ["Reference bundle", release["reference_bundle"]],
        ["Acceptance record", f"{acceptance['record']}, {acceptance['accepted_on']}" if acceptance else f"None. {request['not_accepted']}"]])
    if acceptance:
        add(section, "h3", "Validated performance")
        add_table(section, ["Class of variants", "Known variants that were found", "Calls that were true"], [
            [entry["title"], performance(entry["sensitivity"]), performance(entry["precision"])] for entry in acceptance["classes"]])
        add(section, "p", "The percentages are one-sided 95% lower bounds.")
    add(section, "h3", "Sequencing runs")
    add_table(section, ["Run", "Run ID", "Basecall model", "Modified-base model", "Sequencer software"], [
        [run["key"], run["run_id"], run["basecall_model"], run["modified_base_model"], run["sequencer_software"]] for run in runs])
    add(section, "h3", "Callsets")
    add_table(section, ["Name", "Content"], request["callsets"].items())
    if request["provisional"]:
        add(section, "h3", "Settings that have not been validated")
        add_table(section, ["Stage", "Setting", "Value"], [[spaced(stage), spaced(name), shown(value)]
                                                          for stage, values in request["provisional"].items() for name, value in values.items()])


def performance(measure):
    """What the validation showed, also if it was not enough. The bound is rounded down, because 98.999% must not look like 99%."""
    if measure is None:
        return "No target was set"
    parts = []
    if not measure["shown"]:
        parts.append(f"Not validated. {measure['reason']}")
    if measure["total"]:
        bound = (Decimal(repr(measure["lower_bound"])) * 100).quantize(Decimal("0.01"), ROUND_FLOOR)
        target = float(100 * Decimal(repr(measure["target"])))
        people = f"{measure['samples']:,} {'person' if measure['samples'] == 1 else 'people'}"
        parts.append(f"At least {bound}% (target {target:g}%), {measure['right']:,} of {measure['total']:,} in {people}")
    return " ".join(parts)


def write_review(page, signatures):
    section = page.section("Review")
    add_table(section, ["Name", "Staff ID", "Date", "Comment"], [
        [signature["name"], signature["staff_id"], signature["signed_on"], signature["comment"]] for signature in signatures])
    add(section, "p", "The names are those in the review record. The pipeline checked that the record names two different people and was made for these "
                      "results. It did not check who wrote the record.")


if __name__ == "__main__":
    main()
