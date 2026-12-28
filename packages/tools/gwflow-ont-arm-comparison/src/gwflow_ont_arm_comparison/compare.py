"""Compare the scores of alignment arms, and apply the rule for adopting one. The Task carries this text in its command.

Usage: compare.py REQUEST, where REQUEST is a JSON object. 0/scores.json and 0/places and so on are the scores that it names, and where their variants are.
"""

import gzip
import json
import math
import sys
from collections import Counter
from dataclasses import dataclass
from html import escape
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy import sparse

CONFIDENCE = 0.95
METHOD = ("The arms were scored on the same variants of the same genomes, so they are compared in pairs. The genome was cut into windows, and a bootstrap drew whole windows "
          "with all their variants, the same ones for all arms, genomes, and scores. The interval has the middle 95% of the differences. An arm is non-inferior if the lower "
          "end of the interval is above minus the margin, better if it is above 0, and worse if the upper end is below minus the margin. In every other case, the data "
          "do not tell.")
LIMITATIONS = [
    "The bootstrap draws regions of the genome, not people. So the intervals do not show how the difference varies between people, and some of these genomes are of one family.",
    "Each genome has one set of reads. Other reads of the same person would give other differences.",
    "Nothing outside the confident regions of the truth is judged. An arm that maps reads better there gets nothing for it.",
    "The margins are a decision of the laboratory. Nothing checks that they were fixed before somebody saw a result.",
]
STYLE = """
@page { size: A4 landscape; margin: 14mm; }
body { margin: 0 auto; max-width: 90rem; padding: 1rem; font: 15px/1.5 "Segoe UI", "Liberation Sans", Arial, sans-serif; color: #1a1a1a; background: #fff; }
table { border-collapse: collapse; width: 100%; margin: .5rem 0 1rem; font-size: .9rem; }
th, td { border: 1px solid #b5b5b5; padding: .3rem .5rem; text-align: left; vertical-align: top; overflow-wrap: break-word; }
th { background: #efefef; }
tr { break-inside: avoid; }
"""
# The outcomes in the order of the page, which starts with what stands against an arm.
OUTCOMES = {"worse": "Worse", "too_few": "Too few places to tell", "not_shown": "Not shown to be non-inferior", "better": "Better", "non_inferior": "Non-inferior",
            "not_judged": "Does not decide"}
COUNTS = "truth_tp", "truth_fn", "calls_tp", "calls_fp"
METRICS = "recall", "precision"  # Of the first two counts, and of the other two
RESULTS = {("truth", "TP"): 0, ("truth", "FN"): 1, ("calls", "TP"): 2, ("calls", "FP"): 3,  # Of hap.py and vcfdist
           ("truth", "found"): 0, ("truth", "missed"): 1, ("calls", "true"): 2, ("calls", "false"): 3}  # Of Truvari and the CNV scorer
AT_A_TIME = 250  # Replicates
EXTRA = 2  # Windows of each kind that `sampled` adds. With this number, a loss that no window shows is taken for non-inferior in less than 2.5% of all cases.
LONGER = 10


class Windows:
    """The windows of the genome. Each is drawn as one piece, with all of its variants."""

    def __init__(self, fai, length):
        self.length, self.first, self.count, long_starts = length, {}, 0, []
        with open(fai) as contigs:
            for name, bases, *_ in (line.split("\t") for line in contigs):
                windows = math.ceil(int(bases) / length)
                self.first[name] = self.count
                long_starts += range(self.count, self.count + windows, LONGER)
                self.count += windows
        long_window = np.searchsorted(long_starts, np.arange(self.count), side="right") - 1
        # A matrix that adds up the windows of each longer window.
        self.longer = sparse.csr_matrix((np.ones(self.count), (np.arange(self.count), long_window)))

    def __call__(self, chromosome, position):
        return self.first[chromosome] + position // self.length


@dataclass
class Scored:
    """The scores of one callset. `counts` has a line for each row and metric, and a column for each window. Its two parts are the right and the wrong ones."""
    document: dict
    keys: list
    right: sparse.csr_matrix
    wrong: sparse.csr_matrix


def read_scores(number, item, windows):
    """The scores of a callset, with the number of its variants in every window."""
    document = json.loads(Path(f"{number}/scores.json").read_text())
    name = f"{item['genome']}.{item['arm']}.{item['stage']}"
    if document.get("schema_version") != 2 or (document["callset"], document["genome"], document["purpose"]) != (name, item["genome"], "fit"):
        sys.exit(f"The scores of {name} by {item['scorer']} are for {document.get('callset')}, with the purpose {document.get('purpose')}.")
    keys = [(row["stratum"], row["type"], row.get("size", "all")) for row in document["rows"]]
    strata = {stratum for stratum, _, _ in keys}
    rows_of = {}
    for index, (stratum, kind, size) in enumerate(keys):
        rows_of.setdefault((stratum, kind), []).append((*bounds(size), index))

    counts = Counter()
    for (chromosome, window, regions, kind, length, result), count in Counter(places(f"{number}/places", windows.length)).items():
        for stratum in {"all", *regions.split(",")} & strata:
            for shortest, longest, index in rows_of.get((stratum, kind), ()):
                if shortest <= length <= longest:
                    counts[len(COUNTS) * index + result, windows.first[chromosome] + window] += count
    lines, columns = zip(*counts) if counts else ((), ())
    matrix = sparse.csr_matrix(([*counts.values()], (lines, columns)), shape=(len(COUNTS) * len(keys), windows.count), dtype=float)
    found = np.asarray(matrix.sum(axis=1)).reshape(-1, len(COUNTS))
    for key, row, sums in zip(keys, document["rows"], found):
        if [row[name] for name in COUNTS] != sums.tolist():
            sys.exit(f"The variants of {name} by {item['scorer']} are not those that its scores count in {'/'.join(key)}: "
                     f"{', '.join(f'{name} {row[name]} and {value:.0f}' for name, value in zip(COUNTS, sums))}.")
    return Scored(document, keys, matrix[::2], matrix[1::2])


def bounds(size):
    """The shortest and the longest variant of a row, whose name is such as all, 50-99, or 100000+."""
    if size == "all":
        return 0, math.inf
    first, _, last = size.rstrip("+").partition("-")
    return int(first), int(last) if last else math.inf


def places(path, length):
    """Yield the window, the strata, the type, the length, and the result of every variant that was judged."""
    with gzip.open(path, "rt") as lines:
        first = next(lines)
        read = variants if first.startswith("##fileformat=VCF") else events
        for side, result, chromosome, start, kind, size, strata in read(lines, first.rstrip("\n").split("\t")):
            if (side, result) in RESULTS:
                yield chromosome, start // length, strata, kind, size, RESULTS[side, result]


def variants(lines, _):
    """The variants in the annotated VCF of hap.py. A variant of the truth and a call have their own decision."""
    for line in lines:
        if line.startswith("#"):
            continue
        chromosome, position, _, _, _, _, _, info, keys, *samples = line.rstrip("\n").split("\t")
        strata = next((item[len("Regions="):] for item in info.split(";") if item.startswith("Regions=")), "")
        keys = keys.split(":")
        for side, values in zip(("truth", "calls"), samples, strict=True):
            sample = dict(zip(keys, values.split(":")))
            yield side, sample["BD"], chromosome, int(position) - 1, sample["BVT"], 0, strata


def events(lines, columns):
    """The large variants in the table of a scorer."""
    for line in lines:
        event = dict(zip(columns, line.rstrip("\n").split("\t"), strict=True))
        yield event["side"], event["result"], event["chromosome"], int(event["start"]), event["type"], int(event["length"]), event["strata"]


def check(score, scored):
    """Stop if the arms of a genome were scored in different ways, or if the criteria do not say something about every row."""
    name = f"{score['stage']}/{score['scorer']}"
    of_genome = {}
    for (genome, _), item in scored.items():
        other = of_genome.setdefault(genome, item).document
        for field in ("truth", "unit", "min_sv_length", "min_length"):
            if item.document.get(field) != other.get(field):
                sys.exit(f"The scores of {item.document['callset']} by {score['scorer']} have the {field} {item.document.get(field)}, but those of {other['callset']} "
                         f"have {other.get(field)}.")
    expected = next(iter(scored.values())).keys
    for item in scored.values():
        if item.keys != expected:
            sys.exit(f"The scores of {name} do not all have the same rows. {item.document['callset']} differs.")
    if score["margins"] is None:
        return
    named = margins_of(score)
    for problem, rows in ((f"The criteria have no entry for the rows {{}} of {name}. Give each a margin, or null if it does not decide.", set(expected) - named.keys()),
                          (f"The scores of {name} have no rows {{}}, which the criteria name.", named.keys() - set(expected))):
        if rows:
            sys.exit(problem.format(", ".join(sorted("/".join(row) for row in rows))))


def check_origins(documents):
    """Stop if scores do not come from the same pipeline, science profile, and depth, or those of one genome not from the same reads. Then a difference would not be one between arms."""
    first_of = {}
    for document in documents:
        for about, fields in ((None, ("pipeline", "science_profile_sha256", "depth")), (document["genome"], ("seed", "runs", "campaign_sha256"))):
            first = first_of.setdefault(about, document)
            if differing := [field for field in fields if document["origin"][field] != first["origin"][field]]:
                sys.exit(f"The scores of {document['callset']} by {document['scorer']} and those of {first['callset']} by {first['scorer']} cannot be compared, because these "
                         f"differ: {', '.join(differing)}.")


def margins_of(score):
    """The margins of the laboratory for each row."""
    return {row: entry for entry in score["margins"] or [] for row in product(entry["strata"], entry["types"], entry["sizes"])}


def draws(windows, bootstrap, seed):
    """Yield how often each window is drawn, for some replicates at a time. The same seed gives the same draws, so all arms, genomes, strata, and scores share them.

    The windows of `sampled` are the last ones.
    """
    generator, windows = np.random.default_rng(seed), windows.count + 2 * EXTRA
    for start in range(0, bootstrap["replicates"], AT_A_TIME):
        replicates = min(AT_A_TIME, bootstrap["replicates"] - start)
        yield np.stack([np.bincount(generator.integers(windows, size=windows), minlength=windows) for _ in range(replicates)], axis=1).astype(float)


def sampled(first, second, windows, bootstrap, seed):
    """The difference between two arms in every replicate, with a line for each row and metric.

    A bootstrap that sees no window where the arms differ would say that they are equal, however few variants there are. So some windows are added where only the
    first arm is right, and as many where only the second is. They have as many variants as the other windows where the arms differ.
    """
    differing = abs(first.wrong - second.wrong)
    differing.eliminate_zeros()
    size = np.maximum(total(differing) / np.maximum(differing.getnnz(axis=1), 1), 1)[:, None]
    parts = []
    for drawn in draws(windows, bootstrap, seed):
        genome, better, worse = drawn[:-2 * EXTRA], *(size * extra.sum(axis=0) for extra in np.split(drawn[-2 * EXTRA:], 2))
        parts.append(share(first.right @ genome + better, first.wrong @ genome + worse) - share(second.right @ genome + worse, second.wrong @ genome + better))
    return np.concatenate(parts, axis=1)


def share(right, wrong):
    """The recall or the precision. It has no value where there is nothing."""
    with np.errstate(invalid="ignore"):
        return right / (right + wrong)


def total(matrix):
    return np.asarray(matrix.sum(axis=1)).ravel()


def longer_windows(first, second, windows):
    """How much larger the standard error is if ten windows in a row are drawn as one piece. It is about 1 if the windows are long enough."""
    influence = 0
    for arm, sign in ((first, 1), (second, -1)):
        right, wrong = total(arm.right), total(arm.wrong)
        number = np.maximum(right + wrong, 1)
        influence += sign * (sparse.diags(wrong / number ** 2) @ arm.right - sparse.diags(right / number ** 2) @ arm.wrong)
    long, short = (np.sqrt(total(matrix.multiply(matrix))) for matrix in (influence @ windows.longer, influence))
    return np.divide(long, short, out=np.full(len(short), np.nan), where=short > 0)


def added(items):
    """The scores of several genomes as one. The same window is the same place in every genome."""
    return Scored(items[0].document, items[0].keys, sum(item.right for item in items), sum(item.wrong for item in items))


def compare_scores(score, scored, pair, windows, request, *, decides):
    """Compare two arms in one kind of scores, on the genomes that have both. Return a line for each row and metric, and its replicates."""
    genomes = [genome for genome in dict.fromkeys(genome for genome, _ in scored) if all((genome, arm) in scored for arm in pair)]
    if not genomes:
        return [], np.empty((0, request["bootstrap"]["replicates"]))
    first, second = (added([scored[genome, arm] for genome in genomes]) for arm in pair)
    replicates = sampled(first, second, windows, request["bootstrap"], request["criteria"]["seed"])
    low, high = np.nanquantile(replicates, [(1 - CONFIDENCE) / 2, (1 + CONFIDENCE) / 2], axis=1)
    used = (first.right + first.wrong + second.right + second.wrong).getnnz(axis=1)
    longer, by_genome = longer_windows(first, second, windows), {genome: difference(*(scored[genome, arm] for arm in pair)) for genome in genomes}
    totals = {name: (total(arm.right), total(arm.wrong)) for name, arm in (("first", first), ("second", second))}
    pooled, margins, lines = difference(first, second), margins_of(score), []
    for index, (key, metric) in enumerate((key, metric) for key in first.keys for metric in METRICS):
        line = {"stage": score["stage"], "scorer": score["scorer"], **dict(zip(("stratum", "type", "size"), key)), "metric": metric,
                "margin": margins[key][metric] if margins and decides else None}
        for name, (right, wrong) in totals.items():
            line[name] = {"right": int(right[index]), "total": int(right[index] + wrong[index]), "share": plain(share(right, wrong)[index])}
        line |= {"difference": plain(pooled[index]), "low": plain(low[index]), "high": plain(high[index]),
                 "by_genome": {genome: plain(values[index]) for genome, values in by_genome.items()}, "windows": int(used[index]),
                 "longer_windows": plain(longer[index])}
        lines.append(line | {"outcome": outcome(line, request["bootstrap"]["min_windows"]), "better_if_all_count": False})
    return lines, replicates


def difference(first, second):
    return share(total(first.right), total(first.wrong)) - share(total(second.right), total(second.wrong))


def plain(value):
    return None if np.isnan(value) else round(float(value), 8)


def outcome(line, min_windows):
    """What the interval says about the first arm. Not shown to be non-inferior is not the same as worse."""
    if line["margin"] is None:
        return "not_judged"
    if line["windows"] < min_windows or line["difference"] is None:
        return "too_few"
    if line["low"] > 0:
        return "better"
    if line["low"] > -line["margin"]:
        return "non_inferior"
    return "worse" if line["high"] < -line["margin"] else "not_shown"


def main():
    request = json.loads(sys.argv[1])
    windows = Windows("genome.fa.fai", request["bootstrap"]["block_length"])
    production = request["production_arm"]
    others = sorted({item["arm"] for item in request["scores"]} - {production})
    pairs = [*((arm, production) for arm in others), *combinations(others, 2)]
    compared, documents = {pair: ([], []) for pair in pairs}, []
    for score in request["criteria"]["scores"]:
        scored = {(item["genome"], item["arm"]): read_scores(number, item, windows) for number, item in enumerate(request["scores"])
                  if (item["stage"], item["scorer"]) == (score["stage"], score["scorer"])}
        check(score, scored)
        documents += [item.document for item in scored.values()]
        check_origins(documents)
        for pair, (lines, replicates) in compared.items():
            more, values = compare_scores(score, scored, pair, windows, request, decides=pair[1] == production)
            lines += more
            replicates.append(values)
    contrasts = [judged(pair, lines, np.concatenate(replicates), decides=pair[1] == production) for pair, (lines, replicates) in compared.items()]
    stated = [f"{document['genome']}, {document['scorer']}: {text}" for document in documents for text in document["limitations"]]
    hours = request["cpu_hours"]
    for contrast in contrasts:
        contrast["cpu_hours"] = hours and cost(contrast, hours["rows"])
    comparison = {
        "schema_version": 1, "production_arm": production, "criteria": {name: request["criteria"][name] for name in ("name", "fixed_on", "seed")},
        "bootstrap": request["bootstrap"], "method": METHOD, "contrasts": contrasts,
        "limitations": list(dict.fromkeys([*LIMITATIONS, *request["limitations"], *stated, *(hours["limitations"] if hours else [])]))}
    Path("comparison.json").write_text(json.dumps(comparison, indent=2, ensure_ascii=False) + "\n")
    Path("comparison.html").write_text(page(comparison), encoding="utf-8")


def judged(pair, lines, replicates, *, decides):
    """Apply the rule to two arms: the first is non-inferior in every comparison that decides, and better in at least one."""
    contrast = {"first": pair[0], "second": pair[1], "verdict": None, "deciding": 0, "if_equal": None, "lines": lines}
    if not decides:
        return contrast
    deciding = [index for index, line in enumerate(lines) if line["margin"] is not None]
    outcomes = {lines[index]["outcome"] for index in deciding}
    if "worse" in outcomes:
        verdict = "worse"
    elif outcomes & {"not_shown", "too_few"}:
        verdict = "not_shown"
    else:
        verdict = "met" if "better" in outcomes else "not_better"
    if_equal, stay_better = many([lines[index] for index in deciding], replicates[deciding])
    for index, stays in zip(deciding, stay_better):
        lines[index]["better_if_all_count"] = bool(stays)
    return contrast | {"verdict": verdict, "deciding": len(deciding), "if_equal": if_equal}


def many(lines, replicates):
    """What many comparisons do to the rule. The replicates around their mean show how all differences vary together if two arms are equal.

    Return how often two equal arms give each result, and which comparisons are better even if all of them count. For that, the largest of all differences,
    in standard errors, must be larger than it is for equal arms in 97.5% of the replicates.
    """
    mean, error = np.nanmean(replicates, axis=1, keepdims=True), np.nanstd(replicates, axis=1, keepdims=True)
    noise = np.nan_to_num(replicates - mean)
    low = noise - (mean - np.nanquantile(replicates, (1 - CONFIDENCE) / 2, axis=1, keepdims=True))
    margins, too_few = (np.array([[get(line)] for line in lines]) for get in (lambda line: line["margin"], lambda line: line["outcome"] == "too_few"))
    failed, better = ((low <= -margins) | too_few).any(axis=0), ((low > 0) & ~too_few).any(axis=0)
    limit = np.quantile((noise / error).max(axis=0), (1 + CONFIDENCE) / 2)
    chances = {"not_non_inferior_everywhere": failed, "better_somewhere": better, "meets_the_rule": better & ~failed}
    return {name: round(float(happened.mean()), 3) for name, happened in chances.items()}, ((mean / error > limit) & ~too_few).ravel()


def cost(contrast, rows):
    """The CPU hours of both arms, on the genomes on which they are compared."""
    genomes = sorted({genome for line in contrast["lines"] for genome in line["by_genome"]})
    of_steps = {(row["genome"], row["arm"], row["steps"]): row for row in rows}
    costs = {}
    for arm in (contrast["first"], contrast["second"]):
        costs[arm] = {}
        for steps in ("alignment", "calling"):
            if missing := [genome for genome in genomes if (genome, arm, steps) not in of_steps]:
                sys.exit(f"The CPU hours have no {steps} of {', '.join(missing)} in {arm}.")
            costs[arm][steps] = {name: round(sum(of_steps[genome, arm, steps][name] for genome in genomes), 2) for name in ("jobs", "reserved", "used", "lost_jobs", "lost")}
    return costs


def page(comparison):
    """The comparison for a person, as one HTML file that loads nothing."""
    criteria, bootstrap = comparison["criteria"], comparison["bootstrap"]
    return "".join([
        '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">',
        """<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">""",
        f"<title>Comparison of the alignment arms</title><style>{STYLE}</style></head><body><h1>Comparison of the alignment arms</h1>",
        paragraph(f"Production uses {comparison['production_arm']}. This page changes nothing in production. A person decides which arm it uses."),
        *(section(contrast) for contrast in comparison["contrasts"]),
        "<h2>How the arms were compared</h2>", paragraph(comparison["method"]),
        paragraph(f"Criteria: {criteria['name']}, fixed on {criteria['fixed_on']}. The windows have {bootstrap['block_length']:,} bases. There were {bootstrap['replicates']:,} "
                  f"replicates, with the seed {criteria['seed']}. A comparison with variants in fewer than {bootstrap['min_windows']} windows is not judged."),
        "<h2>What the comparison cannot show</h2><ul>", *(f"<li>{escape(text)}</li>" for text in comparison["limitations"]), "</ul></body></html>\n"])


def section(contrast):
    first, second = contrast["first"], contrast["second"]
    deciding, others = ([line for line in contrast["lines"] if (line["margin"] is not None) is decides] for decides in (True, False))
    deciding.sort(key=lambda line: [*OUTCOMES].index(line["outcome"]))
    if contrast["verdict"]:
        texts = [verdict(contrast, deciding), by_luck(contrast, deciding)]
    else:
        texts, deciding, others = [f"Without a rule, because neither of them is the arm of production. A difference above 0 is in favor of {first}."], [], deciding + others
    long = sum((line["longer_windows"] or 0) > 1.25 for line in deciding)
    if long:
        texts.append(f"In {long} of these comparisons, windows that are ten times as long give a standard error that is more than a quarter larger. Their intervals may be too narrow.")
    return "".join([
        f"<h2>{escape(first)} compared with {escape(second)}</h2>", *map(paragraph, texts), differences(contrast, deciding), "<h3>CPU hours</h3>", *hours_of(contrast),
        "<h3>These comparisons do not decide</h3>" if contrast["verdict"] and others else "", differences(contrast, others)])


def verdict(contrast, deciding):
    """What the rule says, in words. Whoever reads that an arm does not meet it must also read whether it is worse, or whether nobody can tell."""
    first, second, number = contrast["first"], contrast["second"], len(deciding)
    count = Counter(line["outcome"] for line in deciding)
    unclear = count["not_shown"] + count["too_few"]
    match contrast["verdict"]:
        case "met":
            stay = sum(line["better_if_all_count"] for line in deciding if line["outcome"] == "better")
            return (f"{first} meets the adoption rule. It is non-inferior to {second} in all {number} comparisons that decide, and better in {count['better']} of them. "
                    + (f"{stay} of these {'is' if stay == 1 else 'are'} still better if all {number} comparisons are taken into account together." if stay else
                       f"But none of them is still better if all {number} comparisons are taken into account together, so this can be luck."))
        case "not_better":
            return f"{first} does not meet the adoption rule. It is non-inferior to {second} in all {number} comparisons that decide, but it is not better in any of them."
        case "worse":
            return (f"{first} does not meet the adoption rule. It is worse than {second} by more than the margin in {count['worse']} of {number} comparisons."
                    + (f" In {unclear} more, the data do not tell." if unclear else ""))
    return (f"The data do not show whether {first} meets the adoption rule. In {unclear} of {number} comparisons, it is not shown to be non-inferior to {second}. "
            f"That does not mean that it is worse. It is not shown to be worse in any of them, and it is better in {count['better']}.")


def by_luck(contrast, deciding):
    chances = {name: f"{100 * share:.1f}%" for name, share in contrast["if_equal"].items()}
    few = sum(line["outcome"] == "too_few" for line in deciding)
    return (f"Many comparisons make this rule hard to meet, and make it easy to be better somewhere by luck. With these data, an arm that is exactly as good as {contrast['second']} "
            f"would fail to be non-inferior somewhere in {chances['not_non_inferior_everywhere']} of all cases. It would be better somewhere in {chances['better_somewhere']}, and "
            f"meet the whole rule in {chances['meets_the_rule']}."
            + (f" {few} of the comparisons {'has' if few == 1 else 'have'} so few places with variants that no arm can meet the rule while they decide." if few else ""))


def differences(contrast, lines):
    if not lines:
        return ""
    heads = ["Comparison", contrast["first"], contrast["second"], "Difference, in percentage points", "95% interval", "Margin", "Result", "By genome",
             "Windows with variants", "Error with longer windows"]
    return table(heads, [[
        f"{line['stage']}/{line['scorer']}: {line['stratum']} {line['type']}{'' if line['size'] == 'all' else ' ' + line['size']}, {line['metric']}",
        *(shares(line[side]) for side in ("first", "second")), points(line["difference"]), f"{points(line['low'], math.floor)} to {points(line['high'], math.ceil)}",
        "None" if line["margin"] is None else f"{100 * line['margin']:g}",
        OUTCOMES[line["outcome"]] + (", but not if all comparisons count" if line["outcome"] == "better" and not line["better_if_all_count"] else ""),
        ", ".join(f"{genome} {points(value)}" for genome, value in line["by_genome"].items()), f"{line['windows']:,}",
        "None differ" if line["longer_windows"] is None else f"{line['longer_windows']:.2f} times"] for line in lines])


def shares(counts):
    if counts["share"] is None:
        return "None"
    return f"{math.floor(counts['share'] * 1e6) / 1e4:.4f}% ({counts['right']:,} of {counts['total']:,})"


def points(share, rounded=round):
    """A difference in percentage points. The limits of an interval are rounded away from it, so they never look better than they are."""
    return "None" if share is None else f"{rounded(round(share * 1e6, 4)) / 1e4:+.4f}"


def hours_of(contrast):
    """The cost of both arms. Reserved hours are those in which nobody else could use the cores."""
    costs, first, second = contrast["cpu_hours"], contrast["first"], contrast["second"]
    if costs is None:
        yield paragraph("The CPU hours were not measured, or nobody gave them to this comparison.")
        return
    genomes = len({genome for line in contrast["lines"] for genome in line["by_genome"]})
    reserved, lost = ({arm: sum(steps[name] for steps in costs[arm].values()) for arm in (first, second)} for name in ("reserved", "lost"))
    yield paragraph(f"{first} reserved {reserved[first] / genomes:,.0f} CPU hours for each genome, and {second} reserved {reserved[second] / genomes:,.0f}. This counts only jobs that "
                    f"finished. In jobs that failed and ran again, {lost[first]:,.0f} more were lost for {first}, and {lost[second]:,.0f} for {second}.")
    yield table(["Arm", "Steps", "Jobs", "Reserved CPU hours", "Used CPU hours", "Jobs that failed", "Reserved CPU hours that were lost"], [
        [arm, name, *(f"{steps[column]:,.0f}" for column in ("jobs", "reserved", "used", "lost_jobs", "lost"))] for arm in (first, second) for name, steps in costs[arm].items()])


def paragraph(text):
    return f"<p>{escape(text)}</p>"


def table(heads, lines):
    head = "".join(f'<th scope="col">{escape(text)}</th>' for text in heads)
    body = "".join(f"<tr>{''.join(f'<td>{escape(text)}</td>' for text in line)}</tr>" for line in lines)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


if __name__ == "__main__":
    main()
