"""Check the intervals of the bootstrap against data whose answer is known.

Each stratum of these scores is an invented data set of its own, so one run makes the intervals of hundreds of them.
"""

import json
import math
import random
import runpy
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_scores.py")
WINDOWS = 200
SPACE = 5000  # Bases from one variant to the next. A window of the default length has room for 20.


@pytest.fixture
def contrast(run_directory, runtime_image):
    image = runtime_image("gwflow-ont-arm-comparison")

    def contrast(sets, margin=0.01, margin_of_all=0.01, **parameters):
        """Compare the recall of A1 and A3. `sets` has a list of variants by name: the window, and whether A1 and A3 find it."""
        files = {"genome.fa.fai": f"chr1\t{WINDOWS * 100_000}\t6\t60\t61\n"}
        for number, arm in enumerate(("A1", "A3")):
            events = []
            for name, variants in sets.items():
                places = {}
                for window, *found in variants:
                    places[window] = places.get(window, -1) + 1
                    events.append(("found" if found[number] else "missed", "chr1", window * 100_000 + places[window] * SPACE, "SNP", 0, name))
            made = MADE["scores"](f"HG002/{arm}/resolve_pass/happy", events, strata=sets)
            files |= {f"made/{path}": content for path, content in made.items()}
        margins = [{"strata": strata, "types": ["SNP"], "sizes": ["all"], "recall": value, "precision": None}
                   for strata, value in ((["all"], margin_of_all), ([*sets], margin))]
        files["criteria.json"] = json.dumps(json.loads((EXAMPLE / "criteria.json").read_text()) | {
            "scores": [{"stage": "resolve_pass", "scorer": "happy", "margins": margins}]})
        values = ", ".join(f"{name}={value}" for name, value in parameters.items())
        workflow = (EXAMPLE / "workflow.py").read_text().replace('glob("scores/', 'glob("made/scores/')
        workflow = workflow.replace('cpu_hours=CpuHours.load([here / "cpu-hours.json"])', "cpu_hours=None")
        files["workflow.py"] = workflow.replace("BootstrapParameters()", f"BootstrapParameters({values})")
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run()
        run.wait()
        found, = json.loads((run.results / "comparison/comparison.json").read_text())["contrasts"]
        return found
    return contrast


def recalls(contrast):
    return {line["stratum"]: line for line in contrast["lines"] if line["metric"] == "recall"}


@pytest.fixture
def intervals(contrast):
    """The recall of each data set, with its interval."""
    return lambda *args, **options: recalls(contrast(*args, **options))


BOTH, ONLY_A1, ONLY_A3, NEITHER = (True, True), (True, False), (False, True), (False, False)


def variants(per_window, **others):
    """The same number of variants in every window, which both arms find, apart from `others`: a list of variants for some windows, which take the first places."""
    others = {int(window.removeprefix("w")): found for window, found in others.items()}
    return [(window, *found) for window in range(WINDOWS) for found in [*others.get(window, []), *[BOTH] * (per_window - len(others.get(window, [])))]]


def spread(per_window, together, rest=()):
    """A1 alone finds 80 variants, and A3 alone finds 40, with this number of them in each window that has any. Every window also has the variants of `rest`."""
    alone = [*[ONLY_A1] * 80, *[ONLY_A3] * 40]
    by_window = {f"w{start // together}": [*rest, *alone[start:start + together]] for start in range(0, 120, together)}
    return variants(per_window, **{f"w{window}": [*rest] for window in range(WINDOWS)} | by_window)


def width(line):
    return line["high"] - line["low"]


def test_the_interval_of_pairs_agrees_with_the_formula(intervals):
    """The arms call the same variants, so only those that one of them alone finds matter. McNemar's test uses the same standard error for them."""
    found = intervals({"apart": spread(16, 1), "together": spread(16, 4), "hard": spread(16, 1, rest=[NEITHER] * 4)})
    number = 16 * WINDOWS
    error = math.sqrt(80 + 40 - (80 - 40) ** 2 / number) / number
    assert found["apart"]["difference"] == found["together"]["difference"] == found["hard"]["difference"] == 40 / number
    assert width(found["apart"]) == pytest.approx(2 * 1.96 * error, rel=0.08)
    # Groups of four that come and go together tell as much as a quarter of the variants, so the interval is twice as wide.
    assert width(found["together"]) == pytest.approx(2 * 2 * 1.96 * error, rel=0.1)
    # Both arms miss 800 more. Two arms with different variants would have an error of 0.011 then, more than three times as much.
    assert found["hard"]["second"]["share"] == 1 - (800 + 80) / number
    assert width(found["hard"]) == pytest.approx(width(found["apart"]), rel=0.05)


def test_95_percent_of_the_intervals_hold_the_true_difference(intervals):
    """In 10% of the windows, A1 misses each variant with a probability of one half. In 4%, A3 does. So the true difference is -0.03."""
    chance = random.Random(27)

    def one():
        found = []
        for window in range(WINDOWS):
            hard = chance.random()
            for _ in range(5):
                missed = chance.random() < 0.5
                found.append((window, not (hard < 0.1 and missed), not (0.1 <= hard < 0.14 and missed)))
        return found
    sets = {f"set{number}": one() for number in range(300)}

    def covered(found):
        return sum(found[name]["low"] <= -0.03 <= found[name]["high"] for name in sets) / len(sets)
    # By chance alone, the share of 300 intervals is between these two in more than 98% of all cases.
    assert 0.92 <= covered(intervals(sets)) <= 0.98
    # If each variant were drawn for itself, the interval would be too narrow, because the variants of a window are missed together.
    assert covered(intervals(sets, block_length=SPACE)) < 0.85


def test_too_few_variants_do_not_show_that_an_arm_is_as_good(intervals):
    """Both arms find everything here. That says little if there was little to find."""
    found = intervals({"few": [(window, *BOTH) for window in range(60)], "many": variants(20),
                       "few places": [(window, *BOTH) for window in range(49) for _ in range(20)]}, margin=0.01)
    assert {name: (line["difference"], line["outcome"]) for name, line in found.items()} == {
        "all": (0, "non_inferior"), "few": (0, "not_shown"), "many": (0, "non_inferior"), "few places": (0, "too_few")}
    # Of 60 variants without a loss, the exact (Clopper-Pearson) limit says that up to 6% can be lost.
    assert -0.08 < found["few"]["low"] <= -(1 - 0.025 ** (1 / 60))


def test_the_check_with_longer_windows_finds_errors_that_reach_further(intervals):
    """In both sets, A1 misses 60 variants, each in another window. In one of them, the windows are ten in a row."""
    in_a_row = {f"w{10 * block + window}": [ONLY_A3] for block in range(0, 18, 3) for window in range(10)}
    apart = {f"w{window}": [ONLY_A3] for window in random.Random(1).sample(range(WINDOWS), 60)}
    found = intervals({"row": variants(5, **in_a_row), "apart": variants(5, **apart)})
    assert 0.6 < found["apart"]["longer_windows"] < 1.4 and found["row"]["longer_windows"] > 2.5


def by_chance(alone_a1, alone_a3, chance):
    """Sixteen variants in every window. Each that one arm alone finds is in another window."""
    alone = dict(zip(chance.sample(range(WINDOWS), alone_a1 + alone_a3), [[ONLY_A1]] * alone_a1 + [[ONLY_A3]] * alone_a3))
    return variants(16, **{f"w{window}": found for window, found in alone.items()})


def test_what_many_comparisons_do_to_the_rule(contrast):
    """In 20 independent data sets, the arms are equal. So the chances follow from those of one set, which are those of the normal distribution."""
    chance = random.Random(27)
    error = math.sqrt(60 + 60) / (16 * WINDOWS)
    # With this margin, 90% of the comparisons of two equal arms show that one is non-inferior: 1.96 + 1.28 standard errors.
    found = contrast({f"set{number}": by_chance(60, 60, chance) for number in range(20)}, margin=3.24 * error, margin_of_all=None)
    assert (found["deciding"], found["verdict"]) == (20, "not_better")
    assert found["if_equal"]["not_non_inferior_everywhere"] == pytest.approx(1 - 0.9 ** 20, abs=0.06)
    assert found["if_equal"]["better_somewhere"] == pytest.approx(1 - 0.975 ** 20, abs=0.06)
    assert found["if_equal"]["meets_the_rule"] < 0.12


def test_better_somewhere_can_be_luck(contrast):
    """One of 20 comparisons is better by 2.3 standard errors, which happens by chance. An arm that is better by 3.6 is still so if all of them count."""
    chance = random.Random(27)
    equal = {f"set{number}": by_chance(60, 60, chance) for number in range(19)}
    lucky, clear = (contrast(equal | {"one": one}, margin=0.05, margin_of_all=None) for one in (by_chance(70, 45, chance), by_chance(80, 40, chance)))
    for found, stays in ((lucky, False), (clear, True)):
        assert found["verdict"] == "met"
        assert {name: line["better_if_all_count"] for name, line in recalls(found).items() if line["outcome"] == "better"} == {"one": stays}


def test_not_shown_is_not_worse(contrast):
    """A loss of 3 percentage points is more than the margin of 2. Of 60 variants without any loss, nobody can tell."""
    loss = by_chance(0, 100, random.Random(27))
    few = [(window, True, True) for window in range(60)]
    found = contrast({"loss": loss, "few": few}, margin=0.02)
    assert (found["verdict"], recalls(found)["loss"]["outcome"], recalls(found)["few"]["outcome"]) == ("worse", "worse", "not_shown")
    assert contrast({"few": few}, margin=0.02)["verdict"] == "not_shown"
