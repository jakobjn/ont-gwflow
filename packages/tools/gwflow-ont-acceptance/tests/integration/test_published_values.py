"""Compare the bounds and the numbers still needed with published values. None of them was computed with this package or with SciPy.

NIST        NIST/SEMATECH e-Handbook of Statistical Methods, section 7.2.4.1, https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm.
            With 4 defects in 20 units, the exact limits of the two-sided 90% interval are 0.071354 and 0.401029. Each limit of a two-sided 90%
            interval is a one-sided 95% limit. The upper one is also 1 minus the lower limit of the 16 good units. The last digit is only as good as
            the solver of the handbook: exact fractions give 0.4010281.
SANDIA      N. W. Porter, Wilks' Formula Applied to Computational Tools: A Practical Discussion and Verification, SAND2019-1901J, 2019,
            https://www.osti.gov/servlets/purl/1529145, table 1, the columns "Bound" of 95%/95% and 99%/95%. The rank r in the table is one more than the
            number of misses that the sample may have.
ENVSTATS    The R package EnvStats, tolIntNparN, https://search.r-project.org/CRAN/refmans/EnvStats/html/tolIntNparN.html, after an example of the
            US EPA: 24 samples without an exception show a coverage of 0.8826538 with 95% confidence.
AMP_CAP     Jennings et al. 2017, Guidelines for Validation of Next-Generation Sequencing-Based Oncology Panels, https://doi.org/10.1016/j.jmoldx.2017.01.011.
            59 samples without an error show 95% with 95% confidence, and equation 5 gives the number for every other target: ln(0.05) / ln(target).
"""

import pytest
from acceptance_evidence import confirmed, criterion, documents, evaluate, judged

NIST = {(4, 20): 0.071354, (16, 20): 1 - 0.401029}
SANDIA = {0.95: (59, 93, 124, 153, 181, 208, 234, 260, 286, 311), 0.99: (299, 473, 628, 773, 913, 1049, 1182, 1312, 1441, 1568)}
ENVSTATS = {(24, 24): 0.8826538}
AMP_CAP = {0.95: 59, 0.98: 149}  # ln(0.05) / ln(0.98) = 148.3


def test_the_bounds_are_the_published_ones(run_directory, runtime_image):
    published = NIST | ENVSTATS
    classes = {f"c{found}_of_{total}": (found, total) for found, total in published}
    files = documents([criterion(key, 0.5) for key in classes], [confirmed(key, found, total - found) for key, (found, total) in classes.items()])
    found = judged(evaluate(run_directory, runtime_image, files))
    assert {key: entry["sensitivity"]["lower_bound"] for key, entry in found.items()} == {
        key: pytest.approx(published[counts], abs=1e-6) for key, counts in classes.items()}


def test_the_claim_starts_at_the_published_number_of_variants(run_directory, runtime_image):
    """One variant less is not enough, and the evaluation then says that one is missing."""
    rows = [(target, missed, total) for target, totals in SANDIA.items() for missed, total in enumerate(totals)]
    rows += [(target, 0, total) for target, total in AMP_CAP.items()]
    classes = {f"n{number}_{less}": (target, missed, total - less) for number, (target, missed, total) in enumerate(rows) for less in (0, 1)}
    files = documents([criterion(key, target) for key, (target, _, _) in classes.items()],
                      [confirmed(key, total - missed, missed) for key, (_, missed, total) in classes.items()])
    found = judged(evaluate(run_directory, runtime_image, files))
    assert {key: (entry["claimable"], entry["sensitivity"]["still_needed"]) for key, entry in found.items()} == {
        key: (key.endswith("_0"), int(key.endswith("_1"))) for key in classes}
