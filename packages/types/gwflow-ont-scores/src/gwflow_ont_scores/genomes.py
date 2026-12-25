"""Which GIAB genome may be used for what.

Rules, thresholds, and choices are made on the genomes for fitting. HG003 is kept back, and shows how well they work on a genome that decided nothing.
"""

GENOMES = {"HG001": "fit", "HG002": "fit", "HG003": "test", "HG004": "fit", "HG005": "fit", "HG006": "fit", "HG007": "fit"}
PURPOSES = {"fit": "to choose rules, thresholds, or an arm", "test": "to measure rules that are already fixed"}
TRAINED = "The ONT model of DeepVariant 1.10 was trained on this genome, without chr20 to chr22, so its scores here are better than on a new genome."
RELATED = "HG003 is the father of HG002, so half of the variants of HG003 are also in a genome that rules are fitted on."


def purpose_problem(genome, purpose):
    """Why a genome cannot be used for a purpose, or None."""
    if genome not in GENOMES:
        return f"{genome} is not a benchmark genome. These are: {', '.join(GENOMES)}"
    if GENOMES[genome] == purpose:
        return None
    if purpose == "fit":
        return f"{genome} is kept back as the test genome, so it can never be used {PURPOSES['fit']}"
    others = ", ".join(name for name, use in GENOMES.items() if use == "test")
    return f"{genome} is used {PURPOSES['fit']}, so it says nothing about new genomes. The test genome is {others}"


def genome_limitations(genome):
    """What the scores of a genome cannot show, whatever is scored."""
    return [RELATED if GENOMES[genome] == "test" else TRAINED]
