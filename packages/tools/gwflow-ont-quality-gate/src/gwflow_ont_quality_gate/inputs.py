def check_inputs(metrics, not_assessed, rules):
    """Refuse metrics documents and reasons that cannot belong to a verdict by these rules."""
    if not metrics:
        raise ValueError("Provide at least one metrics document")
    if unknown := not_assessed.keys() - rules.keys():
        raise ValueError(f"There is no rule for {', '.join(sorted(unknown))}")
    if not all(not_assessed.values()):
        raise ValueError("State the reason for every check that is not assessed")
