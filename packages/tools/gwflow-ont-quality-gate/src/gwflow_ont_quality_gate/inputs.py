def check_inputs(metrics, not_measured):
    """Refuse a verdict without metrics documents, or without a reason for a metric that is not measured."""
    if not metrics:
        raise ValueError("Provide at least one metrics document")
    if not all(not_measured.values()):
        raise ValueError("State the reason for every metric that is not measured")
