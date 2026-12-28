def open_decisions(record):
    """How many entries that need a decision have none, or were left out without a reason. The number names no finding, because other users can read the messages."""
    decided = {entry["id"] for entry in (*record["variants"], *record["findings"]) if entry["decision"] == "report" or entry["comment"].strip()}
    return len({*record["page"]["must_decide"]} - decided)
