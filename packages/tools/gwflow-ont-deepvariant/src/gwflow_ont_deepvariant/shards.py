"""Divide the contigs of a reference among jobs."""


def divide(lengths, number):
    """Divide contigs into at most `number` runs of neighbors, so that the longest run is as short as possible.

    The runs are in the order of the contigs, so their results only have to be put one after the other.
    """
    totals = [0]
    for length in lengths.values():
        totals.append(totals[-1] + length)
    # The answer is the length of some run.
    limits = sorted({end - start for position, start in enumerate(totals) for end in totals[position + 1:]})
    return next(runs for limit in limits if (runs := _fill(lengths, limit)) and len(runs) <= number)


def _fill(lengths, limit):
    """Runs of at most `limit` bases, or nothing if a contig is longer."""
    runs, size = [], limit
    for name, length in lengths.items():
        if length > limit:
            return []
        if size + length > limit:
            runs.append([])
            size = 0
        runs[-1].append(name)
        size += length
    return runs
