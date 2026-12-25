"""Put the answers of all chromosomes into one table, with the calls that nobody asked the graph about.

It reads windows.tsv and answers.CHROMOSOME.tsv, and writes answers.tsv and metrics.json.
"""


def main(chromosomes):
    answers = {}
    for chromosome in chromosomes:
        for answer in table(f"answers.{chromosome}.tsv", Answer):
            answers[answer.record] = answer
    windows = table("windows.tsv", Window)
    if answers.keys() != {window.record for window in windows if window.status == EXAMINE}:
        raise Refused("The numbers do not add up: the answers are not those of the calls that were chosen")
    write_table("answers.tsv", Answer, [answers.get(window.record) or Answer(window.record, window.status) for window in windows])
    without = sum(answer.status == "no_graph" for answer in answers.values())
    with open("metrics.json", "w") as output:
        json.dump({"schema_version": 1, "metrics": [{"metric": "second_look_calls_without_graph", "value": without, "reason": None}]}, output, indent=2)


start(main)
