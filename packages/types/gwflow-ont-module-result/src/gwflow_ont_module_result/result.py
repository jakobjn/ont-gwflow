"""Write the result document of a module. The jobs carry this text in front of their own program, so it uses only the standard library."""

import json
from collections import Counter
from pathlib import Path

CAUSES = "switched_off", "gate_failed", "always"


def read_copies(path="karyotype.json"):
    """The number of copies of each chromosome by the karyotype document. None means that it is not clear, and then a module cannot judge the chromosome.

    A measured number between two whole ones, such as 2.4, can be a change in a part of the cells. So nothing here rounds it.
    """
    document = json.loads(Path(path).read_text())
    if document["schema_version"] != 1:
        raise ValueError(f"{path} has a schema version that this Task does not know")
    copies = {row["chromosome"]: row["whole_copies"] for row in document["chromosomes"]}
    # If one sex chromosome is not clear, nothing is assumed about the other one either.
    sexes = document["sex_chromosomes"]
    return copies | {f"chr{sex}": None if sexes == "not_confident" else sexes.count(sex) for sex in "XY"}


class ModuleResult:
    """What a module says about its loci in one sample.

    Judge each locus once, with `assessed` or `not_assessed`. `write` refuses a document in which a locus has no judgment, because it would look like
    one without a finding.
    """

    def __init__(self, module, sample, loci, limitations=()):
        self.module, self.sample, self.limitations = module, sample, [*limitations]
        self.loci = [locus | {"state": None, "not_assessed": None, "findings": None} for locus in loci]
        self.measurements = []

    @staticmethod
    def finding(kind, summary, regions=(), variants=(), **details):
        """`summary` is a sentence for the reader, `regions` has (chromosome, start, end), `variants` what `variant` makes, and `details` the values behind the summary."""
        return {"kind": kind, "summary": summary, "regions": [dict(zip(("chromosome", "start", "end"), region)) for region in regions], "variants": [*variants], "details": details}

    @staticmethod
    def variant(chromosome, position, reference, alternative, type=None, end=None, share=None, records=()):
        """A variant as a VCF file has it, so that the integration can compare it with the callset, and add it if it is missing there.

        `type` is that of a structural variant, such as DEL or BND, and `share` is the share of the molecules with the variant, for chrM. `records` has the IDs of the records of the
        callset that the module already knows to be the same event.
        """
        return {"chromosome": chromosome, "position": position, "reference": reference, "alternative": alternative, "type": type, "end": end, "share": share, "records": [*records]}

    def assessed(self, name, findings=()):
        """The module could have seen a finding here. Without one, the reader is told that there is none."""
        self._judge(name, state="finding" if findings else "no_finding", findings=[*findings])

    def not_assessed(self, name, cause, reason):
        """`cause` is one of CAUSES, and `reason` a sentence for the reader."""
        self._judge(name, state="not_assessed", not_assessed={"cause": cause, "reason": reason})

    def measure(self, metric, value, reason=None):
        """A value that a reader should know. Without a value, give the reason."""
        self.measurements.append({"metric": metric, "value": value, "reason": reason})

    def write(self, path):
        document = {"schema_version": 2, "module": self.module, "sample": self.sample, "loci": self.loci, "measurements": self.measurements,
                    "limitations": self.limitations}
        if problems := broken_rules(document):
            raise ValueError("\n".join(problems))
        Path(path).write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")

    def _judge(self, name, **judgment):
        locus = next((locus for locus in self.loci if locus["name"] == name), None)
        if locus is None:
            raise ValueError(f"The module has no locus {name}")
        if locus["state"]:
            raise ValueError(f"The locus {name} was judged twice")
        locus |= judgment


def broken_rules(document):
    """One line for each rule that a document breaks, for the rules that its JSON Schema cannot state."""
    found = [f"The locus {name} is there {count} times" for name, count in Counter(locus["name"] for locus in document["loci"]).items() if count > 1]
    for locus in document["loci"]:
        name, state, why, findings = (locus[field] for field in ("name", "state", "not_assessed", "findings"))
        if state is None:
            found.append(f"The locus {name} has no judgment")
        elif state == "not_assessed":
            if findings is not None:
                found.append(f"The locus {name} was not assessed, and has a list of findings")
            if not why or why["cause"] not in CAUSES or not why["reason"]:
                found.append(f"The locus {name} was not assessed, and has no reason, or not one of the causes {', '.join(CAUSES)}: {why}")
        elif why is not None or findings is None or (state == "finding") != bool(findings):
            found.append(f"The locus {name} has the state {state}, which contradicts its findings or its reason")
        for region in locus["regions"] + [region for finding in findings or () for region in finding["regions"]]:
            if region["start"] >= region["end"]:
                found.append(f"The locus {name} has an empty region: {region['chromosome']}:{region['start']}-{region['end']}")
        for variant in (variant for finding in findings or () for variant in finding["variants"]):
            # Position 0 of a breakend stands for the end of a chromosome.
            if variant["position"] < (variant["type"] != "BND") or variant["alternative"].startswith("<") and (variant["end"] or 0) < variant["position"]:
                found.append(f"The locus {name} has a variant without a place, or with an end before its start: {variant['chromosome']}:{variant['position']}-{variant['end']}")
    return found
