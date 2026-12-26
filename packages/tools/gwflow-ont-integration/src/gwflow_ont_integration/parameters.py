import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from gwflow_ont_integrated_callset import CLASSES, WHY_CHECK

# What a rule can ask for, with the values that exist. Each condition is a list, and one of its values is enough. Only the workflow knows the names of the modules.
CONDITIONS = {"classes": CLASSES, "tiers": ("PASS", "check"), "why_check": WHY_CHECK, "modules": None}


@dataclass(frozen=True)
class IntegrationParameters:
    """What counts as a place without a small variant, what makes a deletion uncertain, and what another method has to confirm. The README explains the values.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_genotype_quality: int
    max_distance: int
    min_calls_against: int
    max_share_against: float
    confirm: Sequence[Mapping]

    def __post_init__(self):
        for name, lowest in (("min_genotype_quality", 1), ("max_distance", 0), ("min_calls_against", 1)):
            if type(getattr(self, name)) is not int or getattr(self, name) < lowest:
                raise ValueError(f"{name} must be an integer of at least {lowest}")
        if not 0 <= self.max_share_against < 1:
            raise ValueError("max_share_against must be a share from 0 to 1, and less than 1")
        if isinstance(self.confirm, (Mapping, str)) or not self.confirm:
            raise ValueError("confirm needs at least one rule. Without one, it would look as if nothing had to be confirmed")
        for rule in self.confirm:
            _refuse_wrong(rule)
        if len({rule["name"] for rule in self.confirm}) < len(self.confirm):
            raise ValueError("Two rules of confirm have the same name")


def _refuse_wrong(rule):
    name, reason = rule.get("name"), rule.get("reason")
    if not isinstance(name, str) or not re.fullmatch("[a-z][a-z0-9_]*", name):
        raise ValueError(f"A rule of confirm needs a name of small letters, digits, and _, not {name!r}")
    if not isinstance(reason, str) or not re.fullmatch(r'[^"\\\n]+', reason):
        raise ValueError(f"The rule {name} needs a reason: one line without quotation marks and backslashes")
    if unknown := sorted(rule.keys() - {"name", "reason", *CONDITIONS}):
        raise ValueError(f"The rule {name} has the unknown condition {', '.join(unknown)}. The conditions are {', '.join(CONDITIONS)}")
    for condition in rule.keys() & CONDITIONS.keys():
        wanted, known = rule[condition], CONDITIONS[condition]
        if isinstance(wanted, str) or not wanted or known and not {*wanted} <= {*known}:
            raise ValueError(f"The condition {condition} of the rule {name} must be a list of {', '.join(known) if known else 'names of modules'}")
    if "modules" in rule and rule.keys() & {"classes", "tiers", "why_check"}:
        raise ValueError(f"The rule {name} asks for a module, and for something that only a record has. It would never apply")
