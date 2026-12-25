"""The review record that two people sign before a sample gets a report."""

import json
import re
import unicodedata
from datetime import date
from importlib.resources import files
from itertools import combinations

from .schema import schema_problems

REVIEW_SCHEMA = json.loads(files(__package__).joinpath("review-record.schema.json").read_text())
VARIANT = "callset", "chromosome", "position", "reference", "alternative"  # The fields that identify a candidate


def review_problems(document):
    """Return one line for each reason why a record cannot be used, whatever results it is for."""
    return schema_problems(document, REVIEW_SCHEMA) or list(_contradictions(document))


def _contradictions(record):
    signatures = list(enumerate(record["signatures"], start=1))
    for (first, one), (second, other) in combinations(signatures, 2):
        for what, same in (("staff ID", "".join(_words(one["staff_id"])) == "".join(_words(other["staff_id"]))),
                           ("name", sorted(_words(one["name"])) == sorted(_words(other["name"])))):
            if same:
                yield f"signatures {first} and {second} have the same {what}, but two different people have to sign"
    for number, signature in signatures:
        try:
            date.fromisoformat(signature["signed_on"])
        except ValueError:
            yield f"signature {number} has a date that does not exist: {signature['signed_on']}"
    variants = [[candidate[field] for field in VARIANT] for candidate in record["candidates"]]
    for number, variant in enumerate(variants, start=1):
        if variant in variants[:number - 1]:
            yield f"candidate {number} is in the record twice"


def _words(text):
    """The words of a text without case, accents, and punctuation, so that "Example, Ada" and "ada EXAMPLE" have the same ones."""
    plain = "".join(character for character in unicodedata.normalize("NFKD", text) if not unicodedata.combining(character))
    return re.findall(r"\w+", plain.casefold())
