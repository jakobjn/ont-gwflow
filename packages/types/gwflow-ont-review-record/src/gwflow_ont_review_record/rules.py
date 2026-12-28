"""The review record that two people sign before a sample gets a report."""

import re
import unicodedata
from datetime import date
from itertools import combinations

from .decisions import open_decisions


def broken_rules(record):
    """Yield the problems with a signed record that passed the schema check."""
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
    if number := open_decisions(record):
        yield (f"{number} {'entry that needs a decision has' if number == 1 else 'entries that need a decision have'} none, or no reason. The review page lists them. "
               "Report each, or leave it out with the reason as its comment")
    for what, entries in ("variant", record["variants"]), ("finding", record["findings"]):
        names = [entry["id"] for entry in entries]
        for number, entry in enumerate(entries, start=1):
            if entry["id"] in names[:number - 1]:
                yield f"{what} {number} is in the record twice"
            if entry["decision"] == "report":
                yield from _open_questions(f"{what} {number}", entry, record["page"])


def _open_questions(subject, entry, page):
    """What the reviewers still have to decide or write about something that they report, and what nobody agreed to."""
    if not entry["comment"].strip():
        yield f"{subject} is reported without a comment. Tell the clinician what it means"
    if entry["about_question"] is None:
        yield f"about_question must be true or false for {subject}. True means that it is about the question of the referral"
    if entry["about_question"] is False and not page["secondary_findings"]:
        yield f"{subject} is reported, but it is not about the question of the referral, and the patient has not agreed to such findings"
    if page["parents"] and entry["name_parents"] is None:
        yield f"name_parents must be true or false for {subject}, because a parent was compared. Look at the consent of the parents first"
    if entry["name_parents"] and not page["parents"]:
        yield f"{subject} has name_parents, but no parent was compared. Write null"


def _words(text):
    """The words of a text without case, accents, and punctuation, so that "Example, Ada" and "ada EXAMPLE" have the same ones."""
    plain = "".join(character for character in unicodedata.normalize("NFKD", text) if not unicodedata.combining(character))
    return re.findall(r"\w+", plain.casefold())
