"""Check the signed review before the pipeline registers a report."""

from gwflow_ont_review_record import REVIEW_SCHEMA, REVIEW_VERSION, broken_rules
from gwflow_ont_samples import schema_problems


def review_problems(document):
    """Return one line for each reason why a record cannot be used, whatever results it is for."""
    if isinstance(document, dict) and not _is_current(document.get("schema_version")):
        # Every other line would only list the fields that another version has.
        return [f"it was written for version {document.get('schema_version')} of the review record, and this release needs version {REVIEW_VERSION}. "
                "Copy review/unsigned.json again, and enter the decisions with the entries from the review page"]
    return schema_problems(document, REVIEW_SCHEMA) or list(broken_rules(document))


def _is_current(version):
    return version == REVIEW_VERSION and type(version) is int
