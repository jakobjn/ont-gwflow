"""The formats of the documents that Tasks retain about the quality of a sample."""

import json
from importlib.resources import files


def _schema(name):
    return json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text())


READ_METRICS_SCHEMA = _schema("read-metrics")
QC_METRICS_SCHEMA = _schema("qc-metrics")
VERDICT_SCHEMA = _schema("verdict")
KARYOTYPE_SCHEMA = _schema("karyotype")
