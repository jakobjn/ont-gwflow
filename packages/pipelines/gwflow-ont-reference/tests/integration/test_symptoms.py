"""The table of related symptoms, made by the real SvAnna from small invented files."""

import gzip
import hashlib
import json
from pathlib import Path

import svanna_files
from svanna_files import SEIZURE

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
# The names in the bundle, and those in svanna_files
NAMES = {"hpo_json": "terms", "hpo_annotations": "diseases", "mim2gene": "disease_genes", "gene_names": "gene_names"}


def test_a_bundle_has_the_table_of_its_own_release_of_hpo(run_directory, runtime_image):
    images = {name: runtime_image(package) for name, package in {"fetch": "gwflow-ont-reference-fetch", "minimap2": "gwflow-ont-minimap2", "svanna": "gwflow-ont-svanna"}.items()}
    published = svanna_files.files(images["svanna"])
    sources = {name: {"file": f"{name}.txt", "checksum": f"sha256:{hashlib.sha256(published[field]).hexdigest()}", "version": "1", "license": "Not stated", "note": "Made up"} for name, field in NAMES.items()}
    run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | {"sources": DEFINITION["sources"] | sources}} | {f"downloads/{name}.txt": published[field] for name, field in NAMES.items()},
                        cores=2, memory="2g")
    with (run.path / "site.toml").open("a") as site:
        site.write('[resources.svanna]\nmemory = "1g"\nwalltime = "00:10:00"\n[images]\n' + "".join(f'{name} = "{image}"\n' for name, image in images.items()))
    run.run()
    run.wait(timeout=300)

    manifest = run.results / "bundles/tiny_1/bundle.json"
    table = json.loads(manifest.read_text())["files"]["svanna_similarity"]
    text = gzip.decompress((manifest.parent / table["path"]).read_bytes()).decode()
    assert f"HPOA={svanna_files.VERSION};" in text and f"\n{SEIZURE}," in text
    assert (table["built_by"]["tool"], table["built_by"]["version"], table["built_by"]["from"]) == ("svanna", "1.2.1", [*NAMES])
    assert "match the manifest" in run.command("ont-reference", "verify", manifest).stdout
