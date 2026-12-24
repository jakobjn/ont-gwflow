"""The files for the benchmark, which leave out its samples: their names, and the samples that they must not hold."""

import json
import re
from importlib.resources import files

from gwflow_ont_reference_fetch import BundledFile, SampledFile, reference_samples

from . import locityper, minigraph, vg

PREFIX = "loo_"
PREFIXES = ("", PREFIX)  # Production has the names without a prefix.
# The sources, each with the file of the bundle that names its samples, and the format of that file
SOURCES = {PREFIX + vg.GBZ: (f"{PREFIX}vg_samples", "table"), PREFIX + minigraph.GFA: (PREFIX + minigraph.GFA, "gfa"),
           PREFIX + locityper.VCF: (PREFIX + locityper.VCF, "vcf")}
SECTION = {
    "type": "object",
    "required": ["samples"],
    "additionalProperties": False,
    "properties": {"samples": {"description": "every sample in these files, and the reference genomes, as the files name them",
                               "type": "array", "minItems": 1, "items": {"type": "string"}}},
}
# The benchmark samples and their relatives by every known name, with the documents that state it.
EXCLUDED = {sample: reason for group in json.loads(files(__package__).joinpath("benchmark_samples.json").read_text())
            for sample, reason in group["samples"].items()}
# T2T-CHM13v2.0 has the Y chromosome of HG002: https://github.com/marbl/CHM13
EXCLUDED_CONTIGS = ("CHM13#chrY",)


def excluded(sample):
    """Why the benchmark must not see a sample, or None. A haplotype such as HG002.1 counts as its sample."""
    name = re.split(r"[.#]", sample.upper())[0]
    # Coriell names the cells GM24385 and their DNA NA24385.
    return EXCLUDED.get(re.sub(r"^GM(?=\d)", "NA", name))


def problems(sources, section):
    """What is wrong with the leave-one-out part of a definition."""
    named = {name for name in sources if name.startswith(PREFIX)}
    found = [f"sources.{name}: the names with {PREFIX} are {', '.join(sorted(SOURCES))}" for name in sorted(named - SOURCES.keys())]
    if named and not section:
        found += [f"sources.{name}: needs the section leave_one_out, which lists the samples in it" for name in sorted(named)]
    if section and not named:
        found.append(f"leave_one_out: needs a source with a name in {', '.join(sorted(SOURCES))}")
    others = {source.record["checksum"]: name for name, source in sources.items() if name not in named}
    found += [f"sources.{name}: is the same file as {other}" for name in sorted(named)
              if (other := others.get(sources[name].record["checksum"]))]
    found += [f"leave_one_out.samples: {sample} is {reason}" for sample in (section or {}).get("samples", ())
              if (reason := excluded(sample))]
    return found


def register_samples(gwf, definition, files, *, resources, image=None):
    """Check the samples that the files themselves name, and return the list of them as a file of the bundle."""
    listed = {}
    for name, (listed_in, file_format) in SOURCES.items():
        if name in definition.sources:
            listed[name] = SampledFile(files[listed_in].file, file_format)
    samples = definition.leave_one_out["samples"]
    key = definition.build_key("gwflow-ont-reference-fetch", samples, *listed, label="leave_one_out")
    check = gwf.task(
        reference_samples(files=listed, samples=samples, excluded_contigs=EXCLUDED_CONTIGS, resources=resources, image=image),
        alias="samples", key=key, result_dir=f"samples/{key}",
    )
    built_by = {"tool": "python", "parameters": {"samples": samples}, "from": [*listed]}
    return {f"{PREFIX}samples": BundledFile(check.outputs["samples"], f"../../samples/{key}/samples.json",
                                            built_by=built_by, versions=check.outputs["versions"])}
