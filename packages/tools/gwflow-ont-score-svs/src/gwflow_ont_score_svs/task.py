import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_scores import GENOMES, Origin, genome_limitations

from .inputs import Benchmark, DepthCalls, GenomeReference, VariantCalls
from .parameters import OverlapParameters, TruvariParameters
from .resources import Resources

OUTPUTS = {"scores": "scores.json", "events": "events.tsv.gz", "versions": "versions.json"}
VERSIONS = """truvari=$(truvari version | sed 's/^Truvari v//')
bcftools=$(bcftools --version | sed -n '1s/.* //p')
python=$(python -c 'import platform; print(platform.python_version())')
printf '{"truvari": "%s", "bcftools": "%s", "python": "%s"}\\n' "${truvari:?}" "${bcftools:?}" "${python:?}" > versions.json"""

NOT_CONFIDENT = "Nothing outside the confident regions of the truth is judged, and those leave out much of the genome that is hard to call."
TRUVARI_LIMITATIONS = [
    "The truth has only deletions and insertions. Inversions, breakends, and other types are not judged.",
    "Counts with _refined are of variants that match only when all bases of their region are compared. The recall and the precision have them as true.",
]
OVERLAP_LIMITATIONS = [
    "Only the covered bases are compared. A call can be true although its ends are far off.",
    "The truth writes a duplication as an insertion. It counts as a duplication only if it repeats the bases beside it, so a copy at another place counts as false.",
    "The genotype is that of the call with the most bases in the variant. For the read depth, it is the estimated number of copies.",
]


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


@task_template
def truvari_scores(
    *,
    calls: VariantCalls,
    benchmark: Benchmark,
    reference: GenomeReference,
    parameters: TruvariParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain how well the deletions and insertions of a callset match the truth in place, length, and bases, in each stratum, from Truvari."""
    if not isinstance(calls, VariantCalls) or not isinstance(parameters, TruvariParameters):
        raise TypeError("Expected VariantCalls and TruvariParameters")
    options = {"filters": calls.filters, **{name: value for name, value in asdict(parameters).items() if name != "min_sv_length"}}
    return _score("truvari", calls, {"calls.vcf.gz": calls.vcf}, benchmark, reference, resources, image,
                  min_length=parameters.min_sv_length, limitations=TRUVARI_LIMITATIONS, options=options)


@task_template
def overlap_scores(
    *,
    calls: VariantCalls | DepthCalls,
    benchmark: Benchmark,
    reference: GenomeReference,
    parameters: OverlapParameters,
    resources: Resources = Resources(cores=1, memory="8g"),
    image: str | Path | None = None,
) -> Task:
    """Retain how well the long deletions and duplications of a callset cover those of the truth, in each stratum."""
    if not isinstance(calls, (VariantCalls, DepthCalls)) or not isinstance(parameters, OverlapParameters):
        raise TypeError("Expected VariantCalls or DepthCalls, and OverlapParameters")
    if isinstance(calls, DepthCalls):
        staged, options = {"cnvs.json": calls.cnvs}, {"caller": calls.caller}
    else:
        staged, options = {"calls.vcf.gz": calls.vcf}, {"filters": calls.filters}
    return _score("overlap", calls, staged, benchmark, reference, resources, image,
                  min_length=parameters.min_length, limitations=OVERLAP_LIMITATIONS, options=options | {"min_overlap": parameters.min_overlap})


def _score(scorer, calls, files_of_calls, benchmark, reference, resources, image, *, min_length, limitations, options):
    if not isinstance(benchmark, Benchmark) or not isinstance(reference, GenomeReference) or not isinstance(resources, Resources):
        raise TypeError("Expected Benchmark, GenomeReference, and Resources")
    if not isinstance(calls.origin, Origin):
        raise TypeError("Expected Origin")
    truth = benchmark.truth
    staged = {"genome.fa": reference.fasta, "genome.fa.fai": reference.fai, "regions": truth.regions, "truth.vcf.gz": truth.vcf, **files_of_calls}
    staged |= {f"strata/{name}": path for name, path in benchmark.strata.items()}
    options |= {"cores": resources.cores, "strata": [*benchmark.strata], "document": {
        "schema_version": 2, "genome": truth.genome, "purpose": GENOMES[truth.genome], "origin": calls.origin.document, "callset": calls.callset, "truth": truth.version,
        "scorer": scorer, "min_length": min_length, "limitations": [*genome_limitations(truth.genome), NOT_CONFIDENT, *limitations]}}
    program = "\n".join(files(__package__).joinpath(f"{name}.py").read_text() for name in ("events", scorer))

    task = Task(inputs=[*staged.values()])
    score = task.target("score", inputs=task.inputs, stage_as=staged, outputs=[*OUTPUTS.values()],
                        cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    script = "\n".join(["umask o=", shlex.join(["python", "-Ic", program, json.dumps(options)]), VERSIONS])
    score << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in OUTPUTS.items():
        task.retain(name, source=score.output(path), path=path)
    return task
