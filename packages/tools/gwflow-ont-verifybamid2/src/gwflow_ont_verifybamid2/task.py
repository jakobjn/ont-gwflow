import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import ContaminationPanel
from .resources import Resources

RETAINED = {"metrics": "metrics.json", "versions": "versions.json"}
TOO_FEW = "VerifyBamID2 needs more than 1000 covered markers and more than 10% of the panel."
NOT_ASSESSED = {"schema_version": 1, "metrics": [{"metric": "contamination", "value": None, "reason": TOO_FEW}]}
# One row describes the sample, and its columns are found by their names.
CONTAMINATION = r"""BEGIN { FS = "\t" }
NR == 1 { sub(/^#/, ""); for (i = 1; i <= NF; i++) column[$i] = i; next }
{ rows++; contamination = $column["FREEMIX"]; markers = $column["#SNPS"]; depth = $column["AVG_DP"] }
END {
    if (rows != 1 || contamination !~ /^[0-9.]+(e-?[0-9]+)?$/) { print "VerifyBamID2 gave no estimate" > "/dev/stderr"; exit 1 }
    row = "{\"metric\": \"%s\", \"value\": %s, \"reason\": null}"
    printf "{\"schema_version\": 1, \"metrics\": [\n  " row ",\n  " row ",\n  " row "\n]}\n", \
        "contamination", sprintf("%.5f", contamination), "contamination_markers", markers, "contamination_marker_depth", sprintf("%.2f", depth)
}"""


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


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def verifybamid2_contamination(
    *,
    alignment: AlignedSample,
    panel: ContaminationPanel,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the fraction of a sample's reads that come from another person, or the reason why it is unknown."""
    if not isinstance(alignment, AlignedSample) or not isinstance(panel, ContaminationPanel) or not isinstance(resources, Resources):
        raise TypeError("Expected AlignedSample, ContaminationPanel, and Resources")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": panel.fasta, "genome.fa.fai": panel.fai,
              "panel.UD": panel.ud, "panel.mu": panel.mu, "panel.bed": panel.bed}
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "contamination",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    # After half of its runs, VerifyBamID2 reports its name and exit status to a server of its authors. It honors http_proxy,
    # so an address where nothing listens keeps the report on this machine.
    # Its messages and its other files describe the ancestry of the sample, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
export http_proxy=http://127.0.0.1:9
if verifybamid2 --SVDPrefix panel --Reference genome.fa --BamFile alignment.bam --Output estimate --ReadType long \\
    --NumThread {resources.cores} > verifybamid2.log 2>&1; then
    awk {shlex.quote(CONTAMINATION)} estimate.selfSM > metrics.json
elif grep -q 'Insufficient Available markers' verifybamid2.log; then
    echo {shlex.quote(json.dumps(NOT_ASSESSED))} > metrics.json
else
    echo "VerifyBamID2 failed. Its messages can hold findings, so they are in verifybamid2.log in the work directory of this job." >&2
    exit 1
fi
version=$( (verifybamid2 --help 2>&1 || true) | sed -n 's/^ *Version://p')
printf '{{"verifybamid2": "%s"}}\\n' "${{version:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
