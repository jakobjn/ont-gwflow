"""The stages of the benchmark, and their resources and images."""

from gwflow_ont_call_qc import Resources as CountResources
from gwflow_ont_cutesv import Resources as CutesvResources
from gwflow_ont_deepvariant import Resources as DeepVariantResources
from gwflow_ont_error_overlap import Resources as ErrorOverlapResources
from gwflow_ont_giab_reset import Resources as ResetResources
from gwflow_ont_karyotype import Resources as KaryotypeResources
from gwflow_ont_longcalld import Resources as LongcalldResources
from gwflow_ont_longphase import PhaseResources
from gwflow_ont_minimap2 import AlignResources
from gwflow_ont_mosdepth import Resources as DepthResources
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_score_small import Resources as SmallScoreResources
from gwflow_ont_score_svs import Resources as SvScoreResources
from gwflow_ont_svpg import Resources as SvpgResources

# The record that holds the resources of each stage.
STAGES = {
    "reset": ResetResources, "intake": IntakeResources, "align": AlignResources, "depth": DepthResources, "karyotype": KaryotypeResources,
    "deepvariant": DeepVariantResources, "longcalld": LongcalldResources, "phase": PhaseResources, "counts": CountResources, "prepare": SmallScoreResources,
    "happy": SmallScoreResources, "vcfdist": SmallScoreResources, "phase_errors": SmallScoreResources, "truvari": SvScoreResources, "overlap": SvScoreResources,
    "error_overlap": ErrorOverlapResources,
}
# These are Composite Tasks. Their resources and images are keyed by child, and they check them.
COMPOSITES = "align_vg", "align_minigraph", "sv", "cnv", "backbone"
# These run once more without their limit on the length, with the resources and the image that they have in `sv`.
UNLIMITED = {"cutesv": CutesvResources, "svpg": SvpgResources}


class Tasks:
    """Adds Tasks to one workflow, with the resources and the image of their stage."""

    def __init__(self, workflow, resources, images):
        known = {*STAGES, *COMPOSITES}
        if resources.keys() != known:
            raise ValueError(f"Provide resources for exactly {', '.join([*STAGES, *COMPOSITES])}, not {', '.join(resources)}")
        if unknown := images.keys() - known:
            raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
        self.workflow = workflow
        self.options = {stage: {"resources": record(**resources[stage]), "image": images.get(stage)} for stage, record in STAGES.items()}
        self.options |= {stage: {"resources": resources[stage], "images": images.get(stage)} for stage in COMPOSITES}
        self.options |= {f"{caller}_unlimited": {"resources": record(**resources["sv"][caller]), "image": images.get("sv", {}).get(caller)}
                         for caller, record in UNLIMITED.items()}

    def add(self, stage, template, key, result_dir, *, alias=None, **inputs):
        """Add a Task, and return its outputs. Its name starts with that of the stage, or with `alias`."""
        return self.workflow.task(template(**inputs, **self.options[stage]), alias=alias or stage, key=key, result_dir=result_dir).outputs
