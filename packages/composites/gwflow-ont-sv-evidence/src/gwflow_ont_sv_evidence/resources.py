from gwflow_ont_cutesv import Resources as CutesvResources
from gwflow_ont_sniffles2 import Resources as Sniffles2Resources
from gwflow_ont_sv_consensus import Resources as ConsensusResources
from gwflow_ont_svpg import Resources as SvpgResources

RESOURCES = {"sniffles2": Sniffles2Resources, "cutesv": CutesvResources, "svpg": SvpgResources, "consensus": ConsensusResources}
CHILDREN = ", ".join(RESOURCES)


def child_resources(resources):
    if resources.keys() != RESOURCES.keys():
        raise ValueError(f"Provide resources for exactly {CHILDREN}, not {', '.join(resources)}")
    return {child: record(**resources[child]) for child, record in RESOURCES.items()}


def child_images(images):
    if unknown := sorted(images.keys() - RESOURCES.keys()):
        raise ValueError(f"There are images for {', '.join(unknown)}, but the children are {CHILDREN}")
    return {child: images.get(child) for child in RESOURCES}
