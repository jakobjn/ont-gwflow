from gwflow_ont_aardvark import Resources as MergeResources
from gwflow_ont_support_tiers import Resources as TierResources

RESOURCES = {"merge": MergeResources, "tiers": TierResources}
CHILDREN = ", ".join(RESOURCES)


def child_resources(resources):
    if resources.keys() != RESOURCES.keys():
        raise ValueError(f"Provide resources for exactly {CHILDREN}, not {', '.join(resources)}")
    return {child: record(**resources[child]) for child, record in RESOURCES.items()}


def child_images(images):
    if unknown := sorted(images.keys() - RESOURCES.keys()):
        raise ValueError(f"There are images for {', '.join(unknown)}, but the children are {CHILDREN}")
    return {child: images.get(child) for child in RESOURCES}
