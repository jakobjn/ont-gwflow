from gwflow_ont_call_qc import Resources as CountResources
from gwflow_ont_deepvariant import Resources as DeepVariantResources
from gwflow_ont_longcalld import Resources as LongcalldResources
from gwflow_ont_quality_gate import Resources as GateResources

# The children by alias, with the record that holds the resources of each. `sv` and `cnv` are composites, which take options by child.
CHILDREN = {
    "deepvariant": DeepVariantResources, "longcalld": LongcalldResources, "sv": dict, "cnv": dict,
    "counts": CountResources, "verdict": GateResources, "gate": GateResources,
}


def child_resources(resources):
    """The resources of each child, from the plain options of a site profile."""
    if resources.keys() != CHILDREN.keys():
        raise ValueError(f"Provide resources for exactly {', '.join(CHILDREN)}, not {', '.join(resources)}")
    return {child: record(**resources[child]) for child, record in CHILDREN.items()}


def child_images(images):
    if unknown := sorted(images.keys() - CHILDREN.keys()):
        raise ValueError(f"There are images for {', '.join(unknown)}, but the children are {', '.join(CHILDREN)}")
    return {child: images.get(child) for child in CHILDREN}
