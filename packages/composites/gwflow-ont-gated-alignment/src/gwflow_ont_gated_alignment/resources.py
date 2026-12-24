from gwflow_ont_karyotype import Resources as KaryotypeResources
from gwflow_ont_minimap2 import AlignResources
from gwflow_ont_mosdepth import Resources as DepthResources
from gwflow_ont_quality_gate import Resources as GateResources
from gwflow_ont_read_qc import Resources as ReadResources
from gwflow_ont_somalier import Resources as IdentityResources
from gwflow_ont_verifybamid2 import Resources as ContaminationResources

# The children by alias, with the record that holds the resources of each.
CHILDREN = {
    "align": AlignResources, "read_qc": ReadResources, "identity": IdentityResources, "contamination": ContaminationResources,
    "depth": DepthResources, "karyotype": KaryotypeResources, "verdict": GateResources, "gate": GateResources,
}


def child_resources(resources, planned):
    """The resources of each child, from the plain options of a site profile. Those of a child that is not planned may stay."""
    check_children(resources, "resources")
    if missing := [child for child in planned if child not in resources]:
        raise ValueError(f"Provide resources for {', '.join(missing)}")
    return {child: CHILDREN[child](**options) for child, options in resources.items()}


def check_children(options, what):
    if unknown := sorted(options.keys() - CHILDREN.keys()):
        raise ValueError(f"There are {what} for {', '.join(unknown)}, but the children are {', '.join(CHILDREN)}")
