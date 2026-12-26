from gwflow_ont_homozygosity import Resources as HomozygosityResources
from gwflow_ont_locityper import Resources as LocityperResources
from gwflow_ont_mitoscope import Resources as MitoscopeResources
from gwflow_ont_parakit import Resources as ParakitResources
from gwflow_ont_unassessed import Resources as UnassessedResources

# The children by alias, with the record that holds the resources of each.
CHILDREN = {
    "locityper": LocityperResources,
    "parakit": ParakitResources,
    "mitoscope": MitoscopeResources,
    "homozygosity": HomozygosityResources,
    "unassessed": UnassessedResources,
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
