from gwflow_ont_cnv_merge import Resources as MergeResources
from gwflow_ont_cnvpytor import Resources as CnvpytorResources
from gwflow_ont_mosdepth import Resources as CoverageResources
from gwflow_ont_qdnaseq import Resources as QdnaseqResources
from gwflow_ont_spectre import Resources as SpectreResources

# The children by alias, with the record that holds the resources of each.
CHILDREN = {"coverage": CoverageResources, "spectre": SpectreResources, "qdnaseq": QdnaseqResources, "cnvpytor": CnvpytorResources, "merge": MergeResources}


def child_resources(resources, planned):
    """The resources of each child, from the plain options of a site profile. Those of a child that is not planned may stay."""
    check_children(resources, "resources")
    if missing := [child for child in planned if child not in resources]:
        raise ValueError(f"Provide resources for {', '.join(missing)}")
    return {child: CHILDREN[child](**options) for child, options in resources.items()}


def check_children(options, what):
    if unknown := sorted(options.keys() - CHILDREN.keys()):
        raise ValueError(f"There are {what} for {', '.join(unknown)}, but the children are {', '.join(CHILDREN)}")
