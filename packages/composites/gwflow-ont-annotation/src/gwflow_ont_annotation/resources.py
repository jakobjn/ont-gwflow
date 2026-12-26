from gwflow_ont_annotsv import Resources as AnnotsvResources
from gwflow_ont_candidate_ranking import Resources as RankingResources
from gwflow_ont_exomiser import Resources as ExomiserResources
from gwflow_ont_known_variants import Resources as KnownVariantResources
from gwflow_ont_svanna import Resources as SvannaResources
from gwflow_ont_vep import Resources as VepResources

# The children by alias, with the record that holds the resources of each.
CHILDREN = {
    "vep": VepResources,
    "known_variants": KnownVariantResources,
    "annotsv": AnnotsvResources,
    "exomiser": ExomiserResources,
    "svanna": SvannaResources,
    "candidate_ranking": RankingResources,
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
