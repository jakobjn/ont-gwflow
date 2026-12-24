from gwflow_ont_vg_giraffe import CountResources, Resources

# The children by alias, with the record that holds the resources of each.
CHILDREN = {"count": CountResources, "sample": Resources, "map": Resources}


def child_resources(resources):
    """The resources of each child, from the plain options of a site profile."""
    check_children(resources, "resources")
    if missing := [child for child in CHILDREN if child not in resources]:
        raise ValueError(f"Provide resources for {', '.join(missing)}")
    return {child: CHILDREN[child](**options) for child, options in resources.items()}


def check_children(options, what):
    if unknown := sorted(options.keys() - CHILDREN.keys()):
        raise ValueError(f"There are {what} for {', '.join(unknown)}, but the children are count, sample, and map")
