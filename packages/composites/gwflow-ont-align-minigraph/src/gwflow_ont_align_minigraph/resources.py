from gwflow_ont_minigraph import Resources

CHILDREN = "align", "project"


def child_resources(resources, planned):
    """The resources of each child. Those of a child that is switched off may stay in a site profile."""
    check_children(resources, "resources")
    if missing := [child for child in planned if child not in resources]:
        raise ValueError(f"Provide resources for {', '.join(missing)}")
    return {child: Resources(**options) for child, options in resources.items()}


def check_children(options, what):
    if unknown := sorted(options.keys() - set(CHILDREN)):
        raise ValueError(f"There are {what} for {', '.join(unknown)}, but the children are {' and '.join(CHILDREN)}")
