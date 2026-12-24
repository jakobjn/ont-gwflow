from gwflow_ont_vg_giraffe import CountResources, Resources

# The children by alias, with the record that holds the resources of each.
RESOURCES = {"count": CountResources, "sample": Resources, "map": Resources}


def check_children(resources, images):
    """Every child needs resources. An image is optional, because a release names its own."""
    if resources.keys() != RESOURCES.keys():
        raise ValueError(f"Provide resources for exactly {', '.join(RESOURCES)}, not {', '.join(resources) or 'nothing'}")
    if unknown := images.keys() - RESOURCES.keys():
        raise ValueError(f"There is no child named {', '.join(sorted(unknown))}, only {', '.join(RESOURCES)}")
