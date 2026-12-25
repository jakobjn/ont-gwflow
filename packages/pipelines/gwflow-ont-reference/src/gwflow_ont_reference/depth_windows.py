"""The optional windows for measuring the depth of a sample: their section in the definition, and the Task that makes them."""

from gwflow_ont_reference_fetch import BundledFile, DepthRegions, WindowParameters, depth_windows

BUILT = "depth_regions"  # The file, by its name in the bundle
SIZES = "window_size", "min_window_size"
_SOURCES = {"type": "array", "minItems": 1, "items": {"type": "string"}}
SECTION = {
    "type": "object",
    "required": ["included", "excluded", *SIZES],
    "additionalProperties": False,
    "properties": {"included": _SOURCES, "excluded": _SOURCES} | dict.fromkeys(SIZES, {"type": "integer"}),
}


def problems(sources, section):
    """What is wrong with the section of a definition."""
    if not section:
        return []
    found = [f"depth_windows.{part}: needs the source {name}" for part in ("included", "excluded") for name in section[part] if name not in sources]
    try:
        _regions(section, dict.fromkeys(section["included"] + section["excluded"]), fai="fai")
        _sizes(section)
    except ValueError as error:
        found.append(f"depth_windows: {error}")
    return found


def register_windows(gwf, definition, files, *, resources, image=None):
    """Make the windows from sources of the definition, and return them as a file of the bundle."""
    section = definition.depth_windows
    origins = [*section["included"], *section["excluded"]]
    key = definition.build_key("gwflow-ont-reference-fetch", section, *origins, "fasta", label=BUILT)
    windows = gwf.task(
        depth_windows(regions=_regions(section, {name: files[name].file for name in origins}, files["fai"].file),
                      parameters=_sizes(section), resources=resources, image=image),
        alias="windows", key=key, result_dir=f"windows/{key}",
    )
    built_by = {"tool": "python", "parameters": section, "from": [*origins, "fai"]}
    return {BUILT: BundledFile(windows.outputs["windows"], f"../../windows/{key}/depth_regions.bed",
                               built_by=built_by, versions=windows.outputs["versions"])}


def _regions(section, files, fai):
    return DepthRegions({name: files[name] for name in section["included"]}, {name: files[name] for name in section["excluded"]}, fai)


def _sizes(section):
    return WindowParameters(**{name: section[name] for name in SIZES})
