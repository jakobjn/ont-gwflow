from gwflow_ont_graph_genotype import SplitResources
from gwflow_ont_locityper import Resources as PanelResources
from gwflow_ont_minigraph import Resources as GraphResources
from gwflow_ont_minimap2 import INDEX_FILES, IndexParameters, ReferenceFasta, minimap2_index
from gwflow_ont_minimap2 import Resources as IndexResources
from gwflow_ont_reference_fetch import BundledFile, FetchParameters, SourceFile, reference_fetch, reference_manifest
from gwflow_ont_reference_fetch import Resources as FetchResources
from gwflow_ont_svanna import SimilarityResources
from gwflow_ont_vg_giraffe import Resources as VgResources

from .depth_windows import register_windows
from .leave_one_out import PREFIXES, register_samples
from .locityper import LOCI, VCF, register_locityper
from .minigraph import GFA, register_minigraph
from .svanna import DISEASE_GENES, register_similarity
from .vg import GBZ, register_split, register_vg

STAGES = {"fetch": FetchResources, "minimap2": IndexResources, "minigraph": GraphResources, "vg": VgResources, "vg_split": SplitResources,
          "locityper": PanelResources, "svanna": SimilarityResources, "manifest": FetchResources}
# What is made of the pangenome, which is optional: the source of each stage, and the function that registers its Tasks
PANGENOME = {"minigraph": (GFA, register_minigraph), "vg": (GBZ, register_vg),
             "vg_split": (GBZ, register_split), "locityper": (VCF, register_locityper)}


def register_reference(gwf, definition, *, resources, images=None):
    """Register the Tasks of a reference release.

    They fetch every source, index the FASTA and the graphs, build the panels and the table of related symptoms, and write the manifest.
    `resources` holds the cores, memory, and walltime of every stage. `images` names local images by package.
    A stage that the definition does not need may have settings, so that a site profile can serve several releases.
    """
    builds = pangenome_builds(definition)
    makes_similarity = DISEASE_GENES in definition.sources
    unused = PANGENOME.keys() - builds.keys()
    if not makes_similarity:
        unused |= {"svanna"}
    needed = [stage for stage in STAGES if stage not in unused]
    if not set(needed) <= resources.keys() <= STAGES.keys():
        raise ValueError(f"Provide resources for {', '.join(needed)}, not {', '.join(resources)}")
    resources = {stage: STAGES[stage](**options) for stage, options in resources.items()}
    images = images or {}
    if unknown := images.keys() - (STAGES.keys() - {"manifest"}):
        raise ValueError(f"There is no image named {', '.join(sorted(unknown))}")

    files = {}
    for name, source in definition.sources.items():
        # As in `build_key`, the checksum lets releases share a file, and keeps a release intact when a later one replaces it.
        key = f"{name}.{source.record['checksum'].partition(':')[2][:8]}"
        fetched = gwf.task(
            reference_fetch(
                source=source_file(definition, source),
                parameters=FetchParameters(source.filename, source.decompress),
                resources=resources["fetch"],
                image=images.get("fetch"),
            ),
            alias="fetch", key=key, result_dir=f"files/{key}",
        )
        files[name] = BundledFile(fetched.outputs["file"], f"../../files/{key}/{source.filename}", source=source.record)

    key = definition.build_key("gwflow-ont-minimap2", definition.minimap2, "fasta")
    index = gwf.task(
        minimap2_index(
            reference=ReferenceFasta(files["fasta"].file),
            parameters=IndexParameters(**definition.minimap2),
            resources=resources["minimap2"],
            image=images.get("minimap2"),
        ),
        alias="minimap2", key=key, result_dir=f"indexes/{key}",
    )
    for name, filename in INDEX_FILES.items():
        built_by = ({"tool": "minimap2", "parameters": definition.minimap2} if name == "minimap2_index" else
                    {"tool": "samtools"})
        files[name] = BundledFile(index.outputs[name], f"../../indexes/{key}/{filename}",
                                  built_by=built_by | {"from": ["fasta"]}, versions=index.outputs["versions"])
    for stage, prefixes in builds.items():
        _, register = PANGENOME[stage]
        for prefix in prefixes:
            files |= register(gwf, definition, files, prefix=prefix, resources=resources[stage], image=images.get(stage))
    if makes_similarity:
        files |= register_similarity(gwf, definition, files, resources=resources["svanna"], image=images.get("svanna"))
    if definition.depth_windows:
        files |= register_windows(gwf, definition, files, resources=resources["manifest"], image=images.get("fetch"))
    if definition.leave_one_out:
        files |= register_samples(gwf, definition, files, resources=resources["manifest"], image=images.get("fetch"))

    gwf.task(
        reference_manifest(
            release=definition.release,
            files=files,
            basecall_models=definition.basecall_models,
            resources=resources["manifest"],
            image=images.get("fetch"),
        ),
        alias="bundle", key=definition.release, result_dir=f"bundles/{definition.release}",
    )


def pangenome_builds(definition):
    """The prefixes of the sources that each stage builds files from, for the stages that have any."""
    # Without these, the stage has nothing to do, and its source is only fetched.
    ready = {"minigraph": definition.minigraph is not None, "vg": True, "vg_split": True, "locityper": LOCI in definition.sources}
    builds = {stage: [prefix for prefix in PREFIXES if prefix + source in definition.sources]
              for stage, (source, _) in PANGENOME.items() if ready[stage]}
    return {stage: prefixes for stage, prefixes in builds.items() if prefixes}


def source_file(definition, source):
    """Use the downloaded copy if there is one. Otherwise the job downloads the file itself."""
    checksum, url = source.record["checksum"], source.record.get("url")
    copy = definition.download_path(source)
    if copy.exists() or not url:
        return SourceFile(checksum, copy=copy)
    return SourceFile(checksum, url=url, listed_in=definition.path)
