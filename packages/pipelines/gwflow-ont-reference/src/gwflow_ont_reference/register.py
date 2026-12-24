from gwflow_ont_minimap2 import INDEX_FILES, IndexParameters, ReferenceFasta, minimap2_index
from gwflow_ont_minimap2 import Resources as IndexResources
from gwflow_ont_reference_fetch import BundledFile, FetchParameters, SourceFile, reference_fetch, reference_manifest
from gwflow_ont_reference_fetch import Resources as FetchResources
from gwflow_ont_vg_giraffe import KMER_LENGTH, GraphReference, vg_index
from gwflow_ont_vg_giraffe import Resources as VgResources

STAGES = {"fetch": FetchResources, "minimap2": IndexResources, "manifest": FetchResources}


def register_reference(gwf, definition, *, resources, images=None):
    """Register the Tasks of a reference release: fetch every source, index the FASTA and a graph, and write the manifest.

    `resources` holds the cores, memory, and walltime of every stage. `images` names local images by package.
    """
    stages = STAGES | ({"vg": VgResources} if "vg_graph" in definition.sources else {})
    if resources.keys() != stages.keys():
        raise ValueError(f"Provide resources for exactly {', '.join(stages)}, not {', '.join(resources)}")
    resources = {stage: stages[stage](**options) for stage, options in resources.items()}
    images = images or {}
    if unknown := images.keys() - (stages.keys() - {"manifest"}):
        raise ValueError(f"There is no image named {', '.join(sorted(unknown))}")

    files = {}
    for name, source in definition.sources.items():
        # The checksum in the key lets releases share a file, and keeps a release intact when a later one replaces it.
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

    index = gwf.task(
        minimap2_index(
            reference=ReferenceFasta(files["fasta"].file),
            parameters=IndexParameters(**definition.minimap2),
            resources=resources["minimap2"],
            image=images.get("minimap2"),
        ),
        alias="minimap2", key=definition.release, result_dir=f"indexes/{definition.release}",
    )
    for name, filename in INDEX_FILES.items():
        built_by = ({"tool": "minimap2", "parameters": definition.minimap2} if name == "minimap2_index" else
                    {"tool": "samtools"})
        files[name] = BundledFile(index.outputs[name], f"../../indexes/{definition.release}/{filename}",
                                  built_by=built_by | {"from": ["fasta"]}, versions=index.outputs["versions"])

    if "vg_graph" in files:
        files["vg_haplotypes"] = register_vg_index(gwf, definition.release, files, resources["vg"], images.get("vg"))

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


def register_vg_index(gwf, release, files, resources, image):
    """Index the graph for arm A1, and compare its GRCh38 paths with the FASTA."""
    index = gwf.task(
        vg_index(graph=GraphReference(files["vg_graph"].file, files["fai"].file), resources=resources, image=image),
        alias="vg", key=release, result_dir=f"vg/{release}",
    )
    return BundledFile(index.outputs["haplotype_index"], f"../../vg/{release}/graph.hapl",
                       built_by={"tool": "vg", "parameters": {"kmer_length": KMER_LENGTH}, "from": ["vg_graph"]},
                       versions=index.outputs["versions"])


def source_file(definition, source):
    """Use the downloaded copy if there is one. Otherwise the job downloads the file itself."""
    checksum, url = source.record["checksum"], source.record.get("url")
    copy = definition.download_path(source)
    if copy.exists() or not url:
        return SourceFile(checksum, copy=copy)
    return SourceFile(checksum, url=url, listed_in=definition.path)
