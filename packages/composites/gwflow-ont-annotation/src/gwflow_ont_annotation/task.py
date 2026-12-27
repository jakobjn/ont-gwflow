from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_annotation_result import AnnotationFiles
from gwflow_ont_annotsv import Annotations as AnnotsvAnnotations
from gwflow_ont_annotsv import annotsv
from gwflow_ont_candidate_ranking import TOOLS, Annotations, GeneKnowledge, candidate_ranking
from gwflow_ont_exomiser import Data, exomiser
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_known_variants import Collections, known_variants
from gwflow_ont_svanna import Database as SvannaDatabase
from gwflow_ont_svanna import Ontology, svanna
from gwflow_ont_vep import Genome, vep

from .inputs import READS, AnnotationReferences
from .parameters import AnnotationParameters
from .resources import check_children, child_resources

# Why a science profile can have a tool switched off. The README of each tool has the sentences of its license.
WHY_OFF = {
    "annotsv": "Nobody states a license for its annotations, which have data of OMIM and other databases.",
    "exomiser": "Some of the scores in its data are for non-commercial or research use only.",
    "svanna": "Its license allows only non-commercial use, and says that nobody should rely on it for a diagnosis.",
}


@task_template
def annotation(
    *,
    callset: IntegratedCallset,
    referral: object,
    references: AnnotationReferences,
    parameters: AnnotationParameters,
    resources: Mapping[str, Mapping[str, object]],
    family: FamilyResult | None = None,
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Annotate the integrated callset of one sample offline, and retain its ranked candidates with the reasons for each place.

    `referral` is a JSON file with `hpo_terms` and `gene_panel`. It is an input and no parameter, because other users can read a command.
    `family` is what the parents say about the sample, for the proband of a family. Only the ranking reads it. `resources` and `images` are keyed by child.
    """
    for value, kind in ((callset, IntegratedCallset), (references, AnnotationReferences), (parameters, AnnotationParameters)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}, not {type(value).__name__}")
    if family is not None and not isinstance(family, FamilyResult):
        raise TypeError("Expected FamilyResult")
    if not referral:
        raise ValueError("Provide the file with the referral of the sample")
    reasons = not_run(references, parameters)
    running = [tool for tool in TOOLS if tool not in reasons]
    resources = child_resources(resources, [*running, "candidate_ranking"])
    images = images or {}
    check_children(images, "images")

    files = {name: path for child in (*running, "candidate_ranking") for name, path in references.files(child).items()}
    if "vep" in running:
        files["fai"] = references.fai
    of_family = [family.family, *([family.origins] if family.origins else [])] if family else []
    composite = CompositeTask(inputs=[callset.vcf, callset.findings, callset.genes, referral, *of_family, *files.values()])

    def add(alias, template, **inputs):
        """The outputs of a new child. The ranked candidates keep the names of their contract, and every other output has the alias in front."""
        child = composite.task(template(**inputs, parameters=getattr(parameters, alias), resources=resources[alias], image=images.get(alias)), alias=alias)
        for name, output in child.outputs.items():
            is_contract = alias == "candidate_ranking" and name != "versions"
            composite.retain(name if is_contract else f"{alias}_{name}", source=output)
        return child.outputs

    found = {}
    if "vep" in running:
        found["vep"] = add("vep", vep, callset=callset, genome=Genome(references.fasta, references.fai, references.genes_gff3))
    if "known_variants" in running:
        found["known_variants"] = add("known_variants", known_variants, callset=callset, collections=Collections(**references.files("known_variants")))
    if "annotsv" in running:
        found["annotsv"] = add("annotsv", annotsv, callset=callset, annotations=AnnotsvAnnotations(references.annotsv_annotations))
    if "exomiser" in running:
        found["exomiser"] = add("exomiser", exomiser, callset=callset, referral=referral, data=Data(references.exomiser_hg38, references.exomiser_phenotype))
    if "svanna" in running:
        ontology = Ontology(references.hpo_json, references.hpo_annotations, references.mim2gene, references.gene_names)
        found["svanna"] = add("svanna", svanna, callset=callset, referral=referral, database=SvannaDatabase(references.svanna_db, ontology, references.svanna_similarity))
    tools = reasons | {tool: AnnotationFiles(outputs["summary"], outputs["lines"]) for tool, outputs in found.items()}
    add("candidate_ranking", candidate_ranking, annotations=Annotations(callset, tools), referral=referral, family=family, knowledge=GeneKnowledge(**references.files("candidate_ranking")),
        databases=references.databases)
    return composite


def not_run(references, parameters):
    """The tools that do not run, each with the reason that the result gives."""
    reasons = {}
    for tool in TOOLS:
        missing = [name for name in READS[tool] if not getattr(references, name)]
        if not getattr(parameters, f"with_{tool}"):
            reasons[tool] = f"The science profile of this pipeline switches this tool off. {WHY_OFF.get(tool, '')}".strip()
        elif tool == "known_variants":  # It can work with any of its files.
            if len(missing) == len(READS[tool]):
                reasons[tool] = f"The reference bundle has none of the collections of variants: {', '.join(missing)}."
        elif missing:
            reasons[tool] = f"The reference bundle has no {missing[0]}."
    return reasons
