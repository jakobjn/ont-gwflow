"""What the verdict on the second look asks of each metric, and what people should do if a sample does not pass."""

from gwflow_ont_quality_gate import Rule

# Every verdict states these. They are no checks, because they are the same for all samples.
LIMITATIONS = (
    "No local assembly has looked at any call. A structural variant that is still unresolved after the second look needs a person who looks at its reads.",
    "The second look on the pangenome graph uses the same reads as the callers. A mistake that is in the reads themselves can confirm itself.",
)
# Neither limit is a value of a science profile. The first one says that the cap was reached, and the cap is a provisional value.
RULES = {
    "second_look_regions_above_cap": Rule(
        flag_above=0, provisional=True,
        action="The sample has more unresolved regions than the second look examines. The others have above_cap in the column graph of resolve/unresolved.bed.gz, "
               "and nobody has looked at them again, so more variants than usual need a person. Look at the contamination and the depth in the verdict on the "
               "alignment, because both can raise the number.",
    ),
    "second_look_calls_without_graph": Rule(
        flag_above=0,
        action="The pangenome graph has no such chromosome for some calls, which have no_graph in the column graph of resolve/unresolved.bed.gz. This says "
               "nothing about the sample. Check the graph in the reference bundle.",
    ),
}
