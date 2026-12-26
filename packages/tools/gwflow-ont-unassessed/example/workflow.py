import os

from gwflow import Workflow
from gwflow_ont_module_result import Locus
from gwflow_ont_unassessed import UnassessedModule, unassessed_modules

gwf = Workflow()
gwf.task(
    unassessed_modules(
        sample="S1",
        modules={
            "copies": UnassessedModule([Locus("GENE1", "The copies of GENE1", ["GENE1"], [("chr1", 100, 200)], decides=["copy_number"])], "always", "GENE1 and GENE1P are too similar."),
            "repeats": UnassessedModule([Locus("GENE2", "The repeat in GENE2", ["GENE2"], decides=()), Locus("GENE3", "The repeat in GENE3", ["GENE3"], decides=())], "switched_off",
                                        "The science profile switches this module off."),
        },
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="unassessed",
    key="S1.A3",
    result_dir="S1/A3/unassessed",
)
