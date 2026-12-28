"""The names in the files, with what each of them means. The Task that writes the files takes them from here, and so can whoever explains them to a person."""

CLASSES = {
    "small": "A change of fewer than 50 bases",
    "structural": "A change of 50 bases or more that the reads themselves show, or a new junction",
    "copy_number": "A deletion or a duplication that the read depth shows. Its ends are only approximate",
}

ZYGOSITIES = {
    "heterozygous": "Some copies have the variant, and at least one does not",
    "homozygous": "Every copy has it, and there are at least two",
    "hemizygous": "It is on the only copy: the karyotype has one copy there, or a deletion that passes has removed the other one",
    "homozygous_or_hemizygous": "Every copy has it. There is only one copy if the deletion in IN_DELETION is real, which is not sure",
    "mosaic": "Only a part of the cells has it",
    "mitochondrial": "A cell has many copies of chrM, and SHARE says how many have it",
    "contradiction": "The genotype does not fit the number of copies there. One of the two is wrong, or only a part of the cells has the variant",
    "no_other_allele": "Every caller that has it shows nothing else there, and the number of copies is not known. So it can be on one copy or on more",
    "unknown": "No caller states it, or the number of copies there is not known",
}

WHY_CHECK = {
    "one_error_mode": "There is only one independent kind of evidence",
    "conflict": "The callers contradict each other, or do so about the same event",
    "not_compared": "The callers could not be compared there",
    "mosaic": "Only a part of the cells has it, and only one caller looks for such variants",
    "copies": "The genotype does not fit the number of copies that the karyotype gives",
    "calls_against": "Too many small variants inside of this deletion do not fit into it. CALLS_AGAINST and CALLS_FOR have the numbers",
    "deletion": "The genotype does not fit a deletion that passes and contains the place",
    "module": "A module decides about this place, and did not find this variant, or gave no answer. The callers of the whole genome are known to be wrong there",
    "never_assessed": "This pipeline cannot judge the place in any sample, because another place in the genome is almost the same",
    "module_only": "Only a module has it",
}

MODULE_ANSWERS = {
    "same": "The module found this variant too",
    "finding": "The module found something at its locus, which is another variant, or cannot be compared with this one",
    "no_finding": "The module judged its locus, and found nothing",
    "not_assessed": "The module gave no answer about its locus. findings.json has the reason",
}

# What an answer in the file of unanswered places can be about. The name of a module is one more, for its own question.
QUESTIONS = {
    "small": "Is there a small variant?",
    "structural": "Is there a structural variant?",
    "copy_number": "Is there a deletion or a duplication that the read depth shows?",
    "phase": "Which variants are on the same copy?",
    "copies": "How many copies are there?",
}

REASONS = {
    "no_usable_reads": "DeepVariant has no read there that it can use. Either no read covers it, or each one fits another place equally well (mapping quality 0). It does not show a deletion",
    "low_quality": "DeepVariant is not sure whether the sample is like the reference there",
    "no_sequence": "The reference has no known bases there, so DeepVariant says nothing",
    "no_caller": "No caller that looks for such variants works on this contig",
    "not_measured": "Nobody measured whether reads cover this contig",
    "not_judged": "No caller of copy-number variants judged it",
    "conflict": "The callers contradict each other, and nothing settles it",
    "not_compared": "The callers found different things that could not be compared",
    "no_copy": "The karyotype has no copy of this chromosome",
    "copies_unclear": "The read depth does not give a whole number of copies, or nobody measured it",
    "not_two_copies": "There are not two copies, or their number is not clear",
    "no_block": "It is outside of the phase blocks",
    "module_not_assessed": "A module decides about it, or is the only one that asks, and gave no answer in this sample",
    "never_assessed": "This pipeline cannot judge it in any sample, because another place in the genome is almost the same",
}

UNANSWERED_COLUMNS = "contig", "start", "end", "question", "reason", "source", "text"

GENE_COLUMNS = (
    "contig", "start", "end", "gene_id", "gene_name", "gene_type", "copies",
    "small", "small_share", "small_exon_share", "small_reasons",
    "structural", "structural_share", "structural_reasons",
    "copy_number", "copy_number_share", "copy_number_reasons",
    "phase", "phase_weakest_link", "phase_no_genotype", "modules",
)


def _values(meanings):
    return "; ".join(f"{name}: {meaning}" for name, meaning in meanings.items())


# The fields that the integration adds to a record: number, type, and description, as in the header.
INFO = {
    "CLASS": ("1", "String", _values(CLASSES)),
    "EXPECTED_COPIES": ("1", "String", "Copies of this place by the karyotype, without any deletion or duplication: a number, unclear, or many for chrM"),
    "ZYGOSITY": ("1", "String", _values(ZYGOSITIES)),
    "SHARE": ("1", "Float", "The share of the molecules of chrM with the variant"),
    "IN_DELETION": (".", "String", "The records of deletions that contain the whole variant, whatever their tier"),
    "IN_DUPLICATION": (".", "String", "The records of duplications that contain the whole variant, whatever their tier"),
    "CALLS_AGAINST": ("1", "Integer", "For a deletion that leaves one copy or none: how many small variants inside do not fit into it, and would pass without it. "
                                      "They are heterozygous, or the deletion leaves no copy"),
    "CALLS_FOR": ("1", "Integer", "For a deletion that leaves one copy or none: how many small variants inside fit into it, and pass"),
    "WHY_CHECK": (".", "String", _values(WHY_CHECK)),
    "MODULES": (".", "String", f"What each module says that decides about this place, as MODULE/LOCUS/ANSWER. {_values(MODULE_ANSWERS)}"),
    "FINDINGS": (".", "String", "The findings of modules about this variant, by their ID in findings.json"),
    "CONFIRM": (".", "String", "The rules of the laboratory by which another method has to confirm it. The header has the reason of each"),
}
