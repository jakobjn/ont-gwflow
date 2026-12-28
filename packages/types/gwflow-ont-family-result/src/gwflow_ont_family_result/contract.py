"""The names in the files, with what each of them means. The Task that writes the files takes them from here, and so can whoever explains them to a person."""

STATES = {
    "compared": "At least one parent was compared with the sample",
    "withheld": "The comparison is not shown, because the laboratory has to settle a question about the samples first",
    "not_compared": "No parent was compared. The reason of each parent says why",
}

# Why a parent was not compared.
CAUSES = {
    "not_listed": "The family in the run manifest has no such parent",
    "closed": "The sample of this parent is closed in the run manifest",
    "stopped": "A quality gate stopped the sample of this parent, and it was then closed",
}

ORIGINS = {
    "mother": "It is from the mother. The father does not have it or gives no copy of this place, or she has it on every copy and the sample on one of two",
    "father": "It is from the father. The mother does not have it or gives no copy of this place, or he has it on every copy and the sample on one of two",
    "both": "The sample has it on both copies, and each parent has it",
    "inherited": "At least one parent has it, and nobody can say from which of them it is, or whether both gave it",
    "half_explained": "The sample seems to have it on both copies, and only one parent has it. The other one was looked at. The second copy can be deleted, come from the same parent, be new, or be an error",
    "new": "No parent who gives this place has it: each has reads that are like the reference there, and none that shows the variant. It is a candidate for a new variant, and no proof",
    "maybe_parent": "No parent was called with it, but at least one read of a parent shows it. That parent can have it, also in only a part of the cells, or the read is wrong",
    "not_known": "Nobody can tell, because at least one parent could not be judged there, and the other one does not have it",
}

ANSWERS = {
    "every_copy": "This parent was called with it on every copy",
    "some_copies": "This parent was called with it on some of the copies",
    "has": "This parent was called with it, and nobody states on how many copies",
    "reads": "This parent was not called with it, but at least one read shows it. The field with the reads has the numbers",
    "absent": "This parent was looked at, and does not have it. If the reads were counted, at least one is like the reference, and none shows the variant",
    "not_known": "Nobody can say whether this parent has it. PARENT_NOTES has the reason",
    "no_copy": "This parent gives no copy of this place, such as a father to the chrX of his son",
    "not_compared": "This parent was not compared at all, or the comparison is withheld. family.json has the reason",
}

NOTES = {
    "check": "The call of this parent has the tier check",
    "other_form": "The callers wrote the variant of this parent in another way, and the sequence is the same",
    "similar": "This parent has a variant of the same type at about the same place with about the same length. It can be another one",
    "joint": "Only the joint call of the family shows that this parent can have it, and the reads are those that Sniffles2 counted",
    "not_callable": "DeepVariant could not judge the place in this parent, or something else is not settled there",
    "no_reads": "No read of this parent goes across the whole place and is like the reference. The others, if any, say nothing about the variant",
    "not_judged": "No caller of copy-number variants judged the place in this parent",
    "no_method": "No method here shows that a parent lacks such a variant",
    "deletion": "This parent has a deletion there. If the sample got that copy, its other copy looks like two",
}

COPY_BY = {
    "genotypes": "The genotypes of the parents allow only this",
    "inside": "For a deletion: the variants inside of it show which parent's copy is left. COPY_VOTES has their number",
    "karyotype": "The sample has only one copy of this place, and only this parent gives it",
    "phase": "Variants with a clear origin beside it in the same phase block say so. COPY_VOTES has their number",
    "reads": "The reads that show it have the haplotype that is from this parent. COPY_VOTES has the number of variants behind that",
}

KINDS = {
    "snv": "One base in the place of another",
    "indel": "Any other change of fewer than 50 bases",
    "structural": "As in CLASS of the integrated callset",
    "copy_number": "As in CLASS of the integrated callset",
}


def _values(meanings):
    return "; ".join(f"{name}: {meaning}" for name, meaning in meanings.items())


_READS = "Reads of the {} across the whole place, or across one end of a structural variant: those that show the variant, those that are like the reference, and the others"

# The fields of a record in origins.vcf.gz: number, type, and description, as in the header.
INFO = {
    "ORIGIN": ("1", "String", f"What the calls of the three people say. COPY can know more. {_values(ORIGINS)}"),
    "MOTHER": ("1", "String", f"What the mother says about it. {_values(ANSWERS)}"),
    "FATHER": ("1", "String", "What the father says about it, in the same words"),
    "PARENT_NOTES": (".", "String", f"What to know about an answer, as PARENT/NOTE. {_values(NOTES)}"),
    "CHILD_READS": ("3", "Integer", _READS.format("sample")),
    "MOTHER_READS": ("3", "Integer", _READS.format("mother")),
    "FATHER_READS": ("3", "Integer", _READS.format("father")),
    "MOTHER_SHARE": ("1", "Float", "For chrM: the share of the molecules of the mother with the variant, if she was called with it"),
    "COPY": ("1", "String", "The copy of the sample that has it, by the parent who gave that copy: mother, father, or both. It is there only where the sample has one copy from each parent, "
                               "or one copy in all, so the same value always means the same copy. It is left out everywhere else, and if nobody knows"),
    "COPY_BY": ("1", "String", _values(COPY_BY)),
    "COPY_VOTES": ("2", "Integer", "The variants with a clear origin beside it that speak for COPY, and those that speak against it"),
    "RUN": ("1", "Integer", "The length of the longest run of one base in the reference that an insertion or a deletion touches. Nanopore reads often have errors in long ones"),
    "REPEAT": ("0", "Flag", "It is in a tandem repeat of the reference"),
    "JOINT": (".", "String", "The joint calls of the family for the same event, by their ID in joint_calls.tsv"),
    "SEGMENT": ("1", "String", "The segment of family.json that it is in. There, one parent seems to have given no copy"),
}

NEW_COLUMNS = (
    "id", "contig", "position", "reference", "alternative", "kind", "tier", "why_check", "zygosity", "origin", "mother", "father", "parent_notes",
    "child_reads_with", "child_reads_reference", "child_reads_other",
    "mother_reads_with", "mother_reads_reference", "mother_reads_other", "mother_chance_missed",
    "father_reads_with", "father_reads_reference", "father_reads_other", "father_chance_missed",
    "run", "repeat", "copy", "copy_by", "copy_votes", "joint",
)

JOINT_COLUMNS = (
    "id", "contig", "position", "end", "type", "length", "filter",
    *(f"{person}_{column}" for person in ("child", "mother", "father") for column in ("genotype", "reads_with", "reads_without")),
    "records",
)
