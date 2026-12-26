"""The names in the files, with what each of them means. The Task that writes the files takes them from here, and so can whoever explains them to a person."""

KINDS = {
    "variant": "A record of the integrated callset",
    "finding": "A finding of a module that is no variant, such as the length of a repeat. It is only in findings.json",
}

# Why a candidate has its place. The science profile gives the points of each rule, and 0 points only say why something is a candidate.
RULES = {
    "consequence": "What the variant does to a transcript. The points depend on the consequence",
    "effect_unknown": "VEP did not judge this variant, so nobody knows whether it has an effect",
    "structural_in_gene": "A structural or copy-number variant touches the gene, and VEP states no consequence with points",
    "clinvar_pathogenic": "ClinVar has this variant as pathogenic, likely pathogenic, or an established risk allele",
    "clinvar_conflicting": "The classifications in ClinVar conflict, and at least one is pathogenic or likely pathogenic",
    "clinvar_benign": "ClinVar has this variant as benign or likely benign",
    "panel_gene": "The gene is in the gene panel of the referral",
    "hpo_gene": "The gene has a known link to HPO terms of the referral. The points depend on the share of the terms",
    "never_seen": "No database has it, and the callset does not say that this place is hard to judge. Nobody says whether the databases could look there",
    "frequent": "A database has it more often than the limit for a frequent variant. It takes no points if ClinVar has criteria for calling it pathogenic",
    "common": "A database has it more often than the limit for a common variant. It takes no points if ClinVar has criteria for calling it pathogenic",
    "every_copy": "Every copy of the gene has the variant",
    "other_copy": "The other copy of the gene has a candidate too",
    "maybe_other_copy": "The gene has another candidate, and nobody knows whether it is on the other copy",
    "new": "Each parent was looked at there, and does not have it, so it can be a new variant. That is a candidate, and no proof",
    "check": "The integrated callset is not sure about this variant",
    "same_codon": "Another call changes the same codon, and can be on the same copy. Together they can have another effect than each of them alone",
    "module_finding": "A module that looks at this place found something. The points depend on the kind of the finding",
    "annotsv_pathogenic": "AnnotSV puts it into ACMG class 4 or 5",
    "annotsv_benign": "AnnotSV puts it into ACMG class 1 or 2",
    "exomiser_top": "It is among the first results of Exomiser",
    "svanna_top": "It is among the first results of SvAnna",
}

# What became of a candidate in a tool
TOOL_STATES = {
    "annotated": "The tool looked at it, and says something about it",
    "nothing": "The tool looked at it, and has nothing to say",
    "not_given": "The tool did not get it, because it cannot judge such a variant",
    "no_answer": "The tool got it, and left it out of its result",
    "not_run": "The tool did not run for this sample",
}

FREQUENCY_STATES = {
    "found": "The database has it, with these numbers",
    "doubtful": "The database has it, but marks the record as unreliable. The numbers do not count for the rank",
    "not_found": "The database does not have it. Nobody says whether its makers could look at this place",
    "not_judged": "The database cannot say anything about the place, or about such a variant. That is not a frequency of 0",
    "not_used": "The reference bundle does not have the database",
}

READS = {"long": "Of long reads", "short": "Of short reads"}

UNITS = {
    "alleles": "The numbers count copies of a chromosome",
    "people": "The numbers count people, because the database has only the number of copies of each person there",
}

MATCHES = {
    "same_alleles": "The same change of the same bases",
    "similar": "A variant of the same type with about the same place and length. It can be another variant",
}

PARTNER_PHASES = {
    "other_copy": "They are on different copies, so no copy of the gene is without one of them",
    "same_copy": "They are on the same copy, so the other copy can be intact",
    "unknown": "Nobody knows whether they are on the same copy",
}

# What a call is that has no line among the candidates
NOT_RANKED = {
    "no_effect": "VEP states only consequences without points, such as a change deep in an intron, and nothing else speaks for the variant",
    "no_gene": "It is in no gene, and nothing else speaks for it",
    "effect_unknown": "VEP did not run, so nobody knows whether it has an effect",
}

TRANSCRIPT_CHOICES = {
    "mane_select": "The transcript that Ensembl and RefSeq agreed on for this gene",
    "mane_plus_clinical": "A second one that is needed to report known clinical variants",
    "canonical": "The transcript that Ensembl chose, for a gene without MANE Select",
    "most_severe": "Another transcript, in which the effect has more points than in the ones above",
}

# What the ranking had to do without
NOT_USED = {
    "hpo_terms": "The HPO terms of the referral",
    "gene_panel": "The gene panel of the referral",
    "tool": "A tool",
    "database": "A database",
    "genes": "Genes that a tool or a module names, and that the annotation of the callset does not have",
    "parents": "A parent, although the sample has a family in the run manifest",
}


def _values(meanings):
    return "; ".join(f"{name}: {meaning}" for name, meaning in meanings.items())


# The fields that the ranking adds to each record of the integrated callset: number, type, and description, as in the header.
INFO = {
    "RANK": ("1", "Integer", "The place among the candidates. Candidates with the same points have the same rank"),
    "POINTS": ("1", "Integer", "The points of the candidate"),
    "NOT_RANKED": ("1", "String", f"Why it is not among the candidates. {_values(NOT_RANKED)}"),
    "GENE": (".", "String", "The genes that VEP names for it"),
    "CONSEQUENCE": (".", "String", "Every consequence in any transcript of these genes, by the terms of the Sequence Ontology"),
    "HGVS": (".", "String", "The names of the change in the chosen transcript of each gene, as GENE/TRANSCRIPT:CHANGE/PROTEIN:CHANGE. The ranking file says which transcript is chosen"),
    "FREQUENCIES": (".", "String", f"What each database says, as DATABASE/STATE/COUNT/NUMBER. {_values(FREQUENCY_STATES)}"),
    "CLINVAR": (".", "String", "The records of ClinVar for the same change, as ID/CLASSIFICATION"),
    "NOT_LOOKED_AT": (".", "String", f"The tools without an answer, as TOOL/STATE. {_values({name: TOOL_STATES[name] for name in ('not_given', 'no_answer', 'not_run')})}"),
}
