"""Say in plain words what the results say, once for both documents. The programs carry this text behind that of document.py."""

import re

LONG = 100  # Longer alleles are only in the callset.
CHROMOSOME = re.compile("(?:chr)?(?:[0-9]+|X|Y|M|MT)")
TYPES = {"DEL": "Deletion", "DUP": "Duplication", "INV": "Inversion", "INS": "Insertion", "BND": "Junction of two places", "CNV": "Change of the number of copies"}
QUESTIONS = {"small": "changes of fewer than 50 bases", "structural": "changes of 50 bases or more", "copy_number": "large deletions and duplications that the read depth shows",
             "phase": "which variants are on the same copy", "copies": "the number of copies"}
PARENTS = {"mother": "the mother", "father": "the father"}

ZYGOSITY = {
    "heterozygous": "Some copies have it, and at least one does not (heterozygous)",
    "homozygous": "Every copy has it, and there are at least two (homozygous)",
    "hemizygous": "It is on the only copy that is there (hemizygous)",
    "homozygous_or_hemizygous": "Every copy has it. Whether there are two copies or only one is not sure",
    "mosaic": "Only a part of the cells has it (mosaic)",
    "mitochondrial": "It is in the mitochondria, of which each cell has many copies",
    "contradiction": "Not clear. The genotype does not fit the number of copies there, so one of the two is wrong, or only a part of the cells has the variant",
    "unknown": "Not known. No caller states how many copies have it",
}

WHY_CHECK = {
    "one_error_mode": "there is only one independent kind of evidence",
    "conflict": "the callers contradict each other",
    "not_compared": "the callers could not be compared there",
    "mosaic": "only a part of the cells has it, and only one caller looks for such variants",
    "copies": "the genotype does not fit the number of copies of this chromosome",
    "calls_against": "too many small variants inside of this deletion do not fit into it",
    "deletion": "the genotype does not fit a deletion at the same place",
    "module": "a special analysis decides about this place, and did not find this variant or gave no answer",
    "never_assessed": "another place in the genome is almost the same, so this method cannot judge the place in any sample",
    "module_only": "only a special analysis of this place has it, and no caller of the whole genome",
}

REASONS = {
    "no_usable_reads": "no read there that the caller can use, because none covers the place or each one fits another place equally well",
    "low_quality": "the caller is not sure whether the sample is like the reference",
    "no_sequence": "the reference has no known bases there",
    "no_caller": "no caller for such variants works there",
    "not_measured": "nobody measured whether reads cover the place",
    "not_judged": "no caller of large deletions and duplications judged it",
    "conflict": "the callers contradict each other",
    "not_compared": "the callers found different things that could not be compared",
    "no_copy": "the sample has no copy of this chromosome",
    "copies_unclear": "the number of copies is not clear",
    "not_two_copies": "there are not two copies, or their number is not clear",
    "no_block": "the reads do not link the variants there",
    "module_not_assessed": "a special analysis decides about it, and gave no answer in this sample",
    "never_assessed": "another place in the genome is almost the same, so this method cannot judge it in any sample",
}

# The names of the Sequence Ontology that VEP uses. A name without a line here is shown as it is.
CONSEQUENCES = {
    "transcript_ablation": "removes the whole transcript", "splice_acceptor_variant": "changes a splice site, where two parts of the gene are joined",
    "splice_donor_variant": "changes a splice site, where two parts of the gene are joined", "stop_gained": "ends the protein too early",
    "frameshift_variant": "shifts the reading frame, so the rest of the protein is different", "stop_lost": "removes the end of the protein", "start_lost": "removes the start of the protein",
    "transcript_amplification": "copies the whole transcript", "feature_elongation": "makes the transcript longer", "feature_truncation": "makes the transcript shorter",
    "inframe_insertion": "adds amino acids", "inframe_deletion": "removes amino acids", "missense_variant": "changes an amino acid", "protein_altering_variant": "changes the protein",
    "splice_donor_5th_base_variant": "is close to a splice site", "splice_region_variant": "is close to a splice site", "splice_donor_region_variant": "is close to a splice site",
    "splice_polypyrimidine_tract_variant": "is close to a splice site", "synonymous_variant": "changes no amino acid", "coding_sequence_variant": "is in the coding sequence",
    "5_prime_UTR_variant": "is in front of the coding sequence", "3_prime_UTR_variant": "is behind the coding sequence", "intron_variant": "is in an intron, which is not coding",
    "non_coding_transcript_exon_variant": "is in a transcript that makes no protein", "upstream_gene_variant": "is in front of the gene", "downstream_gene_variant": "is behind the gene",
}

ORIGINS = {
    "mother": "From the mother", "father": "From the father", "both": "One copy from each parent", "inherited": "At least one parent has it, and nobody can say who gave it",
    "half_explained": "Both copies seem to have it, and only one parent has it", "maybe_parent": "No parent was called with it, but at least one read of a parent shows it",
    "new": "It can be new: each parent has reads without it, and none with it. That is no proof", "not_known": "Nobody can tell, because at least one parent could not be judged there",
}

ANSWERS = {
    "every_copy": "has it on every copy", "some_copies": "has it on some copies", "has": "has it, and nobody states on how many copies", "reads": "was not called with it, but at least one read shows it",
    "absent": "was looked at, and does not have it", "not_known": "could not be judged there", "no_copy": "gives no copy of this place", "not_compared": "was not compared",
}

# What the same analysis says about a parent, for a finding that is no variant
FINDINGS_OF_PARENT = {
    "finding": "has a finding at the same place too", "no_finding": "was looked at, and has no finding there", "not_assessed": "could not be judged there", "no_copy": "gives no copy of this place",
    "not_compared": "was not compared",
}

PARENT_NOTES = {
    "check": "the call is not sure", "other_form": "the callers wrote the variant in another way", "similar": "it is a similar variant, and can be another one",
    "joint": "only the joint call of the family shows it", "not_callable": "the place could not be judged", "no_reads": "no read goes across the whole place",
    "not_judged": "no caller judged the number of copies there", "no_method": "no method here shows that a parent lacks such a variant", "deletion": "there is a deletion at the place",
}

COPY_BY = {
    "genotypes": "the genotypes of the parents", "inside": "the variants inside of the deletion", "karyotype": "the number of copies", "phase": "variants beside it that the same reads show",
    "reads": "the reads that show it",
}

# The kinds of the variants that can be new
NEW_KINDS = {"snv": "One other base", "indel": "Small insertion or deletion", "structural": "Structural variant", "copy_number": "Copy-number variant"}

STATE_OF_PAIR = {"other_copy": "on different copies", "same_copy": "on the same copy", "unknown": "not known"}


def plural(number, one, many=None):
    return f"{number:,} {one if number == 1 else many or one + 's'}"


def listed(words, last="and"):
    words = [*map(str, words)]
    if len(words) < 3:
        return f" {last} ".join(words)
    return f"{', '.join(words[:-1])}, {last} {words[-1]}"


def spaced(name):
    return str(name).replace("_", " ").replace("n50", "N50")


def sentence(text):
    """With a capital letter at the start, and with one mark at the end."""
    text = str(text).strip()
    return text and text[0].upper() + text[1:] + ("" if text[-1] in ".!?" else ".")


def percent(share):
    """A share as a text that never says 0% or 100% unless it is exactly that."""
    value = 100 * share
    if value in (0, 100):
        return f"{value:.0f}%"
    if value < 0.01:
        return "less than 0.01%"
    if value > 99.99:
        return "more than 99.99%"
    return f"{value:.3g}%" if value < 99 else f"{value:.2f}%"


# The variant itself


def entry_of(name, variant):
    """What the review record says about a variant besides the decision. Both a candidate and a record of the callset give the same."""
    mate = re.search(r"[][](.+):([0-9]+)[][]", variant["alternative"] or "") if variant["type"] == "BND" else None
    return {"id": name, "chromosome": variant["contig"], "position": variant["position"], "end": variant["end"], "mate": mate and {"chromosome": mate[1], "position": int(mate[2])},
            "type": variant["type"], "duplicated": variant["duplicated"], "length": variant["length"], "reference": variant["reference"], "alternative": variant["alternative"]}


def variant_of(record):
    """A record of the callset with the fields of a candidate."""
    info = record.info
    return {
        "contig": record.contig, "position": record.position, "end": record.written_end, "reference": record.ref if len(record.ref) <= LONG else None,
        "alternative": record.alt if len(record.alt) <= LONG or record.symbolic else None, "class": record.kind, "type": record.written_type, "duplicated": record.duplicated, "length": record.length, "tier": record.tier,
        "why_check": record.listed("WHY_CHECK"), "zygosity": info["ZYGOSITY"], "expected_copies": info["EXPECTED_COPIES"], "share": float(info["SHARE"]) if "SHARE" in info else None,
        "genotype": record.sample["GT"], "phase_set": record.sample["PS"] if record.sample.get("PS", ".") != "." else None,
        **{name.lower(): record.listed(name) for name in ("IN_DELETION", "IN_DUPLICATION", "SAME_EVENT", "MODULES", "FINDINGS", "CONFIRM")}}


def place(entry):
    """Where it is, as in chr2:1,000-5,000."""
    if entry["duplicated"]:
        first, last = entry["duplicated"]
        return f"{entry['chromosome']}:{first - 1:,}-{last:,}"  # As that of a duplication in the callset, which has the base in front of it
    text = f"{entry['chromosome']}:{entry['position']:,}"
    if entry["mate"]:
        return f"{text} and {entry['mate']['chromosome']}:{entry['mate']['position']:,}"
    return f"{text}-{entry['end']:,}" if entry["end"] > entry["position"] else text


def places_of(regions):
    """Where a finding is. A finding can have many places, and then the first ones are enough for a heading."""
    said = [f"{region['chromosome']}:{region['start'] + 1:,}" + (f"-{region['end']:,}" if region["end"] > region["start"] + 1 else "") for region in regions]
    return listed(said[:2]) + (f", and {plural(len(said) - 2, 'more place')}" if len(said) > 2 else "")


def change(entry):
    """What is different, as in A > G or Deletion of 4,000 bases."""
    if entry["type"]:
        kind = "DUP" if entry["duplicated"] else entry["type"]
        what = TYPES.get(kind, kind)
        return f"{what} of {plural(entry['length'], 'base')}" if entry["length"] else what
    if entry["reference"] and entry["alternative"] and len(entry["reference"] + entry["alternative"]) <= 40:
        return f"{entry['reference']} > {entry['alternative']}"
    # The first base of a long allele only says where the change starts.
    kind = "Change"
    if entry["reference"] and entry["alternative"] and len(entry["reference"]) != len(entry["alternative"]):
        kind = "Insertion" if len(entry["alternative"]) > len(entry["reference"]) else "Deletion"
    return f"{kind} of {plural(entry['length'], 'base')}" if entry["length"] else kind


def one_change(gene):
    """The transcript whose names the documents show first. None if VEP says nothing about the gene."""
    return next(iter(gene["transcripts"]), None) if gene else None


def outside_of_question(candidate, panel_known=True):
    """Why nobody can expect a candidate to be about the question of the referral, or None. Only the reviewers can judge it."""
    genes = candidate["genes"]
    if any(gene["in_panel"] or gene["hpo_terms"] for gene in genes):
        return None
    if not genes:
        return "the annotation names no gene for it"
    if not panel_known or any(gene["hpo_terms"] is None for gene in genes):
        return "nobody knows whether its genes have to do with the question, because the panel or the HPO terms were not used"
    return "none of its genes is in the panel or has a link to an HPO term of the referral"


def database_name(name):
    """The name of a file of the reference bundle for a reader. The kind of the file says nothing to one."""
    return spaced(name.removesuffix("_vcf"))


def main_gene(candidate):
    return next((gene for gene in candidate["genes"] if gene["gene_id"] == candidate["gene"]), None)


def title(candidate):
    """The name of a candidate for a heading: the gene and the change."""
    if candidate["finding"]:
        return candidate["finding"]["title"]
    gene, entry = main_gene(candidate), entry_of(candidate["id"], candidate["variant"])
    effect = one_change(gene)
    if effect and effect["hgvsc"] and not entry["type"]:
        return " ".join(filter(None, [cut(gene["gene_name"]), cut(effect["hgvsc"]), effect["hgvsp"] and f"({cut(effect['hgvsp'])})"]))
    genes = [one["gene_name"] for one in candidate["genes"]]
    return f"{', '.join(map(cut, genes[:3]))}{f' and {len(genes) - 3:,} more genes' if len(genes) > 3 else ''}: {change(entry)}" if genes else change(entry)


def cut(text, length=60):
    """A name for a heading. The whole one is always below it."""
    return text if len(text) <= length else f"{text[:length - 20]}… ({len(text):,} characters)"


def effect_as_text(effect):
    """What VEP says about one transcript."""
    said = list(dict.fromkeys(CONSEQUENCES.get(name, spaced(name)) for name in effect["consequences"]))
    where = [f"exon {effect['exon'].replace('/', ' of ')}" if effect["exon"] else "", f"intron {effect['intron'].replace('/', ' of ')}" if effect["intron"] else ""]
    return sentence(f"It {listed(said)} ({', '.join([*map(spaced, effect['consequences']), *filter(None, where)])})")


def names_of(effect):
    """The HGVS names of the change, with the transcript to which they belong."""
    return ": ".join(filter(None, [effect["transcript_id"], " ".join(filter(None, [effect["hgvsc"], effect["hgvsp"]]))]))


CHOICES = {"mane_select": "the usual transcript for reports (MANE Select)", "mane_plus_clinical": "a further transcript for reports (MANE Plus Clinical)",
           "canonical": "the transcript that Ensembl prefers", "most_severe": "the transcript with the worst effect"}


def copies(variant):
    """How many copies have the variant."""
    text = ZYGOSITY.get(variant["zygosity"], spaced(variant["zygosity"]))
    return f"{text}. {percent(variant['share'])} of the copies in the sample have it" if variant["share"] is not None else text


def confidence(variant):
    """PASS or check, with every reason."""
    if variant["tier"] == "PASS":
        return "PASS: more than one kind of evidence, or a caller with its own quality limit, shows it, and nothing speaks against it."
    why = [WHY_CHECK.get(name, spaced(name)) for name in variant["why_check"]]
    return f"Not sure (check): {listed(why)}." if why else "Not sure (check)."


# What is known about it


def frequency(entry):
    """What one database says."""
    if entry["state"] not in ("found", "doubtful"):
        return entry["text"]
    of = f" of {entry['number']:,}" if entry["number"] else ""
    share = f" ({percent(entry['share'])})" if entry["share"] is not None else ""
    also = [f"{plural(entry[name], 'person', 'people')} {text}" for name, text in (("homozygous", "with it on both copies"), ("hemizygous", "with it on the only copy")) if entry[name]]
    similar = " It is a similar variant, and can be another one." if entry["match"] and entry["match"]["rule"] == "similar" else ""
    doubt = " The database marks this record as unreliable." if entry["state"] == "doubtful" else ""
    return f"{entry['count']:,}{of} {entry['unit'] or 'copies'}{share}{'; ' if also else ''}{', '.join(also)}.{similar}{doubt}"


def highest_frequency(candidate):
    """The database in which the variant is the most frequent, as a pair of a name and a text."""
    found = [entry for entry in candidate["frequencies"] if entry["state"] == "found" and entry["share"] is not None]
    if found:
        entry = max(found, key=lambda entry: entry["share"])
        return entry["database"], percent(entry["share"])
    states = {entry["state"] for entry in candidate["frequencies"]}
    return None, "In no database that was asked" if "not_found" in states else "Not known"


def clinvar(entry):
    parts = [entry["classification"], f"({entry['review']}).", entry["conflicting"] and f"The submitters say: {entry['conflicting']}.",
             entry["conditions"] and f"For: {'; '.join(entry['conditions'])}.", entry["rule"] == "similar" and "It is a similar variant, and can be another one."]
    return f"{' '.join(filter(None, parts))} Variation ID {entry['id']}."


# Two variants in one gene


def disagree(pair):
    """Whether the reads and the parents contradict each other about a pair."""
    said = {pair.get("reads_say"), pair.get("parents_say")} - {None, "unknown"}
    return len(said) > 1


def who_says_so(pair):
    """Who knows on which copies two variants are. A contradiction is a case of its own, so two answers are the same here."""
    known = [name for name, field in (("reads", "reads_say"), ("parents", "parents_say")) if pair.get(field) not in (None, "unknown")]
    if len(known) == 2:
        return "The reads and the parents both say so."
    return f"The {known[0]} say so, and nothing else confirms it." if known else ""


def pair_as_text(pair, other, gene, weakest_link):
    """Two variants in one gene, with who knows on which copies they are."""
    start = f"{gene} also has another variant: {other}."
    if disagree(pair):
        said = pair["text"].removeprefix("The reads and the parents contradict each other. ")
        return f"{start} THE READS AND THE PARENTS CONTRADICT EACH OTHER about the copies, so somebody has to look at the reads. {said}"
    if pair["phase"] == "unknown":
        return f"{start} Nobody knows whether the two are on the same copy or on different ones. {pair['text']}"
    link = f" {link_as_text(weakest_link)}" if pair.get("reads_say") in (None, pair["phase"]) else ""  # The parents do not use the links of the reads.
    return f"{start} The two are {STATE_OF_PAIR[pair['phase']]}. {who_says_so(pair)} {pair['text']}{link}".replace("  ", " ")


def pair_by_reads(pair, other, gene, weakest_link):
    """Two variants in one gene, with nothing that only the parents tell. It sounds the same whether or not the parents know more."""
    start = f"{gene} also has another variant: {other}."
    if pair.get("reads_say") in (None, "unknown") or pair["phase"] != pair["reads_say"]:
        return f"{start} The reads alone do not settle whether the two are on the same copy or on different ones. Ask the laboratory if it matters."
    return f"{start} The two are {STATE_OF_PAIR[pair['phase']]}. The reads say so. {link_as_text(weakest_link)}"


def link_as_text(weakest_link):
    """How far to trust that two variants of a gene are on the same copy or not."""
    if not weakest_link:
        return "Nobody measured how well the reads link the variants of this gene."
    return f"The weakest link between two variants of this gene has {weakest_link} votes. Each earlier variant gives about 20, so a small number means that the order can be wrong."


# The parents


def parent_answers(parents):
    """What each parent has, as a sentence. The notes are PARENT/NOTE."""
    for role in PARENTS:
        if (answer := parents[role]) == "not_compared":
            continue
        notes = [PARENT_NOTES.get(note.partition("/")[2], spaced(note.partition("/")[2])) for note in parents["notes"] if note.partition("/")[0] == role]
        yield f"{sentence(PARENTS[role])[:-1]} {ANSWERS.get(answer, spaced(answer))}{' (' + listed(notes) + ')' if notes else ''}."


def finding_of_parents(facts, name):
    """What the same analysis says about each parent, for a finding of the sample. Nothing if they were not compared for it."""
    for entry in (facts["family"] or {}).get("findings", []):
        if entry["finding"] == name:
            said = [f"{sentence(PARENTS[role])[:-1]} {FINDINGS_OF_PARENT.get(entry[role], spaced(entry[role]))}." for role in PARENTS if entry[role] != "not_compared"]
            return [*said, "This compares only whether there is a finding, and not what it is, such as the length of a repeat."] if said else []
    return []


# The classes of the acceptance record

CLASS_TITLES = {
    "snv": "Changes of a single base", "indel": "Small insertions and deletions, of fewer than 50 bases", "deletion": "Deletions of 50 bases or more", "insertion": "Insertions of 50 bases or more",
    "duplication": "Duplications", "inversion": "Inversions", "translocation": "Junctions of two places, such as translocations", "copy_number": "Large deletions and duplications that only the read depth shows",
    "mosaic": "Variants in only a part of the cells", "mitochondrial": "Variants of the mitochondria", "repeat_expansion": "Lengths of repeats",
}
BY_TYPE = {"DEL": "deletion", "INS": "insertion", "DUP": "duplication", "INV": "inversion", "BND": "translocation"}


def class_of(variant):
    """The key of the class in the acceptance record to which a variant belongs."""
    if variant["contig"] in ("chrM", "MT", "M"):
        return "mitochondrial"
    if variant["zygosity"] == "mosaic" or "MOSAIC" in variant["tier"]:
        return "mosaic"
    if variant["class"] == "copy_number":
        return "copy_number"
    if variant["class"] == "structural":
        return BY_TYPE.get(variant["type"], "structural")
    return "snv" if variant["reference"] and variant["alternative"] and len(variant["reference"]) == len(variant["alternative"]) == 1 else "indel"


def class_of_finding(finding):
    return "repeat_expansion" if finding["module"] == "repeats" else finding["module"]


def class_title(key):
    return CLASS_TITLES.get(key, f"Findings of {spaced(key)}")
