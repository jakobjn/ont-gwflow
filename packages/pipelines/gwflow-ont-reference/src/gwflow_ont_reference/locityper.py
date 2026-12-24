"""The optional panel of haplotypes at hard loci, and the Tasks that build it from a pangenome for Locityper."""

from gwflow_ont_locityper import KMER_LENGTH, Pangenome, kmer_counts, locus_database
from gwflow_ont_reference_fetch import BundledFile

# The sources, by their names in the bundle. Without the loci, a VCF is only fetched.
VCF = "pangenome_vcf"
LOCI = "locityper_loci"
KMERS = "locityper_kmers"  # Those of the genome, so production and the benchmark have the same.
BUILT = {"locityper_db"}


def register_locityper(gwf, definition, files, *, prefix, resources, image=None):
    """Build the panel, and return the new files of the bundle by name. `files` holds those that it already has.

    `prefix` comes before the names of the VCF and of the panel in the bundle.
    """
    new = {} if KMERS in files else register_kmers(gwf, definition, files, resources=resources, image=image)
    vcf = prefix + VCF
    key = definition.build_key("gwflow-ont-locityper", {"kmer_length": KMER_LENGTH}, vcf, LOCI, "fasta")
    pangenome = Pangenome(files[vcf].file, files["fasta"].file, files["fai"].file, (files | new)[KMERS].file)
    panel = gwf.task(
        locus_database(pangenome=pangenome, loci=files[LOCI].file, resources=resources, image=image),
        alias="locityper_db", key=key, result_dir=f"locityper/{key}",
    )
    built_by = {"tool": "locityper", "parameters": {"kmer_length": KMER_LENGTH}, "from": [vcf, LOCI, "fasta", "fai", KMERS]}
    return new | {f"{prefix}locityper_db": BundledFile(panel.outputs["database"], f"../../locityper/{key}/database.tar",
                                                       built_by=built_by, versions=panel.outputs["versions"])}


def register_kmers(gwf, definition, files, *, resources, image):
    key = definition.build_key("gwflow-ont-locityper", {"kmer_length": KMER_LENGTH}, "fasta")
    count = gwf.task(kmer_counts(fasta=files["fasta"].file, resources=resources, image=image),
                     alias="locityper_kmers", key=key, result_dir=f"locityper/{key}")
    built_by = {"tool": "jellyfish", "parameters": {"kmer_length": KMER_LENGTH}, "from": ["fasta"]}
    return {KMERS: BundledFile(count.outputs["counts"], f"../../locityper/{key}/counts.jf",
                               built_by=built_by, versions=count.outputs["versions"])}
