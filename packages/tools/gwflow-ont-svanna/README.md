# gwflow-ont-svanna

Orders the structural variants of one sample by the symptoms of the patient, with [SvAnna](https://github.com/monarch-initiative/SvAnna) 1.2.1.

**The license of SvAnna allows only non-commercial use, and says that nobody should rely on it for a diagnosis** ([License](#license)). The science profile of the production pipeline has it switched off.

There are two Tasks:

- `term_similarity(ontology=Ontology(...), resources=SimilarityResources(...), image=)` retains `table`, which says how much each two terms of the Human Phenotype Ontology (HPO) have in common, and `versions`. It depends on no sample. Make it once for each release of the ontology and keep it with the reference files.
- `svanna(callset=, referral=, database=Database(archive, ontology, similarity), parameters=SvannaParameters(frequent_share=, min_overlap=), resources=, image=)` retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result) with the name `svanna`, and `versions`.

| Input | File |
| --- | --- |
| `Ontology.terms`, `Ontology.diseases` | `hp.json` and `phenotype.hpoa` of one release of HPO |
| `Ontology.disease_genes` | `mim2gene_medgen` of NCBI |
| `Ontology.gene_names` | The complete set of HGNC, as text |
| `Database.archive` | The database as published, such as `2605_hg38.svanna.zip` |
| `referral` | A JSON file with the list `hpo_terms`. It is a file because other users can read a command. |

**The published database is not enough.** SvAnna stops without the four files of `Ontology` and the table. Its own command `setup-phenotype` downloads what is missing. Here all files are given, so it downloads nothing.

## The place

Each variant with a score above 0 gets a statement `place`: 1 for the highest score. The same score has the same place. SvAnna marks a variant that is frequent in its collections and leaves it where it is. Here it comes after all others, and the text says why.
`frequent_share` and `min_overlap` decide what counts as frequent. The scale of the score has no end, and SvAnna gives no limit for it, so only the place counts.

**A place does not say that the symptoms fit.** A variant that changes a gene has a score with any symptom, and a link between the gene and the symptoms adds to it. In a test, the deletion of a gene had the score 1 with an unrelated symptom and 2 with a fitting one.
So if nothing fits, the first places go to the variants with the largest effect on genes. `limitations` says so. A variant with the score 0, such as one far from genes and enhancers, has no statement and counts as `nothing`.

## What SvAnna gets

SvAnna leaves out some records with only a warning in its messages, and ends without an error. So this package writes each variant in the form that SvAnna reads, and compares what comes back:

| Record | What happens |
| --- | --- |
| Any structural variant | It is written as a symbolic allele with a length, because SvAnna leaves out a deletion without a length or with a positive one. SvAnna gives the same score to an insertion with its sequence and without. |
| An insertion with `DUPLICATED` | It is written as a duplication of these bases. |
| The tier `check` | It is given as `PASS`, because SvAnna marks every other filter. |
| A small variant, below 50 bases | Not given |
| An insertion whose length nobody knows | Not given, because SvAnna leaves it out |
| A breakend whose other end is on the same contig | Not given, because its score is always 0 |
| On a contig that SvAnna does not know, such as chrEBV, or beyond the end of a contig | SvAnna leaves it out, and the result says so. |

SvAnna does not use the genotype for its score. So the result says nothing about whether one or both copies are hit.

## The symptoms

An HPO term that was merged or replaced counts as its successor. SvAnna stops at a term that it does not know, so such a term is left out, and `limitations` has their number. Without any term every score is 0. So SvAnna does not run then, and the result gives this reason for each structural variant.

The Task refuses a table that names another release of `phenotype.hpoa` than the file that it gets.

## Resources

What was measured on 2026-12-26 with the real database 2605 and invented variants, with two threads and a limit of 1.5 GB for Java: 25 variants took 15 seconds, and 25,025 variants 24 seconds, with 1.34 GB. **That was with a table for only two terms.**

**The whole table has never been made or read here**, so both defaults for the memory are guesses:

- `SimilarityResources`: 48 GB and 12 hours, with one core. With 3 GB for Java, SvAnna was stopped for lack of memory after two minutes. The release 2026-12-09 of HPO has 19,254 symptoms, and up to 27 million pairs of them have something in common.
- `Resources`: 32 GB and 4 hours, because SvAnna reads the whole table into memory for each sample.

Java gets three quarters of the memory of the job. Each job of a sample unpacks its own copy of the database, 1.4 GB, into its work directory, and removes it at the end.

## License

The [license](https://github.com/monarch-initiative/SvAnna/blob/master/legal/LICENSE) of SvAnna is a "Software License Agreement for Non-Commercial Use". It allows the use "for Non-Commercial purposes only", and its section 3.3 says: "Licensee acknowledges that the Licensed Software is provided as an information resource only, and should not be relied on for any diagnostic or treatment purposes."

The database has CC BY 4.0. HPO has [its own license](https://hpo.jax.org/license): name it, show the version, and do not change the files. `phenotype.hpoa` has annotations from the texts of OMIM, and its [documentation](https://obophenotype.github.io/human-phenotype-ontology/annotations/phenotype_hpoa/) says that whoever uses these in other software has to contact OMIM.
`mim2gene_medgen` has numbers of OMIM, for which NCBI refers to the terms of OMIM. HGNC has CC0.

## Privacy

The files hold findings, and other users get no access to them. The symptoms are only in files and never in a command. The messages of SvAnna can hold a variant or a symptom, so they stay in the work directory. The job log gets only a reason that names neither.

## Test a checkout

Run `./dev check gwflow-ont-svanna` from the repository root. The tests run the real SvAnna, without a network, with a database of three invented genes in the format of the real one. See the repository's [contributor instructions](../../../AGENTS.md).
