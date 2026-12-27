# gwflow-ont-annotsv

Gives each deletion and duplication of one sample the class that [AnnotSV](https://github.com/lgmgeo/AnnotSV) 3.5.11 finds with the ACMG and ClinGen rules for copy-number variants: from 1 (benign) to 5 (pathogenic).

`annotsv(callset=, annotations=Annotations(archive), parameters=AnnotsvParameters(genes=, benign_share=), resources=, image=)` retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result) with the name `annotsv`, and `versions`.
Each class is a statement `acmg_class` whose text has the score and the criteria of AnnotSV.

`annotations` is the archive `Annotations_Human_VERSION.tar.gz` as AnnotSV publishes it. `genes` is `RefSeq` or `ENSEMBL`. `benign_share` is the share of the alleles above which AnnotSV takes a variant of a collection as harmless, from 0.001 to 0.1.

## What AnnotSV gets

AnnotSV leaves out some records of a VCF file without a word. So this package gives it a BED file with only the records that it can judge, and the result has a reason for every other one:

| Record | Why not |
| --- | --- |
| A small variant, below 50 bases | AnnotSV judges only structural variants. |
| An insertion without `DUPLICATED`, an inversion, or a single end of a rearrangement | AnnotSV has a class only for deletions and duplications. |
| On chrM, or on a contig that is not a chromosome | AnnotSV gives a deletion on chrM a class, but the rules are not for chrM. It leaves out the other contigs without a word. |

An insertion with `DUPLICATED` is a second copy of these bases, so AnnotSV gets it as a duplication of them.

A record of the tier `check` and a copy-number variant from read depth are given too. AnnotSV does not learn the tier, the genotype, or the symptoms of the patient, so its class is about the variant and not about the patient. Its option `-hpo` is not used, because it starts a web service, and because other users can read the arguments of a process.

## Missing annotations stop the Task

If a file of its annotations is missing, AnnotSV 3.5.11 gives every variant the class `NA` and ends without an error. So the Task fails if no variant has a class. It also needs the files for CHM13, although it works on GRCh38 here, so do not make the archive smaller.

## Offline

AnnotSV uses no network here, and a test runs the Task without one. AnnotSV writes into its directory of annotations. So each Task unpacks its own copy into its work directory, and removes it at the end.

## Resources

The [manual](https://github.com/lgmgeo/AnnotSV) names 10 GB of memory. The default is 16 GB. **The real annotations, an archive of 5.3 GB, have never been used here.** So the time for a sample, and the space that the unpacked annotations need, are not known.

## License

The program has the GPL 3.0. Its authors state no license for the annotations, which contain data of OMIM, DECIPHER, and others that have their own terms. So the science profile of the production pipeline has AnnotSV switched off until the laboratory has cleared this.

## Privacy

The files hold findings, and other users get no access to them. The messages of AnnotSV can hold a variant, so they stay in the work directory. The job log gets only a reason that names no variant.

## Test a checkout

Run `./dev check gwflow-ont-annotsv` from the repository root. The tests run the real AnnotSV with three invented genes and a few invented regions, in the format of its real annotations. See the repository's [contributor instructions](../../../AGENTS.md).
