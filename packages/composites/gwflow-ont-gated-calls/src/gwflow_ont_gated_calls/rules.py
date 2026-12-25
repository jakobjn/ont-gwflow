"""What the gate after the callers asks of each metric, and what people should do if a sample does not pass."""

from gwflow_ont_quality_gate import Rule

# Every verdict states these. They are no checks, because they are the same for all samples.
LIMITATIONS = (
    "The gate after the variant calling has no limit for the callable fraction, for a low number of SNVs, or for the numbers of insertions, deletions, "
    "structural, mosaic, and copy-number variants. All of them change with the depth of the sample, and this version of the pipeline sets no depth. "
    "So a callset that lacks many variants can pass. The verdict shows the values.",
    "The gate after the variant calling cannot rule out DNA of another person. The check of the contamination after the alignment looks for that.",
    "The check of chrX compares one copy with more than one. It cannot tell two copies from three, and it says nothing about chrY.",
)


def call_rules(parameters):
    """The rules by metric. A check is provisional if it uses a value that is.

    A stop needs a value that no usable human genome has, whatever the depth, the ancestry, or the parents. Everything else is a flag at most.
    """
    def provisional(*names):
        return any(name in parameters.provisional for name in names)

    return {
        "snvs": Rule(
            stop_below=1, flag_above=parameters.flag_many_snvs, stop_above=parameters.stop_many_snvs,
            provisional=provisional("flag_many_snvs", "stop_many_snvs"),
            action="After a stop, use no callset of this sample: DeepVariant found no SNV at all, or far more than any person has, which are errors. "
                   "After a flag, look at the contamination in the verdict on the alignment. DNA of another person, three sets of chromosomes, and false "
                   "calls all raise the number. The ancestry changes it too, and it is highest for African ancestry.",
        ),
        "ti_tv_ratio": Rule(
            stop_below=parameters.stop_low_ti_tv, flag_below=parameters.flag_low_ti_tv,
            flag_above=parameters.flag_high_ti_tv, stop_above=parameters.stop_high_ti_tv,
            provisional=provisional("stop_low_ti_tv", "flag_low_ti_tv", "flag_high_ti_tv", "stop_high_ti_tv", "min_snvs_for_ratios"),
            action="After a stop, use no callset of this sample. After a flag, compare a reported SNV with the reads. Errors at random lower this ratio, "
                   "and damaged DNA can raise it. Ancestry and related parents hardly change it.",
        ),
        "het_hom_ratio": Rule(
            flag_below=parameters.flag_low_het_hom, flag_above=parameters.flag_high_het_hom,
            provisional=provisional("flag_low_het_hom", "flag_high_het_hom", "min_snvs_for_ratios"),
            action="This is no error by itself. A low ratio is normal for a child of related parents, and in some ancestries. Few reads lower it too, because "
                   "one of two alleles is then missed. A high ratio can come from DNA of another person, from three sets of chromosomes, or from "
                   "parents of different ancestry. Look at the contamination and the depth in the verdict on the alignment.",
        ),
        "chrx_difference_from_karyotype": Rule(
            flag_above=parameters.flag_chrx_difference, provisional=provisional("flag_chrx_difference", "min_snvs_for_ratios"),
            action="Compare chrx_relative_heterozygosity in this verdict with karyotype.json. A value near 0 fits one copy of chrX, and one near 1 fits two "
                   "or more. Two copies that are alike also give a low value, as in a child of related parents. Cells with different karyotypes and DNA of "
                   "another person change it too. Confirm the copies of chrX with another method before a variant on chrX or chrY is reported.",
        ),
    }
