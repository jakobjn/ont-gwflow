"""What the gate after the alignment asks of each metric, and what people should do if a sample does not pass."""

from gwflow_ont_quality_gate import Rule

NORMAL_KARYOTYPES = "46,XX", "46,XY"
# Every verdict states these. They are no checks, because they are the same for all samples.
LIMITATIONS = (
    "This version of the pipeline does not verify the identity of the sample. A swapped sample can pass, so confirm the identity in another way.",
    "This version of the pipeline sets no minimum depth, so a sample with a low mean depth can pass.",
    "The karyotype counts the chromosomes in the reads. It is neither the stated sex of the person nor a test for a gene. An unclear number stays unclear, and is never "
    "replaced by the nearest normal one. A change of less than about a quarter of a chromosome is not visible here.",
)


def alignment_rules(parameters):
    """The rules by metric. A check is provisional if it uses a value that is."""
    def provisional(*names):
        return any(name in parameters.provisional for name in names)

    return {
        "aligned_reads": Rule(
            stop_below=1,
            action="No read aligned. Check that the delivery holds reads of this sample, and sequence it again.",
        ),
        "missing_reads": Rule(
            stop_below=0, stop_above=0,
            action="The alignment does not hold the same number of reads as the intake. Do not use it, and report a fault of the pipeline.",
        ),
        "read_n50": Rule(
            stop_below=parameters.min_read_n50, provisional=provisional("min_read_n50"),
            action="The reads are too short to call variants reliably. Extract the DNA again, or ask for a new specimen.",
        ),
        "contamination": Rule(
            flag_above=parameters.flag_contamination, stop_above=parameters.stop_contamination,
            provisional=provisional("flag_contamination", "stop_contamination"),
            action="After a stop, extract the DNA again from the original specimen. After a flag, confirm variants with a low allele fraction.",
        ),
        "karyotype": Rule(
            expected=NORMAL_KARYOTYPES, otherwise="flag",
            provisional=provisional("min_karyotype_depth", "max_copy_deviation", "karyotype_bin_size", "karyotype_bin_quantile", "min_depth_mapping_quality"),
            action="Read karyotype.json. A change can be real, or belong to some of the cells only. Confirm it with another method before it is reported.",
        ),
    }
