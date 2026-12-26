"""Look for known variants and fusions of CYP21A2 with Parakit. The job carries this text behind that of `ModuleResult`.

Usage: parakit.py REQUEST, where REQUEST is a JSON object. It reads the staged files, and writes result.json, calls.tsv, and versions.json.
"""

import csv
import re
import statistics
import subprocess
import sys

sys.path.insert(0, "/opt/parakit")
from parakit import parakit_io, parakit_process, parakit_variants

# Parakit reports what three reads have. There is no option for this number.
MIN_READS = 3
LIMITATIONS = [
    "Parakit knows a variant of CYP21A2 only if the genomes of its graph have it, mostly in the pseudogene. It cannot find any other variant, not even most of those in its list "
    "from ClinVar of September 2024. The measurements have both numbers.",
    "Three reads are enough for a variant, however many reads do not have it. So compare the two numbers: few reads among many can be errors of the sequencing.",
    "A fusion also shows as known variants, because its reads have sequence of the pseudogene next to that of the gene.",
    "Parakit sees a fusion only in reads that go on to the end of the module, about 5,000 bases behind the gene. It misses a deletion of the whole gene that ends in the last "
    "2,500 bases of the module, in TNXB. Then the sample only has fewer modules.",
    "The numbers of modules are estimates for a sample with two copies of chromosome 6. They can be wrong by more than one, so nothing here judges them. Most people have four modules.",
    "A change from one module to the other before the gene, in C4A and C4B, leaves CYP21A2 whole. It is common, so the result only has the number of such places.",
    "The result does not say which variants are on the same chromosome. It says nothing about C4A, C4B, and TNXB, which are in the same region.",
    "Parakit's graph has the genomes of 41 public samples of the Human Pangenome Reference Consortium. For these samples, the result looks better than for a patient.",
]


def main():
    request = json.loads(sys.argv[1])
    known, fusions = (locus["name"] for locus in request["loci"])
    result = ModuleResult("parakit", request["sample"], request["loci"], LIMITATIONS)
    config = json.loads(Path("config.json").read_text())
    _, second, offset, _ = parakit_process.getRegionsFromConfig(config)
    offset += 1
    chromosome, start, end = request["gene"]
    if second[0] != chromosome or not second[1][0] <= start < end <= second[1][1]:
        raise SystemExit("The second module of the graph does not hold CYP21A2")
    graph = "-j", "config.json", "-n", "nodes.tsv"
    run("parakit", "map", "-j", "config.json", "-g", "graph.gfa", "-b", "sample.bam", "-o", "reads.gaf")
    run("parakit", "call", *graph, "-g", "graph.gfa", "-a", "clinvar.tsv", "-m", str(request["markers"]), "-r", "reads.gaf", "-o", "calls.tsv")

    nodes = parakit_io.readNodeInfo("nodes.tsv")
    parakit_io.updateNodesSucsWithGFA(nodes, "graph.gfa")
    reads = parakit_io.readGAF("reads.gaf", nodes)
    clinvar = {f"{row['id']}_{row['nuc.change']}_{row['prot.change']}": row for row in read_table("clinvar.tsv")}
    calls = read_table("calls.tsv")

    # Parakit succeeds without a single read, and its table is then the same as that of a sample without a variant. So count what it could see.
    places = reads_at_known_variants(nodes, reads, offset, request["markers"])
    variants = [describe_variant(call, clinvar[call["sig"]], chromosome) for call in calls if call["sig"] != "None"]
    hidden = sum(1 for count in places if count < MIN_READS)
    if variants or not hidden:
        result.assessed(known, variants)
    else:
        result.not_assessed(known, "gate_failed", f"At {hidden} of {len(places)} places of known variants, fewer than {MIN_READS} reads show the sequence of CYP21A2. "
                            "There are too few or too short reads, or the gene is missing.")
    spanning = reads_over_the_gene(nodes, reads, start - offset, end - offset)
    changes = [describe_fusion(call, nodes, offset, chromosome) for call in calls if call["fusion_start_node"] != "NA"]
    in_gene = [finding for finding in changes if replaces_gene(finding["details"], start, end)]
    if in_gene or spanning >= MIN_READS:
        result.assessed(fusions, in_gene)
    else:
        result.not_assessed(fusions, "gate_failed", f"{spanning} reads reach from before CYP21A2 to the end of its module, and Parakit needs {MIN_READS} to see a fusion.")

    lengths = [int(line.split("\t")[1]) for line in Path("reads.gaf").read_text().splitlines()]
    result.measure("reads", len(reads.path))
    result.measure("median_read_length", statistics.median_low(lengths) if lengths else None, None if lengths else "There is no read.")
    result.measure("known_variants_in_the_list", len(clinvar))
    result.measure("known_variants_that_can_be_found", len(places))
    result.measure("lowest_number_of_reads_at_a_known_variant", min(places))
    result.measure("reads_that_can_show_a_fusion", spanning)
    result.measure("changes_of_module_that_leave_the_gene_whole", len(changes) - len(in_gene))
    # Parakit stops with an error if it counts modules with too few reads.
    enough = spanning >= MIN_READS
    from_ends, from_depth = count_modules(graph) if enough else (None, None)
    reason = None if enough else "There are too few reads."
    result.measure("modules_from_reads_over_their_ends", from_ends, reason)
    result.measure("modules_from_the_depth", from_depth, reason)
    result.write("result.json")
    Path("versions.json").write_text(json.dumps({
        "parakit": "0.2.0",  # It has no option to print this.
        "graphaligner": re.search(r"\d+(\.\d+)+\w*", run("GraphAligner", "--version"))[0],
        "samtools": run("samtools", "--version").split()[1],
    }) + "\n")


def run(*command):
    """Run a command, and return what it prints."""
    finished = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(finished.stdout, flush=True)
    finished.check_returncode()
    return finished.stdout


def count_modules(graph):
    """Both estimates of Parakit for the number of modules on the two chromosomes together."""
    printed = run("parakit", "copy", *graph, "-r", "reads.gaf", "-o", "copies")
    from_ends, from_depth = re.findall(r"^cn\t(\S+)$", printed, flags=re.MULTILINE)
    return float(from_ends), float(from_depth)


def read_table(path):
    with open(path, newline="") as lines:
        return list(csv.DictReader(lines, delimiter="\t"))


def reads_at_known_variants(nodes, reads, offset, markers):
    """For each known variant in the graph, how many reads show the module of the gene there, with or without the variant. This is what `parakit call` counts."""
    found = parakit_variants.ConvertedVariants(markers)
    found.decomposePangenome(nodes)
    found.matchAnnotation("clinvar.tsv", offset)
    found.importReads(reads, nodes)
    return [len(variant.reads_ref | variant.reads_alt) for variant in found.variants.values() if variant.clinvar]


def reads_over_the_gene(nodes, reads, start, end):
    """How many reads can show a fusion at any place of the gene. Parakit wants some markers on both sides of the change."""
    used = []

    class Collector(parakit_variants.Fusions):
        def importSubread(self, markers, path, name, support_only=False):
            used.append((path[self.nmarkers], path[-self.nmarkers]))

    Collector().importReads(reads, nodes)
    distance, = (node["rpos_max"] - node["rpos_min"] for node in nodes.values() if node["class"] == "cyc_l")

    def place(name):
        """Where the marker is in the second module, which has the gene. A marker that only the first module has gets the same place there."""
        node = nodes[name]
        only_in_first = node["class"] == "c1" and node["rpos_min"] == node["rpos_max"]
        return node["rpos_max"] + (distance if only_in_first else 0)

    return sum(1 for first, last in used if place(first) <= start and place(last) >= end)


def describe_variant(call, known, chromosome):
    reads, others = (0 if call[name] == "NA" else len(call[name].split(",")) for name in ("reads_alt", "reads_ref"))
    change = f"{known['nuc.change']} ({known['prot.change']})"
    text = f"{reads} reads of CYP21A2 have {change}, and {others} reads do not. ClinVar: {known['clnsig']}."
    return ModuleResult.finding("known_variant", text, [(chromosome, int(known["start"]) - 1, int(known["end"]))], change=known["nuc.change"], protein_change=known["prot.change"],
                                clinvar_id=known["id"], classification=known["clnsig"], reads=reads, other_reads=others)


def describe_fusion(call, nodes, offset, chromosome):
    """Parakit gives the mean of places in both modules. The markers on the two sides of the change say more."""
    before, after = nodes[call["fusion_start_node"]], nodes[call["node"]]
    if call["copy"] == "c1":
        left, right, order = before["rpos_min"], after["rpos_max"], "from the module of CYP21A1P to that of CYP21A2"
    else:
        left, right, order = after["rpos_min"], before["rpos_max"], "from the module of CYP21A2 to that of CYP21A1P"
    left, right = left + offset, right + offset
    text = f"{call['supp_reads']} reads change {order}. The change is at {chromosome}:{left} in the first module, and at {chromosome}:{right} in the second."
    return ModuleResult.finding("fusion", text, [(chromosome, left - 1, right)], starts_as_pseudogene=call["copy"] == "c1", first_module=left, second_module=right,
                                reads=int(call["supp_reads"]))


def replaces_gene(fusion, start, end):
    """Whether the changed copy lacks some of the gene: the change is behind its start, or a copy that starts with the gene's module leaves it before its end."""
    return fusion["second_module"] > start if fusion["starts_as_pseudogene"] else fusion["second_module"] < end


main()
