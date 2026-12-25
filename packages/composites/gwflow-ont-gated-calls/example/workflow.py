import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters
from gwflow_ont_gated_calls import CallerParameters, CallReferences, GateParameters, gated_calls
from gwflow_ont_longcalld import CallParameters, Reference
from gwflow_ont_samples import AlignedSample
from gwflow_ont_sv_evidence import SvParameters, SvReferences

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
fasta, fai, par_regions = "genome.fa", "genome.fa.fai", "par.bed"
gwf = Workflow()
gwf.task(
    gated_calls(
        sample="S1",
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        references=CallReferences(
            deepvariant=CallingReference(fasta, fai, {"chr1": 30000, "chr2": 30000, "chrX": 30000, "chrY": 30000}, par_regions),
            longcalld=Reference(fasta, fai),
            sv=SvReferences(fasta, fai, tandem_repeats="repeats.bed", graph="graph.gfa", par_regions=par_regions),
            cnv=CnvReferences(fasta, fai, par_regions=par_regions),
        ),
        callers=CallerParameters(
            deepvariant=DeepVariantParameters(**profile["deepvariant"]),
            longcalld=CallParameters(**profile["longcalld"]),
            sv=SvParameters.from_profile(profile["sv"]),
            cnv=CnvParameters.from_profile(profile["cnv"]),
        ),
        parameters=GateParameters(**profile["gate"]),
        resources=profile["resources"],
        images=profile.get("images"),
    ),
    alias="calls",
    key="S1.A3",
    result_dir="S1/A3",
)
