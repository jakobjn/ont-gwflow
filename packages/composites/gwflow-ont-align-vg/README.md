# gwflow-ont-align-vg

`align_vg` is alignment arm A1. It aligns one sample to a pangenome graph and exposes an ordinary BAM file with positions on GRCh38.
[gwflow-ont-vg-giraffe](../../tools/gwflow-ont-vg-giraffe) describes the graph, the alignment, and their limits, with vg 1.79.0.

| Child | Task | Work |
| --- | --- | --- |
| `count` | `kmc_count` | Counts the k-mers of all runs |
| `sample` | `vg_haplotypes` | Samples the haplotypes that fit the sample best into a graph of its own |
| `map` | `giraffe_surject` | Maps the reads to that graph and surjects them to GRCh38 |

```python
alignment = gwf.task(
    align_vg(
        reads=SampleReads("S1", {"R1": intake.outputs["reads"]}),
        graph=IndexedGraph(gbz, haplotype_index, fai),
        parameters=SamplingParameters(num_haplotypes=16),
        resources=site["resources"],  # {"count": {"cores": 8, "memory": "40g", ...}, "sample": {...}, "map": {...}}
    ),
    alias="align", key="S1.A1",
)
AlignedSample("S1.A1", bam=alignment.outputs["bam"], bai=alignment.outputs["bai"])
```

The reads and the outputs `bam`, `bai`, and `versions` are the same as those of `minimap2_align`, so a caller takes either alignment.
`versions` states the tools of `map`. `count_versions` and `sample_versions` state those of the other two.

- `graph` holds files of the reference bundle. `vg_index` makes the haplotype index once for each graph.
- `resources` holds `cores`, `memory`, and `walltime` for each of the three children, as a site profile gives them. `count` also needs
  `kmc_memory`. A missing or unknown child is an error.
- `images` optionally names a local image for a child. All three use the image of gwflow-ont-vg-giraffe.

The k-mer counts and the sampled graph are not exposed, so `gwflow clean align__S1.A1 --delete` deletes them once the alignment is finished. If
the parameters then change, counting runs again.

The [example](example/workflow.py) loads [profile.toml](example/profile.toml). Copy the graph and the reads of the
[example of the tool package](../../tools/gwflow-ont-vg-giraffe/example) beside it.

**Tested** with the real tools on that synthetic example. The arm has not been run on a human graph or on real reads.

## Test a checkout

Run `./dev check gwflow-ont-align-vg` from the repository root. It installs this package,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
