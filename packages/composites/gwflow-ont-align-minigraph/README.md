# gwflow-ont-align-minigraph

The minigraph arm (A2) of the alignment benchmark, as one Composite Task. It connects two Tasks of
[gwflow-ont-minigraph](../../tools/gwflow-ont-minigraph), which describes the files, the metrics, and what was tested.

| Child | What it does |
| --- | --- |
| `align` | Aligns the runs of a sample to an SV graph with minigraph 0.21 |
| `project` | Projects that alignment to GRCh38 with vg 1.79.0. This is a pilot. |

`align_minigraph` takes `SampleReads`, an `SvGraph`, and `ArmParameters(preset, projection)`. With `projection=False` it has no `project`
child, and the graph needs neither its index nor `fai`. Switching the pilot on or off keeps the graph alignment.

| Output | With `projection=True` | With `projection=False` |
| --- | --- | --- |
| `gaf`, `metrics`: the graph alignment, and how the reads align | yes | yes |
| `bam`, `bai`: the files of an `AlignedSample` | yes | no |
| `versions` of the aligner | yes | yes |
| `projection_metrics`, `projection_versions` | yes | no |

`gaf` names the segments of the graph, and has the options that the documentation of SVPG gives for minigraph (`-cx lr --vc`). So a caller
of SVs on the graph can use it, also without the projection. This package calls no variants.

`resources` holds the cores, memory, and walltime of each child, and `images` can name a local image for each. Any other name is an
error. The resources of `project` may stay in a site profile while the pilot is off.

The [example](example/workflow.py) also makes the index of its tiny graph. [profile.toml](example/profile.toml) has the switch. The files are
those of the tool package's example.

## Test a checkout

Run `./dev check gwflow-ont-align-minigraph` from the repository root. It installs this package and builds the image of the tool package,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
