# gwflow-ont-quality-gate

Judges the metrics of a sample by the rules of a pipeline, and stops the sample if it is unusable. Python 3.12.

| Name | What it does |
| --- | --- |
| `quality_verdict(sample=, gate=, metrics=, rules=, not_measured=, limitations=, resources=, image=)` | Retains the verdict. This Task succeeds whatever the outcome. |
| `quality_gate(verdict=, private=, resources=, image=)` | Fails with `QUALITY STOP` if the verdict says stop |
| `Rule` | How one metric is judged, and what to do if it does not pass |

## Build a gate

Two Tasks are needed, because a failed Task retains nothing. Put both in one Composite Task, together with the Tasks whose results they
judge. A Task that reads an output of the composite waits for all its children, so it never runs after a stop. Other samples are not
affected. If a Task reads an output of a child directly, it does not wait for the gate. gwflow allows that only within the composite.

```python
verdict = composite.task(quality_verdict(sample="S1", gate="alignment", metrics=[...], rules={...}), alias="verdict")
composite.task(quality_gate(verdict=verdict.outputs["verdict"]), alias="gate")
composite.retain("verdict", source=verdict.outputs["verdict"])
```

[gwflow-ont-gated-alignment](../../composites/gwflow-ont-gated-alignment) and [gwflow-ont-gated-calls](../../composites/gwflow-ont-gated-calls) are complete examples.

## Rules

`metrics` are [QC metrics documents](../../types/gwflow-ont-samples/README.md#qc-metrics). Each metric may occur once in all of them.
`rules` has one rule for each metric to judge. The verdict lists the other metrics as information, and they change no outcome.
`not_measured` gives a reason for each metric that no Task could be planned for. If the metric has a rule, its check is not assessed.

| Rule | Meaning |
| --- | --- |
| `stop_below`, `flag_below`, `flag_above`, `stop_above` | The limits of a number. A value on a limit passes. |
| `expected` and `otherwise` | The accepted texts, and whether another text is a `flag` or a `stop` |
| `action` | What people should do if the check does not pass |
| `provisional` | Marks a check that depends on a value without validation |

`limitations` are sentences about what the gate never checks, whatever the sample. The verdict states them outside its checks, and they change no outcome.

## Outcomes

| Outcome | A check | The verdict |
| --- | --- | --- |
| `pass` | The value is accepted. | Every check passed. |
| `flag` | Someone has to look at it, but the sample continues. | No check says stop, and at least one is a flag or was not assessed. |
| `not_assessed` | There is no value. The reason says why. | Not used |
| `stop` | The sample must not continue. | At least one check says stop. |

So a check that could not run never looks like a pass. A rule needs either a value, or a reason why there is none: from the Task that
tried to measure it, or in `not_measured`. Otherwise, the verdict Task fails. It also fails for a metric that
occurs twice, or that is not a finite number. The gate passes only a verdict that it can read and that agrees with its own checks. These
technical failures never contain the words `QUALITY STOP`.

See the [format of the verdict](../../types/gwflow-ont-samples/README.md#verdict).

## Privacy

A verdict can hold findings, such as a karyotype.

- **Files.** Other users can never read the verdict. The umask of the operator decides whether the group can.
- **Job logs.** They follow the umask too, so other users can often read them. A message names each check with its outcome and its action, and shows
  the value and the limits of numbers only. For texts and for every reason, it points to the verdict. So the action of a rule must not
  hold anything about the sample.
- **A private gate.** If a number or a flag reveals something about the person, such as how related the parents are, or that the karyotype is
  not a normal one, use `private=True`. The job log then names no check. It is the same after a pass and after a flag, and points to the verdict.
  The gates of the production pipeline are private.
- **Command lines.** They show the rules and the limitations, but no value of the sample.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) judges two metrics documents by the limits in [profile.toml](example/profile.toml). With a higher limit for
the depth, the gate fails. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-quality-gate` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-quality-gate/images/runtime/envs/runtime
```
