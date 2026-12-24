# gwflow-ont-quality-gate

Judges the metrics of a sample by the rules of a pipeline, and stops the sample if it is unusable. Python 3.12.

| Name | What it does |
| --- | --- |
| `quality_verdict(sample=, gate=, metrics=, rules=, stated=, not_assessed=, resources=, image=)` | Retains the verdict. This Task succeeds whatever the outcome. |
| `quality_gate(verdict=, resources=, image=)` | Fails with `QUALITY STOP` if the verdict says stop |
| `Rule` | How one metric is judged, and what to do if it does not pass |
| `StatedValues` | What the referral states, for the rules that compare with it |

## Build a gate

Two Tasks are needed, because a failed Task retains nothing. Put both in one Composite Task, together with the Tasks whose results they
judge. A Task that reads an output of the composite waits for all its children, so it never runs after a stop. Other samples are not
affected. If a Task reads an output of a child directly, it does not wait for the gate. gwflow allows that only within the composite.

```python
verdict = composite.task(quality_verdict(sample="S1", gate="alignment", metrics=[...], rules={...}), alias="verdict")
composite.task(quality_gate(verdict=verdict.outputs["verdict"]), alias="gate")
composite.retain("verdict", source=verdict.outputs["verdict"])
```

[gwflow-ont-gated-alignment](../../composites/gwflow-ont-gated-alignment) is a complete example.

## Rules

`metrics` are [QC metrics documents](../../types/gwflow-ont-samples/README.md#qc-metrics). Each metric may occur once in all of them.
`rules` has one rule for each metric to judge. The verdict lists the other metrics as information.

| Rule | Meaning |
| --- | --- |
| `stop_below`, `flag_below`, `flag_above`, `stop_above` | The limits of a number. A value on a limit passes. |
| `expected` and `otherwise` | The accepted texts, and whether another text is a `flag` or a `stop` |
| `stated` and `otherwise` | The same, but the accepted text is a value from `StatedValues` |
| `stop_unless_passed` | The name of another metric. A flag becomes a stop unless the check of that metric passed. |
| `action` | What people should do if the check does not pass |
| `provisional` | Marks a check that depends on a value without validation |

A command line never shows the values in `StatedValues`, because every user of a compute node can read the arguments of its processes.
A Logical input carries them to the job in a file. It has the stated values as its identity, so another change in the
manifest does not judge a sample again. But gwflow refuses a file that changes **while** the Task runs. If someone writes the manifest during those
seconds, the verdict Task fails and has to be run again.

## Outcomes

| Outcome | A check | The verdict |
| --- | --- | --- |
| `pass` | The value is accepted. | Every check passed. |
| `flag` | Someone has to look at it, but the sample continues. | No check says stop, and at least one is a flag or was not assessed. |
| `not_assessed` | There is no value. The reason says why. | Not used |
| `stop` | The sample must not continue. | At least one check says stop. |

So a check that could not run never looks like a pass. A rule needs either a value, or a reason why there is none: from the Task that
tried to measure it, or in `not_assessed` if no Task could be planned. Otherwise, the verdict Task fails. It also fails for a metric that
occurs twice, or that is not a finite number. The gate passes only a verdict that it can read and that agrees with its own checks. These
technical failures never contain the words `QUALITY STOP`.

See the [format of the verdict](../../types/gwflow-ont-samples/README.md#verdict).

## Privacy

A verdict can hold findings, such as a karyotype, and what the referral states.

- **Files.** Other users can never read the verdict. The umask of the operator decides whether the group can.
- **Job logs.** They follow the umask too, so other users can often read them. A message names each check with its outcome and its action, and shows
  the value and the limits of numbers only. For texts and for every reason, it points to the verdict. So the action of a rule must not
  hold anything about the sample. If a number would reveal a finding, such as the copies of chrY, do not write a rule for it.
- **Command lines.** They show the rules, but not the values in `StatedValues`.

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
