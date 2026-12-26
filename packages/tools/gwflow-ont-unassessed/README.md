# gwflow-ont-unassessed

Writes the [result](../../types/gwflow-ont-module-result) of each module that does not run. So every module has a document, and a reader learns what nobody looked at.

`unassessed_modules(sample=, modules=, after=, resources=, image=)` retains one document for each entry of `modules`, under the name of the module, and `versions` with the version of Python.

`after` is optional. **Pass a result that only a usable sample has**, such as its phased callset. The Task needs no file of the sample, so without `after` it also writes documents for a sample that a quality gate stops.

`UnassessedModule(loci, cause, reason)` is a module that does not run.

| `cause` | Use it if |
| --- | --- |
| `switched_off` | the science profile switches the module off, or the reference bundle lacks one of its files |
| `always` | no sample can be judged at these loci |

`gate_failed` is refused, because a module whose gate failed has run and writes its own document.

The Task runs only Python 3.12. The [example](example/workflow.py) is also its test.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

## Test a checkout

Run `./dev check gwflow-ont-unassessed` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
