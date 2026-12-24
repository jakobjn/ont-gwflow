# ont-gwflow

Clinical ONT pipeline as gwflow Task packages. Under construction on the `integration` branch.

## Try it

You need x86-64 Linux, Conda, curl, and Apptainer. Slurm is not needed.

```bash
./dev check
```

The first run creates the environment from [conda-linux-64.lock](conda-linux-64.lock) and builds
the image of the [example package](packages/tools/gwflow-ont-line-count). It then checks the package
layers and runs every test, including the example on local workers.

See [AGENTS.md](AGENTS.md) before you change or add a package.
