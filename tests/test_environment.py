"""Several worktrees share one Conda environment and keep their own packages."""


def output(result):
    assert result.returncode == 0, result.stdout
    return result.stdout


def test_the_locked_versions(clone):
    copy = clone()
    output(copy.dev("install"))
    versions = "import sys; from importlib.metadata import version as v; print(sys.version_info[:2], v('gwf'), v('gwflow'))"
    assert output(copy.run(".env/bin/python", "-c", versions)) == "(3, 12) 3.0.0 1.2.0\n"
    assert output(copy.run(".env/bin/gwflow", "--version")) == "gwflow, version 1.2.0\n"


def test_worktrees_do_not_replace_each_others_packages(clone):
    name, module = "gwflow-ont-records", "gwflow_ont_records"
    show = f"import {module} as m, sys; print(getattr(m, 'ORIGIN', None), sys.base_prefix)"
    copies = [clone("one"), clone("two")]
    for copy in copies:
        output(copy.dev("new", "types", name))
        source = copy.path / f"packages/types/{name}/src/{module}/__init__.py"
        source.write_text(f"ORIGIN = {copy.path.name!r}\n")
        output(copy.dev("install"))
    seen = [output(copy.run(".env/bin/python", "-c", show)).split() for copy in copies]
    assert [origin for origin, _ in seen] == ["one", "two"]
    assert seen[0][1] == seen[1][1], "Both should share one Conda environment"

    # An edit reaches the environment with the next install, and a deleted package leaves it.
    source.write_text("ORIGIN = 'edited'\n")
    output(copy.dev("install"))
    assert output(copy.run(".env/bin/python", "-c", show)).split()[0] == "edited"
    source.parents[2].rename(copy.path / "elsewhere")
    output(copy.dev("install"))
    assert "ModuleNotFoundError" in copy.run(".env/bin/python", "-c", show).stdout


def test_a_local_gwflow_replaces_the_locked_one_in_one_worktree(clone, tmp_path):
    source = tmp_path / "gwflow-source"
    (source / "src/gwflow").mkdir(parents=True)
    (source / "pyproject.toml").write_text(
        '[build-system]\nrequires = ["setuptools"]\nbuild-backend = "setuptools.build_meta"\n'
        '[project]\nname = "gwflow"\nversion = "1.2.0"\n')
    (source / "src/gwflow/__init__.py").touch()
    (source / "src/gwflow/cli.py").write_text("def console_main():\n    print('local gwflow')\n")
    changed, untouched = clone("changed"), clone("untouched")
    assert str(source) in output(changed.dev("gwflow", source))
    assert output(changed.run(".env/bin/gwflow")) == "local gwflow\n"
    # Every later install says which gwflow the results come from.
    assert str(source) in output(changed.dev("install"))
    assert sorted(path.name for path in source.iterdir()) == ["pyproject.toml", "src"]
    assert "1.2.0 from the lock" in output(untouched.dev("install"))
    assert output(untouched.run(".env/bin/gwflow", "--version")) == "gwflow, version 1.2.0\n"
