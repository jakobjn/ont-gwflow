"""The rules that keep the GitHub workflows safe, and keep one check in charge of a merge."""

import re

import pytest
from workspace import ROOT

FILES = {path.relative_to(ROOT).as_posix(): path.read_text() for path in sorted(ROOT.glob(".github/**/*.y*ml"))}
CI = ".github/workflows/ci.yml"


def test_the_required_check_waits_for_every_other_job_whatever_its_result():
    jobs = FILES[CI].partition("\njobs:\n")[2]
    names = set(re.findall(r"(?m)^  ([\w-]+):$", jobs))
    check = re.search(r"(?ms)^  gwflow-ci:\n(.*?)(?=^  \S|\Z)", jobs)[1]
    assert "\n    if: always()\n" in f"\n{check}"
    assert set(re.search(r"needs: \[(.*)\]", check)[1].split(", ")) == names - {"gwflow-ci"}
    assert "continue-on-error" not in jobs


@pytest.mark.parametrize("name", FILES)
def test_every_action_is_pinned_by_commit(name):
    for action in re.findall(r"\buses:\s*(\S+)", FILES[name]):
        assert action.startswith("./") or re.search(r"@[0-9a-f]{40}$", action), action


@pytest.mark.parametrize("name", FILES)
def test_pull_requests_get_no_secrets_no_write_access_and_no_path_filter(name):
    assert "pull_request_target" not in FILES[name]
    if "pull_request" in FILES[name]:
        assert "\npermissions:\n  contents: read\n" in FILES[name]
        assert not re.search(r"\bsecrets\b|:\s*write|\bpaths(-ignore)?:", FILES[name])
