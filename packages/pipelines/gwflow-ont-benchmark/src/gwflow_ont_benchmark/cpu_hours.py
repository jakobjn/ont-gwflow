"""What each alignment arm of a campaign cost, from the accounting of Slurm. Only Slurm knows this, and only after the jobs have ended."""

import json
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass

from .tasks import UNLIMITED

FIELDS = "JobIDRaw", "JobName%1024", "State", "CPUTimeRAW", "TotalCPU", "WorkDir"
LIMITATIONS = [
    "The CPU hours are those of the steps that production has: the alignment, the callers, the second look, and the phase. The two gates, the intake, the annotation, and the modules are "
    "the same for every arm, and are not here. Neither is what it takes to build the graphs and indexes, once for each release of the reference.",
    "Slurm counts what a job reserved: its cores times its hours. This includes the time in which a program did not use all of them. The used hours can be too low, because Slurm may miss "
    "programs that were stopped.",
    "The hours depend on the cores that the site profile gives each step, on the machines, and on what else ran there. Compare arms only if they ran on the same partition.",
]


class CpuHoursError(ValueError):
    """The reason why the CPU hours of a campaign cannot be added up."""


@dataclass(frozen=True)
class Record:
    """One time that Slurm started a job. A job that it started again has several."""
    state: str
    reserved: float
    used: float
    directory: str


def cpu_hours(genomes, arms, since):
    """The CPU hours of the campaign in this directory, for each genome and arm."""
    jobs = campaign_jobs({f"{genome}.{arm}": (genome, arm) for genome in genomes for arm in arms})
    records = accounting(since)
    current = {submission for submissions in jobs.values() for submission in submissions.values()}
    # Another campaign has jobs with the same names, but it has another directory.
    directories = {record.directory for submission in current for record in records[submission]}
    by_job = defaultdict(list)
    for name, found in records.items():
        by_job[public(name)] += [record for record in found if record.directory in directories]

    rows = []
    for (genome, arm, steps), submissions in jobs.items():
        sums = Counter()
        for job, submission in submissions.items():
            done = [record for record in records[submission] if record.state == "COMPLETED"]
            if len(done) != 1:
                raise CpuHoursError(f"Slurm has no finished job for {job}, which gwflow submitted as {submission}. Does it start after the date of --since? Slurm also needs a "
                                    "moment after the end of a job, and removes old records.")
            lost = [record for record in by_job[job] if record is not done[0]]
            sums.update(jobs=1, reserved=done[0].reserved, used=done[0].used, lost_jobs=len(lost), lost=sum(record.reserved for record in lost))
        rows.append({"genome": genome, "arm": arm, "steps": steps, **{name: round(sums[name], 3) for name in ("jobs", "reserved", "used", "lost_jobs", "lost")}})
    return {"schema_version": 1, "rows": rows, "limitations": LIMITATIONS}


def campaign_jobs(keys):
    """The current submission of every job that counts, by genome, arm, and steps. `keys` has the genome and the arm of each Instance key."""
    jobs = {(*place, steps): {} for place in keys.values() for steps in ("alignment", "calling")}
    status = json.loads(called("gwflow", "status", "--json", "--details"))
    only_here = {f"{caller}_unlimited" for caller in UNLIMITED}
    unfinished = []
    for task in status["tasks"]:
        stage, _, key = task["name"].partition("/")[0].partition("__")
        # The key of a scorer also has the name of its callset.
        if key not in keys or stage in only_here:
            continue
        if task["next_action"] != "reuse":
            unfinished.append(task["name"])
        jobs[(*keys[key], "alignment" if stage == "align" else "calling")] |= {job["name"]: job["submission_name"] for job in task["jobs"]}
    if unfinished:
        raise CpuHoursError(f"{', '.join(unfinished)} {'has' if len(unfinished) == 1 else 'have'} not finished")
    return jobs


def accounting(since):
    """The records of all jobs of this user, by the name under which gwflow submitted them."""
    # With --allocations, Slurm gives no used time. Without it, every job also has a line for each of its steps, whose time is in that of the job.
    lines = called("sacct", "--duplicates", "--local", "--noheader", "--parsable2", f"--starttime={since}", f"--format={','.join(FIELDS)}").splitlines()
    records = defaultdict(list)
    for line in lines:
        number, name, state, reserved, used, directory = line.split("|", len(FIELDS) - 1)
        if "." not in number:
            records[name].append(Record(state.partition(" ")[0], int(reserved) / 3600, hours(used), directory))
    return records


def hours(text):
    """The hours of a time such as 1-02:30:00, 02:30:00, or 30:00.123."""
    days, _, clock = text.rpartition("-")
    seconds = 0.0
    for part in clock.split(":"):
        seconds = 60 * seconds + float(part)
    return 24 * int(days or 0) + seconds / 3600


def public(submission):
    """The name of a job without the attempt and the submission of gwflow."""
    return submission.rsplit("__", 2)[0]


def called(*command):
    try:
        return subprocess.run(command, check=True, capture_output=True, text=True).stdout
    except FileNotFoundError as error:
        raise CpuHoursError(f"There is no command {command[0]} here. Run this where you submit jobs.") from error
    except subprocess.CalledProcessError as error:
        raise CpuHoursError(f"{command[0]} failed: {error.stderr.strip()}") from error
