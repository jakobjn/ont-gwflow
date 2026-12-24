"""Write the synthetic reads of this example again. Run it with the image of this package as its only argument.

    PYTHONPATH=tests .env/bin/python packages/tools/gwflow-ont-read-intake/example/make_reads.py IMAGE
"""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import synthetic_reads as synthetic
from gwflow_ont_read_intake import ReadSet, inspect, samtools_command

HERE = Path(__file__).resolve().parent
RUN = synthetic.run_id("example")
GROUP = synthetic.read_group(RUN)
QUALITIES = 14.5, 8.5, 9.0, 21.25, 7.0
READS = [synthetic.with_quality(read, quality) for read, quality in zip(synthetic.make_reads("example", 5, GROUP), QUALITIES)]
samtools = samtools_command(sys.argv[1])

# The same five reads as two uBAM files, and in another order as one uCRAM file.
contents = {
    "reads_1.bam": synthetic.ubam(READS[:3], GROUP),
    "reads_2.bam": synthetic.ubam(READS[3:], GROUP),
    "reads.cram": subprocess.run([*samtools, "view", "--cram", "--no-PG", "-"], input=synthetic.ubam(READS[::-1], GROUP),
                                 stdout=subprocess.PIPE, check=True).stdout,
}


def write_run(name, files):
    entries, found = [], ReadSet()
    for file in files:
        (HERE / file).write_bytes(contents[file])
        entry = {"format": "uCRAM" if file.endswith(".cram") else "uBAM", "sha256": hashlib.sha256(contents[file]).hexdigest()}
        inspection = inspect(HERE / file, **entry, names=lambda name: None, samtools=samtools)
        assert not inspection.problems, inspection.problems
        entries.append({"path": file} | entry)
        found += inspection.records
    run = {"key": "R1", "run_id": RUN, "sequencer_software": "MinKNOW 25.09.16", "basecall_model": synthetic.MODEL,
           "modified_base_model": synthetic.MODIFIED, "files": entries, "records": found.identity()}
    (HERE / name).write_text(json.dumps(run, indent=2) + "\n")


write_run("run.json", ["reads_1.bam", "reads_2.bam"])
write_run("run_as_ucram.json", ["reads.cram"])
write_run("run_without_second_file.json", ["reads_1.bam"])
