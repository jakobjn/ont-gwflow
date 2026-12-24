from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """The target has two processes, because samtools decodes uCRAM. The walltime leaves a margin: 100 gigabases take an
    estimated 15 to 45 minutes, which was not measured on a full-size file."""

    memory: str = "2g"
    walltime: str = "06:00:00"
