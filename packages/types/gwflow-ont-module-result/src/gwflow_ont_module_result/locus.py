import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass

NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


@dataclass(frozen=True)
class Locus:
    """One thing that a module judges: a place in the genome, or one question about it, such as the number of copies of a gene.

    `title` is what a reader sees. `genes` names every gene that the judgment is about, and `regions` holds (chromosome, start, end), as in BED.
    """

    name: str
    title: str
    genes: Sequence[str] = ()
    regions: Sequence[tuple[str, int, int]] = ()

    def __post_init__(self):
        if not NAME.fullmatch(self.name) or not self.title:
            raise ValueError(f"A locus needs a title, and a name of letters, digits, and _.-, not {self.name!r}")
        for chromosome, start, end in self.regions:
            if not chromosome or not 0 <= start < end:
                raise ValueError(f"The locus {self.name} has an empty region, or one outside of a chromosome: {chromosome}:{start}-{end}")

    def record(self):
        """The locus as the document has it."""
        regions = [dict(zip(("chromosome", "start", "end"), region, strict=True)) for region in self.regions]
        return asdict(self) | {"genes": [*self.genes], "regions": regions}
