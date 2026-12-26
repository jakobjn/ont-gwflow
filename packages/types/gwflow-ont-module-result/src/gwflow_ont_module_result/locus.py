import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field

NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
CLASSES = "small", "structural", "copy_number"


@dataclass(frozen=True)
class Locus:
    """One thing that a module judges: a place in the genome, or one question about it, such as the number of copies of a gene.

    `title` is what a reader sees. `genes` names every gene that the judgment is about, and `regions` holds (chromosome, start, end), as in BED.
    `decides` names the classes of variants, from CLASSES, about which the module has the last word in these regions. It has no default, so that every module says it: an empty list
    means that the module only adds information.
    """

    name: str
    title: str
    genes: Sequence[str] = ()
    regions: Sequence[tuple[str, int, int]] = ()
    decides: Sequence[str] = field(kw_only=True)

    def __post_init__(self):
        if not NAME.fullmatch(self.name) or not self.title:
            raise ValueError(f"A locus needs a title, and a name of letters, digits, and _.-, not {self.name!r}")
        if isinstance(self.decides, str) or not {*self.decides} <= {*CLASSES}:
            raise ValueError(f"decides of the locus {self.name} must be a list with some of {', '.join(CLASSES)}, not {self.decides!r}")
        for chromosome, start, end in self.regions:
            if not chromosome or not 0 <= start < end:
                raise ValueError(f"The locus {self.name} has an empty region, or one outside of a chromosome: {chromosome}:{start}-{end}")

    def record(self):
        """The locus as the document has it."""
        regions = [dict(zip(("chromosome", "start", "end"), region, strict=True)) for region in self.regions]
        return asdict(self) | {"genes": [*self.genes], "regions": regions, "decides": [*self.decides]}
