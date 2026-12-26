"""Run the commands of the two Tasks on an invented sample, in the image and with the files that gwflow would stage."""

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from functools import cached_property
from html.parser import HTMLParser
from pathlib import Path

import review_files
from gwflow_ont_clinical_report import Alignment, Genome, PageLimits, Release, ReportParameters, ReviewParameters, SignedReview, clinical_report, review_bundle
from gwflow_ont_samples import Run
from in_image import in_image

RELEASE = Release(pipeline="1.2.0", science_profile=20, reference_bundle="GRCh38_test")
RUNS = [Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2", ())]
SIGNATURES = [{"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""}, {"name": "Bo Sample", "staff_id": "BS2", "signed_on": "2026-12-21", "comment": "Compared with the referral."}]
PLACES = [("chr20", 100_123, "G"), ("chr2", 50_200, "A"), ("chr1", 400_000), ("chr1", 1_300_000), ("chr22", 120_500), ("chr9", 280_100), ("chr1", 850_000), ("chrX", 150_000)]


class Page(HTMLParser):
    """The text of each section, the rows of the tables, and the tags."""

    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.text, self.tags, self.title, self.sections, self.rows, self.links = text, [], "", {}, [], {}
        self._open, self._section, self._words = [], None, []
        self.feed(text)
        self.close()

    def handle_starttag(self, tag, attributes):
        attributes = dict(attributes)
        self.tags.append((tag, attributes))
        if tag not in ("meta", "br", "img"):
            self._open.append(tag)
        if tag == "section":
            self._words = []
        if tag == "tr":
            self.rows.append([])
        if tag in ("td", "th"):
            self.rows[-1].append("")

    def handle_endtag(self, tag):
        if tag == "section":
            text = " ".join(" ".join(self._words).split())
            self.sections[self._section] = text
            self._section = None
        self._open.pop()

    def handle_data(self, data):
        if self._open and self._open[-1] == "title":
            self.title += data
        if "section" in self._open:
            self._words.append(data)
            if self._open[-1] == "h2":
                self._section = data
            if self.rows and self.rows[-1] and {"td", "th"} & {*self._open[self._open.index("section"):]}:
                self.rows[-1][-1] += data

    def row(self, start):
        """The value of the first row whose first cell is this."""
        return next(row[1] for row in self.rows if row and row[0] == start)

    @property
    def everything(self):
        return " ".join(self.sections.values())


class Sample:
    """The files of one invented sample, and the results of the Tasks on them."""

    def __init__(self, directory, image, invented=None, referral=None, parents=False, limits=None, reads=True, **files):
        self.directory, self.image = Path(directory), image
        self.given = self.directory / "given"
        self.given.mkdir(parents=True)
        self.invented = invented or review_files.normal()
        self.results = {name: self.write(name.replace("/", "_"), content) for name, content in review_files.results(self.invented, **files).items()}
        sequences = review_files.genome()
        fasta, fai = review_files.fasta(sequences)
        self.genome = Genome(self.write("genome.fa", fasta.encode()), self.write("genome.fa.fai", fai.encode()), self.write("genes.gff3.gz", review_files.gff3()))
        self.write("S1.sam", review_files.reads(sequences, PLACES if reads else []).encode())
        in_image(image, self.given, "samtools view --bam --no-PG --write-index -o S1.bam##idx##S1.bam.bai S1.sam; zcat annotation_variants | bgzip > S1.vcf.gz; tabix -p vcf S1.vcf.gz")
        self.results |= {"haplotag/bam": self.given / "S1.bam", "haplotag/bai": self.given / "S1.bam.bai", "annotation/variants": self.given / "S1.vcf.gz", "annotation/variants_tbi": self.given / "S1.vcf.gz.tbi"}
        self.parents = {}
        for role in ("mother", "father") if parents else ():
            self.write(f"{role}.sam", review_files.reads(sequences, [("chr20", 100_123)], name=role).encode())
            in_image(image, self.given, f"samtools view --bam --no-PG --write-index -o {role}.bam##idx##{role}.bam.bai {role}.sam")
            self.parents[role] = Alignment(self.given / f"{role}.bam", self.given / f"{role}.bam.bai")
        self.referral = self.write("referral.json", json.dumps(review_files.REFERRAL | (referral or {})).encode())
        self.limits = PageLimits(**(review_files.LIMITS | (limits or {})))

    def write(self, name, content):
        path = self.given / name
        path.write_bytes(content)
        return path

    def run(self, target, directory, files):
        """Run the command of a target in an empty directory with its staged files. Return the completed process."""
        directory.mkdir(exist_ok=True)
        for staged, source in target.stage_as.items():
            (directory / staged).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(files.get(str(source), source), directory / staged)
        command = ["apptainer", "--quiet", "exec", "--containall", "--bind", directory, "--bind", self.given, "--pwd", directory, self.image, "bash", "-ec", target.spec]
        return subprocess.run(list(map(str, command)), text=True, capture_output=True)

    def review(self, **parameters):
        """The directory with the review bundle, and the completed process of the job that wrote it."""
        task = review_bundle(sample="S1", runs={"R1": "a" * 64}, results=self.results, verdicts=["align/verdict"], referral=self.referral, genome=self.genome, parents=self.parents,
                             parameters=ReviewParameters(**{"release": RELEASE, "limits": self.limits, "titles": review_files.TITLES} | parameters), image=self.image)
        directory = Path(tempfile.mkdtemp(dir=self.directory))
        completed = self.run(task.targets["checksums"], directory / "checksums", {})
        assert completed.returncode == 0, completed.stderr
        bundle = task.targets["bundle"]
        completed = self.run(bundle, directory / "bundle", {str(task.targets["checksums"].output("checksums.json")): directory / "checksums/checksums.json"})
        self.task = task
        return directory / "bundle", completed

    @cached_property
    def bundle(self):
        directory, completed = self.review()
        assert completed.returncode == 0, completed.stderr + (directory / "messages.log").read_text()
        assert completed.stdout + completed.stderr == ""
        return directory

    @cached_property
    def page(self):
        return Page((self.bundle / "review.html").read_text())

    @cached_property
    def table(self):
        """candidates.tsv as a dictionary for each line, by the ID of the candidate."""
        head, *lines = (self.bundle / "candidates.tsv").read_text().splitlines()
        assert "\t" in head, head
        rows = [dict(zip(head.split("\t"), line.split("\t"), strict=True)) for line in lines]
        return {row["id"]: row for row in rows}

    def entry(self, name, decision="report", comment="It fits the symptoms.", name_parents=None):
        """The entry of a candidate for the review record, as a reviewer copies it from the table."""
        return json.loads(self.table[name]["entry_for_the_record"]) | {"decision": decision, "comment": comment, "name_parents": name_parents}

    def report(self, variants=(), findings=(), change=lambda directory: None, results=None, record=None, **parameters):
        """Sign the review, and write the report. Return the completed process and the page. `change` can change the files after the record was checked."""
        document = json.loads((self.bundle / "unsigned.json").read_text()) | {"sample_id": "LAB-1", "conclusion": ["The variant in KCNQ2 explains the seizures."], "variants": [*variants], "findings": [*findings],
                                                                               "signatures": SIGNATURES} | (record or {})
        content = json.dumps(document).encode()
        directory = Path(tempfile.mkdtemp(dir=self.directory))
        (directory / "signed.json").write_bytes(content)
        signed = SignedReview(directory / "signed.json", hashlib.sha256(content).hexdigest(), "LAB-1", RUNS)
        task = clinical_report(review=signed, unsigned=self.bundle / "unsigned.json", facts=self.bundle / "facts.json", results=self.results, verdicts=["align/verdict"],
                               parameters=ReportParameters(**{"release": RELEASE} | parameters), image=self.image)
        # gwflow writes this file for a Logical input.
        (directory / "review.json").write_text(json.dumps({"identity": signed.identity, "files": {"record": str(directory / "signed.json")}}))
        target = task.targets["report"]
        staged = {name: source for name, source in target.stage_as.items()}
        for name, source in staged.items():
            (directory / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, directory / name)
        change(directory)
        command = ["apptainer", "--quiet", "exec", "--containall", "--bind", directory, "--pwd", directory, self.image, "bash", "-ec", target.spec]
        completed = subprocess.run(list(map(str, command)), text=True, capture_output=True)
        written = directory / "report.html"
        self.last = directory
        return completed, Page(written.read_text()) if completed.returncode == 0 else None


def readable_by_others(directory):
    return [path for path in Path(directory).rglob("*") if path.is_file() and path.stat().st_mode & 0o007]


def dates(text):
    return {*re.findall(r"\d{4}-\d{2}-\d{2}", text)}


def without_umask():
    """A job must close its files itself, whatever the umask of the site is."""
    return os.umask(0o022)
