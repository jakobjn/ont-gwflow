"""Run the commands of the two Tasks on an invented sample, in the image and with the files that gwflow would stage."""

import hashlib
import json
import shutil
import subprocess
import tempfile
from collections import Counter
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
PLACES = [("chr20", 100_123, "A"), ("chr5", 61_700, "T"), ("chr4", 400_000), ("chr4", 1_300_000), ("chr22", 120_500), ("chr9", 280_100), ("chr4", 850_000), ("chrX", 150_000), ("chr9", 5700, "A"), ("chr1", 700_000)]


BLOCKS = {"p", "div", "li", "td", "th", "tr", "h1", "h2", "h3", "h4", "pre", "table", "ul", "ol", "summary"}


class Page(HTMLParser):
    """The text of each section, the rows of the tables, and the tags. Two blocks have a line end between them, and the parts of one word have nothing, as a reader sees them."""

    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.text, self.tags, self.title, self.sections, self.rows = text, [], "", {}, []
        self.classes = {"long": set(), "whole": set()}  # The words that a browser may break anywhere, and those that it may not break at all
        self.breaks = {}  # The number of places in each word where the page itself allows a break
        self._open, self._texts = [], []
        self.feed(text)
        self.close()

    def handle_starttag(self, tag, attributes):
        attributes = dict(attributes)
        self.tags.append((tag, attributes))
        if tag == "wbr":
            self._open[-1][1]["breaks"] += 1
        if tag in ("meta", "br", "img", "wbr"):
            return
        if tag in BLOCKS:
            self._write("\n")
        # The table around the whole page is no cell of a table.
        inside = tag == "section" or any(name == "section" for name, _ in self._open)
        entry = {"tag": tag if inside else None, "parts": [], "breaks": 0, "class": attributes.get("class"), "cells": []}
        self._texts.append(entry)
        if inside and tag in ("td", "th"):
            next(one for name, one in reversed(self._open) if name == "tr")["cells"].append(entry)
        self._open.append((tag, entry))

    def handle_endtag(self, tag):
        _, entry = self._open.pop()
        text = "".join(entry["parts"]).strip()
        if tag == "title":
            self.title = text
        if tag == "section":
            self.sections[text.partition("\n")[0]] = " ".join(text.split())
        if tag == "tr" and entry["tag"]:
            self.rows.append(["".join(cell["parts"]).strip() for cell in entry["cells"]])
        if tag == "span" and entry["class"] in self.classes:
            self.classes[entry["class"]].add(text)
            self.breaks[text] = entry["breaks"]
        if tag in BLOCKS:
            self._write("\n")

    def handle_data(self, data):
        self._write(data)

    def _write(self, data):
        for _, entry in self._open:
            if data != "\n" or entry["parts"] and entry["parts"][-1] != "\n":
                entry["parts"].append(data)

    def text_of(self, tag, containing=""):
        """The text in each tag of this name."""
        texts = ["".join(entry["parts"]).strip() for entry in self._texts if entry["tag"] == tag]
        return [text for text in texts if containing in text]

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
        self.verdicts = [name for name in self.results if name.endswith("/verdict")]
        sequences = review_files.genome(self.invented.records)
        fasta, fai = review_files.fasta(sequences)
        self.genome = Genome(self.write("genome.fa", fasta.encode()), self.write("genome.fa.fai", fai.encode()), self.write("genes.gff3.gz", review_files.gff3()))
        self.write("S1.sam", review_files.reads(sequences, PLACES if reads else []).encode())
        in_image(image, self.given, "samtools view --bam --no-PG --write-index -o S1.bam##idx##S1.bam.bai S1.sam; zcat annotation_variants | bgzip > S1.vcf.gz; tabix -p vcf S1.vcf.gz")
        self.results |= {"haplotag/bam": self.given / "S1.bam", "haplotag/bai": self.given / "S1.bam.bai", "annotation/variants": self.given / "S1.vcf.gz", "annotation/variants_tbi": self.given / "S1.vcf.gz.tbi"}
        self.parents = {}
        for role in ("mother", "father") if parents else ():
            self.write(f"{role}.sam", review_files.reads(sequences, [("chr20", 100_123), ("chr9", 5700), ("chr1", 700_000)], name=role).encode())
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
        once(target)
        for staged, source in target.stage_as.items():
            (directory / staged).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(files.get(str(source), source), directory / staged)
        command = ["apptainer", "--quiet", "exec", "--containall", "--bind", directory, "--bind", self.given, "--pwd", directory, self.image, "bash", "-ec", target.spec]
        return subprocess.run(list(map(str, command)), text=True, capture_output=True)

    def review(self, **parameters):
        """The directory with the review bundle, and the completed process of the job that wrote it."""
        task = review_bundle(sample="S1", runs={"R1": "a" * 64}, results=self.results, verdicts=self.verdicts, referral=self.referral, genome=self.genome, parents=self.parents,
                             parameters=ReviewParameters(**{"release": RELEASE, "limits": self.limits, "titles": review_files.TITLES} | parameters), image=self.image)
        directory = Path(tempfile.mkdtemp(dir=self.directory))
        completed = self.run(task.targets["checksums"], directory / "checksums", {})
        assert completed.returncode == 0, completed.stderr
        bundle = task.targets["bundle"]
        completed = self.run(bundle, directory / "bundle", {str(task.targets["checksums"].output("checksums.json")): directory / "checksums/checksums.json"})
        self.outputs = [Path(path).name for path in bundle.outputs]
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
        # An ID that a spreadsheet could run as a formula has an apostrophe in front.
        return {row["id"].removeprefix("'"): row for row in rows}

    def entry(self, name, decision="report", comment="It fits the symptoms.", name_parents=None, about_question=True):
        """The entry of a candidate for the review record, as a reviewer copies it from the table. The karyotype is only on the page."""
        copied = self.table[name]["entry_for_the_record"] if name in self.table else next(text for text in self.page.text_of("pre") if json.loads(text)["id"] == name)
        return json.loads(copied) | {"decision": decision, "comment": comment, "about_question": about_question, "name_parents": name_parents}

    def report(self, variants=(), findings=(), change=lambda directory: None, record=None, decide=True, **parameters):
        """Sign the review, and write the report. Return the completed process and the page. `change` can change the files after the record was checked.

        What needs a decision and has none is left out with a reason, unless `decide` is false.
        """
        document = json.loads((self.bundle / "unsigned.json").read_text()) | {"sample_id": "LAB-1", "conclusion": ["The variant in KCNQ2 explains the seizures."], "variants": [*variants], "findings": [*findings],
                                                                               "signatures": SIGNATURES}
        decided = {entry["id"] for entry in (*variants, *findings)}
        for name in document["page"]["must_decide"] if decide else ():
            if name not in decided:
                entry = self.entry(name, "leave_out", "It does not explain the symptoms.")
                document["findings" if "summary" in entry else "variants"].append(entry)
        document |= record or {}
        content = f"{json.dumps(document, indent=2, ensure_ascii=False)}\n".encode()
        directory = Path(tempfile.mkdtemp(dir=self.directory))
        (directory / "signed.json").write_bytes(content)
        signed = SignedReview(directory / "signed.json", hashlib.sha256(content).hexdigest(), "LAB-1", RUNS)
        task = clinical_report(review=signed, unsigned=self.bundle / "unsigned.json", facts=self.bundle / "facts.json", results=self.results, verdicts=self.verdicts,
                               parameters=ReportParameters(**{"release": RELEASE} | parameters), image=self.image)
        # gwflow writes this file for a Logical input.
        (directory / "review.json").write_text(json.dumps({"identity": signed.identity, "files": {"record": str(directory / "signed.json")}}))
        target = task.targets["report"]
        once(target)
        for name, source in target.stage_as.items():
            (directory / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, directory / name)
        change(directory)
        command = ["apptainer", "--quiet", "exec", "--containall", "--bind", directory, "--pwd", directory, self.image, "bash", "-ec", target.spec]
        completed = subprocess.run(list(map(str, command)), text=True, capture_output=True)
        written = directory / "report.html"
        self.last = directory
        return completed, Page(written.read_text()) if completed.returncode == 0 else None


def once(target):
    """gwflow links the files instead of copying them, and refuses one that gets two names."""
    twice = [source for source, number in Counter(map(str, target.stage_as.values())).items() if number > 1]
    assert not twice, f"These files have two names in the work directory: {twice}"


def example(sample):
    """What two people could sign about the invented sample with parents. The patient has not agreed to findings beside the question, and the mother has not agreed to findings about her."""
    def entry(name, comment, decision="report", name_parents=False, about_question=True):
        return sample.entry(name, decision, comment, name_parents=name_parents, about_question=about_question)

    beside = {"comment": "It is not about the question, and the patient has not agreed to such findings.", "decision": "leave_out", "about_question": False}
    return {
        "variants": [
            entry("small_1", "This variant is known to cause epilepsy that starts in the first weeks of life, and it fits the seizures and the delay of this child.", name_parents=True),
            entry("small_2", "Together with the next variant it can cause an epilepsy that vitamin B6 can treat (pyridoxine-dependent epilepsy). We suggest to measure alpha-AASA."),
            entry("small_3", "It is not sure. Another method has to confirm it before anyone acts on it."),
            entry("sv_DUP_1", "It copies a part of CDKL5. Nobody knows whether that changes the gene, and it is not sure."),
            *(entry(name, **beside) for name in ("sv_INV_1", "sv_BND_1", "mito_1"))],
        "findings": [entry(review_files.FMR1, "A repeat of this length can add to the delayed development. Another method has to confirm the length."), entry(review_files.HTT, **beside)],
        "record": {"conclusion": [
            "The variant c.821C>T in KCNQ2 most likely explains the seizures and the delayed development. Neither parent has it, so it is most likely new in this child.",
            "Two variants in ALDH7A1 can cause an epilepsy that vitamin B6 can treat. One of them is not sure, so please have it confirmed first.",
            "The repeat in FMR1 is longer than normal. Please have it confirmed, and offer genetic counseling."]}}


def readable_by_others(directory):
    return [path for path in Path(directory).rglob("*") if path.is_file() and path.stat().st_mode & 0o007]
