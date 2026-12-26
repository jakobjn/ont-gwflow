"""What the program says about a record, and that no record can vanish."""

import json
import os
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_annotation_result import ANNOTATION_PROGRAM, AnnotationFiles

program = {}
exec(ANNOTATION_PROGRAM, program)  # noqa: S102 - as a job does


def record(name="v1", ref="A", alt="G", genotype="0/1", **info):
    fields = {"CLASS": "small", "EXPECTED_COPIES": "2", "ZYGOSITY": "heterozygous"} | info
    return program["Record"]("\t".join(["chr1", "1000", name, ref, alt, "50", "PASS", ";".join(f"{key}={value}" for key, value in fields.items()), "GT:PS", f"{genotype}:."]) + "\n")


class RecordTests(unittest.TestCase):
    def test_the_genotype_for_a_tool_follows_the_zygosity(self):
        for zygosity, genotype, info, expected in (
            ("heterozygous", "0|1", {}, ("0/1", False)), ("heterozygous", "0/1/.", {"EXPECTED_COPIES": "3"}, ("0/1", False)), ("homozygous", "1/1", {}, ("1/1", False)),
            ("hemizygous", "1", {"EXPECTED_COPIES": "1"}, ("1/1", False)), ("homozygous_or_hemizygous", "1/1", {}, ("1/1", False)), ("contradiction", "0/1", {"EXPECTED_COPIES": "1"}, ("0/1", True)),
            ("unknown", "./.", {}, ("0/1", True)), ("mosaic", "0/1", {}, ("0/1", True)), ("mitochondrial", "./.", {"SHARE": "0.21"}, ("0/1", False)), ("mitochondrial", "./.", {}, ("0/1", True)),
        ):
            with self.subTest(zygosity=zygosity, info=info):
                self.assertEqual(record(genotype=genotype, ZYGOSITY=zygosity, **info).genotype_for_tools, expected)

    def test_the_place_and_the_length_of_each_kind_of_variant(self):
        for name, given, expected in (
            ("a change of one base", record(), (None, 1000, 1)), ("three other bases", record(ref="ACG", alt="TTT"), (None, 1002, 3)), ("a small deletion", record(ref="ACG", alt="A"), (None, 1002, 2)),
            ("a small insertion", record(ref="A", alt="ACG"), (None, 1000, 2)), ("a deletion", record(ref="N", alt="<DEL>", CLASS="structural", SVTYPE="DEL", END="1100", SVLEN="-100"), ("DEL", 1100, 100)),
            ("an insertion without a length", record(ref="N", alt="<INS>", CLASS="structural", SVTYPE="INS"), ("INS", 1000, None)),
            ("a breakend", record(ref="N", alt="N[chr2:500[", CLASS="structural", SVTYPE="BND"), ("BND", 1000, None)),
            ("a duplication by the depth", record(ref="N", alt="<DUP>", CLASS="copy_number", SVTYPE="DUP", END="9000"), ("DUP", 9000, 8000)),
        ):
            with self.subTest(name):
                self.assertEqual((given.type, given.end, given.length), expected)


class ResultTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(directory.name)
        # The unit tests have no bgzip, and its format does not matter here.
        Path("bgzip").write_text("#!/bin/sh\nexec cat\n")
        Path("bgzip").chmod(0o700)
        path = os.environ["PATH"]
        self.addCleanup(os.environ.__setitem__, "PATH", path)
        os.environ["PATH"] = f"{directory.name}:{path}"

    def test_every_record_is_counted_once(self):
        with program["AnnotationResult"]("vep", "116", ["genes_gff3"]) as result:
            result.annotated(record("a"), statements=[])
            result.nothing(record("b"))
            result.not_given(record("c"), "Too long.")
            result.not_given(record("d", CLASS="copy_number"), "No depth.", whole_class=True)
            result.not_given(record("e", CLASS="copy_number"), "No depth.", whole_class=True)
            result.no_answer(record("f"), "It says nothing.")
            result.no_answer(record("g"), "It says nothing.")
        result.write()
        document = json.loads(Path("vep.json").read_text())
        self.assertEqual({name: document[name] for name in ("records", "given", "annotated", "nothing")}, {"records": 7, "given": 4, "annotated": 1, "nothing": 1})
        self.assertEqual([(entry["state"], entry["class"], entry["records"], entry["ids"]) for entry in document["left_out"]],
                         [("not_given", "copy_number", 2, None), ("not_given", None, 1, ["c"]), ("no_answer", None, 2, ["f", "g"])])
        self.assertEqual(json.loads(Path("vep.jsonl.gz").read_text())["id"], "a")
        result.document["given"] += 1
        with self.assertRaisesRegex(RuntimeError, "do not add up"):
            result.write()

    def test_a_missing_file_is_refused(self):
        with self.assertRaises(ValueError):
            AnnotationFiles("vep.json", None)


if __name__ == "__main__":
    unittest.main()
