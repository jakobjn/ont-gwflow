# gwflow-ont-annotation-result

What one annotation tool says about the records of an [integrated callset](../gwflow-ont-integrated-callset), and what became of every record that it was given. It needs only Python, and has no Tasks.

Each tool has a format of its own, and each of them leaves some records out without a word. So the package of each tool turns its output into these two files, and [gwflow-ont-candidate-ranking](../../tools/gwflow-ont-candidate-ranking) reads nothing else.

| Field of `AnnotationFiles` | File | Content |
| --- | --- | --- |
| `summary` | `TOOL.json` | The version, the databases, and the number of records that were given, annotated, looked at without a word, and left out. Its JSON Schema is `ANNOTATION_SCHEMA`, version 1. |
| `lines` | `TOOL.jsonl.gz` | One JSON document per line for each record about which the tool says something, in the order of the callset. The JSON Schema of a line is `LINE_SCHEMA`. |

**Both hold findings.** Never write their content to a job log, and start each script with `umask o=`.

- A record without a line, and not in `left_out`, was looked at. The tool has nothing to say about it.
- `left_out` has the state `not_given` if the tool cannot judge such a record, and `no_answer` if the tool got it and did not mention it. If a reason holds for a whole class, there is no list of `ids`.
- `unless_stated` has what each database says about a record without an entry for it, by the class of the record. So the usual answer, that a database does not have a variant, is there once and not millions of times.
- `transcripts`, `frequencies`, and `clinvar` are facts. `statements` has the opinion of a tool: the ACMG class of AnnotSV, or the place in the list of Exomiser or SvAnna. Scores are only in the text, because they are on scales of their own.

## The program

`ANNOTATION_PROGRAM` is the text of [program.py](src/gwflow_ont_annotation_result/program.py). A Task puts it in front of its own program. It needs `bgzip`.

- `records(path)` goes through the integrated callset.
- `record.genotype_for_tools` has the genotype for a tool that reads `GT`, and whether it is a guess:

| `ZYGOSITY` | Genotype | A guess |
| --- | --- | --- |
| `heterozygous`, also with three copies | `0/1` | No |
| `homozygous`, `hemizygous`, `homozygous_or_hemizygous` | `1/1` | No. No other copy is without it, whether there is one or two. |
| `mitochondrial` | `0/1` | Only without a `SHARE` |
| `mosaic`, `contradiction`, `unknown` | `0/1`, which rules the least out | Yes |

- `record.type`, `record.start`, and `record.end` have the event. An insertion with `DUPLICATED` is a `DUP` of these bases. `record.position`, `record.ref`, `record.alt`, `record.written_end`, and `record.written_type` have what the callset says.
- `AnnotationResult` counts the records and writes both files. It refuses to write if the numbers do not add up.

## Test a checkout

Run `./dev check gwflow-ont-annotation-result` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
