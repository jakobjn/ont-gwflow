"""Write text from outside into HTML, XML, and tables without letting it change their structure. The programs carry this text behind that of ANNOTATION_PROGRAM.

Names, comments, gene names, HPO terms, and everything from a tool can hold markup, a formula, or a control character. Nothing here trusts any of them.
"""

import hashlib
import unicodedata
import xml.etree.ElementTree as ET

MARK = "Not validated for clinical use"
LONGEST_WORD = 30  # A longer word, such as an allele or a checksum, may break. Every other one stays whole, because half of a gene name can be the name of another gene.
STYLE = """
@page { size: A4; margin: 13mm 14mm; }
:root { --ink: #1b1f24; --soft: #57606a; --line: #c4c9cf; --tint: #f3f4f6; --alert: #9b1c1c; --doubt: #7a4b00; --link: #0b4f8a; }
* { box-sizing: border-box; }
body { margin: 0 auto; max-width: 62rem; padding: 1.25rem; font: 15px/1.5 "Liberation Sans", Arial, "Segoe UI", sans-serif; color: var(--ink); background: #fff; overflow-wrap: break-word; }
h1 { font-size: 1.6rem; line-height: 1.2; margin: .75rem 0 .5rem; }
h2 { font-size: 1.25rem; line-height: 1.25; margin: 0 0 .5rem; }
h3 { font-size: 1.02rem; margin: 1.1rem 0 .3rem; }
h4 { font-size: .95rem; margin: .8rem 0 .2rem; }
p { margin: .35rem 0 .6rem; }
ul, ol { margin: .3rem 0 .7rem; padding-left: 1.4rem; }
li { margin: .15rem 0; }
a { color: var(--link); }
section { border-top: 2px solid var(--ink); margin-top: 1.75rem; padding-top: .75rem; }
.pages, .pages > * > tr > td { width: 100%; border: 0; padding: 0; }
.pages { table-layout: fixed; }
table { border-collapse: collapse; }
section table { width: 100%; margin: .4rem 0 1rem; font-size: .87rem; line-height: 1.4; }
section th, section td { border: 1px solid var(--line); padding: .28rem .45rem; min-width: 4.5rem; text-align: left; vertical-align: top; }
.long { overflow-wrap: anywhere; }
.whole { white-space: nowrap; }
section th { background: var(--tint); }
section tbody th { width: 11.5rem; font-weight: 600; }
section tr { break-inside: avoid; }
h2, h3, h4, section > .mark, section p:has(+ table), section p:has(+ ul), section > table > thead { break-after: avoid; }
code { font: .86em "Liberation Mono", Consolas, monospace; overflow-wrap: anywhere; }
.mark { margin: 0 0 .6rem; padding: .25rem .5rem; border: 2px solid var(--alert); color: var(--alert); font-weight: 700; }
.answer { border-left: 4px solid var(--ink); padding: .1rem 0 .1rem .9rem; font-size: 1.08rem; }
.note { color: var(--soft); font-size: .9rem; }
.strong { font-weight: 700; }
.flag, .not_assessed, .no, .partly { font-weight: 700; }
.flag { background: #fdecc8; }
.not_assessed, .no { background: #e4e6e9; }
.check { color: var(--doubt); font-weight: 700; }
.item { border: 1px solid var(--line); padding: .5rem .75rem .25rem; margin: 0 0 1rem; }
.item > h3 { margin-top: .1rem; }
.item table { margin-bottom: .5rem; }
.contents { columns: 2; }
details { margin: .3rem 0 .5rem; }
summary { cursor: pointer; color: var(--link); }
pre { white-space: pre-wrap; overflow-wrap: anywhere; font: .82rem/1.35 "Liberation Mono", Consolas, monospace; background: var(--tint); padding: .5rem; margin: .3rem 0; }
@media print {
  body { max-width: none; padding: 0; font-size: 10.5pt; }
  details:not([open]) { display: none; }
  a { color: inherit; text-decoration: none; }
}
"""


class Page:
    """An HTML document. Its text is escaped when it is written, so no text can change the structure.

    A mark is in the title, in every section with its reason, and on every printed page. A new section gets it by itself.
    """

    def __init__(self, title, lines, mark, reason):
        self.mark = mark and f"{mark}. {reason}"
        self.root = ET.Element("html", lang="en")
        head = add(self.root, "head")
        add(head, "meta", charset="utf-8")
        # Nothing may be loaded or run, even if a mistake here lets a text through.
        add(head, "meta", http_equiv="Content-Security-Policy", content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'")
        add(head, "meta", name="viewport", content="width=device-width")
        add(head, "meta", name="referrer", content="no-referrer")
        ET.SubElement(head, "title").text = visible(f"{mark}. {title}" if mark else title)
        ET.SubElement(head, "style").text = STYLE
        pages = add(add(self.root, "body"), "table", class_="pages", role="presentation")
        if mark:
            # Browsers print the head of a table again on every page.
            add(add(add(add(pages, "thead"), "tr"), "td"), "p", mark, class_="mark")
        self.content = add(add(add(pages, "tbody"), "tr"), "td")
        add(self.content, "h1", title)
        for line in lines:
            add(self.content, "p", line)

    def section(self, title, name=None):
        section = add(self.content, "section", **{"id": name} if name else {})
        add(section, "h2", title)
        if self.mark:
            add(section, "p", self.mark, class_="mark")
        return section

    def html(self):
        return f"<!DOCTYPE html>\n{ET.tostring(self.root, encoding='unicode', method='html')}\n"


def add(parent, tag, text=None, **attributes):
    """Add an element. A tuple as its text has parts, of which each is a text or a pair of a class and a text."""
    child = ET.SubElement(parent, tag, {name.rstrip("_").replace("_", "-"): visible(value) for name, value in attributes.items()})
    for part in text if isinstance(text, tuple) else () if text is None else (text,):
        if isinstance(part, tuple):
            add(child, "span", part[1], class_=part[0])
        else:
            add_words(child, visible(part))
    return child


def add_words(parent, text):
    """Append a text. A very long word may break at any place, and best behind a mark in it. A browser would also break a short one behind a hyphen, as in MT-ND4, so that one is held together, as is a change such as G > A."""
    for number, part in enumerate(re.split(rf"(\S{{{LONGEST_WORD + 1},}}|\b[ACGTN]{{1,12}} > [ACGTN]{{1,12}}\b|\w\S*[-/?!|]\S*\w)", text)):
        if number % 2 == 0:
            append(parent, part)
        elif len(part) <= LONGEST_WORD:
            append(ET.SubElement(parent, "span", {"class": "whole"}), part)
        else:
            word = ET.SubElement(parent, "span", {"class": "long"})
            first, *others = re.split(r"(?<=[^\w\s])|(?<=_)", part)
            append(word, first)
            for piece in filter(None, others):
                ET.SubElement(word, "wbr")
                append(word, piece)


def append(element, text):
    if len(element):
        element[-1].tail = (element[-1].tail or "") + text
    else:
        element.text = (element.text or "") + text


def visible(text):
    """Show a character that is not text, or that changes the direction of the text around it, as a question mark in a box."""
    return "".join("\N{REPLACEMENT CHARACTER}" if hidden(character) else character for character in str(text))


def hidden(character):
    return not character.isascii() and (unicodedata.category(character) in ("Cc", "Cs", "Cn", "Zl", "Zp") or unicodedata.bidirectional(character) in (
        "LRE", "RLE", "LRO", "RLO", "PDF", "LRI", "RLI", "FSI", "PDI")) or character < " " or character == "\x7f"


def add_table(section, heads, rows, styles=None):
    """Add a table with a head. `styles` gives a class for the first cell of each row."""
    table = add(section, "table")
    head = add(add(table, "thead"), "tr")
    for text in heads:
        add(head, "th", text, scope="col")
    body = add(table, "tbody")
    for number, row in enumerate(rows):
        line = add(body, "tr")
        for column, text in enumerate(row):
            add(line, "td", text, **{"class_": styles[number]} if styles and column == 0 and styles[number] else {})
    return table


def add_fields(section, fields):
    """Add a table with a name and a value in each row. A field without a value is left out. A list has one paragraph for each entry."""
    body = add(add(section, "table"), "tbody")
    for name, value in fields:
        if value in (None, "", [], ()):
            continue
        line = add(body, "tr")
        add(line, "th", name, scope="row")
        if isinstance(value, list):
            cell = add(line, "td")
            for text in value:
                add(cell, "div", text)
        else:
            add(line, "td", value)


def add_list(section, texts, tag="ul"):
    items = add(section, tag)
    for text in texts:
        add(items, "li", text)
    return items


def as_json(value, indent=None):
    """JSON that a person can copy from a page or a table. A character that nobody could see is written as its code, so the copy is still the same text."""
    text = json.dumps(value, indent=indent, ensure_ascii=False)
    return "".join(f"\\u{ord(character):04x}" if hidden(character) and character != "\n" else character for character in text)


def add_json(parent, value):
    """Add a block with JSON. Its line ends are the only ones that a page has inside of a text."""
    add(parent, "pre").text = as_json(value, indent=2)


def cell(value):
    """A value for a table that somebody can open in a spreadsheet. A text that a spreadsheet would run as a formula gets an apostrophe in front, and no value can start another cell or row."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, (int, float)):
        return str(value)
    text = visible(value)
    # Some spreadsheets also read the wide forms of these characters, and skip spaces in front.
    return f"'{text}" if text.lstrip()[:1] in tuple("=+-@\uff1d\uff0b\uff0d\uff20") or text[:1] in ("'", '"') else text


def xml(root):
    """An XML document. Characters that XML does not allow are replaced, because no program could open the file otherwise."""
    for element in root.iter():
        for name, value in element.attrib.items():
            element.set(name, visible(value))
    ET.indent(root)
    return f'<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n{ET.tostring(root, encoding="unicode")}\n'


def mark_of(request):
    """The mark, and its reason. An accepted release has it only for the classes of variants that the evidence does not support."""
    if not request["acceptance"]:
        return MARK, request["not_accepted"]
    if titles := [entry["title"] for entry in request["acceptance"]["classes"] if not entry["claimable"]]:
        return f"{MARK}: {'; '.join(titles)}", "The acceptance record covers only other classes."
    return None, None
