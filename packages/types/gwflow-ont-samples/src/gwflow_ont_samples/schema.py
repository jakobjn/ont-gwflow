"""Check a JSON document against a JSON Schema, for the keywords that the schemas of this package use.

The frontend environment has no JSON Schema library. An unknown keyword is an error, so that a schema
cannot state a rule that is not checked.
"""

import json
import re

TYPES = {"object": dict, "array": list, "string": str, "boolean": bool, "null": type(None), "integer": int,
         "number": (int, float)}
ANNOTATIONS = {"$schema", "$id", "$defs", "title", "description", "default"}


def schema_problems(value, schema, root=None, path=""):
    """Return one line for each broken rule."""
    root = root or schema
    if "$ref" in schema:
        schema = root["$defs"][schema["$ref"].removeprefix("#/$defs/")] | schema
    found = []

    def report(message, help=schema.get("description")):
        found.append(f"{path or 'The document'} {message}{f'. {help}' if help else ''}")

    def of(*names):
        # In Python, true and false are also integers.
        return isinstance(value, tuple(TYPES[name] for name in names)) and ("boolean" in names or type(value) is not bool)

    for keyword, rule in schema.items():
        match keyword:
            case "type":
                names = [rule] if isinstance(rule, str) else rule
                if not of(*names):
                    report(f"must be of type {' or '.join(names)}, not {short(value)}")
                    return found  # The other rules assume the type.
            case "const" if value != rule or type(value) is not type(rule):
                report(f"must be {json.dumps(rule)}, not {short(value)}")
            case "enum" if value not in rule:
                report(f"must be one of {', '.join(map(str, rule))}, not {short(value)}")
            case "pattern" if of("string") and not re.fullmatch(rule, value):
                report(f"has the invalid value {short(value)}")
            case "minLength" if of("string") and len(value) < rule:
                report("must not be empty" if rule == 1 else f"must have at least {rule} characters")
            case "maxLength" if of("string") and len(value) > rule:
                report(f"has {len(value)} characters, more than the {rule} allowed: {short(value)}")
            case "minimum" if of("number") and value < rule:
                report(f"must be at least {rule}, not {value}")
            case "minItems" if of("array") and len(value) < rule:
                report("must not be empty" if rule == 1 else f"must have at least {rule} entries")
            case "maxItems" if of("array") and len(value) > rule:
                report(f"has {len(value)} entries, more than the {rule} allowed")
            case "uniqueItems" if of("array") and len({json.dumps(item) for item in value}) < len(value):
                report("repeats an entry")
            case "required" if of("object"):
                for name in rule:
                    if name not in value:
                        report(f"lacks {name}", help=schema["properties"][name].get("description"))
            case "additionalProperties" if of("object"):
                for name in sorted(value.keys() - schema["properties"].keys()):
                    report(f"has the unknown field {name}", help=None)
            case "properties" if of("object"):
                for name, item in value.items():
                    if name in rule:
                        found += schema_problems(item, rule[name], root, f"{path}.{name}" if path else name)
            case "items" if of("array"):
                for index, item in enumerate(value):
                    found += schema_problems(item, rule, root, f"{path}[{index}]")
            case _ if keyword not in SUPPORTED:
                raise NotImplementedError(f"The schema uses the keyword {keyword}")
    return found


SUPPORTED = ANNOTATIONS | {
    "$ref", "type", "const", "enum", "pattern", "minLength", "maxLength", "minimum", "minItems", "maxItems", "uniqueItems",
    "required", "additionalProperties", "properties", "items",
}


def short(value):
    text = json.dumps(value, ensure_ascii=False)
    return text if len(text) <= 80 else f"{text[:77]}..."
