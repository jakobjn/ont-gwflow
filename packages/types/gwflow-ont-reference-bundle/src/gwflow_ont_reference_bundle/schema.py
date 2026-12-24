"""Check a JSON document against a JSON Schema. The frontend environment has no JSON Schema package."""

import re

TYPES = {"object": dict, "array": list, "string": str, "integer": int, "boolean": bool}
ANNOTATIONS = {"$schema", "$id", "title", "description"}
CHECKS = {"type", "const", "pattern", "required", "properties", "additionalProperties", "propertyNames",
          "minProperties", "items", "minItems", "oneOf"}


def schema_problems(value, schema, where="document"):
    """Return one line for each way in which the value breaks the schema."""
    if unsupported := schema.keys() - ANNOTATIONS - CHECKS:
        raise NotImplementedError(f"This checker does not know {', '.join(sorted(unsupported))}")
    if "type" in schema and type(value) is not TYPES[schema["type"]]:
        return [f"{where}: expected {schema['type']}, not {value!r}"]
    if "const" in schema and value != schema["const"]:
        return [f"{where}: expected {schema['const']!r}, not {value!r}"]
    # In Python, $ also matches before a final newline.
    if "pattern" in schema and not re.search(schema["pattern"].replace("$", r"\Z"), value):
        return [f"{where}: {value!r} is not {schema['description']}"]
    found = []
    if isinstance(value, dict):
        found += object_problems(value, schema, where)
    if isinstance(value, list):
        if len(value) < schema.get("minItems", 0):
            found.append(f"{where}: needs at least {schema['minItems']}")
        for number, item in enumerate(value):
            found += schema_problems(item, schema.get("items", {}), f"{where}[{number}]")
    if "oneOf" in schema and sum(not schema_problems(value, option) for option in schema["oneOf"]) != 1:
        names = [name for option in schema["oneOf"] for name in option["required"]]
        found.append(f"{where}: needs exactly one of {', '.join(names)}")
    return found


def object_problems(value, schema, where):
    found = [f"{where}: {name} is missing" for name in schema.get("required", ()) if name not in value]
    if len(value) < schema.get("minProperties", 0):
        found.append(f"{where}: needs at least {schema['minProperties']}")
    properties = schema.get("properties", {})
    others = schema.get("additionalProperties", {})
    for name, item in value.items():
        if "propertyNames" in schema:
            found += schema_problems(name, schema["propertyNames"], where)
        if name not in properties and others is False:
            found.append(f"{where}: {name} is not a known property")
        else:
            found += schema_problems(item, properties.get(name, others), f"{where}.{name}")
    return found
