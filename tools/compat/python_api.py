#!/usr/bin/env python3
"""Snapshot and compare the Python interface of cRacklet.

The interface is everything the compiled module py11_cracklet exports (the
`cracklet` package re-exports all of it): classes with their methods,
static methods, properties and base classes, enumerations with their values,
module-level functions and constants. Functions are described by the
signatures pybind11 writes at the top of their docstrings, so argument
names, types and default values are part of the comparison.

Commands:

  dump  [-o FILE]           import py11_cracklet (put the python/ directory of
                            a build on PYTHONPATH) and write its interface
  diff  OLD NEW             compare two dumps: removed or changed entries are
                            incompatibilities, added entries are listed apart
  check SNAPSHOT            dump the importable module and compare it with
                            SNAPSHOT, and check that the cracklet package
                            re-exports every module-level name; exit status
                            1 on an incompatibility

How the snapshot of upstream was made (upstream build at commit 64520a3 with
CRACKLET_PYTHON_INTERFACE=ON, pybind11 2.11.1):

  PYTHONPATH=<upstream build>/python/cracklet python3 tools/compat/python_api.py dump \\
      -o tests/compat/upstream_python_api.txt
"""

import argparse
import inspect
import json
import re
import sys

MODULE = "py11_cracklet"


def signatures(obj, name):
    """Signature lines that pybind11 puts at the top of a docstring, one per
    overload."""
    doc = getattr(obj, "__doc__", None) or ""
    out = []
    for line in doc.splitlines():
        m = re.match(r"^\s*(?:\d+\.\s+)?(%s\(.*\)(?:\s*->\s*.*)?)\s*$" % re.escape(name), line)
        if m and "(*args, **kwargs)" not in m.group(1):
            # pybind11 3 lists a generic (*args, **kwargs) line for overloads
            out.append(normalize_signature(m.group(1)))
    return sorted(set(out))


def normalize_signature(sig):
    """Write a signature the way pybind11 2.11 does, so that builds with
    another pybind11 version (Homebrew has 3.x) compare equal. Only the
    spelling changes between versions, not what the function accepts."""
    sig = re.sub(r"\s+", " ", sig).strip()
    replacements = [
        ("typing.SupportsFloat", "float"),
        ("typing.SupportsInt", "int"),
        ("typing.SupportsIndex", "int"),
        ("collections.abc.Sequence[", "List["),
        ("collections.abc.Mapping[", "Dict["),
        ("typing.Annotated[numpy.typing.ArrayLike, numpy.float64]", "numpy.ndarray[numpy.float64]"),
        ("typing.Annotated[numpy.typing.ArrayLike, numpy.uint32]", "numpy.ndarray[numpy.uint32]"),
        ("numpy.typing.NDArray[numpy.float64]", "numpy.ndarray[numpy.float64]"),
        ("numpy.typing.NDArray[numpy.uint32]", "numpy.ndarray[numpy.uint32]"),
        # numpy array spellings changed between pybind11 versions
        ("numpy.ndarray[numpy.float64]", "numpy.ndarray[float64]"),
    ]
    for old, new in replacements:
        sig = sig.replace(old, new)
    sig = re.sub(r"\blist\[", "List[", sig)
    sig = re.sub(r"\bdict\[", "Dict[", sig)
    return sig


def doc_text(obj):
    """Free text of a docstring, without the signature lines."""
    doc = getattr(obj, "__doc__", None) or ""
    lines = [l for l in doc.splitlines()
             if not re.match(r"^\s*(?:\d+\.\s+)?\w+\(.*\)", l) and l.strip() != "Overloaded function."]
    return " ".join(" ".join(lines).split())


def dump_module(mod):
    entries = []
    for name, obj in sorted(vars(mod).items()):
        if name.startswith("__"):
            continue
        if inspect.isclass(obj):
            entries += dump_class(name, obj)
        elif callable(obj):
            entries.append({"kind": "function", "scope": "", "name": name,
                            "signatures": signatures(obj, name), "doc": doc_text(obj)})
        else:
            entries.append({"kind": "constant", "scope": "", "name": name,
                            "type": type(obj).__name__, "value": repr_value(obj)})
    return sorted(entries, key=lambda e: (e["scope"], e["kind"], e["name"]))


def repr_value(obj):
    if hasattr(obj, "__int__") and type(obj).__module__ == MODULE:
        return "%s(%d)" % (type(obj).__name__, int(obj))
    return repr(obj)


def dump_class(name, cls):
    is_enum = hasattr(cls, "__members__") and hasattr(cls, "__int__")
    entries = [{"kind": "enum" if is_enum else "class", "scope": "", "name": name,
                "bases": [b.__name__ for b in cls.__bases__],
                "doc": doc_text(cls)}]
    if is_enum:
        for member, value in sorted(cls.__members__.items()):
            entries.append({"kind": "enumerator", "scope": name, "name": member, "value": int(value)})
    for attr, obj in sorted(vars(cls).items()):
        if attr.startswith("__") and attr not in ("__init__", "__call__", "__getitem__",
                                                  "__setitem__", "__len__", "__iter__"):
            continue
        if attr.startswith("_pybind11"):
            continue
        if is_enum and attr in cls.__members__:
            continue
        if isinstance(obj, property):
            entries.append({"kind": "property", "scope": name, "name": attr,
                            "readonly": obj.fset is None,
                            "signatures": signatures(obj.fget, "") if obj.fget else [],
                            "doc": doc_text(obj)})
        elif isinstance(obj, staticmethod):
            f = obj.__func__
            entries.append({"kind": "staticmethod", "scope": name, "name": attr,
                            "signatures": signatures(f, attr), "doc": doc_text(f)})
        elif type(obj).__name__ in ("instancemethod", "builtin_function_or_method", "function",
                                    "method_descriptor", "wrapper_descriptor"):
            entries.append({"kind": "method", "scope": name, "name": attr,
                            "signatures": signatures(obj, attr), "doc": doc_text(obj)})
        elif type(obj).__name__ == "pybind11_static_property" or "property" in type(obj).__name__:
            entries.append({"kind": "static_property", "scope": name, "name": attr,
                            "readonly": getattr(obj, "fset", None) is None,
                            "doc": doc_text(obj)})
        elif callable(obj):
            entries.append({"kind": "method", "scope": name, "name": attr,
                            "signatures": signatures(obj, attr), "doc": doc_text(obj)})
        else:
            entries.append({"kind": "attribute", "scope": name, "name": attr,
                            "type": type(obj).__name__, "value": repr_value(obj)})
    return entries


def key(e):
    return (e["kind"], e["scope"], e["name"])


def describe(e):
    q = (e["scope"] + "." if e["scope"] else "") + e["name"]
    if e.get("signatures"):
        return "%s %s: %s" % (e["kind"], q, " | ".join(e["signatures"]))
    if e["kind"] == "enumerator":
        return "enumerator %s = %d" % (q, e["value"])
    if e["kind"] in ("class", "enum"):
        return "%s %s(%s)" % (e["kind"], q, ", ".join(e["bases"]))
    if "value" in e:
        return "%s %s = %s" % (e["kind"], q, e["value"])
    return "%s %s" % (e["kind"], q)


def compare(old, new):
    new_by_key = {key(e): e for e in new}
    old_keys = {key(e) for e in old}
    removed, changed, docs, added = [], [], [], []
    for e in old:
        n = new_by_key.get(key(e))
        if n is None:
            removed.append("removed: " + describe(e))
            continue
        diffs = []
        # every upstream overload must still exist with the same signature
        missing = sorted(set(e.get("signatures", [])) - set(n.get("signatures", [])))
        if missing:
            diffs.append("signature(s) no longer offered: " + " | ".join(missing)
                         + "\n    now: " + " | ".join(n.get("signatures", [])))
        for field in ("value", "readonly", "bases"):
            if field in e and e[field] != n.get(field):
                if field == "readonly" and e[field] and not n.get(field):
                    continue  # a read-only property made writable is compatible
                if field == "bases" and set(e[field]) <= set(n.get(field, [])):
                    continue
                diffs.append("%s %r -> %r" % (field, e[field], n.get(field)))
        if diffs:
            changed.append("changed: %s\n    %s" % (describe(e), "\n    ".join(diffs)))
        if e.get("doc", "") != n.get("doc", ""):
            docs.append("docstring changed: %s\n    was: %s\n    now: %s" % (
                describe(e), e.get("doc", ""), n.get("doc", "")))
    for e in new:
        if key(e) not in old_keys:
            added.append("added: " + describe(e))
    return removed, changed, docs, added


def read_snapshot(path):
    return [json.loads(l) for l in open(path) if l.strip() and not l.startswith("#")]


def write_snapshot(entries, path):
    import py11_cracklet
    lines = ["# Python interface of cRacklet, written by tools/compat/python_api.py dump",
             "# Module: %s" % py11_cracklet.__name__,
             "# One JSON object per line. Regenerate, do not edit."]
    lines += [json.dumps(e, sort_keys=True) for e in entries]
    text = "\n".join(lines) + "\n"
    if path in (None, "-"):
        sys.stdout.write(text)
    else:
        open(path, "w").write(text)


def report(old, new, show_added=True, show_docs=True):
    removed, changed, docs, added = compare(old, new)
    for s in removed + changed:
        print(s)
    if show_docs:
        for s in docs:
            print(s)
    if show_added:
        for s in added:
            print(s)
    print("%d removed, %d changed, %d docstrings changed, %d added"
          % (len(removed), len(changed), len(docs), len(added)))
    return 1 if removed or changed else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dump")
    d.add_argument("-o", "--output")
    c = sub.add_parser("diff")
    c.add_argument("old")
    c.add_argument("new")
    k = sub.add_parser("check")
    k.add_argument("snapshot")
    args = ap.parse_args()

    if args.cmd == "dump":
        import py11_cracklet
        write_snapshot(dump_module(py11_cracklet), args.output)
    elif args.cmd == "diff":
        sys.exit(report(read_snapshot(args.old), read_snapshot(args.new)))
    elif args.cmd == "check":
        import py11_cracklet
        print("module:", py11_cracklet.__file__)
        snapshot = read_snapshot(args.snapshot)
        status = report(snapshot, dump_module(py11_cracklet))
        try:
            import cracklet
        except ImportError as error:
            print("cannot import the cracklet package:", error)
            return sys.exit(1)
        missing = sorted(e["name"] for e in snapshot if not e["scope"] and not hasattr(cracklet, e["name"]))
        for name in missing:
            print("removed from the cracklet package: " + name)
        sys.exit(1 if status or missing else 0)


if __name__ == "__main__":
    main()
