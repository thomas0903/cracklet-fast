#!/usr/bin/env python3
"""Snapshot and compare the public C++ API of cRacklet.

The public API is everything declared in the installed headers (the
CRACKLET_LIBRARY_PUBLIC_HDRS list of src/CMakeLists.txt): classes with their
public and protected members (and private virtual methods, which a user
subclass can still override), free functions, enums, typedefs, global
constants and macros.

Commands:

  dump  SRC_DIR [-o FILE]   parse the headers of SRC_DIR (a cRacklet source
                            tree) and write the API, one entry per line
  diff  OLD NEW             compare two dumps: removed or changed entries are
                            incompatibilities, added entries are listed apart
  check SNAPSHOT SRC_DIR    dump SRC_DIR and compare it with SNAPSHOT; exit
                            status 1 if an entry was removed or changed
  probe SNAPSHOT [-o FILE]  write a C++ file that compiles only if every entry
                            of SNAPSHOT is still declared with the same
                            signature (tests/compat/api_surface_probe.cc)

The dump uses libclang (pip install libclang). The probe needs nothing but
a C++17 compiler, so the test that compiles it runs everywhere.

How the snapshot of upstream was made (commit 64520a3):

  git worktree add /tmp/upstream 64520a3cec59c8c3db0bd5d5636395d969005c71
  python3 tools/compat/cpp_api.py dump /tmp/upstream \\
      -o tests/compat/upstream_cpp_api.txt
  python3 tools/compat/cpp_api.py probe tests/compat/upstream_cpp_api.txt \\
      -o tests/compat/api_surface_probe.cc
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile

# Headers that pull in all the others (directly or through their own
# includes). The dump checks that every public header was reached.
TOP_HEADERS = [
    "spectral_model.hh",
    "simulation_driver.hh",
    "data_dumper.hh",
    "interfacer.hh",
    "coulomb_law.hh",
    "regularized_coulomb_law.hh",
    "cohesive_law_viscoelastic.hh",
    "rate_and_state_law.hh",
    "convolution_manager.hh",
    "ring_buffer.hh",
]
# spectral_convolution_manager.hh has no include guard upstream; it is
# reached through spectral_model.hh.

# Template arguments used to check member function templates that have no
# explicit specialization in the headers. Each listed instantiation must
# keep compiling.
TEMPLATE_ARGS = {
    "Dumper::dump": [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]],
    "Dumper::dump_text": [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]],
    "Dumper::dump_binary": [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]],
    "PointsDumper::dump_text": [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]],
    "PointsDumper::dump_binary": [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]],
    "cRacklet::is_equal": [["Real"]],
    "cRacklet::is_negative": [["Real"]],
    "operator<<": [["Real"]],
}

# Class templates are checked for these arguments.
CLASS_TEMPLATE_ARGS = {
    "RingBuffer": ["Real"],
    "Interfacer": ["_linear_coupled_cohesive", "_viscoelastic_coupled_cohesive",
                   "_rate_and_state", "_weakening_rate_and_state",
                   "_regularized_rate_and_state",
                   "_regularized_weakening_rate_and_state"],
}


# --------------------------------------------------------------------------
# Dump
# --------------------------------------------------------------------------
def public_headers(src_dir):
    """The CRACKLET_LIBRARY_PUBLIC_HDRS list of src/CMakeLists.txt."""
    text = open(os.path.join(src_dir, "src", "CMakeLists.txt")).read()
    match = re.search(r"set\(CRACKLET_LIBRARY_PUBLIC_HDRS(.*?)\)", text, re.S)
    return sorted(match.group(1).split())


def include_flags():
    """Include directories for FFTW and GSL headers."""
    flags = []
    for var in ("CRACKLET_COMPAT_INCLUDES",):
        if os.environ.get(var):
            flags += ["-I" + d for d in os.environ[var].split(os.pathsep)]
    for prefix in ("/opt/homebrew/include", "/usr/local/include"):
        if os.path.isdir(prefix):
            flags.append("-I" + prefix)
    return flags


def system_include_flags():
    """libclang from pip does not know where the system C++ headers are; ask
    the system compiler."""
    try:
        out = subprocess.run(["c++", "-E", "-x", "c++", "-v", "-"], input="",
                             capture_output=True, text=True).stderr
    except OSError:
        return []
    flags, inside = [], False
    for line in out.splitlines():
        if line.startswith("#include <...> search starts here"):
            inside = True
        elif line.startswith("End of search list"):
            inside = False
        elif inside:
            path = line.strip().replace(" (framework directory)", "")
            if path.endswith("(framework directory)"):
                continue
            flags += ["-isystem", path]
    return flags


def norm_type(spelling):
    """Canonical type spelling without standard-library implementation
    details, so dumps made with libstdc++ and libc++ compare equal."""
    s = spelling
    s = re.sub(r"\bstd::(__1|__cxx11|__debug)::", "std::", s)
    s = re.sub(r",\s*std::allocator<[^<>]*(<[^<>]*>)?[^<>]*>", "", s)
    s = re.sub(r",\s*std::char_traits<char>", "", s)
    s = s.replace("std::basic_string<char>", "std::string")
    s = s.replace("std::basic_ifstream<char>", "std::ifstream")
    s = s.replace("std::basic_fstream<char>", "std::fstream")
    s = s.replace("std::basic_ofstream<char>", "std::ofstream")
    s = s.replace("std::basic_ostream<char>", "std::ostream")
    s = s.replace("std::basic_istream<char>", "std::istream")
    s = s.replace("std::basic_stringstream<char>", "std::stringstream")
    s = s.replace("std::basic_ostringstream<char>", "std::ostringstream")
    s = re.sub(r"\s+", " ", s).strip()
    s = s.replace(" *", "*").replace(" &", "&")
    return s


def dump(src_dir):
    import clang.cindex as ci
    from clang.cindex import CursorKind as K, AccessSpecifier as A
    libclang = os.environ.get("CRACKLET_LIBCLANG")
    if not libclang and sys.platform == "darwin":
        # The libclang of the pip package is older than the C++ headers of
        # recent macOS SDKs; Apple's own libclang matches them.
        for candidate in ("/Library/Developer/CommandLineTools/usr/lib/libclang.dylib",
                          "/Applications/Xcode.app/Contents/Developer/Toolchains/"
                          "XcodeDefault.xctoolchain/usr/lib/libclang.dylib"):
            if os.path.exists(candidate):
                libclang = candidate
                break
    if libclang:
        ci.Config.set_library_file(libclang)
    else:
        try:
            ci.conf.lib
        except Exception:
            # Distribution packages of the bindings (python3-clang) may not
            # find the shared library by its plain name
            import glob
            candidates = sorted(glob.glob("/usr/lib/llvm-*/lib/libclang.so*") +
                                glob.glob("/usr/lib/*/libclang-*.so*"), reverse=True)
            if not candidates:
                raise
            ci.Config.set_library_file(candidates[0])

    src = os.path.realpath(os.path.join(src_dir, "src"))
    headers = public_headers(src_dir)
    with tempfile.TemporaryDirectory() as tmp:
        tu_file = os.path.join(tmp, "all_headers.cc")
        with open(tu_file, "w") as f:
            for h in TOP_HEADERS:
                f.write('#include "%s"\n' % h)
        args = ["-x", "c++", "-std=c++17", "-I" + src] + include_flags() + system_include_flags()
        index = ci.Index.create()
        tu = index.parse(tu_file, args=args)
        errors = [d for d in tu.diagnostics if d.severity >= ci.Diagnostic.Error]
        if errors:
            for d in errors:
                print(d, file=sys.stderr)
            sys.exit("cpp_api.py: the headers do not parse, see above")

        entries = []
        seen_files = set()

        def in_public_header(c):
            loc = c.location
            if loc.file is None:
                return False
            path = os.path.realpath(loc.file.name)
            if os.path.dirname(path) != src:
                return False
            name = os.path.basename(path)
            if name in headers:
                seen_files.add(name)
                return True
            return False

        def qual_name(c):
            parts = []
            while c is not None and c.kind != K.TRANSLATION_UNIT:
                parts.append(c.spelling)
                c = c.semantic_parent
            return "::".join(reversed(parts))

        def access(c):
            return {A.PUBLIC: "public", A.PROTECTED: "protected",
                    A.PRIVATE: "private"}.get(c.access_specifier, "public")

        def default_texts(fn):
            out = []
            for p in fn.get_arguments():
                toks = [t.spelling for t in p.get_tokens()]
                if "=" in toks:
                    out.append(" ".join(toks[toks.index("=") + 1:]))
                else:
                    out.append(None)
            return out

        def template_params(c):
            out = []
            for ch in c.get_children():
                if ch.kind == K.TEMPLATE_TYPE_PARAMETER:
                    out.append("class " + ch.spelling)
                elif ch.kind == K.TEMPLATE_NON_TYPE_PARAMETER:
                    out.append(ch.type.spelling + " " + ch.spelling)
            return out

        def function_entry(c, scope, kind):
            params = [ch.type.spelling for ch in c.get_children() if ch.kind == K.PARM_DECL]
            canon = []
            for ch in c.get_children():
                if ch.kind == K.PARM_DECL:
                    canon.append(norm_type(ch.type.get_canonical().spelling))
            if c.kind == K.FUNCTION_TEMPLATE:
                ret = c.result_type.spelling if c.result_type.spelling else ""
            else:
                ret = c.result_type.spelling
            defaults = []
            for ch in c.get_children():
                if ch.kind == K.PARM_DECL:
                    toks = [t.spelling for t in ch.get_tokens()]
                    defaults.append(" ".join(toks[toks.index("=") + 1:]) if "=" in toks else None)
            e = {
                "kind": kind,
                "scope": scope,
                "name": c.spelling,
                "access": access(c) if scope and not scope.startswith("cRacklet") else "public",
                "params": params,
                "params_canonical": canon,
                "return": ret,
                "return_canonical": norm_type(c.result_type.get_canonical().spelling),
                "const": c.is_const_method() if kind in ("method", "method_template") else False,
                "static": c.is_static_method() if kind in ("method", "method_template") else False,
                "virtual": c.is_virtual_method() if kind == "method" else False,
                "pure": c.is_pure_virtual_method() if kind == "method" else False,
                "defaults": defaults,
                "file": os.path.basename(c.location.file.name),
            }
            if kind.endswith("template"):
                e["template_params"] = template_params(c)
            if c.kind == K.CONSTRUCTOR:
                e["explicit"] = "explicit" in [t.spelling for t in c.get_tokens()][:3]
            return e

        def signature_key(m):
            return (m.spelling, tuple(norm_type(a.type.get_canonical().spelling)
                                      for a in m.get_children() if a.kind == K.PARM_DECL),
                    m.is_const_method())

        def overrides_base_method(method, cls):
            """True if a (direct or indirect) base class of cls declares a
            virtual method with the same name and parameters."""
            key = signature_key(method)
            todo = [ch.type.get_canonical().get_declaration()
                    for ch in cls.get_children() if ch.kind == K.CXX_BASE_SPECIFIER]
            while todo:
                base = todo.pop()
                for ch in base.get_children():
                    if ch.kind == K.CXX_METHOD and ch.is_virtual_method() and signature_key(ch) == key:
                        return True
                    if ch.kind == K.CXX_BASE_SPECIFIER:
                        todo.append(ch.type.get_canonical().get_declaration())
            return False

        def visit_class(c, scope_prefix, template=None):
            name = c.spelling
            qual = scope_prefix + name
            bases = []
            for ch in c.get_children():
                if ch.kind == K.CXX_BASE_SPECIFIER:
                    bases.append("%s %s%s" % (access(ch), "virtual " if "virtual" in
                                              [t.spelling for t in ch.get_tokens()] else "",
                                              ch.type.spelling))
            entries.append({
                "kind": "class_template" if template is not None else "class",
                "scope": scope_prefix.rstrip(":"),
                "name": name,
                "bases": bases,
                "template_params": template or [],
                "final": any(ch.kind == K.CXX_FINAL_ATTR for ch in c.get_children()),
                "abstract": bool(c.is_abstract_record()) if template is None else None,
                "file": os.path.basename(c.location.file.name),
            })
            for ch in c.get_children():
                acc = access(ch)
                if ch.kind == K.CXX_METHOD:
                    if acc == "private" and not ch.is_virtual_method():
                        continue
                    if acc == "private" and overrides_base_method(ch, c):
                        # A private override cannot be called by users, and a
                        # subclass overrides the base class's virtual instead.
                        continue
                    entries.append(function_entry(ch, qual, "method"))
                elif ch.kind == K.FUNCTION_TEMPLATE:
                    if acc == "private":
                        continue
                    entries.append(function_entry(ch, qual, "method_template"))
                elif ch.kind == K.CONSTRUCTOR:
                    if acc == "private":
                        continue
                    e = function_entry(ch, qual, "constructor")
                    e["name"] = name  # libclang spells template constructors differently by version
                    e["deleted"] = "delete" in [t.spelling for t in ch.get_tokens()]
                    entries.append(e)
                elif ch.kind == K.DESTRUCTOR:
                    entries.append({"kind": "destructor", "scope": qual, "name": "~" + name,
                                    "access": acc, "virtual": ch.is_virtual_method(),
                                    "file": os.path.basename(ch.location.file.name)})
                elif ch.kind in (K.FIELD_DECL, K.VAR_DECL):
                    if acc == "private":
                        continue
                    entries.append({"kind": "static_member" if ch.kind == K.VAR_DECL else "data_member",
                                    "scope": qual, "name": ch.spelling, "access": acc,
                                    "type": ch.type.spelling,
                                    "type_canonical": norm_type(ch.type.get_canonical().spelling),
                                    "file": os.path.basename(ch.location.file.name)})
                elif ch.kind in (K.STRUCT_DECL, K.CLASS_DECL) and ch.is_definition():
                    if acc == "private":
                        continue
                    visit_class(ch, qual + "::")
                elif ch.kind == K.ENUM_DECL:
                    if acc != "private":
                        visit_enum(ch, qual + "::")
                elif ch.kind in (K.TYPEDEF_DECL, K.TYPE_ALIAS_DECL):
                    if acc != "private":
                        entries.append({"kind": "typedef", "scope": qual, "name": ch.spelling,
                                        "access": acc,
                                        "type": ch.underlying_typedef_type.spelling,
                                        "type_canonical": norm_type(ch.underlying_typedef_type.get_canonical().spelling),
                                        "file": os.path.basename(ch.location.file.name)})

        def visit_enum(c, scope_prefix):
            entries.append({"kind": "enum", "scope": scope_prefix.rstrip(":"), "name": c.spelling,
                            "scoped": c.is_scoped_enum(),
                            "file": os.path.basename(c.location.file.name)})
            for v in c.get_children():
                if v.kind == K.ENUM_CONSTANT_DECL:
                    entries.append({"kind": "enumerator", "scope": scope_prefix + c.spelling,
                                    "name": v.spelling, "value": v.enum_value,
                                    "file": os.path.basename(v.location.file.name)})

        def visit_scope(cursor, ns_prefix):
            for c in cursor.get_children():
                if c.kind == K.NAMESPACE:
                    if c.spelling == "std":
                        continue
                    visit_scope(c, ns_prefix + c.spelling + "::")
                    continue
                if not in_public_header(c):
                    continue
                if c.kind in (K.CLASS_DECL, K.STRUCT_DECL) and c.is_definition():
                    visit_class(c, ns_prefix)
                elif c.kind == K.CLASS_TEMPLATE and c.is_definition():
                    visit_class(c, ns_prefix, template=template_params(c))
                elif c.kind == K.ENUM_DECL:
                    visit_enum(c, ns_prefix)
                elif c.kind == K.FUNCTION_DECL:
                    if c.semantic_parent != c.lexical_parent:
                        continue  # out-of-line definition of a declared function
                    sem = c.semantic_parent
                    if sem is not None and sem.kind in (K.CLASS_DECL, K.STRUCT_DECL, K.CLASS_TEMPLATE):
                        continue
                    entries.append(function_entry(c, ns_prefix.rstrip(":"), "function"))
                elif c.kind == K.FUNCTION_TEMPLATE:
                    sem = c.semantic_parent
                    if sem is not None and sem.kind in (K.CLASS_DECL, K.STRUCT_DECL, K.CLASS_TEMPLATE):
                        continue
                    entries.append(function_entry(c, ns_prefix.rstrip(":"), "function_template"))
                elif c.kind in (K.CXX_METHOD, K.CONVERSION_FUNCTION):
                    # Out-of-line definitions are skipped; explicit
                    # specializations of member templates are recorded,
                    # unless the template is private.
                    spec = ci.conf.lib.clang_getSpecializedCursorTemplate(c)
                    if spec is None or spec.kind != K.FUNCTION_TEMPLATE:
                        continue
                    if spec.access_specifier == A.PRIVATE:
                        continue
                    sem = c.semantic_parent
                    if sem.kind not in (K.CLASS_DECL, K.STRUCT_DECL):
                        continue
                    if c.kind == K.CONVERSION_FUNCTION:
                        entries.append({"kind": "conversion", "scope": qual_name(sem),
                                        "name": "operator " + c.result_type.spelling,
                                        "target": c.result_type.spelling,
                                        "target_canonical": norm_type(c.result_type.get_canonical().spelling),
                                        "const": c.is_const_method(),
                                        "access": access(spec),
                                        "file": os.path.basename(c.location.file.name)})
                        continue
                    e = function_entry(c, qual_name(sem), "method_specialization")
                    e["access"] = access(spec)
                    e["template"] = spec.spelling
                    toks = [t.spelling for t in c.get_tokens()]
                    # template arguments as written: name < ... > (
                    try:
                        i = toks.index(c.spelling)
                        j = toks.index("(", i)
                        e["template_args"] = " ".join(toks[i + 1:j])[1:-1].strip()
                    except ValueError:
                        e["template_args"] = ""
                    entries.append(e)
                elif c.kind == K.VAR_DECL:
                    entries.append({"kind": "variable", "scope": ns_prefix.rstrip(":"),
                                    "name": c.spelling, "type": c.type.spelling,
                                    "type_canonical": norm_type(c.type.get_canonical().spelling),
                                    "file": os.path.basename(c.location.file.name)})
                elif c.kind in (K.TYPEDEF_DECL, K.TYPE_ALIAS_DECL):
                    entries.append({"kind": "typedef", "scope": ns_prefix.rstrip(":"), "name": c.spelling,
                                    "access": "public",
                                    "type": c.underlying_typedef_type.spelling,
                                    "type_canonical": norm_type(c.underlying_typedef_type.get_canonical().spelling),
                                    "file": os.path.basename(c.location.file.name)})

        visit_scope(tu.cursor, "")

    # Macros: read from the header text, ignoring macros that a header
    # defines and undefines again.
    for h in headers:
        text = open(os.path.join(src, h)).read()
        defined = re.findall(r"^[ \t]*#[ \t]*define[ \t]+(\w+)(\([^)]*\))?[ \t]*(.*)$", text, re.M)
        undefined = set(re.findall(r"^\s*#\s*undef\s+(\w+)", text, re.M))
        for name, args, value in defined:
            if name in undefined:
                continue
            entries.append({"kind": "macro", "scope": "", "name": name,
                            "args": args, "value": value.strip(), "file": h})

    seen_files |= {e["file"] for e in entries}
    missing = sorted(set(headers) - seen_files)
    # Headers that only hold inline definitions declare nothing new.
    missing = [h for h in missing if not h.endswith("_inline_impl.hh")]
    # rate_and_state_formulations.hh is included inside RateAndStateLaw and
    # holds private structs only
    missing = [h for h in missing if h != "rate_and_state_formulations.hh"]
    if missing:
        print("cpp_api.py: note: no public declaration found in " + ", ".join(missing), file=sys.stderr)

    # Merge duplicates (a class reached through several includes is visited once
    # by libclang, but explicit specializations may be declared twice).
    unique = {}
    for e in entries:
        unique[json.dumps(e, sort_keys=True)] = e
    lines = sorted(unique, key=lambda s: (entry_key(json.loads(s)), s))
    return [json.loads(s) for s in lines]


# --------------------------------------------------------------------------
# Comparison
# --------------------------------------------------------------------------
def qualified(e):
    return (e["scope"] + "::" if e.get("scope") else "") + e["name"]


def entry_key(e):
    """Identity of an entry: what must exist in the new tree."""
    k = e["kind"]
    if k in ("method", "constructor", "function", "method_template", "function_template",
             "method_specialization"):
        return (k, qualified(e), tuple(e.get("params_canonical", [])), e.get("const", False),
                e.get("template_args", ""))
    if k == "conversion":
        return (k, e["scope"], e["target_canonical"], e["const"])
    return (k, qualified(e))


def describe(e):
    k = e["kind"]
    if k in ("method", "constructor", "function", "method_template", "function_template",
             "method_specialization"):
        pre = ""
        if e.get("template_params"):
            pre = "template<%s> " % ", ".join(e["template_params"])
        flags = []
        if e.get("static"):
            pre += "static "
        if e.get("virtual"):
            pre += "virtual "
        params = []
        for p, d in zip(e["params"], e.get("defaults") or [None] * len(e["params"])):
            params.append(p + (" = " + d if d is not None else ""))
        name = qualified(e)
        if e.get("template_args"):
            name += "<%s>" % e["template_args"]
        s = "%s%s%s(%s)" % (pre, (e["return"] + " ") if k != "constructor" else "", name,
                            ", ".join(params))
        if e.get("const"):
            s += " const"
        if e.get("pure"):
            s += " = 0"
        return "%s %s" % (e.get("access", "public"), s)
    if k in ("data_member", "static_member", "variable"):
        return "%s %s%s %s" % (e.get("access", "public"),
                               "static " if k == "static_member" else "", e["type"], qualified(e))
    if k == "typedef":
        return "typedef %s %s" % (e["type"], qualified(e))
    if k == "enumerator":
        return "enumerator %s = %s" % (qualified(e), e["value"])
    if k == "macro":
        return "#define %s%s %s" % (e["name"], e["args"], e["value"])
    if k in ("class", "class_template"):
        s = "class " + qualified(e)
        if e.get("template_params"):
            s = "template<%s> %s" % (", ".join(e["template_params"]), s)
        if e.get("bases"):
            s += " : " + ", ".join(e["bases"])
        return s
    if k == "conversion":
        return "%s %s::%s()%s" % (e["access"], e["scope"], e["name"], " const" if e["const"] else "")
    if k == "destructor":
        return "%s %s%s()" % (e["access"], "virtual " if e["virtual"] else "", qualified(e))
    return "%s %s" % (k, qualified(e))


def compare(old, new):
    """Return (incompatible, changed_details, added) lists of strings."""
    new_by_key = {entry_key(e): e for e in new}
    old_keys = {entry_key(e) for e in old}
    new_by_name = {}
    for e in new:
        new_by_name.setdefault((e["kind"], qualified(e)), []).append(e)

    removed, changed, added = [], [], []
    for e in old:
        k = entry_key(e)
        n = new_by_key.get(k)
        if n is None:
            alts = new_by_name.get((e["kind"], qualified(e)), [])
            if alts:
                changed.append("signature changed: %s\n    now: %s" % (
                    describe(e), "\n    now: ".join(describe(a) for a in alts)))
            else:
                removed.append("removed: " + describe(e))
            continue
        diffs = []
        for field in ("access", "virtual", "pure", "static", "return_canonical", "type_canonical",
                      "value", "explicit", "deleted", "final", "bases", "scoped", "abstract"):
            if field in e and e.get(field) != n.get(field):
                # a class that stopped being abstract is compatible, one that
                # became abstract cannot be instantiated or subclassed as before
                if field == "abstract" and not n.get(field):
                    continue
                # a protected member made public is compatible
                if field == "access" and e[field] == "protected" and n.get(field) == "public":
                    continue
                if field == "final" and not n.get(field):
                    continue
                if field == "explicit" and not n.get(field):
                    continue
                diffs.append("%s %r -> %r" % (field, e.get(field), n.get(field)))
        if "defaults" in e and e["defaults"] != n.get("defaults"):
            for i, (a, b) in enumerate(zip(e["defaults"], n.get("defaults") or [])):
                if a is not None and not same_default(a, b):
                    diffs.append("default of parameter %d %r -> %r" % (i + 1, a, b))
        if e["kind"] == "macro" and (e["value"] != n["value"] or e["args"] != n["args"]):
            diffs.append("macro value %r -> %r" % (e["value"], n["value"]))
        if diffs:
            changed.append("changed: %s\n    %s" % (describe(e), "; ".join(diffs)))
    old_classes = {qualified(e) for e in old if e["kind"] in ("class", "class_template")}
    for e in new:
        if entry_key(e) in old_keys:
            continue
        if e["kind"] == "method" and e.get("pure") and e.get("scope") in old_classes:
            # every user subclass of an upstream class would have to implement it
            changed.append("new pure virtual function in upstream class %s: %s\n"
                           "    user subclasses that do not implement it no longer compile"
                           % (e["scope"], describe(e)))
        else:
            added.append("added: " + describe(e))
    return removed, changed, added


def same_default(a, b):
    if b is None:
        return False
    if a.replace(" ", "") == b.replace(" ", ""):
        return True
    try:
        return float(a.rstrip("fF")) == float(b.rstrip("fF"))
    except ValueError:
        return False


# --------------------------------------------------------------------------
# Probe generation
# --------------------------------------------------------------------------
PROBE_HEADER = """\
/**
 * @file   api_surface_probe.cc
 *
 * @brief  Compile-time check of the public C++ API of upstream cRacklet
 *
 * GENERATED FILE, do not edit. It is written by
 *
 *   python3 tools/compat/cpp_api.py probe tests/compat/upstream_cpp_api.txt \\
 *       -o tests/compat/api_surface_probe.cc
 *
 * from the snapshot of the API of upstream cRacklet 64520a3 (see
 * tests/compat/README.md). Every public or protected member, free function,
 * enumerator, typedef and macro of the snapshot is checked:
 *
 *   - functions by converting their address to the exact pointer type of the
 *     upstream signature (overloads added later do not matter), and default
 *     arguments by calling them with the defaulted arguments left out;
 *   - virtual functions by overriding them in a derived class with the
 *     `override` keyword; that class overrides every virtual function of the
 *     class and its bases and must not be abstract, so a pure virtual function
 *     added to a class users subclass is caught;
 *   - constructors by calling them from a derived class;
 *   - data members, typedefs and enumerators by their types and values.
 *
 * Protected members are reached from classes derived from the class that
 * declares them, as a user subclass would. This file compiles if and only if
 * the current headers still offer everything upstream offered with the same
 * signatures. Additions are not checked.
 */
#include <type_traits>
#include <utility>
"""


def cpp_ident(s):
    return re.sub(r"\W", "_", s)


def generate_probe(entries, snapshot_name):
    out = [PROBE_HEADER]
    for h in TOP_HEADERS:
        out.append('#include "%s"' % h)
    out.append("")
    out.append("// Macros")
    for e in entries:
        if e["kind"] == "macro":
            out.append("#ifndef %s\n#error \"macro %s of upstream cRacklet is no longer defined\"\n#endif"
                       % (e["name"], e["name"]))
    out.append("")

    classes = [e for e in entries if e["kind"] in ("class", "class_template")]
    by_scope = {}
    for e in entries:
        by_scope.setdefault(e.get("scope", ""), []).append(e)
    # names of types nested in each class, to qualify them inside probes of
    # other (nested) classes
    nested_types = {}
    for e in entries:
        if e["kind"] in ("class", "class_template", "enum", "typedef") and e.get("scope") \
           and not e["scope"].startswith("cRacklet"):
            nested_types.setdefault(e["scope"], set()).add(e["name"])

    def qualify_nested(spelling, enclosing):
        """Qualify names of types nested in the enclosing classes of a nested
        class (they are not found from a class derived from the nested one)."""
        s = spelling
        for outer in enclosing:
            for n in nested_types.get(outer, ()):
                s = re.sub(r"(?<![\w:])%s\b" % re.escape(n), outer + "::" + n, s)
        return s

    class_by_qual = {qualified(c): c for c in classes}

    def enclosing_of(q):
        parts = q.split("::")
        return ["::".join(parts[:i]) for i in range(1, len(parts))]

    def resolve_base(spelling, from_qual):
        """Snapshot class named by a base specifier written in from_qual."""
        name = re.sub(r"<.*>$", "", spelling.split()[-1])
        parts = from_qual.split("::")[:-1]
        for i in range(len(parts), -1, -1):
            candidate = "::".join(parts[:i] + [name])
            if candidate in class_by_qual:
                return candidate
        return None

    def chain_virtuals(q):
        """(declaring class, method) for every virtual method of class q and
        of its bases, the most derived declaration first."""
        seen, out, todo = set(), [], [q]
        while todo:
            scope = todo.pop(0)
            for m in by_scope.get(scope, []):
                if m["kind"] == "method" and m["virtual"]:
                    key = (m["name"], tuple(m["params_canonical"]), m["const"])
                    if key not in seen:
                        seen.add(key)
                        out.append((scope, m))
            for b in class_by_qual[scope].get("bases", []):
                base = resolve_base(b, scope)
                if base is not None:
                    todo.append(base)
        return out

    counter = [0]

    def uid():
        counter[0] += 1
        return counter[0]

    for cls in classes:
        qual = qualified(cls)
        enclosing = []
        parts = qual.split("::")
        for i in range(1, len(parts)):
            enclosing.append("::".join(parts[:i]))
        members = by_scope.get(qual, [])
        instantiations = [None]
        if cls["kind"] == "class_template":
            instantiations = CLASS_TEMPLATE_ARGS.get(cls["name"])
            if not instantiations:
                out.append("// class template %s: no template arguments listed, not checked\n" % qual)
                continue
        for targ in instantiations:
            T = qual if targ is None else "%s<%s>" % (qual, targ)
            P = "Probe_%s%s" % (cpp_ident(qual), "" if targ is None else "_" + cpp_ident(targ))
            body, overrides, ctors = [], [], []

            def qualify(spelling, enclosing, _targ=targ, _tparams=cls.get("template_params") or []):
                # names of the template parameters are not visible in a
                # derived class: replace them by the template arguments
                s = qualify_nested(spelling, enclosing)
                if _targ is not None:
                    s = substitute(s, _tparams, [_targ])
                return s

            for m in members:
                k = m["kind"]
                if k == "method":
                    params = [qualify(p, enclosing) for p in m["params"]]
                    ret = qualify(m["return"], enclosing)
                    sig = "%s (%s::*)(%s)%s" % (ret, T, ", ".join(params), " const" if m["const"] else "")
                    if m["static"]:
                        sig = "%s (*)(%s)" % (ret, ", ".join(params))
                    body.append("    // %s" % describe(m))
                    if m["access"] == "private":
                        # a private virtual cannot be named, only overridden
                        pass
                    else:
                        body.append("    (void)static_cast<%s>(&%s::%s);" % (sig, P, m["name"]))
                        body += default_calls(m, P, params, static=m["static"])
                elif k == "method_template":
                    key = qualified(m)
                    for args in TEMPLATE_ARGS.get(key, []):
                        params = [substitute(qualify(p, enclosing), m["template_params"], args) for p in m["params"]]
                        ret = substitute(qualify(m["return"], enclosing), m["template_params"], args)
                        sig = "%s (%s::*)(%s)%s" % (ret, T, ", ".join(params), " const" if m["const"] else "")
                        if m["static"]:
                            sig = "%s (*)(%s)" % (ret, ", ".join(params))
                        body.append("    // %s with %s" % (describe(m), ", ".join(args)))
                        body.append("    (void)static_cast<%s>(&%s::template %s<%s>);" % (
                            sig, P, m["name"], ", ".join(args)))
                    if key not in TEMPLATE_ARGS:
                        body.append("    // %s: checked through its explicit specializations" % describe(m))
                elif k == "constructor":
                    if m.get("deleted"):
                        continue
                    params = [qualify(p, enclosing) for p in m["params"]]
                    n_required = sum(1 for d in m["defaults"] if d is None)
                    for n in range(n_required, len(params) + 1):
                        ctors.append((m, params[:n]))
                elif k == "destructor":
                    if m["virtual"]:
                        body.append("    static_assert(std::has_virtual_destructor<%s>::value, \"%s\");"
                                    % (T, describe(m)))
                elif k == "data_member":
                    typ = qualify(m["type"], enclosing)
                    body.append("    // %s" % describe(m))
                    body.append("    (void)static_cast<%s %s::*>(&%s::%s);" % (typ, T, P, m["name"]))
                elif k == "static_member":
                    typ = qualify(m["type"], enclosing)
                    body.append("    // %s" % describe(m))
                    body.append("    static_assert(std::is_same<decltype(%s::%s), %s>::value, \"%s\");"
                                % (P, m["name"], typ, describe(m)))
                elif k == "typedef":
                    typ = qualify(m["type"], enclosing)
                    body.append("    static_assert(std::is_same<%s::%s, %s>::value, \"%s\");"
                                % (P, m["name"], typ, describe(m)))
            for e in by_scope.get(qual, []):
                if e["kind"] == "method_specialization":
                    params = [qualify(p, enclosing) for p in e["params"]]
                    ret = qualify(e["return"], enclosing)
                    sig = "%s (%s::*)(%s)%s" % (ret, T, ", ".join(params), " const" if e["const"] else "")
                    if e["static"]:
                        sig = "%s (*)(%s)" % (ret, ", ".join(params))
                    body.append("    // %s" % describe(e))
                    body.append("    (void)static_cast<%s>(&%s::template %s<%s>);" % (
                        sig, P, e["name"], e["template_args"]))

            for e in by_scope.get(qual, []):
                if e["kind"] == "conversion":
                    src = ("const %s &" if e["const"] else "%s &") % T
                    body.append("    static_assert(std::is_convertible<%s, %s>::value, \"%s\");"
                                % (src, qualify(e["target"], enclosing), describe(e)))

            if cls.get("final"):
                out.append("// %s is final: members are checked from outside\n" % T)
                continue
            out.append("// %s" % describe(cls))
            out.append("struct %s : %s {" % (P, T))
            out.append("  static void check() {")
            out += body
            out.append("  }")
            out.append("};")
            # A subclass that overrides every virtual function upstream
            # declared, in the class and its bases, must not be abstract: a
            # pure virtual function added later makes it abstract.
            for scope, m in chain_virtuals(qual):
                if scope == qual:
                    params = [qualify(p, enclosing) for p in m["params"]]
                    ret = qualify(m["return"], enclosing)
                else:
                    params = [qualify_nested(p, enclosing_of(scope)) for p in m["params"]]
                    ret = qualify_nested(m["return"], enclosing_of(scope))
                overrides.append("  %s %s(%s)%s override { throw 0; } // upstream: %s"
                                 % (ret, m["name"], ", ".join(params), " const" if m["const"] else "",
                                    describe(m)))
            out.append("// every virtual function of %s (and its bases) that a subclass can override" % T)
            out.append("struct %s_overrides : %s {" % (P, T))
            out += overrides
            out.append("};")
            out.append("static_assert(!std::is_abstract<%s_overrides>::value, \"a subclass of %s that "
                       "overrides every upstream virtual function is abstract: a pure virtual function "
                       "was added\");" % (P, T))
            for m, params in ctors:
                cname = "%s_ctor%d" % (P, uid())
                args = ", ".join("std::forward<%s>(a%d)" % (p, i) for i, p in enumerate(params))
                decl = ", ".join("%s a%d" % (p, i) for i, p in enumerate(params))
                out.append("// %s with %d argument(s)" % (describe(m), len(params)))
                out.append("struct %s : %s { %s(%s) : %s(%s) {} };" % (cname, T, cname, decl, T, args))
            out.append("")

    # Free functions, variables, enumerators, typedefs at namespace scope
    out.append("namespace compat_probe_free {")
    out.append("inline void check() {")
    for e in entries:
        k = e["kind"]
        if e.get("scope") and k not in ("enumerator",) and not e["scope"].startswith("cRacklet"):
            continue
        q = qualified(e)
        if k == "function":
            out.append("  // %s" % describe(e))
            out.append("  (void)static_cast<%s (*)(%s)>(&%s);" % (e["return"], ", ".join(e["params"]), q))
            out += default_calls(e, None, e["params"], static=True, free=q)
        elif k == "function_template":
            for args in TEMPLATE_ARGS.get(q, []):
                params = [substitute(p, e["template_params"], args) for p in e["params"]]
                ret = substitute(e["return"], e["template_params"], args)
                out.append("  // %s with %s" % (describe(e), ", ".join(args)))
                out.append("  (void)static_cast<%s (*)(%s)>(&%s <%s>);" % (ret, ", ".join(params), q, ", ".join(args)))
        elif k == "variable":
            out.append("  static_assert(std::is_same<decltype(%s), %s>::value, \"%s\");" % (q, e["type"], describe(e)))
        elif k == "enumerator":
            out.append("  static_assert(static_cast<long long>(%s) == %d, \"%s\");" % (q, e["value"], describe(e)))
        elif k == "typedef" and not e.get("scope"):
            out.append("  static_assert(std::is_same<%s, %s>::value, \"%s\");" % (q, e["type"], describe(e)))
        elif k == "typedef":
            out.append("  static_assert(std::is_same<%s, %s>::value, \"%s\");" % (q, e["type"], describe(e)))
    out.append("}")
    out.append("}")
    out.append("")
    out.append("int main() {")
    out.append("  compat_probe_free::check();")
    for cls in classes:
        qual = qualified(cls)
        insts = [None] if cls["kind"] == "class" else CLASS_TEMPLATE_ARGS.get(cls["name"], [])
        if cls.get("final"):
            continue
        for targ in insts:
            P = "Probe_%s%s" % (cpp_ident(qual), "" if targ is None else "_" + cpp_ident(targ))
            out.append("  %s::check();" % P)
    out.append("  return 0;")
    out.append("}")
    return "\n".join(attach_descriptions(out)) + "\n"


def attach_descriptions(lines):
    """Move the description comment that precedes a group of checks to the
    end of each check line: a compiler error then shows the upstream
    declaration that the failing line checks."""
    out, description = [], None
    for line in lines:
        stripped = line.strip()
        is_check = stripped.startswith("(void)") or stripped.startswith("static_assert")
        if stripped.startswith("// ") and line.startswith("  ") and not is_check:
            description = stripped[3:]
            continue
        if is_check and description:
            out.append("%s // upstream: %s" % (line, description))
            continue
        description = None
        out.append(line)
    return out


def substitute(spelling, template_params, args):
    s = spelling
    for p, a in zip(template_params, args):
        words = p.split()
        if len(words) < 2:
            continue  # unnamed template parameter
        name = words[-1]
        s = re.sub(r"\b%s\b" % re.escape(name), a, s)
    return s


def default_calls(m, P, params, static=False, free=None):
    """Calls that leave out each defaulted trailing argument."""
    out = []
    defaults = m.get("defaults") or []
    n_required = sum(1 for d in defaults if d is None)
    for n in range(n_required, len(params)):
        args = ", ".join("std::declval<%s>()" % (p if "&" in p else p) for p in params[:n])
        if free:
            out.append("  (void)sizeof((%s(%s), 0)); // defaults after argument %d" % (free, args, n))
        elif static:
            out.append("    (void)sizeof((%s::%s(%s), 0)); // defaults after argument %d"
                       % (P, m["name"], args, n))
        else:
            out.append("    (void)sizeof((std::declval<%s &>().%s(%s), 0)); // defaults after argument %d"
                       % (P, m["name"], args, n))
    return out


def generate_sizes(entries):
    """A program that prints size, alignment and number of virtual functions
    of every class of the snapshot, to compare the ABI of two builds."""
    out = ["// Generated by tools/compat/cpp_api.py sizes", "#include <cstdio>",
           "#include <type_traits>"]
    out += ['#include "%s"' % h for h in TOP_HEADERS]
    out.append("int main() {")
    for e in entries:
        if e["kind"] not in ("class", "class_template"):
            continue
        q = qualified(e)
        insts = [q]
        if e["kind"] == "class_template":
            insts = ["%s<%s>" % (q, a) for a in CLASS_TEMPLATE_ARGS.get(e["name"], [])[:1]]
        for t in insts:
            out.append('  std::printf("%%-60s size %%4zu align %%2zu polymorphic %%d\\n", "%s", sizeof(%s), alignof(%s), (int)std::is_polymorphic<%s>::value);'
                       % (t, t, t, t))
    out.append("  return 0;")
    out.append("}")
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------
def read_snapshot(path):
    entries = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        entries.append(json.loads(line))
    return entries


def write_snapshot(entries, path, source):
    lines = ["# Public C++ API of cRacklet, written by tools/compat/cpp_api.py dump",
             "# Source: %s" % source,
             "# One JSON object per line. Regenerate, do not edit."]
    for e in entries:
        lines.append(json.dumps(e, sort_keys=True))
    text = "\n".join(lines) + "\n"
    if path in (None, "-"):
        sys.stdout.write(text)
    else:
        open(path, "w").write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dump")
    d.add_argument("src_dir")
    d.add_argument("-o", "--output")
    d.add_argument("--source-label", help="text for the Source line of the header")
    c = sub.add_parser("diff")
    c.add_argument("old")
    c.add_argument("new")
    c.add_argument("--no-added", action="store_true")
    k = sub.add_parser("check")
    k.add_argument("snapshot")
    k.add_argument("src_dir")
    p = sub.add_parser("probe")
    p.add_argument("snapshot")
    p.add_argument("-o", "--output")
    z = sub.add_parser("sizes", help="write a program printing the size of every class")
    z.add_argument("snapshot")
    z.add_argument("-o", "--output")
    args = ap.parse_args()

    if args.cmd == "dump":
        entries = dump(args.src_dir)
        write_snapshot(entries, args.output, args.source_label or os.path.abspath(args.src_dir))
    elif args.cmd == "diff":
        removed, changed, added = compare(read_snapshot(args.old), read_snapshot(args.new))
        for s in removed + changed:
            print(s)
        if not args.no_added:
            for s in added:
                print(s)
        print("%d removed, %d changed, %d added" % (len(removed), len(changed), len(added)))
        sys.exit(1 if removed or changed else 0)
    elif args.cmd == "check":
        # Exit code 77 tells ctest that the check could not run
        # (SKIP_RETURN_CODE in tests/compat/CMakeLists.txt)
        try:
            import clang.cindex  # noqa: F401
        except ImportError:
            print("libclang Python bindings not found (pip install libclang): not run")
            sys.exit(77)
        try:
            current = dump(args.src_dir)
        except Exception as error:
            if type(error).__name__ == "LibclangError":
                print("libclang could not be loaded (%s): not run" % error)
                sys.exit(77)
            raise
        removed, changed, added = compare(read_snapshot(args.snapshot), current)
        for line in removed + changed:
            print(line)
        print("%d removed, %d changed, %d added (additions are allowed)"
              % (len(removed), len(changed), len(added)))
        sys.exit(1 if removed or changed else 0)
    elif args.cmd == "sizes":
        text = generate_sizes(read_snapshot(args.snapshot))
        if args.output:
            open(args.output, "w").write(text)
        else:
            sys.stdout.write(text)
    elif args.cmd == "probe":
        text = generate_probe(read_snapshot(args.snapshot), args.snapshot)
        if args.output:
            open(args.output, "w").write(text)
        else:
            sys.stdout.write(text)


if __name__ == "__main__":
    main()
