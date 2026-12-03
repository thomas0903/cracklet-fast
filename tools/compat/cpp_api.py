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
  sizes SNAPSHOT [-o FILE]  write a program that prints the size of every
                            class, to compare the ABI of two builds

The dump uses libclang (pip install libclang). The probe needs nothing but
a C++17 compiler, so the test that compiles it runs everywhere.

How the snapshot of upstream was made (commit 64520a3):

  git worktree add /tmp/upstream 64520a3cec59c8c3db0bd5d5636395d969005c71
  python3 tools/compat/cpp_api.py dump /tmp/upstream \\
      --source-label "upstream cRacklet 64520a3cec59c8c3db0bd5d5636395d969005c71" \\
      -o tests/compat/upstream_cpp_api.txt
  python3 tools/compat/cpp_api.py probe tests/compat/upstream_cpp_api.txt \\
      -o tests/compat/api_surface_probe.cc

A dump is one JSON object per declaration. The keys every entry has are kind,
scope, name and file; the other keys depend on the kind (see function_entry()
and the add_* methods of ApiCollector). After a libclang upgrade, compare a dump of upstream
with tests/compat/upstream_cpp_api.txt: a difference points at the function
that reads that kind of declaration.
"""

import argparse
import glob
import json
import os
import re
import subprocess
import sys
import tempfile

# The bindings are needed by dump and check only. Without them, check reports
# the test as skipped instead of failing.
try:
    import clang.cindex as cindex
    from clang.cindex import AccessSpecifier, CursorKind
except ImportError:
    cindex = None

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
DUMPED_TYPES = [["CrackProfile"], ["std::vector<Real>"], ["std::vector<UInt>"]]
TEMPLATE_ARGS = {
    "Dumper::dump": DUMPED_TYPES,
    "Dumper::dump_text": DUMPED_TYPES,
    "Dumper::dump_binary": DUMPED_TYPES,
    "PointsDumper::dump_text": DUMPED_TYPES,
    "PointsDumper::dump_binary": DUMPED_TYPES,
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

# The libclang of the pip package is older than the C++ headers of recent
# macOS SDKs; Apple's own libclang matches them.
APPLE_LIBCLANG = [
    "/Library/Developer/CommandLineTools/usr/lib/libclang.dylib",
    "/Applications/Xcode.app/Contents/Developer/Toolchains/"
    "XcodeDefault.xctoolchain/usr/lib/libclang.dylib",
]

# Kinds of entries that describe a function. They share the keys written by
# function_entry() and are told apart by their parameter types.
FUNCTION_KINDS = ("method", "constructor", "function", "method_template",
                  "function_template", "method_specialization")

# Spellings of standard library types that differ between libstdc++ and libc++
# or carry the default template arguments, replaced by the plain name.
STD_TYPE_NAMES = [
    ("std::basic_string<char>", "std::string"),
    ("std::basic_ifstream<char>", "std::ifstream"),
    ("std::basic_fstream<char>", "std::fstream"),
    ("std::basic_ofstream<char>", "std::ofstream"),
    ("std::basic_ostream<char>", "std::ostream"),
    ("std::basic_istream<char>", "std::istream"),
    ("std::basic_stringstream<char>", "std::stringstream"),
    ("std::basic_ostringstream<char>", "std::ostringstream"),
]


def is_class_scope(scope):
    """True for the scope of a class member. Namespace scopes start with
    cRacklet; the empty scope is the global namespace."""
    return bool(scope) and not scope.startswith("cRacklet")


def qualified(entry):
    """The qualified name of an entry, as written in C++."""
    return (entry["scope"] + "::" if entry.get("scope") else "") + entry["name"]


def write_output(text, path):
    """Write text to the file at path, or to stdout if path is None."""
    if path is None:
        sys.stdout.write(text)
    else:
        with open(path, "w") as f:
            f.write(text)


# --------------------------------------------------------------------------
# Dump
# --------------------------------------------------------------------------
def public_headers(src_dir):
    """The CRACKLET_LIBRARY_PUBLIC_HDRS list of src/CMakeLists.txt."""
    with open(os.path.join(src_dir, "src", "CMakeLists.txt")) as f:
        text = f.read()
    match = re.search(r"set\(CRACKLET_LIBRARY_PUBLIC_HDRS(.*?)\)", text, re.S)
    return sorted(match.group(1).split())


def include_flags():
    """Include directories for FFTW and GSL headers: those listed in
    CRACKLET_COMPAT_INCLUDES, then the usual Homebrew and /usr/local ones."""
    flags = []
    if os.environ.get("CRACKLET_COMPAT_INCLUDES"):
        flags += ["-I" + d for d in os.environ["CRACKLET_COMPAT_INCLUDES"].split(os.pathsep)]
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
            # Apple's compiler marks framework directories with a suffix.
            flags += ["-isystem", line.strip().replace(" (framework directory)", "")]
    return flags


def norm_type(spelling):
    """Canonical type spelling without standard-library implementation
    details, so dumps made with libstdc++ and libc++ compare equal."""
    s = spelling
    s = re.sub(r"\bstd::(__1|__cxx11|__debug)::", "std::", s)
    s = re.sub(r",\s*std::allocator<[^<>]*(<[^<>]*>)?[^<>]*>", "", s)
    s = re.sub(r",\s*std::char_traits<char>", "", s)
    for long_name, short_name in STD_TYPE_NAMES:
        s = s.replace(long_name, short_name)
    s = re.sub(r"\s+", " ", s).strip()
    s = s.replace(" *", "*").replace(" &", "&")
    return s


def load_libclang():
    """Point the bindings at a libclang that parses the system headers: the
    one named by CRACKLET_LIBCLANG, Apple's on macOS, or the default one."""
    library = os.environ.get("CRACKLET_LIBCLANG")
    if not library and sys.platform == "darwin":
        library = next((path for path in APPLE_LIBCLANG if os.path.exists(path)), None)
    if library:
        cindex.Config.set_library_file(library)
        return
    try:
        cindex.conf.lib
    except Exception:
        # Distribution packages of the bindings (python3-clang) may not
        # find the shared library by its plain name
        candidates = sorted(glob.glob("/usr/lib/llvm-*/lib/libclang.so*") +
                            glob.glob("/usr/lib/*/libclang-*.so*"), reverse=True)
        if not candidates:
            raise
        cindex.Config.set_library_file(candidates[0])


def parse_headers(src, work_dir):
    """Parse one file that includes TOP_HEADERS. Exits if the headers do not
    parse: a dump of a partial parse would report false removals."""
    tu_file = os.path.join(work_dir, "all_headers.cc")
    with open(tu_file, "w") as f:
        for header in TOP_HEADERS:
            f.write('#include "%s"\n' % header)
    args = ["-x", "c++", "-std=c++17", "-I" + src] + include_flags() + system_include_flags()
    tu = cindex.Index.create().parse(tu_file, args=args)
    errors = [d for d in tu.diagnostics if d.severity >= cindex.Diagnostic.Error]
    if errors:
        for d in errors:
            print(d, file=sys.stderr)
        sys.exit("cpp_api.py: the headers do not parse, see above")
    return tu


def access_of(cursor):
    """public, protected or private. Declarations outside a class count as
    public."""
    return {AccessSpecifier.PUBLIC: "public", AccessSpecifier.PROTECTED: "protected",
            AccessSpecifier.PRIVATE: "private"}.get(cursor.access_specifier, "public")


def file_of(cursor):
    return os.path.basename(cursor.location.file.name)


def qualified_name(cursor):
    """Qualified name of a declaration, from its semantic parents."""
    parts = []
    while cursor is not None and cursor.kind != CursorKind.TRANSLATION_UNIT:
        parts.append(cursor.spelling)
        cursor = cursor.semantic_parent
    return "::".join(reversed(parts))


def tokens_of(cursor):
    return [t.spelling for t in cursor.get_tokens()]


def declared_in_class(cursor):
    """True for a member written outside its class (an out-of-line
    definition or specialization), which the class visit already covers."""
    parent = cursor.semantic_parent
    return parent is not None and parent.kind in (CursorKind.CLASS_DECL, CursorKind.STRUCT_DECL,
                                                  CursorKind.CLASS_TEMPLATE)


def parameters_of(cursor):
    return [child for child in cursor.get_children() if child.kind == CursorKind.PARM_DECL]


def default_argument(parameter):
    """The default argument of a parameter as written, or None."""
    tokens = tokens_of(parameter)
    return " ".join(tokens[tokens.index("=") + 1:]) if "=" in tokens else None


def template_params(cursor):
    """Template parameters of a class or function template, as written in a
    template<...> list."""
    params = []
    for child in cursor.get_children():
        if child.kind == CursorKind.TEMPLATE_TYPE_PARAMETER:
            params.append("class " + child.spelling)
        elif child.kind == CursorKind.TEMPLATE_NON_TYPE_PARAMETER:
            params.append(child.type.spelling + " " + child.spelling)
    return params


def type_fields(clang_type):
    """The type of a data member, variable or typedef as written and in the
    form that compares equal across standard libraries."""
    return {"type": clang_type.spelling,
            "type_canonical": norm_type(clang_type.get_canonical().spelling)}


def function_entry(cursor, scope, kind):
    """Entry of a function of any of the FUNCTION_KINDS. The canonical
    parameter types identify an overload; the types as written and the
    default arguments are what a user sees."""
    params = parameters_of(cursor)
    is_method = kind in ("method", "method_template")
    entry = {
        "kind": kind,
        "scope": scope,
        "name": cursor.spelling,
        "access": access_of(cursor) if is_class_scope(scope) else "public",
        "params": [p.type.spelling for p in params],
        "params_canonical": [norm_type(p.type.get_canonical().spelling) for p in params],
        "return": cursor.result_type.spelling,
        "return_canonical": norm_type(cursor.result_type.get_canonical().spelling),
        "const": cursor.is_const_method() if is_method else False,
        "static": cursor.is_static_method() if is_method else False,
        "virtual": cursor.is_virtual_method() if kind == "method" else False,
        "pure": cursor.is_pure_virtual_method() if kind == "method" else False,
        "defaults": [default_argument(p) for p in params],
        "file": file_of(cursor),
    }
    if kind.endswith("template"):
        entry["template_params"] = template_params(cursor)
    if cursor.kind == CursorKind.CONSTRUCTOR:
        entry["explicit"] = "explicit" in tokens_of(cursor)[:3]
    return entry


def signature_key(method):
    """What makes two methods the same for overriding: name, canonical
    parameter types and const."""
    return (method.spelling,
            tuple(norm_type(p.type.get_canonical().spelling) for p in parameters_of(method)),
            method.is_const_method())


def base_classes(cls):
    """Declarations of the direct base classes of cls."""
    return [child.type.get_canonical().get_declaration()
            for child in cls.get_children() if child.kind == CursorKind.CXX_BASE_SPECIFIER]


def overrides_base_method(method, cls):
    """True if a (direct or indirect) base class of cls declares a
    virtual method with the same name and parameters."""
    key = signature_key(method)
    todo = base_classes(cls)
    while todo:
        base = todo.pop()
        for child in base.get_children():
            if (child.kind == CursorKind.CXX_METHOD and child.is_virtual_method()
                    and signature_key(child) == key):
                return True
        todo += base_classes(base)
    return False


class ApiCollector:
    """Walks the parsed headers and collects one entry per public declaration.

    visit_scope() and visit_class() dispatch on the cursor kind to one add_*
    method per kind of declaration. A libclang upgrade that changes how a
    declaration is reported shows up as a difference in the dump of upstream
    for that kind only.
    """

    def __init__(self, src, headers):
        self.src = src
        self.headers = headers
        self.entries = []
        # Public headers in which a declaration was found
        self.seen_files = set()
        K = CursorKind
        self.scope_handlers = {
            K.CLASS_DECL: self.add_class,
            K.STRUCT_DECL: self.add_class,
            K.CLASS_TEMPLATE: self.add_class_template,
            K.ENUM_DECL: self.add_enum,
            K.FUNCTION_DECL: self.add_free_function,
            K.FUNCTION_TEMPLATE: self.add_free_function_template,
            K.CXX_METHOD: self.add_member_specialization,
            K.CONVERSION_FUNCTION: self.add_member_specialization,
            K.VAR_DECL: self.add_variable,
            K.TYPEDEF_DECL: self.add_typedef,
            K.TYPE_ALIAS_DECL: self.add_typedef,
        }
        self.member_handlers = {
            K.CXX_METHOD: self.add_method,
            K.FUNCTION_TEMPLATE: self.add_method_template,
            K.CONSTRUCTOR: self.add_constructor,
            K.DESTRUCTOR: self.add_destructor,
            K.FIELD_DECL: self.add_data_member,
            K.VAR_DECL: self.add_data_member,
            K.STRUCT_DECL: self.add_nested_class,
            K.CLASS_DECL: self.add_nested_class,
            K.ENUM_DECL: self.add_member_enum,
            K.TYPEDEF_DECL: self.add_member_typedef,
            K.TYPE_ALIAS_DECL: self.add_member_typedef,
        }

    def in_public_header(self, cursor):
        """True if cursor is declared in one of the public headers of src."""
        if cursor.location.file is None:
            return False
        path = os.path.realpath(cursor.location.file.name)
        if os.path.dirname(path) != self.src:
            return False
        name = os.path.basename(path)
        if name in self.headers:
            self.seen_files.add(name)
            return True
        return False

    # Namespace scope ------------------------------------------------------

    def visit_scope(self, cursor, namespace_prefix):
        """Collect the declarations of a namespace (or of the translation
        unit) that are written in a public header."""
        for child in cursor.get_children():
            if child.kind == CursorKind.NAMESPACE:
                if child.spelling != "std":
                    self.visit_scope(child, namespace_prefix + child.spelling + "::")
            elif self.in_public_header(child):
                handler = self.scope_handlers.get(child.kind)
                if handler is not None:
                    handler(child, namespace_prefix)

    def add_class(self, cursor, namespace_prefix):
        if cursor.is_definition():
            self.visit_class(cursor, namespace_prefix)

    def add_class_template(self, cursor, namespace_prefix):
        if cursor.is_definition():
            self.visit_class(cursor, namespace_prefix, template=template_params(cursor))

    def add_enum(self, cursor, namespace_prefix):
        self.visit_enum(cursor, namespace_prefix)

    def add_free_function(self, cursor, namespace_prefix):
        if cursor.semantic_parent != cursor.lexical_parent:
            return  # out-of-line definition of a declared function
        if declared_in_class(cursor):
            return
        self.entries.append(function_entry(cursor, namespace_prefix.rstrip(":"), "function"))

    def add_free_function_template(self, cursor, namespace_prefix):
        if declared_in_class(cursor):
            return
        self.entries.append(function_entry(cursor, namespace_prefix.rstrip(":"),
                                           "function_template"))

    def add_member_specialization(self, cursor, namespace_prefix):
        """A member function written outside its class. Out-of-line
        definitions are skipped: the class visit has them. Explicit
        specializations of member templates are recorded, unless the
        template is private."""
        template = cindex.conf.lib.clang_getSpecializedCursorTemplate(cursor)
        if template is None or template.kind != CursorKind.FUNCTION_TEMPLATE:
            return
        if template.access_specifier == AccessSpecifier.PRIVATE:
            return
        cls = cursor.semantic_parent
        if cls.kind not in (CursorKind.CLASS_DECL, CursorKind.STRUCT_DECL):
            return
        if cursor.kind == CursorKind.CONVERSION_FUNCTION:
            self.entries.append(self.conversion_entry(cursor, cls, template))
            return
        entry = function_entry(cursor, qualified_name(cls), "method_specialization")
        entry["access"] = access_of(template)
        entry["template"] = template.spelling
        entry["template_args"] = specialization_args(cursor)
        self.entries.append(entry)

    @staticmethod
    def conversion_entry(cursor, cls, template):
        target = cursor.result_type
        return {"kind": "conversion", "scope": qualified_name(cls),
                "name": "operator " + target.spelling,
                "target": target.spelling,
                "target_canonical": norm_type(target.get_canonical().spelling),
                "const": cursor.is_const_method(),
                "access": access_of(template),
                "file": file_of(cursor)}

    def add_variable(self, cursor, namespace_prefix):
        entry = {"kind": "variable", "scope": namespace_prefix.rstrip(":"),
                 "name": cursor.spelling, "file": file_of(cursor)}
        entry.update(type_fields(cursor.type))
        self.entries.append(entry)

    def add_typedef(self, cursor, namespace_prefix):
        self.entries.append(typedef_entry(cursor, namespace_prefix.rstrip(":"), "public"))

    # Class scope ----------------------------------------------------------

    def visit_class(self, cursor, scope_prefix, template=None):
        """Collect a class (or class template, then template holds its
        parameters) and its members that a user can name or override."""
        name = cursor.spelling
        bases = []
        for child in cursor.get_children():
            if child.kind == CursorKind.CXX_BASE_SPECIFIER:
                virtual = "virtual " if "virtual" in tokens_of(child) else ""
                bases.append("%s %s%s" % (access_of(child), virtual, child.type.spelling))
        self.entries.append({
            "kind": "class_template" if template is not None else "class",
            "scope": scope_prefix.rstrip(":"),
            "name": name,
            "bases": bases,
            "template_params": template or [],
            "final": any(child.kind == CursorKind.CXX_FINAL_ATTR for child in cursor.get_children()),
            "abstract": bool(cursor.is_abstract_record()) if template is None else None,
            "file": file_of(cursor),
        })
        qual = scope_prefix + name
        for child in cursor.get_children():
            handler = self.member_handlers.get(child.kind)
            if handler is None:
                continue
            # Private members are not part of the API, except virtual
            # methods (add_method) and destructors, whose access decides
            # whether users can delete objects of the class.
            if access_of(child) == "private" and child.kind not in (CursorKind.CXX_METHOD,
                                                                    CursorKind.DESTRUCTOR):
                continue
            handler(child, cursor, qual)

    def add_method(self, cursor, cls, qual):
        if access_of(cursor) == "private":
            if not cursor.is_virtual_method():
                return
            if overrides_base_method(cursor, cls):
                # A private override cannot be called by users, and a
                # subclass overrides the base class's virtual instead.
                return
        self.entries.append(function_entry(cursor, qual, "method"))

    def add_method_template(self, cursor, cls, qual):
        self.entries.append(function_entry(cursor, qual, "method_template"))

    def add_constructor(self, cursor, cls, qual):
        entry = function_entry(cursor, qual, "constructor")
        entry["name"] = cls.spelling  # libclang spells template constructors differently by version
        entry["deleted"] = "delete" in tokens_of(cursor)
        self.entries.append(entry)

    def add_destructor(self, cursor, cls, qual):
        self.entries.append({"kind": "destructor", "scope": qual, "name": "~" + cls.spelling,
                             "access": access_of(cursor), "virtual": cursor.is_virtual_method(),
                             "file": file_of(cursor)})

    def add_data_member(self, cursor, cls, qual):
        kind = "static_member" if cursor.kind == CursorKind.VAR_DECL else "data_member"
        entry = {"kind": kind, "scope": qual, "name": cursor.spelling,
                 "access": access_of(cursor), "file": file_of(cursor)}
        entry.update(type_fields(cursor.type))
        self.entries.append(entry)

    def add_nested_class(self, cursor, cls, qual):
        if cursor.is_definition():
            self.visit_class(cursor, qual + "::")

    def add_member_enum(self, cursor, cls, qual):
        self.visit_enum(cursor, qual + "::")

    def add_member_typedef(self, cursor, cls, qual):
        self.entries.append(typedef_entry(cursor, qual, access_of(cursor)))

    # Both scopes ----------------------------------------------------------

    def visit_enum(self, cursor, scope_prefix):
        """Collect an enum and its enumerators with their values."""
        self.entries.append({"kind": "enum", "scope": scope_prefix.rstrip(":"),
                             "name": cursor.spelling, "scoped": cursor.is_scoped_enum(),
                             "file": file_of(cursor)})
        for value in cursor.get_children():
            if value.kind == CursorKind.ENUM_CONSTANT_DECL:
                self.entries.append({"kind": "enumerator", "scope": scope_prefix + cursor.spelling,
                                     "name": value.spelling, "value": value.enum_value,
                                     "file": file_of(value)})


def typedef_entry(cursor, scope, access):
    entry = {"kind": "typedef", "scope": scope, "name": cursor.spelling, "access": access,
             "file": file_of(cursor)}
    entry.update(type_fields(cursor.underlying_typedef_type))
    return entry


def specialization_args(cursor):
    """Template arguments of an explicit specialization as written, from the
    tokens name < ... > ( of its declaration."""
    tokens = tokens_of(cursor)
    try:
        name_at = tokens.index(cursor.spelling)
        paren_at = tokens.index("(", name_at)
    except ValueError:
        return ""
    return " ".join(tokens[name_at + 1:paren_at])[1:-1].strip()


def macro_entries(src, headers):
    """Macros, read from the header text. Macros that a header defines and
    undefines again are local to it and skipped."""
    entries = []
    for header in headers:
        with open(os.path.join(src, header)) as f:
            text = f.read()
        defined = re.findall(r"^[ \t]*#[ \t]*define[ \t]+(\w+)(\([^)]*\))?[ \t]*(.*)$", text, re.M)
        undefined = set(re.findall(r"^\s*#\s*undef\s+(\w+)", text, re.M))
        for name, args, value in defined:
            if name not in undefined:
                entries.append({"kind": "macro", "scope": "", "name": name,
                                "args": args, "value": value.strip(), "file": header})
    return entries


def report_headers_without_declarations(headers, seen_files):
    """A public header with no declaration in the dump may mean it was not
    reached from TOP_HEADERS. This is a note, not an error."""
    missing = sorted(set(headers) - seen_files)
    # Headers that only hold inline definitions declare nothing new.
    missing = [h for h in missing if not h.endswith("_inline_impl.hh")]
    # rate_and_state_formulations.hh is included inside RateAndStateLaw and
    # holds private structs only
    missing = [h for h in missing if h != "rate_and_state_formulations.hh"]
    if missing:
        print("cpp_api.py: note: no public declaration found in " + ", ".join(missing), file=sys.stderr)


def unique_sorted(entries):
    """Entries without duplicates, sorted by identity. libclang visits a
    class reached through several includes once, but explicit
    specializations may be declared twice."""
    unique = {json.dumps(e, sort_keys=True) for e in entries}
    lines = sorted(unique, key=lambda s: (entry_key(json.loads(s)), s))
    return [json.loads(s) for s in lines]


def dump(src_dir):
    """The public API of the cRacklet source tree src_dir, as a sorted list
    of entries."""
    load_libclang()
    src = os.path.realpath(os.path.join(src_dir, "src"))
    headers = public_headers(src_dir)
    collector = ApiCollector(src, headers)
    with tempfile.TemporaryDirectory() as work_dir:
        tu = parse_headers(src, work_dir)
        collector.visit_scope(tu.cursor, "")
    entries = collector.entries + macro_entries(src, headers)
    report_headers_without_declarations(headers, collector.seen_files | {e["file"] for e in entries})
    return unique_sorted(entries)


# --------------------------------------------------------------------------
# Comparison
# --------------------------------------------------------------------------
def entry_key(e):
    """Identity of an entry: what must exist in the new tree."""
    k = e["kind"]
    if k in FUNCTION_KINDS:
        return (k, qualified(e), tuple(e.get("params_canonical", [])), e.get("const", False),
                e.get("template_args", ""))
    if k == "conversion":
        return (k, e["scope"], e["target_canonical"], e["const"])
    return (k, qualified(e))


def describe(e):
    """One line of C++-like text for an entry, used in reports and in the
    comments of the probe."""
    k = e["kind"]
    if k in FUNCTION_KINDS:
        pre = ""
        if e.get("template_params"):
            pre = "template<%s> " % ", ".join(e["template_params"])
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


# Fields compared between an old entry and the new entry with the same key
COMPARED_FIELDS = ("access", "virtual", "pure", "static", "return_canonical", "type_canonical",
                   "value", "explicit", "deleted", "final", "bases", "scoped", "abstract")


def compatible_change(field, old_value, new_value):
    """True for a change of field that code written against the old entry
    survives."""
    # A class that stopped being abstract or final, or a constructor that
    # stopped being explicit, accepts everything it accepted before.
    if field in ("abstract", "final", "explicit"):
        return not new_value
    # A protected member made public is compatible
    if field == "access":
        return old_value == "protected" and new_value == "public"
    return False


def same_default(a, b):
    """True if default argument texts a and b give the same value."""
    if b is None:
        return False
    if a.replace(" ", "") == b.replace(" ", ""):
        return True
    try:
        return float(a.rstrip("fF")) == float(b.rstrip("fF"))
    except ValueError:
        return False


def incompatible_changes(old, new):
    """What changed between two entries with the same key in a way that can
    break user code, as a list of short texts."""
    diffs = []
    for field in COMPARED_FIELDS:
        if field in old and old.get(field) != new.get(field) \
           and not compatible_change(field, old.get(field), new.get(field)):
            diffs.append("%s %r -> %r" % (field, old.get(field), new.get(field)))
    if "defaults" in old and old["defaults"] != new.get("defaults"):
        for i, (a, b) in enumerate(zip(old["defaults"], new.get("defaults") or [])):
            if a is not None and not same_default(a, b):
                diffs.append("default of parameter %d %r -> %r" % (i + 1, a, b))
    if old["kind"] == "macro" and (old["value"] != new["value"] or old["args"] != new["args"]):
        diffs.append("macro value %r -> %r" % (old["value"], new["value"]))
    return diffs


def compare(old, new):
    """Return (removed, changed, added) lists of strings. Removed and changed
    entries are incompatibilities."""
    new_by_key = {entry_key(e): e for e in new}
    old_keys = {entry_key(e) for e in old}
    new_by_name = {}
    for e in new:
        new_by_name.setdefault((e["kind"], qualified(e)), []).append(e)

    removed, changed, added = [], [], []
    for e in old:
        n = new_by_key.get(entry_key(e))
        if n is None:
            alternatives = new_by_name.get((e["kind"], qualified(e)), [])
            if alternatives:
                changed.append("signature changed: %s\n    now: %s" % (
                    describe(e), "\n    now: ".join(describe(a) for a in alternatives)))
            else:
                removed.append("removed: " + describe(e))
            continue
        diffs = incompatible_changes(e, n)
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
    """s with every character that cannot appear in a C++ identifier
    replaced by an underscore."""
    return re.sub(r"\W", "_", s)


def probe_name(qual, template_arg):
    """Name of the struct that checks class qual (instantiated with
    template_arg if it is a class template)."""
    return "Probe_%s%s" % (cpp_ident(qual), "" if template_arg is None else "_" + cpp_ident(template_arg))


def enclosing_scopes(qual):
    """The classes (or namespaces) that enclose qual, outermost first."""
    parts = qual.split("::")
    return ["::".join(parts[:i]) for i in range(1, len(parts))]


def substitute(spelling, template_params, args):
    """spelling with each named template parameter replaced by its
    argument."""
    s = spelling
    for p, a in zip(template_params, args):
        words = p.split()
        if len(words) < 2:
            continue  # unnamed template parameter
        name = words[-1]
        s = re.sub(r"\b%s\b" % re.escape(name), a, s)
    return s


def function_pointer_type(ret, params, class_type=None, const=False):
    """Pointer type of a free or static function (class_type None) or of a
    member function of class_type."""
    if class_type is None:
        return "%s (*)(%s)" % (ret, ", ".join(params))
    return "%s (%s::*)(%s)%s" % (ret, class_type, ", ".join(params), " const" if const else "")


def nb_required_params(entry):
    return sum(1 for d in entry.get("defaults") or [] if d is None)


def default_argument_calls(entry, params, callee, indent):
    """Calls of callee that leave out each defaulted trailing argument, in
    unevaluated context."""
    lines = []
    for n in range(nb_required_params(entry), len(params)):
        args = ", ".join("std::declval<%s>()" % p for p in params[:n])
        lines.append("%s(void)sizeof((%s(%s), 0)); // defaults after argument %d"
                     % (indent, callee, args, n))
    return lines


class ClassInstantiation:
    """A class of the snapshot as checked by one probe struct: the class
    itself, or a class template with one argument from CLASS_TEMPLATE_ARGS."""

    def __init__(self, writer, cls, template_arg):
        self.writer = writer
        self.qual = qualified(cls)
        self.template_arg = template_arg
        self.template_params = cls.get("template_params") or []
        self.enclosing = enclosing_scopes(self.qual)
        # The checked type and the name of the struct derived from it
        self.type = self.qual if template_arg is None else "%s<%s>" % (self.qual, template_arg)
        self.probe = probe_name(self.qual, template_arg)

    def qualify(self, spelling):
        """A type spelled in the class, made valid in a derived class:
        nested types of enclosing classes are qualified, and the names of
        template parameters (not visible there) become the arguments."""
        s = self.writer.qualify_nested(spelling, self.enclosing)
        if self.template_arg is not None:
            s = substitute(s, self.template_params, [self.template_arg])
        return s

    def method_pointer_type(self, ret, params, entry):
        return function_pointer_type(ret, params, None if entry["static"] else self.type,
                                     entry["const"])


class ProbeWriter:
    """Writes the C++ file that checks every entry of a snapshot (see
    PROBE_HEADER for what it checks and how)."""

    def __init__(self, entries):
        self.entries = entries
        self.classes = [e for e in entries if e["kind"] in ("class", "class_template")]
        self.class_by_qual = {qualified(c): c for c in self.classes}
        self.entries_by_scope = {}
        for e in entries:
            self.entries_by_scope.setdefault(e.get("scope", ""), []).append(e)
        # Names of the types nested in each class, to qualify them inside
        # probes of other (nested) classes
        self.nested_types = {}
        for e in entries:
            if e["kind"] in ("class", "class_template", "enum", "typedef") \
               and is_class_scope(e.get("scope")):
                self.nested_types.setdefault(e["scope"], set()).add(e["name"])
        # Numbers the constructor checks: their struct names must be unique
        self.nb_constructor_probes = 0
        self.member_checks = {
            "method": self.method_check,
            "method_template": self.method_template_check,
            "destructor": self.destructor_check,
            "data_member": self.data_member_check,
            "static_member": self.static_member_check,
            "typedef": self.member_typedef_check,
        }
        self.free_checks = {
            "function": self.function_check,
            "function_template": self.function_template_check,
            "variable": self.variable_check,
            "enumerator": self.enumerator_check,
            "typedef": self.typedef_check,
        }

    def write(self):
        out = [PROBE_HEADER]
        for h in TOP_HEADERS:
            out.append('#include "%s"' % h)
        out.append("")
        out += self.macro_checks()
        out.append("")
        for cls in self.classes:
            out += self.class_probes(cls)
        out += self.free_probe()
        out += self.main_function()
        return "\n".join(attach_descriptions(out)) + "\n"

    def macro_checks(self):
        lines = ["// Macros"]
        for e in self.entries:
            if e["kind"] == "macro":
                lines.append("#ifndef %s\n#error \"macro %s of upstream cRacklet is no longer defined\"\n#endif"
                             % (e["name"], e["name"]))
        return lines

    def instantiations(self, cls):
        """Template arguments a class is checked with: [None] for a class."""
        if cls["kind"] == "class":
            return [None]
        return CLASS_TEMPLATE_ARGS.get(cls["name"], [])

    def qualify_nested(self, spelling, enclosing):
        """Qualify names of types nested in the enclosing classes of a nested
        class (they are not found from a class derived from the nested one)."""
        s = spelling
        for outer in enclosing:
            for n in self.nested_types.get(outer, ()):
                s = re.sub(r"(?<![\w:])%s\b" % re.escape(n), outer + "::" + n, s)
        return s

    def resolve_base(self, spelling, from_qual):
        """Snapshot class named by a base specifier written in from_qual."""
        name = re.sub(r"<.*>$", "", spelling.split()[-1])
        parts = from_qual.split("::")[:-1]
        for i in range(len(parts), -1, -1):
            candidate = "::".join(parts[:i] + [name])
            if candidate in self.class_by_qual:
                return candidate
        return None

    def chain_virtuals(self, qual):
        """(declaring class, method) for every virtual method of class qual and
        of its bases, the most derived declaration first."""
        seen, out, todo = set(), [], [qual]
        while todo:
            scope = todo.pop(0)
            for m in self.entries_by_scope.get(scope, []):
                if m["kind"] == "method" and m["virtual"]:
                    key = (m["name"], tuple(m["params_canonical"]), m["const"])
                    if key not in seen:
                        seen.add(key)
                        out.append((scope, m))
            for b in self.class_by_qual[scope].get("bases", []):
                base = self.resolve_base(b, scope)
                if base is not None:
                    todo.append(base)
        return out

    # Classes --------------------------------------------------------------

    def class_probes(self, cls):
        """The checks of one class, for each of its instantiations."""
        instantiations = self.instantiations(cls)
        if not instantiations:
            return ["// class template %s: no template arguments listed, not checked\n" % qualified(cls)]
        lines = []
        for template_arg in instantiations:
            lines += self.instantiation_probe(cls, ClassInstantiation(self, cls, template_arg))
        return lines

    def instantiation_probe(self, cls, inst):
        """A struct derived from the class whose check() names every member,
        a struct that overrides every virtual function, and one struct per
        way of calling each constructor."""
        if cls.get("final"):
            return ["// %s is final: members are checked from outside\n" % inst.type]
        members = self.entries_by_scope.get(inst.qual, [])
        body = []
        for m in members:
            check = self.member_checks.get(m["kind"])
            if check is not None:
                body += check(m, inst)
        for m in members:
            if m["kind"] == "method_specialization":
                body += self.specialization_check(m, inst)
        for m in members:
            if m["kind"] == "conversion":
                body += self.conversion_check(m, inst)
        lines = ["// %s" % describe(cls),
                 "struct %s : %s {" % (inst.probe, inst.type),
                 "  static void check() {"]
        lines += body
        lines += ["  }", "};"]
        lines += self.overrides_probe(inst)
        for m in members:
            if m["kind"] == "constructor" and not m.get("deleted"):
                lines += self.constructor_probes(m, inst)
        lines.append("")
        return lines

    def method_check(self, m, inst):
        params = [inst.qualify(p) for p in m["params"]]
        ret = inst.qualify(m["return"])
        lines = ["    // %s" % describe(m)]
        # A private virtual cannot be named, only overridden
        if m["access"] != "private":
            lines.append("    (void)static_cast<%s>(&%s::%s);"
                         % (inst.method_pointer_type(ret, params, m), inst.probe, m["name"]))
            if m["static"]:
                callee = "%s::%s" % (inst.probe, m["name"])
            else:
                callee = "std::declval<%s &>().%s" % (inst.probe, m["name"])
            lines += default_argument_calls(m, params, callee, "    ")
        return lines

    def method_template_check(self, m, inst):
        key = qualified(m)
        lines = []
        for args in TEMPLATE_ARGS.get(key, []):
            params = [substitute(inst.qualify(p), m["template_params"], args) for p in m["params"]]
            ret = substitute(inst.qualify(m["return"]), m["template_params"], args)
            lines.append("    // %s with %s" % (describe(m), ", ".join(args)))
            lines.append("    (void)static_cast<%s>(&%s::template %s<%s>);" % (
                inst.method_pointer_type(ret, params, m), inst.probe, m["name"], ", ".join(args)))
        if key not in TEMPLATE_ARGS:
            lines.append("    // %s: checked through its explicit specializations" % describe(m))
        return lines

    def destructor_check(self, m, inst):
        if not m["virtual"]:
            return []
        return ["    static_assert(std::has_virtual_destructor<%s>::value, \"%s\");"
                % (inst.type, describe(m))]

    def data_member_check(self, m, inst):
        return ["    // %s" % describe(m),
                "    (void)static_cast<%s %s::*>(&%s::%s);"
                % (inst.qualify(m["type"]), inst.type, inst.probe, m["name"])]

    def static_member_check(self, m, inst):
        return ["    // %s" % describe(m),
                "    static_assert(std::is_same<decltype(%s::%s), %s>::value, \"%s\");"
                % (inst.probe, m["name"], inst.qualify(m["type"]), describe(m))]

    def member_typedef_check(self, m, inst):
        return ["    static_assert(std::is_same<%s::%s, %s>::value, \"%s\");"
                % (inst.probe, m["name"], inst.qualify(m["type"]), describe(m))]

    def specialization_check(self, m, inst):
        params = [inst.qualify(p) for p in m["params"]]
        ret = inst.qualify(m["return"])
        return ["    // %s" % describe(m),
                "    (void)static_cast<%s>(&%s::template %s<%s>);" % (
                    inst.method_pointer_type(ret, params, m), inst.probe, m["name"],
                    m["template_args"])]

    def conversion_check(self, m, inst):
        source = ("const %s &" if m["const"] else "%s &") % inst.type
        return ["    static_assert(std::is_convertible<%s, %s>::value, \"%s\");"
                % (source, inst.qualify(m["target"]), describe(m))]

    def overrides_probe(self, inst):
        """A subclass that overrides every virtual function upstream
        declared, in the class and its bases, must not be abstract: a pure
        virtual function added later makes it abstract."""
        lines = ["// every virtual function of %s (and its bases) that a subclass can override" % inst.type,
                 "struct %s_overrides : %s {" % (inst.probe, inst.type)]
        for scope, m in self.chain_virtuals(inst.qual):
            if scope == inst.qual:
                params = [inst.qualify(p) for p in m["params"]]
                ret = inst.qualify(m["return"])
            else:
                params = [self.qualify_nested(p, enclosing_scopes(scope)) for p in m["params"]]
                ret = self.qualify_nested(m["return"], enclosing_scopes(scope))
            lines.append("  %s %s(%s)%s override { throw 0; } // upstream: %s"
                         % (ret, m["name"], ", ".join(params), " const" if m["const"] else "",
                            describe(m)))
        lines.append("};")
        lines.append("static_assert(!std::is_abstract<%s_overrides>::value, \"a subclass of %s that "
                     "overrides every upstream virtual function is abstract: a pure virtual function "
                     "was added\");" % (inst.probe, inst.type))
        return lines

    def constructor_probes(self, m, inst):
        """One derived struct per number of arguments a constructor can be
        called with, its defaulted arguments left out one by one."""
        params = [inst.qualify(p) for p in m["params"]]
        lines = []
        for n in range(nb_required_params(m), len(params) + 1):
            self.nb_constructor_probes += 1
            name = "%s_ctor%d" % (inst.probe, self.nb_constructor_probes)
            args = ", ".join("std::forward<%s>(a%d)" % (p, i) for i, p in enumerate(params[:n]))
            decl = ", ".join("%s a%d" % (p, i) for i, p in enumerate(params[:n]))
            lines.append("// %s with %d argument(s)" % (describe(m), n))
            lines.append("struct %s : %s { %s(%s) : %s(%s) {} };"
                         % (name, inst.type, name, decl, inst.type, args))
        return lines

    # Namespace scope ------------------------------------------------------

    def free_probe(self):
        """Free functions, variables, enumerators (of every scope) and
        typedefs at namespace scope."""
        lines = ["namespace compat_probe_free {", "inline void check() {"]
        for e in self.entries:
            if is_class_scope(e.get("scope")) and e["kind"] != "enumerator":
                continue
            check = self.free_checks.get(e["kind"])
            if check is not None:
                lines += check(e, qualified(e))
        lines += ["}", "}", ""]
        return lines

    def function_check(self, e, qual):
        return (["  // %s" % describe(e),
                 "  (void)static_cast<%s>(&%s);" % (function_pointer_type(e["return"], e["params"]), qual)]
                + default_argument_calls(e, e["params"], qual, "  "))

    def function_template_check(self, e, qual):
        lines = []
        for args in TEMPLATE_ARGS.get(qual, []):
            params = [substitute(p, e["template_params"], args) for p in e["params"]]
            ret = substitute(e["return"], e["template_params"], args)
            lines.append("  // %s with %s" % (describe(e), ", ".join(args)))
            lines.append("  (void)static_cast<%s>(&%s <%s>);"
                         % (function_pointer_type(ret, params), qual, ", ".join(args)))
        return lines

    def variable_check(self, e, qual):
        return ["  static_assert(std::is_same<decltype(%s), %s>::value, \"%s\");"
                % (qual, e["type"], describe(e))]

    def enumerator_check(self, e, qual):
        return ["  static_assert(static_cast<long long>(%s) == %d, \"%s\");"
                % (qual, e["value"], describe(e))]

    def typedef_check(self, e, qual):
        return ["  static_assert(std::is_same<%s, %s>::value, \"%s\");"
                % (qual, e["type"], describe(e))]

    def main_function(self):
        lines = ["int main() {", "  compat_probe_free::check();"]
        for cls in self.classes:
            if cls.get("final"):
                continue
            for template_arg in self.instantiations(cls):
                lines.append("  %s::check();" % probe_name(qualified(cls), template_arg))
        lines += ["  return 0;", "}"]
        return lines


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


def generate_probe(entries):
    """The C++ file that compiles only if every entry still exists."""
    return ProbeWriter(entries).write()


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
        types = [q]
        if e["kind"] == "class_template":
            types = ["%s<%s>" % (q, a) for a in CLASS_TEMPLATE_ARGS.get(e["name"], [])[:1]]
        for t in types:
            out.append('  std::printf("%%-60s size %%4zu align %%2zu polymorphic %%d\\n", "%s", sizeof(%s), alignof(%s), (int)std::is_polymorphic<%s>::value);'
                       % (t, t, t, t))
    out.append("  return 0;")
    out.append("}")
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------
# Snapshot files and command line
# --------------------------------------------------------------------------
def read_snapshot(path):
    entries = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                entries.append(json.loads(line))
    return entries


def write_snapshot(entries, path, source):
    """Write entries one JSON object per line, after a header naming the
    source tree. path None or - means stdout."""
    lines = ["# Public C++ API of cRacklet, written by tools/compat/cpp_api.py dump",
             "# Source: %s" % source,
             "# One JSON object per line. Regenerate, do not edit."]
    lines += [json.dumps(e, sort_keys=True) for e in entries]
    write_output("\n".join(lines) + "\n", None if path == "-" else path)


def run_dump(args):
    if cindex is None:
        sys.exit("cpp_api.py: libclang Python bindings not found (pip install libclang)")
    entries = dump(args.src_dir)
    write_snapshot(entries, args.output, args.source_label or os.path.abspath(args.src_dir))


def run_diff(args):
    removed, changed, added = compare(read_snapshot(args.old), read_snapshot(args.new))
    for s in removed + changed:
        print(s)
    if not args.no_added:
        for s in added:
            print(s)
    print("%d removed, %d changed, %d added" % (len(removed), len(changed), len(added)))
    sys.exit(1 if removed or changed else 0)


def run_check(args):
    # Exit code 77 tells ctest that the check could not run
    # (SKIP_RETURN_CODE in tests/compat/CMakeLists.txt)
    if cindex is None:
        print("libclang Python bindings not found (pip install libclang): not run")
        sys.exit(77)
    try:
        current = dump(args.src_dir)
    except cindex.LibclangError as error:
        print("libclang could not be loaded (%s): not run" % error)
        sys.exit(77)
    removed, changed, added = compare(read_snapshot(args.snapshot), current)
    for line in removed + changed:
        print(line)
    print("%d removed, %d changed, %d added (additions are allowed)"
          % (len(removed), len(changed), len(added)))
    sys.exit(1 if removed or changed else 0)


def run_probe(args):
    write_output(generate_probe(read_snapshot(args.snapshot)), args.output)


def run_sizes(args):
    write_output(generate_sizes(read_snapshot(args.snapshot)), args.output)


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
    commands = {"dump": run_dump, "diff": run_diff, "check": run_check,
                "probe": run_probe, "sizes": run_sizes}
    commands[args.cmd](args)


if __name__ == "__main__":
    main()
