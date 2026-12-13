# Sphinx configuration for the PyMC++ user documentation (pymcpp).
#
# Local build:
#   pip install -r docs/requirements.txt && sphinx-build docs docs/_build
# pymcpp must be importable for the API reference. docs/requirements.txt pins
# the release, which Read the Docs installs (see .readthedocs.yaml): the
# reference is that of the release, not of this checkout. To document a module
# built from the checkout, install the other requirements only.

import os
import re
import shutil
import subprocess
from pathlib import Path

from sphinx.ext.napoleon import docstring as _napoleon

# Make autodoc import the compiled pymcpp module (real docstrings) instead of
# executing the installed .pyi stub, which is not runnable Python.
os.environ["SPHINX_AUTODOC_IGNORE_NATIVE_MODULE_TYPE_STUBS"] = "1"

project = "PyMC++"
author = "OMEGA Research Group, Imperial College London"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "myst_nb",
    "sphinx_copybutton",
]

# The tutorial notebooks live in notebook/ at the repository root. Sphinx
# requires all its sources under its root directory, so they are copied to
# docs/notebooks before each build; that directory is not tracked. It was a
# symbolic link to notebook/, with which the links from one notebook to
# another were lost: they are resolved from the target of the link, outside
# of the sources.
_docs = Path(__file__).resolve().parent
_notebooks = sorted((_docs.parent / "notebook").glob("*.ipynb"))
_copies = _docs / "notebooks"
if _copies.is_symlink():
    _copies.unlink()
_copies.mkdir(exist_ok=True)
for _copy in _copies.glob("*.ipynb"):
    if _copy.name not in {_nb.name for _nb in _notebooks}:
        _copy.unlink()  # removed or renamed since the last build
for _nb in _notebooks:
    _copy = _copies / _nb.name
    if not _copy.exists() or _copy.stat().st_mtime < _nb.stat().st_mtime:
        shutil.copy2(_nb, _copy)

# The reference of the C++ library: Doxygen generates it from the headers
# (doxygen/MC++.dox, main page doxygen/MC++.txt) into _cpp/site/cpp, and Sphinx
# copies that directory into the site (html_extra_path), at cpp/: one site for
# Python and C++. Read the Docs installs Doxygen and Graphviz
# (.readthedocs.yaml). Doxygen's output goes to _cpp/doxygen.log; its
# warnings do not stop the build (the release check, `make check`, is where
# they are errors). A local build without Doxygen leaves the C++ pages out,
# with a notice; MCPP_DOCS_NO_DOXYGEN=1 leaves them out on purpose.
_doxygen_dir = _docs / "_cpp"
_doxygen_site = _doxygen_dir / "site"
html_extra_path = []
_doxygen = shutil.which("doxygen")
if os.environ.get("MCPP_DOCS_NO_DOXYGEN"):
    print("MC++ C++ reference: skipped (MCPP_DOCS_NO_DOXYGEN)")
elif _doxygen is None:
    print("MC++ C++ reference: Doxygen not found, the pages under cpp/ are left out")
else:
    shutil.rmtree(_doxygen_site, ignore_errors=True)  # no page of a removed header
    _doxygen_site.mkdir(parents=True)
    _doxyfile = (
        f"@INCLUDE = {_docs / 'doxygen' / 'MC++.dox'}\n"
        f"OUTPUT_DIRECTORY = {_doxygen_site}\n"
        "HTML_OUTPUT = cpp\nGENERATE_HTML = YES\nGENERATE_LATEX = NO\nQUIET = YES\n"
        + ("" if shutil.which("dot") else "HAVE_DOT = NO\n")
    )
    # Doxygen reads the configuration from standard input ("-"), and runs from
    # doxygen/, the directory its INPUT, IMAGE_PATH and logo are relative to. An older
    # Doxygen than the Doxyfile's (1.15) notes each setting it does not know:
    # harmless, and kept in the log with the rest.
    with open(_doxygen_dir / "doxygen.log", "w") as _log:
        subprocess.run([_doxygen, "-"], input=_doxyfile, text=True,
                       cwd=_docs / "doxygen", stdout=_log, stderr=subprocess.STDOUT,
                       check=True)
    html_extra_path = [str(_doxygen_site)]

# Render the outputs stored in the notebooks; never execute them (some, like
# ffann and ffkan, need PyTorch).
nb_execution_mode = "off"

# Render $...$ / $$...$$ LaTeX in the notebooks' markdown cells, and bare
# \begin{align} environments. Some notebooks write a displayed equation as
# $$...$$ on the lines that follow its sentence, with no blank line between:
# without myst_dmath_double_inline that is read as inline math between the
# wrong pairs of dollars, to the end of the paragraph.
myst_enable_extensions = ["dollarmath", "amsmath"]
myst_dmath_double_inline = True

# MathJax: load the mathtools extension for macros like \coloneqq used in the
# notebooks.
mathjax3_config = {
    "loader": {"load": ["[tex]/mathtools"]},
    "tex": {"packages": {"[+]": ["mathtools"]}},
}

# The docstring of a property or an attribute: Napoleon reads the text before its first colon as its type ("int: the
# order" gives the type int), which suits a docstring written so, but not one in prose ("Reduction constraints - 0:
# none" gave the type "Reduction constraints - 0").  The text before the colon is taken as a type only where it reads
# as one: words such as list, of, or, None, int, and names of classes (FFVar, PolImg.Options, RELAX_FFDET), with
# whatever is within parentheses; otherwise the docstring is written as it is.
_TYPE_WORDS = {"of", "or", "and", "None", "list", "tuple", "set", "dict", "shape", "int", "bool", "float", "str"}
_TYPE_NAME = re.compile(r"[A-Za-z_][\w.]*")


def _looks_like_type(text):
    if "(self" in text:
        return False
    while True:  # what is within parentheses, nested or not, is left out
        stripped = re.sub(r"\([^()]*\)", " ", text)
        if stripped == text:
            break
        text = stripped
    words = text.replace(",", " ").split()
    if len(words) == 1:  # a single name: Interval, FFGraph, PolImg.Options, RELAX_FFDET, int
        return _TYPE_NAME.fullmatch(words[0]) is not None and (words[0] in _TYPE_WORDS or not words[0].islower())
    # several words: each a type word or a name that cannot be an English word (FFVar, ANN, FFOp.TYPE), so that
    # "list of FFVar" and "KAN or None" are types, "Total order of the monomial" and "For FFNLPSLV" are not
    return bool(words) and all(w in _TYPE_WORDS or _code_name(w) for w in words)


def _code_name(w):
    return _TYPE_NAME.fullmatch(w) is not None and (sum(c.isupper() for c in w) > 1 or "." in w or "_" in w)


_parse_attribute = _napoleon.GoogleDocstring._parse_attribute_docstring


def _attribute_docstring(self):
    first = self._lines.get(0) if self._lines else ""
    before, colon, after = self._partition_field_on_colon(first or "")
    if colon and after and _looks_like_type(before.strip()):
        return _parse_attribute(self)
    return self._consume_to_end()


_napoleon.GoogleDocstring._parse_attribute_docstring = _attribute_docstring


def _enum_names(app, what, name, obj, options, lines):
    # pybind11 gives the property `name` of every enumeration the signature of its getter as docstring,
    # "name(self: object, /) -> str"
    if name.endswith(".name") and lines and lines[0].startswith("name(self"):
        lines[:] = ["Name of the value."]

# pybind11 documents a function with several signatures as "name(*args, **kwargs)", the line "Overloaded function.",
# then a numbered list: "1. name(self: ..., x: ...) -> ...", its text, "2. name(...)", its text.  Left as it is, every
# summary table says "name(*args, **kwargs)  Overloaded function." and the signatures are plain paragraphs.  Here the
# docstring opens with the first paragraph of text of the overloads (the tables show its first sentence), and each
# overload becomes an entry of its own, with its signature and its text (as in CRONOS's documentation).
_OVERLOAD = re.compile(r"^\d+\. (\w+)\((?:self: [\w.]+(?:, )?)?(.*)\)(?: -> (.*))?$")


def _overloads_signature(app, what, name, obj, options, signature, return_annotation):
    if signature == "(*args, **kwargs)" and "\nOverloaded function.\n" in (getattr(obj, "__doc__", None) or ""):
        return "(...)", None


def _overloads_entries(app, what, name, obj, options, lines):
    if not lines or lines[0].strip() != "Overloaded function.":
        return
    kind = "method" if what in ("method", "class") else "function"
    entries = []
    for line in lines[1:]:
        m = _OVERLOAD.match(line)
        if m:
            ret = f" -> {m.group(3)}" if m.group(3) else ""
            entries += ["", f".. py:{kind}:: {m.group(1)}({m.group(2)}){ret}", "   :no-index:", ""]
        else:
            entries.append(f"   {line}" if line.strip() else "")
    lead = []  # the first paragraph of text among the overloads: the first one may have none (a default constructor)
    for line in entries:
        if line.startswith(".. py:") or line.strip() == ":no-index:" or not line.strip():
            if lead:
                break
            continue
        lead.append(line.strip())
    lines[:] = lead + entries + [""]


def setup(app):
    app.connect("autodoc-process-docstring", _enum_names, priority=400)  # before Napoleon (500)
    app.connect("autodoc-process-signature", _overloads_signature)
    app.connect("autodoc-process-docstring", _overloads_entries)


autosummary_generate = True

autodoc_default_options = {
    "members": True,
    "undoc-members": True,
}

# Not a tutorial: the companion notebook of the JOSS paper. Not sources: what
# a local build writes under docs/ (sphinx-build docs docs/_build puts the
# pages in _build, myst-nb its copies of the notebooks in jupyter_execute, and
# Doxygen the C++ pages in _cpp), the sources of the C++ reference (doxygen/)
# and the logos (images/).
exclude_patterns = ["notebooks/joss_paper.ipynb", "_build", "jupyter_execute", "_cpp", "doxygen", "images"]

html_theme = "pydata_sphinx_theme"
html_title = "PyMC++"

# Logo of MC++ (images/, shared with the README and the Doxygen pages): the theme shows the light or the
# dark variant with its colour mode; the icon follows the browser's colour
# scheme by itself.
html_theme_options = {
    "logo": {
        "image_light": "images/mcpp-logo.svg",
        "image_dark": "images/mcpp-logo-dark.svg",
        "text": "PyMC++",
        "alt_text": "PyMC++ documentation - Home",
    },
}
html_favicon = "images/mcpp-logo-55.svg"
