# Sphinx configuration for the PyMC++ user documentation (pymcpp).
#
# Local build:
#   pip install -r docs/requirements.txt && sphinx-build docs docs/_build
# pymcpp must be importable for the API reference. docs/requirements.txt pins
# the release, which Read the Docs installs (see .readthedocs.yaml): the
# reference is that of the release, not of this checkout. To document a module
# built from the checkout, install the other requirements only.

import os
import shutil
import subprocess
from pathlib import Path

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
