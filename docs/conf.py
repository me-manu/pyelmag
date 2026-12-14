"""Sphinx configuration for pyelmag (Markdown pages via MyST, API via autodoc)."""
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

project = "pyelmag"
author = "Manuel Meyer"
copyright = "2026, Manuel Meyer; ELMAG: M. Kachelrieß, S. Ostapchenko, R. Tomàs, M. Blytt"

# the version is defined once, in meson.build
with open(os.path.join(ROOT, "meson.build")) as f:
    release = re.search(r"version\s*:\s*'([^']+)'", f.read()).group(1)
version = release

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
]

source_suffix = {".md": "markdown", ".rst": "restructuredtext"}
exclude_patterns = ["_build", "requirements.txt"]

# MyST: GitHub-style heading anchors, so links like 03_...md#magnetic-field work
myst_heading_anchors = 4
myst_enable_extensions = ["dollarmath", "colon_fence"]
suppress_warnings = ["myst.header"]

# the Fortran extension is not built on Read the Docs
autodoc_mock_imports = ["pyelmag._elmagcore"]
autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": False}
autosummary_generate = True
napoleon_numpy_docstring = True
napoleon_google_docstring = False

html_theme = "furo"
html_title = f"pyelmag {release}"
html_theme_options = {
    "source_repository": "https://github.com/me-manu/pyelmag",
    "source_branch": "main",
    "source_directory": "docs/",
}
