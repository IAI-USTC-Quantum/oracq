"""Sphinx configuration for the English documentation tree.

Only pure-Python sources are imported here; optional backends are never faked.
The Chinese mirror tree lives under ``zh/`` with its own ``zh/conf.py`` and is
excluded from this build.
"""

import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "docs/_ext"))
project = "oracq"
author = "oracq developers"
copyright = "2026, oracq developers"
release = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
language = "en"
extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "sphinx.ext.doctest",
    "sphinxcontrib.mermaid",
    "search_support",
    "api_language_links",
]
html_search_language = "en"
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
exclude_patterns = ["archive/**", "_build/**", "README.md", "zh/**"]
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist", "fieldlist"]
myst_fence_as_directive = ["mermaid"]
myst_heading_anchors = 4
html_theme = "furo"
html_title = "OracQ"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {
    "announcement": (
        '<div class="oq-eco-bar">'
        '<div class="oq-eco-links">'
        '<span class="oq-eco-label">Verified FTQC Stack</span>'
        '<a class="oq-eco-pill is-active" href="https://iai-ustc-quantum.github.io/oracq/">OracQ</a>'
        '<a class="oq-eco-pill" href="https://quantum-atlas-ai.github.io/OracqVerify/">OracqVerify &#8599;</a>'
        '<a class="oq-eco-pill" href="https://github.com/quantum-atlas-ai/qatlib">Qatlib &#8599;</a>'
        "</div>"
        '<div class="oq-eco-meta">'
        '<a href="https://iai-ustc-quantum.github.io/oracq/roadmap.html">Roadmap</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://arxiv.org/abs/2610.41431">Paper &#8599;</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://github.com/IAI-USTC-Quantum/oracq">GitHub &#8599;</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://iai-ustc-quantum.github.io/oracq/zh/">中文</a>'
        "</div>"
        "</div>"
    ),
    "source_repository": "https://github.com/IAI-USTC-Quantum/oracq/",
    "source_branch": "main",
    "source_directory": "docs/",
    "light_css_variables": {
        "font-stack": '"DM Sans", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif',
        "font-stack--monospace": 'ui-monospace, "SFMono-Regular", Consolas, "Liberation Mono", monospace',
        "color-brand-primary": "#1d4d85",
        "color-brand-content": "#1a4a80",
        "color-background-primary": "#faf9f5",
        "color-background-secondary": "#f2f0e8",
        "color-background-hover": "#eae7dc",
        "color-background-border": "#d8d9ce",
        "color-foreground-primary": "#1e2730",
        "color-foreground-secondary": "#465463",
        "color-foreground-muted": "#667484",
        "color-sidebar-background": "#f3f1ea",
        "color-sidebar-background-border": "#d8d9ce",
        "color-announcement-background": "#12263d",
        "color-announcement-text": "#e7eff8",
        "color-code-background": "#efeee8",
    },
    "dark_css_variables": {
        "font-stack": '"DM Sans", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif',
        "font-stack--monospace": 'ui-monospace, "SFMono-Regular", Consolas, "Liberation Mono", monospace',
        "color-brand-primary": "#8ec2ff",
        "color-brand-content": "#8ec2ff",
        "color-background-primary": "#0e1621",
        "color-background-secondary": "#141f2d",
        "color-background-hover": "#1b2a3d",
        "color-background-border": "#263649",
        "color-foreground-primary": "#e8eff7",
        "color-foreground-secondary": "#aebfd2",
        "color-foreground-muted": "#7d92aa",
        "color-sidebar-background": "#111b28",
        "color-sidebar-background-border": "#223244",
        "color-announcement-background": "#0a1726",
        "color-announcement-text": "#e5effb",
        "color-code-background": "#152233",
    },
}
autodoc_typehints = "none"
autodoc_member_order = "bysource"
autodoc_default_options = {"members": True, "undoc-members": True, "show-inheritance": True}
autosummary_generate = True
napoleon_google_docstring = True
napoleon_numpy_docstring = False
napoleon_use_ivar = True
# Built-in ``type`` in annotations (e.g. ``tuple[type, ...]``) collides with
# several ``*.type`` attribute targets; Sphinx only picks among duplicates for
# display, so this hint class is suppressed here.
suppress_warnings = ["ref.python", "myst.xref_missing"]
doctest_global_setup = "from oracq import *"
