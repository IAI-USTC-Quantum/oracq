"""Sphinx configuration for the Chinese documentation tree.

Shares every setting with the English root configuration and overrides only
the language-specific knobs. Build with the repository root ``docs`` directory
as this tree's parent, e.g. ``sphinx-build -b html docs/zh out/docs/zh``.
"""

from pathlib import Path

_en_conf = Path(__file__).resolve().parents[1] / "conf.py"
_namespace = {"__file__": str(_en_conf)}
exec(compile(_en_conf.read_text(encoding="utf-8"), str(_en_conf), "exec"), _namespace)
globals().update(_namespace)

# Chinese overrides: Chinese UI strings, the custom zh+identifier search
# tokenizer provided by docs/_ext/search_support.py, and paths that are
# relative to this zh/ source directory.
language = "zh_CN"
html_search_language = "oracq"
html_title = "OracQ 中文文档"
html_static_path = ["../_static"]
exclude_patterns = ["_build/**"]
html_theme_options = {
    **html_theme_options,
    "announcement": (
        '<div class="oq-eco-bar">'
        '<div class="oq-eco-links">'
        '<span class="oq-eco-label">Verified FTQC Stack</span>'
        '<a class="oq-eco-pill is-active" href="https://iai-ustc-quantum.github.io/oracq/zh/">OracQ</a>'
        '<a class="oq-eco-pill" href="https://quantum-atlas-ai.github.io/OracqVerify/">OracqVerify &#8599;</a>'
        '<a class="oq-eco-pill" href="https://github.com/quantum-atlas-ai/qatlib">Qatlib &#8599;</a>'
        "</div>"
        '<div class="oq-eco-meta">'
        '<a href="https://iai-ustc-quantum.github.io/oracq/zh/roadmap.html">路线图</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://arxiv.org/abs/2610.41431">论文 &#8599;</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://github.com/IAI-USTC-Quantum/oracq">GitHub &#8599;</a>'
        '<span class="oq-eco-sep">&middot;</span>'
        '<a href="https://iai-ustc-quantum.github.io/oracq/">English</a>'
        "</div>"
        "</div>"
    ),
}
