"""Link generated API pages across the English and Chinese Sphinx trees."""

import posixpath
from html import escape


def add_api_language_link(app, docname, source):
    """Place a relative link to the matching API page just below the RST title."""
    if not docname.startswith("api/"):
        return
    title, separator, body = source[0].partition("\n\n")
    if not separator:
        raise ValueError(f"expected a standalone API page heading in {docname}")
    chinese = app.config.language == "zh_CN"
    here, there = ("zh", "") if chinese else ("", "zh")
    directory = posixpath.dirname(posixpath.join(here, docname))
    destination = posixpath.join(there, docname + ".html")
    href = escape(posixpath.relpath(destination, directory), quote=True)
    switch = (
        f'<a href="{href}" hreflang="en">English</a> · <strong>简体中文</strong>'
        if chinese
        else f'<strong>English</strong> · <a href="{href}" hreflang="zh-Hans">简体中文</a>'
    )
    source[0] = f"{title}\n\n.. raw:: html\n\n   <p>{switch}</p>\n\n{body}"


def setup(app):
    app.connect("source-read", add_api_language_link)
    return {"version": "1", "parallel_read_safe": True, "parallel_write_safe": True}
