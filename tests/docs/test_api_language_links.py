"""Check both directions of the switch on every generated API page."""

import importlib.util
import posixpath
import unittest
from html.parser import HTMLParser
from pathlib import Path
from types import SimpleNamespace

DOCS = Path(__file__).resolve().parents[2] / "docs"
spec = importlib.util.spec_from_file_location(
    "api_language_links", DOCS / "_ext/api_language_links.py"
)
links = importlib.util.module_from_spec(spec)
spec.loader.exec_module(links)


class Anchors(HTMLParser):
    def __init__(self):
        super().__init__()
        self.targets = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.targets.append(dict(attrs)["href"])


class ApiLanguageTests(unittest.TestCase):
    def test_each_generated_page_links_to_its_mirror(self):
        for language, source_dir, mirror in (("en", "", "zh"), ("zh_CN", "zh", "")):
            app = SimpleNamespace(config=SimpleNamespace(language=language))
            root = DOCS / source_dir
            pages = sorted((root / "api").rglob("*.rst"))
            self.assertTrue(pages)
            for page in pages:
                with self.subTest(page=page.relative_to(DOCS)):
                    rel = page.relative_to(root)
                    self.assertTrue((DOCS / mirror / rel).is_file())
                    source = [page.read_text(encoding="utf-8")]
                    title, body = source[0].split("\n\n", 1)
                    links.add_api_language_link(app, rel.with_suffix("").as_posix(), source)
                    self.assertTrue(source[0].startswith(title + "\n\n.. raw:: html"))
                    self.assertTrue(source[0].endswith(body))
                    parser = Anchors()
                    parser.feed(source[0][len(title) : -len(body)])
                    self.assertEqual(len(parser.targets), 1)
                    path = posixpath.join(source_dir, rel.parent.as_posix(), parser.targets[0])
                    expected = posixpath.join(mirror, rel.with_suffix(".html").as_posix())
                    self.assertEqual(posixpath.normpath(path), expected)

    def test_handwritten_manual_is_unchanged(self):
        source = ["# A manual"]
        links.add_api_language_link(None, "manual/index", source)
        self.assertEqual(source, ["# A manual"])
