"""Render a release checkout's README into the GitHub Pages landing page."""

import argparse
import re
from html import escape
from pathlib import Path
from shutil import copyfile
from urllib.parse import unquote, urlsplit, urlunsplit

from bs4 import BeautifulSoup
from markdown_it import MarkdownIt

REPOSITORY = "https://github.com/helenhuangmath/SimpNetworkViz"
DOCS_SOURCE = Path(__file__).resolve().parent
START = "<!-- README guide start -->"
END = "<!-- README guide end -->"


def render_guide(checkout, ref):
    markdown = MarkdownIt("commonmark").enable("table")
    readme = BeautifulSoup(
        markdown.render((checkout / "README.md").read_text(encoding="utf-8")),
        "html.parser",
    )
    sections = []
    for heading in readme.select("h1, h2"):
        label = heading.get_text()
        if heading.name == "h2":
            anchor = re.sub(r"[^\w -]", "", label.lower()).replace(" ", "-")
            heading["id"] = anchor
            sections.append(f'<a href="#{anchor}">{escape(label)}</a>')
        heading.name = "h3"

    for element in readme.select("a[href], img[src]"):
        attr = "src" if element.name == "img" else "href"
        url = urlsplit(element[attr])
        if url.scheme or url.netloc or not url.path:
            continue

        path = unquote(url.path)
        source = checkout / path
        if not source.exists():
            raise FileNotFoundError(source)
        if path.startswith("docs/images/"):
            relative = "images/readme/" + path.removeprefix("docs/images/")
            destination = DOCS_SOURCE.parent / "docs" / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            copyfile(source, destination)
            element[attr] = urlunsplit(("", "", relative, url.query, url.fragment))
            if element.name == "img":
                element["loading"] = "lazy"
        else:
            view = "tree" if source.is_dir() else "blob"
            element[attr] = f"{REPOSITORY}/{view}/{ref}/{element[attr]}"

    nav = '\n          '.join(sections)
    return (
        f'<nav class="guide-nav" aria-label="Project guide sections">\n'
        f'          {nav}\n'
        f'        </nav>\n'
        f'        <article class="guide-content">\n{readme}\n        </article>'
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path, help="Path to the release checkout")
    parser.add_argument("ref", help="GitHub tag or commit for repository links")
    args = parser.parse_args()

    page = DOCS_SOURCE / "_extra/index.html"
    prefix, body = page.read_text(encoding="utf-8").split(START, maxsplit=1)
    _, suffix = body.split(END, maxsplit=1)
    guide = render_guide(args.checkout, args.ref)
    page.write_text(f"{prefix}{START}\n        {guide}\n        {END}{suffix}", encoding="utf-8")


if __name__ == "__main__":
    main()
