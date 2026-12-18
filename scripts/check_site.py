"""Validate CLI pages, shared styles and navigation before deployment."""

from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.links = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            if attrs["id"] in self.ids:
                raise ValueError(f"Duplicate HTML id: {attrs['id']}")
            self.ids.add(attrs["id"])
        for attribute in ("href", "src"):
            if attribute in attrs:
                self.links.append(attrs[attribute])


def main():
    root = Path(__file__).resolve().parents[1] / "site"
    pages = {}
    for source in root.rglob("*.html"):
        page = Page()
        page.feed(source.read_text(encoding="utf-8"))
        pages[source] = page
    for source, page in pages.items():
        for target in page.links:
            parsed = urlsplit(target)
            if parsed.scheme or parsed.netloc:
                continue
            path = (source.parent / unquote(parsed.path)).resolve() if parsed.path else source
            if path.is_dir():
                path /= "index.html"
            if not path.is_relative_to(root) or not path.is_file():
                raise ValueError(f"{source}: missing or escaping local asset: {target}")
            if parsed.fragment and path in pages and unquote(parsed.fragment) not in pages[path].ids:
                raise ValueError(f"{source}: unknown fragment: {target}")
    for source in (root / "index.html", root / "cloud-genomics/index.html"):
        page = pages[source]
        for link in ("https://www.openvax.org/assets/site.css", "https://www.openvax.org/#software"):
            if link not in page.links:
                raise ValueError(f"Missing shared stylesheet or software overview in {source}")
    links = sum(len(page.links) for page in pages.values())
    print(f"Validated {len(pages)} pages and {links} links/assets.")


if __name__ == "__main__":
    main()
