"""Validate the CLI guide, cloud guide and package atlas before deployment."""

from datetime import date
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.links = []
        self.selections = []
        self.directory_links = []
        self.in_directory = False
        self.snapshot = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            if attrs["id"] in self.ids:
                raise ValueError(f"Duplicate HTML id: {attrs['id']}")
            self.ids.add(attrs["id"])
        for attribute in ("href", "src"):
            if attribute in attrs:
                self.links.append(attrs[attribute])
        if "data-select" in attrs:
            self.selections.append(attrs["data-select"])
        if tag == "ul" and attrs.get("id") == "repository-directory":
            self.in_directory = True
        if tag == "a" and self.in_directory:
            self.directory_links.append(attrs["href"])
        if tag == "time":
            self.snapshot = attrs.get("datetime")

    def handle_endtag(self, tag):
        if tag == "ul":
            self.in_directory = False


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
    atlas = root / "atlas"
    page = pages[atlas / "index.html"]
    data = json.loads((atlas / "packages.json").read_text())
    if page.snapshot != date.fromisoformat(data["snapshot"]).isoformat():
        raise ValueError("Static directory and package map snapshot dates differ")
    packages = data["packages"]
    names = [package["id"] for package in packages]
    if not names or not all(names) or len(set(names)) != len(names):
        raise ValueError("Package identifiers must be unique and nonempty")
    required = ("label", "category", "tagline", "summary", "input", "output", "boundary", "repository")
    for package in packages:
        if any(not isinstance(package.get(key), str) or not package[key].strip() for key in required):
            raise ValueError(f"Incomplete package description: {package['id']}")
        if not package["repository"].startswith("https://github.com/"):
            raise ValueError(f"Invalid package repository: {package['id']}")
        if package["repository"] not in page.directory_links:
            raise ValueError(f"Package missing from static directory: {package['id']}")
        if "guide" in package and package["guide"] not in page.directory_links:
            raise ValueError(f"Guide missing from static directory: {package['id']}")
        for dependency in package["dependencies"]:
            if dependency not in names or dependency == package["id"]:
                raise ValueError(f"Invalid dependency: {package['id']} -> {dependency}")
    if set(page.selections) - set(names):
        raise ValueError("Workflow links refer to unknown packages")
    links = sum(len(p.links) for p in pages.values())
    print(f"Site validated: {len(pages)} pages, {len(names)} packages, {links} links/assets, all dependency targets present.")


if __name__ == "__main__":
    main()
