"""Check a fresh CMake docs target with Python 3.10+. Pass the build directory."""
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.anchors = set()
        self.links = []
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        fields = dict(attrs)
        for key in ("id", "name"):
            if fields.get(key):
                self.anchors.add(fields[key])
        for key in ("href", "src"):
            if fields.get(key):
                self.links.append(fields[key])


docs = Path(sys.argv[1]).resolve() / "docs"
html = docs / "html"
latex = docs / "latex"
pages = {path: Page(path) for path in html.rglob("*.html")}
errors = []
header = (docs.parent / "TraceHBondsConfig.h").read_text()
version = re.search(r'^#define TraceHBonds_VERSION "(\d+\.\d+\.\d+)"$', header, re.M)
if not version:
    sys.exit("Missing configured project version")
for path in (html / "index.html", latex / "refman.tex"):
    if not path.is_file() or version[1] not in path.read_text(encoding="utf-8").replace(r"\+", ""):
        errors.append(f"{path.name} missing version {version[1]}")

for path, page in pages.items():
    for link in page.links:
        url = urlsplit(link)
        if url.scheme in ("https", "http", "mailto", "javascript", "data") or url.netloc:
            continue
        target = (path.parent / unquote(url.path)).resolve() if url.path else path
        if url.scheme or not target.is_file():
            errors.append(f"{path.name} missing local resource {link}")
        elif url.fragment and target in pages and unquote(url.fragment) not in pages[target].anchors:
            errors.append(f"{path.name} missing anchor {link}")

# A title page alone can succeed even if an include or a declaration disappeared.
for stem in ("main_8cpp", "freeVolumeMain_8cpp", "molAssignMain_8cpp",
             "pairDistMain_8cpp", "CommandLine_8h", "structAtomRadii", "structFreeVolumeOptions",
             "classWorkerPool", "structworker__data__s", "namespacefreevolume"):
    for path in (html / (stem + ".html"), latex / (stem + ".tex")):
        if not path.is_file():
            errors.append(f"Missing {path}")

tex = "\n".join(path.read_text(encoding="utf-8") for path in latex.glob("*.tex"))
labels = set(re.findall(r"\\label\{([^}]+)", tex))
targets = set(re.findall(r"\\(?:doxylink|ref|pageref|hyperlink)\{([^}]+)", tex))
errors.extend(f"Missing LaTeX label {key}" for key in sorted(targets - labels))
# Keep public methods visible when hiding private declarations from Doxygen.
for stem, names in {
    "index": ("RunCommandLine", "HBs()", "integrationConverged", "groupFreeVolume"),
    "classperiodic_1_1PeriodicGrid": ("visitBins", "visitUntil"),
    "classFrameSelection": ("parse", "all", "contains", "contiguous", "complete"),
    "classResultFile": ("discard", "prepare", "stagingPath", "publish"),
}.items():
    for path in (html / (stem + ".html"), latex / (stem + ".tex")):
        if not path.is_file():
            errors.append(f"Missing {path}")
            continue
        text = path.read_text(encoding="utf-8").replace(r"\+", "")
        for name in names:
            # Match method declarations even when "all" also occurs in prose.
            if stem == "index":
                found = name in text
            else:
                # Skip closing HTML tags or LaTeX braces before the arguments.
                found = re.search(r"\b" + re.escape(name) + r"(?:</\w+>|})*\s*\(", text)
            if not found:
                errors.append(f"{path.name} missing {name}")

print(f"Checked {len(pages)} HTML pages and {len(targets)} LaTeX reference targets")
if errors:
    sys.exit("\n".join(sorted(set(errors))))
