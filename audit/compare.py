"""Compare exact windows with local, optional checkouts listed in PRIOR-ART.md."""
import argparse
from collections import defaultdict
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
REFERENCES = {
    "4454aa": ["proof/proof.tex", "proof/sector3.md", "proof/check8.py",
               "decagon/verify.py", "octagon/verify.py"],
    "dtq1997": ["README.zh-CN.md"],
    "brh": ["scripts/independent_verifier.py", "scripts/n5_brh_conditional_certificate.py"],
    "coxeter": ["src/tile_cover.py"],
}


def windows(path, size):
    text = re.sub(r"\s+", "", path.read_text(encoding="utf-8"))
    for i in range(len(text) - size + 1):
        yield text[i:i + size]


def compare(directory, code):
    size = 64 if code else 30
    suffixes = {".cpp", ".hpp", ".inc", ".py"} if code else {".md"}
    corpus = [p for p in ROOT.glob("*/*") if p.suffix in suffixes and
              p.parent.name not in {"demo", "docs", "audit"} and
              p.relative_to(ROOT).as_posix() != "decidability/README.md"]
    if code:
        corpus.append(ROOT / "verify.py")
    index = defaultdict(set)
    external = 0
    for name, files in REFERENCES.items():
        for filename in files:
            if filename.endswith(".py") != code:
                continue
            external += 1
            path = directory / name / filename
            for token in windows(path, size):
                index[token].add((name, filename))
    pairs = set()
    for path in sorted(corpus):
        for token in windows(path, size):
            for ref in index.get(token, ()):
                pairs.add((path.relative_to(ROOT).as_posix(), *ref))
    print(f"window {size}, {len(corpus)} local files, {external} reference files, {len(pairs)} pairs")
    for pair in sorted(pairs):
        print(*pair)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="parent of the four reference directories")
    args = parser.parse_args()
    compare(args.directory, False)
    compare(args.directory, True)
