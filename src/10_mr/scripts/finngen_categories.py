"""Official FinnGen R13 disease-category names.

The pipeline's system codes (``config.R::SYSTEMS``: "circulatory", "behavior",
"cancer", ...) are analysis shorthand invented while building the outcome
catalogue.  The names that belong on a figure are the ones FinnGen publishes,
so they are read from the endpoint manifest that produced the catalogue instead
of being typed in by hand:

    phenocode  phenotype  category
    I9_STR_EXH Stroke ... IX Diseases of the circulatory system (I9_)

``outcome_catalog.csv`` keeps that ``category`` column verbatim, one value per
system, which is what this module parses.
"""
import csv
import os
import re

CATEGORY_RE = re.compile(r"^([IVXL]+)\s+(.*?)\s*\(([^)]+)\)\s*$")


def load(out_dir, filename="outcome_catalog.csv"):
    """Return {system: {"numeral", "title", "code", "full"}}.

    "full" is the manifest string exactly as published, e.g.
    "IX Diseases of the circulatory system (I9_)".
    """
    path = os.path.join(out_dir, filename)
    if not os.path.exists(path):
        raise FileNotFoundError(path)

    seen = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            system, raw = r.get("system"), (r.get("category") or "").strip()
            if not system or not raw:
                continue
            seen.setdefault(system, set()).add(raw)

    out = {}
    for system, raws in seen.items():
        if len(raws) > 1:
            raise ValueError("%s maps to %d FinnGen categories: %s"
                             % (system, len(raws), sorted(raws)))
        raw = raws.pop()
        m = CATEGORY_RE.match(raw)
        if not m:
            raise ValueError("unparsed FinnGen category: %r" % raw)
        numeral, title, code = m.groups()
        out[system] = dict(numeral=numeral, title=title, code=code, full=raw)
    return out


ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7,
         "VIII": 8, "IX": 9, "X": 10, "XI": 11, "XII": 12, "XIII": 13,
         "XIV": 14, "XV": 15, "XVI": 16, "XVII": 17, "XVIII": 18, "XIX": 19}


def chapter(cat):
    """ICD-10 chapter number for a category dict, for sorting. 99 if unknown."""
    return ROMAN.get(cat["numeral"], 99)


def wrap(text, width=30):
    """Greedy wrap for a rotated tick label."""
    words, lines, cur = text.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 <= width:
            cur = (cur + " " + w).strip()
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return "\n".join(lines)
