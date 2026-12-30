#!/usr/bin/env python3
"""Embed the two compact repository tables into docs/index.html.

Source tables (unchanged; only read)
  ref/rna_layer/rna_judgement.tsv  per-target RNA layer verdicts (89 rows)
  ref/curated/expected_calls.tsv   hand-curated calls used as a check (19 rows)

The tables are embedded as JSON in the <script id="rna-data"> and
<script id="curated-data"> blocks of docs/index.html, so the site needs no
network request for its interactive tables.

Usage: python docs/build_tables.py
No third-party packages are needed.
"""
import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def int_or_none(v):
    v = (v or "").strip()
    try:
        return int(v)
    except ValueError:
        return None


def load_rna():
    rows = read_tsv(ROOT / "ref" / "rna_layer" / "rna_judgement.tsv")
    out = []
    for r in rows:
        out.append({
            "sp": r["species"],
            "t": r["target"],
            "c": r["v2_call"],
            "r": r["v2_reason"],
            "v": r["rna_verdict"],
            "d": r["detail"],
            "n": int_or_none(r["aligned_reads"]),
            "i": r["introns_supported"],
            "ri": r["reads_per_intron"],
        })
    return out


def load_curated():
    rows = read_tsv(ROOT / "ref" / "curated" / "expected_calls.tsv")
    out = []
    for r in rows:
        out.append({
            "sp": r["species"],
            "k": r["key"],
            "c": r["curated_call"],
            "d": r["curated_detail"],
            "p": r["curated_protein"],
        })
    return out


def payload(items):
    s = json.dumps(items, ensure_ascii=False, separators=(",", ":"))
    # keep the JSON safe inside an HTML <script> element
    return s.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")


def inject(html, tag_id, data):
    pattern = r'(<script id="%s" type="application/json">).*?(</script>)' % re.escape(tag_id)
    new, n = re.subn(pattern, lambda m: m.group(1) + data + m.group(2), html, flags=re.S)
    if n != 1:
        raise SystemExit("could not find script block %s in index.html" % tag_id)
    return new


def main():
    rna = load_rna()
    cur = load_curated()
    index = HERE / "index.html"
    html = index.read_text(encoding="utf-8")
    html = inject(html, "rna-data", payload(rna))
    html = inject(html, "curated-data", payload(cur))
    index.write_text(html, encoding="utf-8")
    print("wrote %d RNA targets (%d bytes) and %d curated calls (%d bytes) into docs/index.html" % (
        len(rna), len(payload(rna)), len(cur), len(payload(cur))))


if __name__ == "__main__":
    main()
