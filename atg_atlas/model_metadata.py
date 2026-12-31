"""Join GPL570 sample IDs to public GEO covariates and provisional title keys."""

import csv
import re
from collections import Counter
from pathlib import Path

from atg_atlas.audit import ROOT, tsv
from atg_atlas.geo import samples

KEYS = {
    "GSE4290": r"(HF\d+)(?:-\d+)?_U133P\d+",
    "GSE76894": r"H\d+_((?:PO|LO)\d+)IR\d+(?:-[A-Za-z]+)?:.*",
    "GSE16879": r"((?:CO\d+|CDc(?:NR|R)\d+))(?:_beforeT)?",
}
COVARIATES = {"age": "age (years)", "sex": "gender (m/f)",
              "bmi": "body mass index (bmi)", "batch": "batch"}


def main():
    audit = ROOT / "results/audit/sample_eligibility.tsv"
    with audit.open(newline="", encoding="utf-8") as handle:
        eligible = [r for r in csv.DictReader(handle, delimiter="\t")
                    if r["series"] in KEYS and r["status"] in {"case", "control"}]
    for series, pattern in KEYS.items():
        path = ROOT / f"data/raw/geo/{series}.soft"
        with path.open(encoding="utf-8", errors="replace") as handle:
            records = {record.accession: record for record in samples(handle)}
        rows = []
        for row in sorted(eligible, key=lambda x: x["sample"]):
            if row["series"] != series:
                continue
            record = records[row["sample"]]
            match = re.fullmatch(pattern, record.title, re.IGNORECASE)
            key = match[1].upper() if match else "NA"
            values = [record.fields.get(key, "NA") for key in COVARIATES.values()]
            rows.append((record.accession, row["status"], row["explicit_label"], key, *values))
        counts = Counter(r[3] for r in rows if r[3] != "NA")
        output = ROOT / f"results/preprocess/{series}/metadata_join.tsv"
        tsv(output, ("gsm", "group", "explicit_label", "title_key", *COVARIATES, "title_key_status"),
            ((*r, "unparsed" if r[3] == "NA" else "repeated" if counts[r[3]] > 1 else "unique") for r in rows))
        print(series, len(rows), "eligible GSMs;", sum(r[3] == "NA" for r in rows),
              "unparsed title keys;", sum(n > 1 for n in counts.values()), "repeated title keys")


if __name__ == "__main__":
    main()
