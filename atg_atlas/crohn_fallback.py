"""Join the frozen GSE193677 fallback manifest to deposited gene-count values."""

import gzip
import math
import re
from collections import Counter

from atg_atlas.audit import tsv
from atg_atlas.geo import samples
from atg_atlas.replication_metadata import RAW, OUT

GENES = {"ENSG00000070540": "wipi1", "ENSG00000157954": "wipi2"}


def select(records):
    unique = {}
    for r in records:
        f = r.fields
        site = f.get("regionre")
        if site not in {"leftcolon", "rightcolon"}:
            continue
        group = {("cd", "i"): "case", ("control", "noni"): "control"}.get((f.get("ibd_disease"), f.get("typere")))
        if not group:
            continue
        match = re.match(r"(MSCCR_reGRID_(\d+)_Biopsy_(\d+)),", r.title)
        if not match:
            raise ValueError(f"Missing public specimen key: {r.accession}")
        age, sex = f.get("study_eligibility_age_at_endo"), f.get("demographics_gender")
        if age in {None, "na", ""} or sex not in {"female", "male"}:
            continue
        rank = (site != "rightcolon", int(match[3]))
        key = match[2]
        row = (r.accession, match[1], key, group, site, float(age), sex)
        if key in unique and unique[key][1][3] != group:
            raise ValueError("A participant key appears in both groups")
        if key not in unique or rank < unique[key][0]:
            unique[key] = rank, row
    rows = sorted(r for _, r in unique.values())
    support = Counter((r[3], r[4]) for r in rows)
    if len(support) != 4:
        raise ValueError("No case-control overlap in one or more colon regions")
    return rows, support


def extract(path, rows):
    with gzip.open(path, "rt", encoding="ascii") as handle:
        col = [x.strip('"') for x in next(handle).split()]
        if len(set(col)) != len(col):
            raise ValueError("Duplicated count-table specimen key")
        positions = [col.index(r[1]) for r in rows]
        total = [0.0] * len(positions)
        targets = {}
        all_genes = set()
        for line in handle:
            fields = line.split()
            if len(fields) != len(col) + 1:
                raise ValueError("Count table is not rectangular")
            gene = fields[0].strip('"')
            if gene in all_genes:
                raise ValueError(f"Duplicated gene: {gene}")
            all_genes.add(gene)
            values = [float(fields[i + 1]) for i in positions]
            if not all(math.isfinite(x) and x >= 0 for x in values):
                raise ValueError(f"Invalid count value: {gene}")
            total = [a + b for a, b in zip(total, values)]
            if gene in GENES:
                targets[GENES[gene]] = values
        if len(targets) != 2 or not all(x > 0 for x in total):
            raise ValueError("Missing WIPI counts or nonpositive library total")
        return total, targets, len(col), len(all_genes)


def main():
    with (RAW / "GSE193677.soft").open(encoding="utf-8", errors="replace") as handle:
        rows, support = select(samples(handle))
    cols = ("gsm", "deposited_key", "participant_key", "group", "site", "age", "sex")
    tsv(OUT / "GSE193677_manifest.tsv", cols, rows)
    count_file = RAW / "GSE193677_MSCCR_Biopsy_counts.txt.gz"
    totals, targets, columns, genes = extract(count_file, rows)
    tsv(OUT / "GSE193677_wipi_counts.tsv", (*cols, "deposited_library_sum", "wipi1", "wipi2"),
        ((*r, totals[i], targets["wipi1"][i], targets["wipi2"][i]) for i, r in enumerate(rows)))
    print(f"GSE193677: {genes} gene rows, {columns} deposited specimen columns.", support)
    print("Fraction at >=1 CPM:", {g: sum(x / n >= 1e-6 for x, n in zip(v, totals)) / len(rows) for g, v in targets.items()})


if __name__ == "__main__":
    main()
