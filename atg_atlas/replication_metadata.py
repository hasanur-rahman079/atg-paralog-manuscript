"""Freeze candidate replication sample strata without accessing expression."""

import re
from collections import Counter, defaultdict

from atg_atlas.audit import ROOT, tsv
from atg_atlas.geo import samples

RAW = ROOT / "data/raw/replication"
OUT = ROOT / "results/replication"


def gbm(records):
    # The paper reports seven repeat tumors, without specimen links in GEO.
    # Exclude every GBM with a nonunique exact age/sex profile across all gliomas
    # in the conservative analysis. This is a safeguard, not donor matching.
    records = list(records)
    def profile(record):
        return record.fields.get("age at diagnosis"), record.fields.get("gender")
    profiles = Counter(profile(r) for r in records if r.fields.get("histology") != "control")
    rows = []
    for r in records:
        group = {"gbm (grade iv)": "case", "control": "control"}.get(r.fields.get("histology"))
        if r.fields.get("tissue") == "brain" and group:
            match = re.fullmatch(r"(?:glioma|control) (\d+)", r.title, flags=re.IGNORECASE)
            if not match:
                raise ValueError(f"Unknown GBM title format: {r.accession}")
            key = profile(r)
            ambiguous = group == "case" and (None in key or profiles[key] > 1)
            reason = "possible_repeat_demographic_profile" if ambiguous else "historical_brain_comparison"
            rows.append((r.accession, group, match[1], "NA", True, reason))
    if len({r[2] for r in rows}) != len(rows):
        raise ValueError("Duplicated GSE16011 sample keys")
    return rows


def crohn(records):
    candidates = []
    for r in records:
        # Match the available colon subsite; do not pool sigmoid controls.
        title = r.title.partition("_")
        if r.fields.get("tissue") != "colon" or "ascending/descending colon" not in title[2].lower():
            continue
        label = (r.fields.get("diagnosis"), r.fields.get("inflammation"))
        group = {("crohn's disease", "inflamed"): "case", ("healthy control", "uninflamed"): "control"}.get(label)
        if group:
            if not title[0].isdigit() or not r.fields.get("batch"):
                raise ValueError(f"Missing candidate subject key or batch: {r.accession}")
            candidates.append((r.accession, group, title[0], r.fields["batch"]))
    support = defaultdict(set)
    for _, group, _, batch in candidates:
        support[batch].add(group)
    shared = {b for b, support_groups in support.items() if support_groups == {"case", "control"}}
    people = defaultdict(list)
    for r in candidates:
        people[r[2]].append(r)
    if any(len({r[1] for r in rs}) > 1 for rs in people.values()):
        raise ValueError("Participant key assigned to both disease groups")
    supported = ([r for r in rs if r[3] in shared] for rs in people.values())
    chosen = {min(rs, key=lambda r: r[0])[0] for rs in supported if rs}
    support = defaultdict(set)
    for gsm, group, _, batch in candidates:
        if gsm in chosen:
            support[batch].add(group)
    shared_final = {b for b, support_groups in support.items() if support_groups == {"case", "control"}}
    return [(*r, r[0] in chosen and r[3] in shared_final,
             "selected" if r[0] in chosen and r[3] in shared_final else
             "outside_shared_processing_batch" if r[3] not in shared_final else "additional_biopsy_same_key")
            for r in sorted(candidates)]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for gse, select, expected in (("GSE16011", gbm, {"case": 159, "control": 8}),
                                  ("GSE179285", crohn, {"case": 14, "control": 12})):
        with (RAW / f"{gse}.soft").open(encoding="utf-8", errors="replace") as handle:
            rows = select(samples(handle))
        assert Counter(r[1] for r in rows) == expected
        retained = [r for r in rows if r[4]]
        assert len({r[2] for r in retained}) == len(retained)
        tsv(OUT / f"{gse}_manifest.tsv", ("gsm", "group", "title_key", "batch", "eligible", "reason"),
            ((*r[:4], "TRUE" if r[4] else "FALSE", r[5]) for r in rows))
        print(gse, "candidate", Counter(r[1] for r in rows), "retained", Counter(r[1] for r in retained),
              "retained batch counts", Counter((r[3], r[1]) for r in retained))


if __name__ == "__main__":
    main()
