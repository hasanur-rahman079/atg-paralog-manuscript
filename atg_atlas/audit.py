"""Download public GEO metadata once and generate reproducible audit TSVs."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen

from atg_atlas.geo import classify, coverage, platform_candidates, samples, subsets

ROOT = Path(__file__).resolve().parents[1]
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
GDS = "https://ftp.ncbi.nlm.nih.gov/geo/datasets/GDS1nnn/GDS1962/soft/GDS1962.soft.gz"
STATUSES = ("case", "control", "excluded")


def acquire(raw, name, url):
    path = raw / name
    if not path.exists():
        temp = path.with_suffix(path.suffix + ".part")
        try:
            with urlopen(url, timeout=70) as src, temp.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            if not temp.stat().st_size:
                raise ValueError(f"Empty download: {url}")
            temp.chmod(0o444)
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    return name, url, path.stat().st_size, digest


def tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def run(config_path, raw, output):
    study = json.loads(config_path.read_text(encoding="utf-8"))
    cohorts, genes, pairs = study["discovery"], study["panel"], study["primary_pairs"]
    if len(set(genes)) != len(genes) or any(len(set(pair)) != 2 or not set(pair) <= set(genes) for pair in pairs):
        raise ValueError("Invalid panel or primary pair configuration")
    platforms = sorted({item["platform"] for item in cohorts.values()})
    urls = {f"{g}.soft": f"{GEO}{g}&targ=gsm&view=brief&form=text" for g in cohorts}
    urls.update({f"{g}.soft": f"{GEO}{g}&targ=self&view=full&form=text" for g in platforms})
    urls["GDS1962.soft.gz"] = GDS
    raw.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        sources = list(pool.map(lambda item: acquire(raw, *item), urls.items()))
    with gzip.open(raw / "GDS1962.soft.gz", "rt", encoding="utf-8", errors="replace") as handle:
        curated = subsets(handle)
    if not {"glioblastomas", "non-tumor"} <= set(curated) or curated["glioblastomas"] & curated["non-tumor"]:
        raise ValueError("Missing or overlapping curated GBM sets")
    sample_rows, summary = [], []
    for cohort, design in cohorts.items():
        counts, explicit, seen = Counter(), Counter(), set()
        with (raw / f"{cohort}.soft").open(encoding="utf-8", errors="replace") as handle:
            for sample in samples(handle):
                if sample.accession in seen:
                    raise ValueError(f"Duplicate sample {sample.accession}: {cohort}")
                seen.add(sample.accession)
                eligible = classify(cohort, sample, curated)
                counts[eligible.status] += 1
                explicit[eligible.status] += int(eligible.explicit_label)
                sample_rows.append((cohort, sample.accession, design["platform"], eligible.status,
                                    eligible.reason, int(eligible.explicit_label)))
        if [counts[k] for k in STATUSES] != design["expected"]:
            raise ValueError(f"{cohort} count drift: observed {dict(counts)}, expected {design['expected']}")
        if cohort == "GSE4290" and not (curated["glioblastomas"] | curated["non-tumor"]) <= seen:
            raise ValueError("Curated GBM sample missing from series")
        summary.append((cohort, design["platform"], *[counts[k] for k in STATUSES], explicit["case"], design["context"]))
    gene_rows, pair_rows = [], []
    for platform in platforms:
        with (raw / f"{platform}.soft").open(encoding="utf-8", errors="replace") as handle:
            annotation = platform_candidates(handle)
        gene_rows.extend(coverage(platform, annotation, genes))
        for a, b in pairs:
            count_a, count_b = len(annotation.get(a, ())), len(annotation.get(b, ()))
            state = "nominal_both" if count_a and count_b else "nominal_incomplete"
            pair_rows.append((platform, a, b, count_a, count_b, state, "not_verified"))
    tsv(output / "sample_eligibility.tsv", ("series", "sample", "platform", "status", "reason", "explicit_label"), sample_rows)
    tsv(output / "cohort_summary.tsv", ("series", "platform", "case", "control", "excluded", "explicit_cases", "context"), summary)
    tsv(output / "nominal_gene_coverage.tsv", ("platform", "symbol", "candidate_count", "candidate_ids", "status"), gene_rows)
    tsv(output / "nominal_pair_coverage.tsv", ("platform", "gene_a", "gene_b", "candidates_a", "candidates_b", "nominal_status", "sequence_specificity"), pair_rows)
    tsv(output / "inputs.tsv", ("file", "url", "bytes", "sha256"), sources)
    run_info = {"stage": "public_metadata_only", "python": sys.version.split()[0],
                "completed_utc": datetime.now(timezone.utc).isoformat(),
                "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest()}
    (output / "run.json").write_text(json.dumps(run_info, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/study.json")
    parser.add_argument("--raw", type=Path, default=ROOT / "data/raw/geo")
    parser.add_argument("--out", type=Path, default=ROOT / "results/audit")
    args = parser.parse_args()
    for cohort, platform, case, control, excluded, explicit, _ in run(args.config, args.raw, args.out):
        print(f"{cohort} ({platform}): {case} case, {control} control, {excluded} excluded; {explicit} explicit cases")
    print(f"Audit tables: {args.out}")


if __name__ == "__main__":
    main()
