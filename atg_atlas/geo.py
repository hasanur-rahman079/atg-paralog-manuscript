"""Parse GEO metadata and apply the approved discovery-cohort rules."""

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable, Iterator


@dataclass(frozen=True)
class Sample:
    accession: str
    title: str
    fields: dict[str, str]


@dataclass(frozen=True)
class Eligibility:
    status: str
    reason: str
    explicit_label: bool = True


def samples(lines: Iterable[str]) -> Iterator[Sample]:
    accession, title = "", ""
    fields: dict[str, str] = {}
    for line in lines:
        name, sep, value = line.rstrip("\r\n").partition(" = ")
        if not sep:
            continue
        if name == "^SAMPLE":
            if accession:
                yield Sample(accession, title, fields)
            if not re.fullmatch(r"GSM[0-9]+", value):
                raise ValueError(f"Invalid sample accession: {value!r}")
            accession, title, fields = value, "", {}
        elif accession and name == "!Sample_title":
            title = value
        elif accession and name in {"!Sample_characteristics_ch1", "!Sample_characteristics_ch2"}:
            key, colon, content = value.partition(":")
            if colon:
                key, content = key.strip().lower(), content.strip().lower()
                if key in fields and fields[key] != content:
                    raise ValueError(f"Conflicting {key!r} fields for {accession}")
                fields[key] = content
    if accession:
        yield Sample(accession, title, fields)


def subsets(lines: Iterable[str]) -> dict[str, set[str]]:
    result: dict[str, set[str]] = {}
    label = ""
    for line in lines:
        line = line.rstrip("\r\n")
        if line == "!dataset_table_begin":
            break
        tag, _, value = line.partition(" = ")
        if tag == "^SUBSET":
            label = ""
        elif tag == "!subset_description":
            label = value
        elif tag == "!subset_sample_id" and label:
            result.setdefault(label, set()).update(x.strip() for x in value.split(","))
    return result


def classify(cohort: str, sample: Sample, curated: dict[str, set[str]] | None = None) -> Eligibility:
    """Apply sample eligibility, without asserting donor independence."""
    fields = sample.fields
    if cohort == "GSE4290":
        if curated is None or not all(curated.get(k) for k in ("glioblastomas", "non-tumor")):
            raise ValueError("GBM requires curated GDS1962 disease subsets")
        label = fields.get("histopathological diagnostic", "")
        for subset, status, expected in (
            ("glioblastomas", "case", "glioblastoma, grade 4"),
            ("non-tumor", "control", "non-tumor"),
        ):
            if sample.accession in curated[subset]:
                if label and label != expected:
                    raise ValueError(f"Curated GBM label conflict: {sample.accession}")
                source = "GDS1962_and_GSM" if label else "GDS1962_only"
                return Eligibility(status, source, bool(label))
        if label in {"glioblastoma, grade 4", "non-tumor"}:
            raise ValueError(f"Eligible GBM label absent from GDS1962: {sample.accession}")
        return Eligibility("excluded", "outside_GDS1962_primary_subsets", bool(label))
    if cohort == "GSE33000":
        label = fields.get("disease status", "")
        status = {"alzheimer's disease": "case", "non-demented": "control"}.get(label, "excluded")
        return Eligibility(status, label or "missing_disease_status", bool(label))
    if cohort == "GSE76894":
        label = fields.get("diabetes status (nd (non-diabetic), t2d (type 2 diabetic))", "")
        status = {"t2d": "case", "nd": "control"}.get(label, "excluded")
        return Eligibility(status, label or "missing_diabetes_status", bool(label))
    if cohort == "GSE16879":
        disease = fields.get("disease", "").lower()
        site = fields.get("tissue", "")
        timing = fields.get("before or after first infliximab treatment", "")
        if site == "colon" and disease == "cd" and timing == "before first infliximab treatment":
            return Eligibility("case", "colonic_cd_before_first_infliximab")
        if site == "colon" and disease == "control" and timing == "not applicable":
            return Eligibility("control", "colonic_control")
        return Eligibility("excluded", "outside_colonic_baseline_contrast", bool(disease and site and timing))
    raise ValueError(f"Unconfigured cohort: {cohort}")


def platform_candidates(lines: Iterable[str]) -> dict[str, set[str]]:
    """Index exact historical symbols. Their presence does not verify probes."""
    iterator = iter(lines)
    for line in iterator:
        if line.strip() == "!platform_table_begin":
            break
    else:
        raise ValueError("No GEO platform table found")
    table = csv.DictReader(iterator, delimiter="\t", quoting=csv.QUOTE_NONE)
    columns = table.fieldnames or []
    symbol = next((name for name in ("Gene Symbol", "ORF") if name in columns), None)
    if "ID" not in columns or symbol is None:
        raise ValueError(f"Unsupported GEO annotation columns: {columns}")
    found: dict[str, set[str]] = defaultdict(set)
    terminated = False
    for row in table:
        identifier = (row["ID"] or "").strip()
        if identifier == "!platform_table_end":
            terminated = True
            break
        for label in (row[symbol] or "").split("///"):
            label = label.strip()
            if label and identifier:
                found[label].add(identifier)
    if not terminated or not found:
        raise ValueError("Empty or incomplete platform table")
    return dict(found)


def coverage(platform: str, mapping: dict[str, set[str]], genes: Iterable[str]):
    for gene in genes:
        matches = sorted(mapping.get(gene, ()))
        yield (platform, gene, len(matches), ";".join(matches), "nominal_only" if matches else "no_nominal_match")
