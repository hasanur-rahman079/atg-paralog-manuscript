"""Verify WIPI probes against a pinned Ensembl cDNA reference (both strands)."""

import csv
import gzip
import re
from collections import defaultdict
from itertools import groupby

from atg_atlas.audit import tsv
from atg_atlas.replication_metadata import RAW, OUT

TARGETS = {"WIPI1": "ENSG00000070540", "WIPI2": "ENSG00000157954"}
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def candidates(reference):
    # Also look for exact target-matching probes missed by legacy annotations.
    words = defaultdict(set)
    symbol_by_gene = {gene: symbol for symbol, gene in TARGETS.items()}
    with gzip.open(reference, "rb") as handle:
        current = None
        for is_header, group in groupby(handle, key=lambda x: x.startswith(b">")):
            if is_header:
                gene = re.search(rb"\bgene:(ENSG[0-9]+)", next(group))
                current = symbol_by_gene.get(gene[1].decode()) if gene else None
            elif current:
                text = b"".join(x.strip() for x in group).upper()
                for i in range(len(text) - 59):
                    seq = text[i:i + 60]
                    words[seq].add(current)
                    words[seq.translate(COMPLEMENT)[::-1]].add(current)
    with (RAW / "GPL6480.soft").open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.strip() == "!platform_table_begin":
                break
        table = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        for row in table:
            if row["ID"] == "!platform_table_end":
                break
            symbol = row["GENE_SYMBOL"]
            seq = row["SEQUENCE"].upper().encode("ascii")
            if symbol in TARGETS and not re.fullmatch(rb"[ACGT]{60}", seq):
                raise ValueError(f"Invalid 60-mer: {row['ID']}")
            for gene in sorted(words.get(seq, set()) | ({symbol} if symbol in TARGETS else set())):
                yield row["ID"], gene, seq


def scan(reference, probes):
    # Any hit with <=1 substitution must contain at least one exact 30-nt half.
    # This method does not test indels or hybridization thermodynamics.
    seeds = defaultdict(list)
    for probe_id, _, seq in probes:
        for strand in {seq, seq.translate(COMPLEMENT)[::-1]}:
            for offset in (0, 30):
                seeds[strand[offset:offset + 30]].append((probe_id, strand, offset))
    exact, near = defaultdict(set), defaultdict(set)
    with gzip.open(reference, "rb") as handle:
        groups = groupby(handle, key=lambda x: x.startswith(b">"))
        for is_header, header in groups:
            if not is_header:
                raise ValueError("Invalid FASTA header")
            record = next(header)
            gene = re.search(rb"\bgene:(ENSG[0-9]+)", record)
            key = gene[1].decode() if gene else record.split()[0].decode()
            is_header, seq_lines = next(groups)
            if is_header:
                raise ValueError("Empty FASTA record")
            transcript = b"".join(x.strip() for x in seq_lines).upper()
            for half, search in seeds.items():
                i = transcript.find(half)
                while i >= 0:
                    for probe_id, query, offset in search:
                        start = i - offset
                        if start >= 0 and start + 60 <= len(transcript):
                            match = transcript[start:start + 60]
                            if match == query:
                                exact[probe_id].add(key)
                            elif sum(a != b for a, b in zip(match, query)) == 1:
                                near[probe_id].add(key)
                    i = transcript.find(half, i + 1)
    return exact, near


def main():
    reference = RAW / "Homo_sapiens.GRCh38.cdna.all.fa.gz"
    probes = list(candidates(reference))
    if {symbol for _, symbol, _ in probes} != set(TARGETS):
        raise ValueError("Missing nominal WIPI targets")
    exact, near = scan(reference, probes)
    rows = []
    for pid, symbol, _ in probes:
        target = TARGETS[symbol]
        approved = exact[pid] == {target} and not (near[pid] - {target})
        rows.append((pid, symbol, target, ";".join(sorted(exact[pid])), ";".join(sorted(near[pid])),
                     "pass" if approved else "fail"))
    tsv(OUT / "GPL6480_wipi_probe_specificity.tsv",
        ("probe", "symbol", "target_ensembl", "exact_cdna_genes", "one_substitution_cdna_genes", "screen"), rows)
    for row in rows:
        print(*row, sep="\t")


if __name__ == "__main__":
    main()
