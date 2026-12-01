#!/usr/bin/env python3
"""Generate the source-linked SBMA research register from its thematic Markdown reports.

Run from the repository root: python research/methods/build_evidence_index.py
The generator reads only repository files and performs no network access.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path

DOMAINS = {
    "GE": "Genetic evidence", "TE": "Treatment evidence",
    "CO": "Clinical outcomes", "DE": "Diagnostic evidence",
    "ME": "Molecular evidence",
}
HEADING = re.compile(r"^## ([A-Z]{2}-\d+) — (.+?)\s*$")
STATUS = re.compile(r"^\*\*Status: (.*?)\*\*\s*$")
SOURCE = re.compile(r"^Sources?(?: for (.+?))?:\s*(.*)$")
LINK = re.compile(r"\[([^\]]+)\]\(((?:[^()]|\([^()]*\))+)\)")
FIELDS = ["evidence_id", "domain", "heading", "status", "report_path", "heading_line",
          "heading_anchor", "source_citations", "source_urls", "source_url_count",
          "related_relative_links", "aggregate_output_rows", "focused_artifact_paths"]
FOCUSED = {
    "CO-01": ["research/clinical-evidence/prism_fatigue_check.py",
              "research/clinical-evidence/prism_fatigue_results.csv"],
    "TE-01": ["research/clinical-evidence/leuprorelin_source_comparison.csv"],
    "TE-11": ["research/pioneer-endpoint-audit/source_values.csv", "research/pioneer-endpoint-audit/analysis.py", "research/pioneer-endpoint-audit/results.csv"],
    "TE-12": ["research/bvs857-missingness-audit/inputs.csv", "research/bvs857-missingness-audit/reproduce.py", "research/bvs857-missingness-audit/results.csv"],
    "TE-13": ["research/exercise-pilot-audit/inputs.csv", "research/exercise-pilot-audit/reproduce.py", "research/exercise-pilot-audit/results.csv"],
    "CO-14": ["research/sleep-outcomes/reproduce_sleep.py", "research/sleep-outcomes/sleep-results.txt"],
    "CO-15": ["research/sleep-outcomes/reproduce_sleep.py", "research/sleep-outcomes/sleep-results.txt"],
    "CO-16": ["research/prism-table-audit/rows.csv", "research/prism-table-audit/analysis.py", "research/prism-table-audit/audit.csv", "research/prism-table-audit/results.txt"],
    "CO-17": ["research/functional-composite-audit/inputs.csv", "research/functional-composite-audit/analysis.py", "research/functional-composite-audit/results.csv"],
    "CO-18": ["research/natural-history-missingness/inputs.csv", "research/natural-history-missingness/analysis.py", "research/natural-history-missingness/results.csv"],
    "CO-19": ["research/patient-priority-coverage/theme_mapping.csv", "research/patient-priority-coverage/analysis.py", "research/patient-priority-coverage/coverage_summary.csv", "research/patient-priority-coverage/conditional_overlap_bounds.csv"],
    "ME-09": ["research/urinary-biomarker-audit/table3_urinary_ratio.csv", "research/urinary-biomarker-audit/table5_reported.csv", "research/urinary-biomarker-audit/reproduce.py", "research/urinary-biomarker-audit/multiplicity_summary.csv", "research/urinary-biomarker-audit/walking_correlations.csv", "research/urinary-biomarker-audit/urinary_mean_profile.csv"],
    "DE-08": ["research/clinical-ascertainment/inputs.csv", "research/clinical-ascertainment/reproduce.py", "research/clinical-ascertainment/results.csv"],
    "DE-09": ["research/clinical-ascertainment/inputs.csv", "research/clinical-ascertainment/reproduce.py", "research/clinical-ascertainment/results.csv"],
    "DE-10": ["research/japan-certificate-demography/certificate_age_counts.csv", "research/japan-certificate-demography/population_5year_bands.csv", "research/japan-certificate-demography/reproduce.py", "research/japan-certificate-demography/annual_summary.csv", "research/japan-certificate-demography/decomposition_by_age.csv", "research/japan-certificate-demography/decomposition_summary.csv"],
    "DE-11": ["research/participation-survey-audit/invitation_inputs.csv", "research/participation-survey-audit/item_inputs.csv", "research/participation-survey-audit/reproduce.py", "research/participation-survey-audit/invitation_bounds.csv", "research/participation-survey-audit/difference_bounds.csv", "research/participation-survey-audit/item_compatibility.csv", "research/participation-survey-audit/item_solutions.csv"],
}


def slug(heading: str) -> str:
    # All numbered headings use the same simple GitHub Markdown heading convention.
    # Preserve Unicode letters, numbers, underscores and existing hyphens.
    return re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-")


def target_ids(spec: str) -> set[str]:
    """Expand same-prefix and explicit ranges, e.g. GE-01–02 or GE-01–GE-02."""
    ids = set()
    for part in re.split(r"[,;/]| and ", spec):
        part = part.strip()
        match = re.fullmatch(r"([A-Z]{2})-(\d+)(?:[–—](?:\1-)?(\d+))?", part)
        if not match:
            raise ValueError(f"Unrecognized shared-source range: {spec}")
        domain, start, end = match.groups()
        ids.update(f"{domain}-{i:0{len(start)}d}" for i in range(int(start), int(end or start) + 1))
    return ids


def ordered_unique(items):
    return list(dict.fromkeys(items))


def encode(items):
    return json.dumps(items, ensure_ascii=False, separators=(",", ":"))


def collect(root: Path) -> list[dict]:
    reports = sorted((root / "research").glob("**/README.md"))
    rows = []
    aggregate_counts = Counter()
    results_file = root / "research/methods/aggregate_results.csv"
    if results_file.exists():
        with results_file.open(newline="", encoding="utf-8") as f:
            aggregate_counts.update(r["evidence_id"] for r in csv.DictReader(f))
    for report in reports:
        rel = report.relative_to(root).as_posix()
        lines = report.read_text(encoding="utf-8").splitlines()
        headings = []
        source_blocks = []
        current = None
        for lineno, line in enumerate(lines, start=1):
            if line.startswith("## "):
                match = HEADING.match(line)
                current = None
                if match and match[1].split("-")[0] in DOMAINS:
                    current = {"id": match[1], "title": match[2], "line": lineno, "status": ""}
                    headings.append(current)
                continue
            if current and (match := STATUS.match(line)):
                current["status"] = match[1].rstrip(".")
            if match := SOURCE.match(line):
                if match[1]:
                    ids = target_ids(match[1])
                elif current:
                    ids = {current["id"]}
                else:
                    continue
                source_blocks.append((ids, line))
        report_ids = {h["id"] for h in headings}
        for ids, _ in source_blocks:
            if not ids <= report_ids:
                raise ValueError(f"Unknown shared-source target(s) in {rel}: {ids - report_ids}")
        for h in headings:
            evidence_id = h["id"]
            citations = [block for ids, block in source_blocks if evidence_id in ids]
            links = ordered_unique(link for citation in citations for _, link in LINK.findall(citation))
            urls = [link for link in links if link.startswith(("http://", "https://"))]
            local_links = [link for link in links if not link.startswith(("http://", "https://"))]
            if not h["status"] or not urls:
                raise ValueError(f"Missing status or external source in {rel}:{h['line']} ({evidence_id})")
            focused = [path for path in FOCUSED.get(evidence_id, []) if (root / path).is_file()]
            rows.append({
                "evidence_id": evidence_id,
                "domain": DOMAINS[evidence_id.split("-")[0]],
                "heading": h["title"],
                "status": h["status"],
                "report_path": rel,
                "heading_line": h["line"],
                "heading_anchor": slug(f"{evidence_id} — {h['title']}"),
                "source_citations": "\n".join(citations),
                "source_urls": encode(urls),
                "source_url_count": len(urls),
                "related_relative_links": encode(local_links),
                "aggregate_output_rows": aggregate_counts[evidence_id],
                "focused_artifact_paths": encode(focused),
            })
    if not rows:
        raise ValueError("No numbered evidence findings found")
    counts = Counter(row["evidence_id"] for row in rows)
    dup = [k for k, n in counts.items() if n > 1]
    if dup:
        raise ValueError(f"Duplicate evidence IDs: {dup}")
    order = {domain: i for i, domain in enumerate(DOMAINS)}
    rows.sort(key=lambda row: (order[row["evidence_id"].split("-")[0]], int(row["evidence_id"].split("-")[1])))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2], help="Repository root")
    p.add_argument("--output", type=Path, default=None, help="Output CSV (default: research/evidence_index.csv)")
    args = p.parse_args()
    root = args.root.resolve()
    rows = collect(root)
    output = args.output or root / "research/evidence_index.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Indexed {len(rows)} evidence IDs with {sum(r['source_url_count'] for r in rows)} source-link references: {output}")


if __name__ == "__main__":
    main()
