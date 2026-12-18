"""Offline integrity checks for the 17 December 2026 SBMA review.

Use a clean source checkout. Only temporary copies receive regenerated files.
This checks local provenance and calculations, not scientific validity or live URLs.
"""
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
from urllib.parse import urlsplit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RESEARCH = ROOT / "research"
PRISM = RESEARCH / "prism-table-audit"
LEGACY = ("japan-certificate-demography/output_checksums.sha256",
          "pioneer-endpoint-audit/SHA256.txt",
          "participation-survey-audit/output_checksums.sha256",
          "urinary-biomarker-audit/output_checksums.sha256")
LABELS = {"47": ("retired", "on disability"),
          "4": ("category 4", "neither working nor on disability"),
          "83": ("category 5", "retired")}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def local(path):
    path = path.resolve()
    require(path.is_relative_to(ROOT) and path.is_file(), f"Missing or non-local file {path}")
    return path


def read(path):
    return local(path).read_text(encoding="utf-8")


def rows(path):
    with local(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def lf(data):
    return data.replace(b"\r\n", b"\n")


def check_digests():
    for entry in read(HERE / "review_checksums.sha256").splitlines():
        expected, name = entry.split("  ", 1)
        require(digest(local(ROOT / name).read_bytes()) == expected,
                f"Review digest differs for {name}. Check the revision and line endings.")
    n = 0
    changed = set()
    for name in LEGACY:
        manifest = RESEARCH / name
        for entry in read(manifest).splitlines():
            expected, filename = entry.split()
            path = local(manifest.parent / filename)
            data = path.read_bytes()
            n += 1
            if digest(data) == expected:
                continue
            require(digest(lf(data).replace(b"\n", b"\r\n")) == expected,
                    f"Unexplained historical digest mismatch for {path}")
            changed.add(path.relative_to(RESEARCH).as_posix())
    require(n == 15 and changed == {
        "japan-certificate-demography/annual_summary.csv",
        "japan-certificate-demography/decomposition_by_age.csv",
        "japan-certificate-demography/decomposition_summary.csv",
        "pioneer-endpoint-audit/source_values.csv", "pioneer-endpoint-audit/results.csv"
    }, "Review the historical checksum inventory")
    print(f"Historical digests: {n - len(changed)} exact and {len(changed)} recovered with CRLF")
    for name in sorted(changed):
        print("  CRLF only:", name)


def check_register():
    index = rows(RESEARCH / "evidence_index.csv")
    notes = [json.loads(s) for s in read(RESEARCH / "review_register.jsonl").splitlines()]
    human = read(RESEARCH / "review-notes.md")
    entries = {r["evidence_id"]: r for r in index}
    ids = {r["id"] for r in notes}
    require(len(index) == len(entries) == len(notes) == len(ids) == 57 and ids == set(entries),
            "Expected a one-to-one review of all 57 IDs")
    require(Counter(r["assessment"] for r in notes) == {
        "Clarification needed": 13, "Conditional": 19, "Exploratory": 12, "Descriptive": 13
    }, "Review category counts changed")
    require(sum(len(n["source_urls"]) for n in notes) == 156, "Source-link count changed")
    for note in notes:
        key = note["id"]
        item = entries[key]
        report = local(ROOT / item["report_path"])
        line = int(item["heading_line"])
        require(note["report"] == item["report_path"] and note["heading_line"] == line
                and read(report).splitlines()[line - 1] == f"## {key} — {item['heading']}",
                f"Report pointer differs for {key}")
        require(note["review_anchor"] == "research/review-notes.md#" + key.lower()
                and human.count(f"\n### {key}\n") == 1, f"Review anchor differs for {key}")
        section = human.split(f"\n### {key}\n")[1].split("\n##")[0]
        require(f"({report.relative_to(RESEARCH).as_posix()}#{item['heading_anchor']})" in section,
                f"Original report link missing for {key}")
        for field in ["source_locator", "challenge", "check_next"] + (
                ["reading_note"] if "reading_note" in note else []):
            require(note[field].strip() and note[field] in section, f"Check {key} {field}")
        require(set(note["related_ids"]) <= ids - {key}, f"Check related IDs for {key}")
        urls = note["source_urls"]
        require(urls and set(json.loads(item["source_urls"])) <= set(urls)
                and len(urls) == len(set(urls)), f"Missing or duplicate source for {key}")
        for url in urls:
            parts = urlsplit(url)
            require(parts.scheme in ("https", "http") and parts.netloc and f"({url})" in section,
                    f"Check {key} source {url}")
        for link in json.loads(item["related_relative_links"]):
            local(report.parent / link.split("#")[0])
        for link in (json.loads(item["focused_artifact_paths"]) + note["review_artifacts"]
                     + note["historical_label_paths"]):
            local(ROOT / link)
    print("Register: 57 unique IDs, 13 open clarifications, 156 ID–URL pairs, local paths checked")


def execute(path, root):
    result = subprocess.run([sys.executable, "-I", "-B", str(path)], cwd=root,
                            capture_output=True, timeout=180)
    require(result.returncode == 0, f"{path.name} failed\n{result.stderr.decode(errors='replace')}")
    return result.stdout


def check_prism():
    for stem in ("rows", "audit"):
        before = rows(PRISM / f"{stem}.csv")
        after = rows(PRISM / f"{stem}-reviewed.csv")
        require(len(before) == len(after) == 41, f"Unexpected row count in {stem}")
        seen = []
        for a, b in zip(before, after):
            expected = a.copy()
            if a["block"] == "employment" and a["count"] in LABELS:
                old, new = LABELS[a["count"]]
                require(a["category"] == old, "Historical employment label changed")
                expected["category"] = new
                seen.append(a["count"])
            require(expected == b, f"Unexpected change in {stem} for {a}")
        require(sorted(seen) == sorted(LABELS), "Check all three employment labels")
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        shutil.copyfile(PRISM / "rows-reviewed.csv", root / "rows.csv")
        shutil.copyfile(PRISM / "analysis.py", root / "analysis.py")
        stdout = execute(root / "analysis.py", root)
        require(lf(stdout) == lf((PRISM / "results.txt").read_bytes()), "PRISM results changed")
        require(lf((root / "audit.csv").read_bytes()) == lf((PRISM / "audit-reviewed.csv").read_bytes()),
                "PRISM reviewed calculation differs")
    print("CO-16: 41 rows, only 3 employment labels changed, same 3 arithmetic flags")


def check_scenarios():
    # CO-17, Inagaki Table 2. Endpoints included for conservative rounding bounds.
    values = {r["measure"]: r for r in rows(RESEARCH / "functional-composite-audit/inputs.csv")}
    m = F(values["ALSFRS-R"]["mean_change"])
    lower, upper = (m - F("0.005")) * 49, (m + F("0.005")) * 49
    require(ceil(lower) > floor(upper), "Revisit the 49-integer-change argument")
    tongue = values["tongue_pressure_kPa"]
    # Marginal SDs 7.2 and 3.4 are printed in Table 2, not in the transcription of means.
    sd_min = (F("7.2") - F("0.05")) - (F("3.4") + F("0.05"))
    sd_max = (abs(F(tongue["mean_change"])) + F("0.005")) / (F(tongue["SRM"]) - F("0.00005"))
    require(sd_min > sd_max, "Revisit the paired SD check")
    print(f"CO-17: no integer in [{float(lower):.3f}, {float(upper):.3f}], "
          f"conditional tongue SD bounds {float(sd_min):.2f} > {float(sd_max):.2f} kPa")
    # TE-04, sponsor slides 14–15. Assumes six plotted controls are a subset of eight.
    scenarios = [round(float((F(11, 17) - F(4 + k, 8)) * 100), 1) for k in range(3)]
    require(scenarios == [14.7, 2.2, -10.3], "Check TE-04 figure reconstruction")
    print("TE-04: percentage-point scenarios for 0, 1 or 2 additional responders:", scenarios)


def rerun():
    jobs = json.loads(read(HERE / "review_targets.json"))
    outputs = [p for group in jobs.values() for p in group]
    require(len(jobs) == 15 and len(outputs) == len(set(outputs)) == 24, "Unexpected replay list")
    counts = Counter()
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        # Copy tracked study materials only. Do not touch the original output files.
        for src in RESEARCH.rglob("*"):
            if src.is_file() and src.suffix in {".md", ".csv", ".py", ".txt", ".sha256"}:
                dst = root / src.relative_to(ROOT)
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(local(src), dst)
        for script, group in jobs.items():
            require(local(ROOT / script).is_relative_to(RESEARCH)
                    and (root / script).resolve().is_relative_to(root), f"Check {script}")
            for output in group:
                require((root / output).resolve().is_relative_to(root), f"Check {output}")
                (root / output).unlink()
            stdout = execute(root / script, root)
            for output in group:
                original = local(ROOT / output).read_bytes()
                if output.endswith(".txt"):
                    # The original index also checks that captured text output is present.
                    (root / output).write_bytes(stdout)
                new = (root / output).read_bytes()
                require(lf(new) == lf(original), f"Regenerated content differs for {output}")
                state = "exact" if new == original else "CRLF/LF only"
                print(f"  {state:12} {output}")
                counts[state] += 1
    print(f"Replay: {len(jobs)} programs, {sum(counts.values())} outputs, "
          f"{counts['exact']} exact, {counts['CRLF/LF only']} line-ending differences")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="Run the 15 historical scripts in a temporary copy")
    check = parser.parse_args()
    check_register()
    check_digests()
    check_prism()
    check_scenarios()
    if check.rerun:
        rerun()
