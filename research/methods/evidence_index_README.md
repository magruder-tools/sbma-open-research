# Machine-readable evidence register

The [evidence register](../evidence_index.csv) is a claim-level navigation and source-traceability table, generated directly from the numbered thematic reports. Each evidence ID appears exactly once. Use the evidence ID in corrections, counterevidence, independent checks, or citations to a specific release.

| Column | Meaning |
| --- | --- |
| `evidence_id`, `domain`, `heading`, `status` | Persistent claim identifier, thematic area, current report heading, and verbatim status (without the terminal punctuation). IDs should be retained across revisions even if headings are edited. |
| `report_path`, `heading_line`, `heading_anchor` | Repository-relative path, one-based line number, and generated Markdown heading fragment in the indexed snapshot. Use a tagged release's path and line for a fixed reference. |
| `source_citations` | Source citation line(s) as printed in the report, including source locators. Shared source lines apply to each specified evidence ID. |
| `source_urls`, `source_url_count` | A JSON-encoded array of distinct external links on the source line(s), and its length. Links identify cited material, not distinct articles or independent cohorts. |
| `related_relative_links` | JSON-encoded array of linked internal materials, relative to the claim report. |
| `aggregate_output_rows` | Number of matching rows in the [aggregate arithmetic results](aggregate_results.csv); zero means the evidence ID is not included in that particular CSV. |
| `focused_artifact_paths` | JSON-encoded array of selected focused-computation or source-extraction artifact paths. Not a guarantee that all steps of the original analysis are reproduced by the artifact. |

## Regenerate

Run from the repository root:

```bash
python research/methods/build_evidence_index.py
```

The standard-library script reads the numbered genetic, treatment, clinical outcome, diagnostic and molecular evidence sections and their source lines. It also recognizes shared source ranges, e.g. `Sources for GE-01–02:`. It stops for a missing status, a missing external source, an unknown shared-range target, or duplicate IDs. Preserve those conventions in new evidence sections. No internet requests are made.

This register improves navigation and source traceability. It neither verifies the linked sources live nor establishes that a source supports the associated claim, that separate citations are scientifically independent, or that an analysis is fully reproducible. Reports retain the reasoning, assumptions, uncertainty, and limitations. Some reconstructions refer to public figures or summary tables with no complete released computational workflow. Reproducibility materials use transcribed public aggregate inputs; they do not establish independent clinical or biological replication.

For an exact fixed citation, record the version DOI or Git tag, evidence ID and report path. For a proposed correction, identify the source location and alternative interpretation in [the contribution process](../../CONTRIBUTING.md).
