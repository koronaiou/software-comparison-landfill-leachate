# Environmental Risk Assessment (ERA)

Risk quotient (RQ) calculation itself was done in Excel (see manuscript Materials & Methods for the RQmax/RQmean/PNEC methodology) — no script for that step. This folder contains one Python notebook: a post-hoc dedup step applied to the RQ-annotated consensus feature table.

## `ppm_grouping.ipynb`

Two-part notebook. Takes `consensus_features.xlsx` (must already contain `neutral_mass`, `mz`, and `RQmax` columns — i.e. run after the Excel-based RQ calculation) and produces a deduplicated feature list, one row per unique mass.

**Part 1 — Group by mass accuracy (cells 1–13):**
- Groups rows so that any two values within **5 ppm** of each other share a group number, computed independently for `neutral_mass` (→ `group_neutral_mass`) and `mz` (→ `group_mz`).
- Implemented via Union-Find over sorted values (O(n log n)) rather than an all-pairs comparison — scales fine even for large feature tables.
- Singleton rows (no match within 5 ppm) still get their own unique group number; `NaN` masses stay `NaN`.
- Includes a manual sanity-check cell (edit `group_id` to inspect any specific group's members and their pairwise ppm differences).
- Output: `consensus_features_grouped.xlsx` (original data + two new group columns).

**Part 2 — Deduplicate by highest RQmax (cells 14–18):**
- Within each `group_mz`, keeps only the row with the highest `RQmax` (ties broken by original row order).
- **`BYPASS_GROUPS`** — a hardcoded list of specific `group_mz` numbers whose rows are all kept regardless of RQmax (used for cases requiring manual override — e.g. genuine isomers within 5 ppm that shouldn't be collapsed into one row). **This list (`[3, 6, 13, 15, 39, 53, 95, 111, 121]`) is specific to the exact `consensus_features.xlsx` used in this run** — if the consensus table changes (new features, re-curation, etc.), group numbers will shift and this list needs to be re-derived by re-inspecting the grouped output, not reused as-is.
- Includes a preview cell showing the winning row for the first 5 multi-row groups, for manual QC before trusting the output.
- Output: `consensus_features_grouped_deduplicated.xlsx`.

### Usage
Edit the config cell near the top:
```python
INPUT_FILE  = "consensus_features.xlsx"
OUTPUT_FILE = "consensus_features_grouped.xlsx"
COL_NEUTRAL_MASS = "neutral_mass"
COL_MZ           = "mz"
PPM_THRESHOLD    = 5.0
```
and the dedup config further down:
```python
COL_RQMAX         = "RQmax"
OUTPUT_FILE_DEDUP = "consensus_features_grouped_deduplicated.xlsx"
BYPASS_GROUPS     = [...]   # re-derive per run, see note above
```
Run top to bottom; check the preview cells before trusting the final output.

### Dependencies
```bash
pip install pandas numpy openpyxl
```
