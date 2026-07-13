# Workflow 3 — MS-DIAL + SIRIUS

Scripts for the WF3 pipeline: spectral library preparation for MS-DIAL, followed by SIRIUS-based structure/formula annotation, followed by Schymanski confidence-level assignment. Run in the order below.

## Pipeline order

```
1. mona_to_msdial.py              → filter/format MoNA library for MS-DIAL
2. fix_cfmid_msp_for_msdial.py    → fix CFM-ID predicted libraries for MS-DIAL
   (load both into MS-DIAL 5, run feature detection + library search, export CSV)
   (export MGF from MS-DIAL, run SIRIUS 6.3.7, export TSVs)
3. workflow3_confidence_levels_PI.py   → integrate + score positive mode
4. workflow3_confidence_levels_NI.py   → integrate + score negative mode
```

Steps 1–2 are one-time library prep (rerun only if the source MoNA/CFM-ID files change). Steps 3–4 are rerun whenever MS-DIAL or SIRIUS is re-exported, or scoring thresholds change.

---

## `mona_to_msdial.py`

Converts the raw MoNA MSP export into two MS-DIAL-ready spectral libraries (positive/negative), filtering for usable HRMS MS2 spectra.

**What it does:**
- Keeps only records with Spectrum_type = MS2, ≥3 fragment peaks, and ≥90% of fragment m/z values reported to ≥4 decimal places (a proxy for HRMS-quality data vs. low-res spectra).
- Derives `PrecursorMZ`/`Precursor_type` when missing, in priority order: (a) already in the record, (b) parsed from a `computed [adduct]=value` token in the Comments field, (c) calculated from `ExactMass` + `Ion_mode` using a small table of common ESI adduct mass offsets.
- Splits output into positive-mode and negative-mode MSP files (MS-DIAL requires per-polarity libraries).
- Logs every dropped record with a reason (`too_few_peaks`, `not_ms2`, `low_decimal_precision`, `no_precursor_mz`, `no_ion_mode`) to a skipped-records file.

**Input:** raw `MoNA-export-LC-MS-MS_Spectra.msp`

**Output:**
- `MoNA_MSDIAL_positive.msp`
- `MoNA_MSDIAL_negative.msp`
- `MoNA_MSDIAL_skipped.txt` (audit log of dropped records + reason)

**Usage:**
1. Edit the `INPUT_MSP`, `OUT_POS`, `OUT_NEG`, `OUT_SKIPPED` paths at the top of the script.
2. Run:
   ```bash
   python mona_to_msdial.py
   ```
3. Load `MoNA_MSDIAL_positive.msp` / `MoNA_MSDIAL_negative.msp` as spectral libraries in MS-DIAL (matched to the corresponding polarity project).

**Dependencies:** Python standard library only (`re`, `os`, `typing`, `collections`) — no external packages required.

**Adjustable parameters** (top of file): `MIN_PEAKS` (3), `REQUIRE_MS2` (True), `MIN_DECIMAL_PLACES` (4), `MIN_FRACTION_WITH_DECIMALS` (0.90), `MZ_OUTPUT_DECIMALS` (4).

---

## `fix_cfmid_msp_for_msdial.py`

Post-processes CFM-ID-predicted spectral library MSP files (leachate suspects + FAIR TPs) so MS-DIAL will parse them correctly.

**What it does:**
1. Replaces tab-separated peak lines with space-separated (MS-DIAL requires `mz intensity` separated by a space; CFM-ID exports use tabs).
2. Adds a missing `Precursor_type` field, inferred from `Ion_mode` (`P` → `[M+H]+`, `N` → `[M-H]-`), inserted immediately before the `Num Peaks` line if not already present.

**Input:** the two CFM-ID predicted MSP files (`..._PI_leachate.msp`, `..._NI_leachate.msp`) hardcoded as `FILES` pairs at the top of the script — edit these paths (and add more pairs, e.g. for the FairTPs library, following the same tuple pattern) as needed.

**Output:** `..._MSDIAL.msp` versions of each input file, plus a per-file console summary (records processed, tab separators fixed, Precursor_type fields added).

**Usage:**
1. Edit the `FILES` list at the top (input path, output path) for each MSP you need to fix.
2. Run:
   ```bash
   python fix_cfmid_msp_for_msdial.py
   ```
3. Load the resulting `_MSDIAL.msp` files into MS-DIAL as additional spectral libraries.

**Dependencies:** Python standard library only (`os`).

---

## `workflow3_confidence_levels_PI.py` / `workflow3_confidence_levels_NI.py`

Integrates MS-DIAL's library-search output with SIRIUS's independent structure/formula/CANOPUS predictions, assigns Schymanski confidence levels, and exports a multi-sheet Excel results file. **The PI and NI scripts are identical except for their input/output file paths** (positive vs. negative ionization mode) — keep any logic edits synced between the two.

**Confidence level scheme (Schymanski et al. 2014):**

*MS-DIAL:*
| Library matched | Level 2a/2b requires | Else |
|---|---|---|
| MoNA (experimental) | reverse dot product ≥ 0.8 **and** matched-peaks % ≥ 0.5 **and** ≥3 matched peaks | Level 3 → **2a** |
| CFM-ID (predicted: leachate or FairTPs) | reverse dot product ≥ 0.7 **and** matched-peaks % ≥ 0.5 **and** ≥3 matched peaks | Level 3 → **2b** |

*SIRIUS:*
- COSMIC score (`ConfidenceScoreExact`) ≥ 0.7 → **2b**; otherwise or no structure → **3**
- SIRIUS can only upgrade a feature to 2b, never to 2a (2a requires an experimental reference spectrum match, which de novo CSI:FingerID/COSMIC predictions cannot provide).

*Final level* = the better (numerically lower/higher-confidence) of the MS-DIAL and SIRIUS levels, i.e. 2a > 2b > 3. `Confidence_source` records whether MS-DIAL, SIRIUS, or both drove the final call; `SIRIUS_rescued` flags features that were Level 3 by MS-DIAL alone but upgraded to 2b by SIRIUS.

**Other processing:**
- Parses the `Comment` field to tag each MS-DIAL hit's library source (MoNA / CFM-ID leachate / CFM-ID FairTPs).
- Flags features whose best MS-DIAL match came from a blank-labeled reference spectrum (`Blank_flag`) for manual review.
- Resolves NORMAN SusDat placeholder names (`NS00XXXXX`) to real compound names via a NORMAN SusDat lookup CSV, where available.
- Compares MS-DIAL vs. SIRIUS molecular formula agreement per feature.
- Merges CANOPUS ClassyFire/NPC compound-class predictions.

**Inputs (edit paths at top of script):**
- `MSDIAL_CSV` — MS-DIAL alignment export (`MsmsIncluded_...csv`; loaded with `skiprows=4`)
- `SIRIUS_DIR` — folder containing SIRIUS's `structure_identifications.tsv`, `formula_identifications.tsv`, `canopus_structure_summary.tsv`
- `NORMAN_CSV` — NORMAN SusDat lookup table (optional; script warns and skips NS-number resolution if not found)

**Output:** `workflow3_final_results_PI.xlsx` (or `_NI.xlsx`) with sheets:
| Sheet | Contents |
|---|---|
| `All_features` | complete table, all scores/flags |
| `Level_2a` | high-confidence experimental matches |
| `Level_2b` | predicted-library or SIRIUS-confident matches |
| `Level_3` | tentative identifications |
| `Blank_flagged` | features needing manual blank review |
| `SIRIUS_rescued` | features upgraded 3→2b by SIRIUS alone |

Also prints a full summary breakdown (per-level counts, MS-DIAL vs. SIRIUS vs. final, formula agreement, blank flags) to console.

**Usage:**
1. Edit `MSDIAL_CSV`, `SIRIUS_DIR`, `NORMAN_CSV`, `OUTPUT_XLSX` (and thresholds, if needed) at the top.
2. Run:
   ```bash
   python workflow3_confidence_levels_PI.py
   python workflow3_confidence_levels_NI.py
   ```
3. Merge the two output Excel files' `All_features` sheets downstream (WF3 processes one polarity at a time; positive/negative results must be combined post hoc for consensus curation).

**Dependencies:**
```
pandas
numpy
openpyxl   # required by pandas ExcelWriter(engine='openpyxl')
```
Install with:
```bash
pip install pandas numpy openpyxl
```

---

## Known gotchas (worth keeping in the README so they don't get rediscovered)

- **SMILES sourcing bug:** downstream, if a Level sheet's `SMILES` column is empty for a row, code that reads `chem_ids()` from this output can silently fall back to `SIRIUS_SMILES` — meaning SIRIUS's predicted structure can override the winning library annotation's identity in later consensus matching. Always verify `SMILES`/`INCHIKEY` are populated from the correct source (MS-DIAL library hit) before using these files downstream, or run an explicit correction pass (OPSIN name→SMILES + InChIKey-2D cross-check) on residual empty rows.
- **SIRIUS export:** always export SIRIUS results without score pre-filtering — pre-filtering discards structurally valuable lower-scoring hits that these scripts still want to see (e.g. for the `SIRIUS_rescued` calculation).
- Paths in all four scripts are hardcoded Windows paths (`C:\Users\User\...`) — edit them at the top of each file before running; there's no CLI/config-file argument parsing.
