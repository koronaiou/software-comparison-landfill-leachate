# CFM-ID Predicted Spectral Library Building (NORMAN suspects + FAIR TPs)

Builds the CFM-ID-predicted MSP spectral libraries used for compound annotation. **These libraries are shared between two workflows**: Compound Discoverer + CFM-ID (WF4) and MS-DIAL + SIRIUS (WF3) — both load the same MSP output from this pipeline. Two source compound lists are covered: (1) NORMAN SusDat suspects matched to observed MS2 precursor masses ("leachate" library), and (2) the FAIR TPs (transformation products) database, filtered to predecessors relevant to this study's target compound classes.

## Pipeline order

```
1. precursor_extrraction.ipynb   → extract MS2 precursors, match to NORMAN SusDat, build CFM-ID input, parse CFM-ID output into MSP (leachate library)
2. merge_FAIR_TPs_data.ipynb     → prepare the FAIR TPs compound list before running it through CFM-ID separately
3. (external) run CFM-ID on both compound lists — not scripted, see note below
4. fix_cfmid_msp_for_msdial.py   → (in 03_workflow3_msdial_sirius/) fixes the resulting MSPs for MS-DIAL import
```

---

## `precursor_extrraction.ipynb`

The larger of the two notebooks — covers extraction through to a finished MSP library for the NORMAN-suspect ("leachate") side, run once per polarity (PI/NI).

**Steps, in order:**

1. **Extract MS2 precursor masses from raw data** — parses every `.mzML` file in a folder, keeps only MS2 spectra, records precursor m/z + polarity (from the scan filter string) + source filename, rounds to 4 decimals, and drops duplicate rounded m/z values. Output: `PI_precursors.csv` / `NI_precursors.csv`.
2. **Remove solvent-blank artifacts** — flags any sample precursor within 5 ppm of a precursor also seen in a solvent blank file (matched by `"Solvent"` in the filename) and drops it. Output: `PI_filtered_precursors.csv` / `NI_filtered_precursors.csv`.
3. **Match to NORMAN SusDat** — for each remaining precursor, searches the NORMAN SusDat MS-ready SMILES export (`susdat_2025-06-03-092022_MSreadySMILES.csv`) for entries whose theoretical `[M+H]+` (positive) or `[M-H]-` (negative) falls within 5 ppm, then deduplicates by `Norman_SusDat_ID` (keeping first match per compound). Output: `PI_Suspects_For_CFMID.csv` / `NI_Suspects_For_CFMID.csv`.
4. **Build the CFM-ID input file** — extracts just `Norman_SusDat_ID` + `MS_Ready_SMILES`, deduplicates, writes as a tab-separated `.txt` (CFM-ID's expected input format). Output: `PI_CFMID_input.txt` / `NI_CFMID_input.txt`.
5. **(External step, not in this notebook)** — CFM-ID is run on this input file, per polarity, producing one prediction `.txt` per compound (named by `Norman_SusDat_ID`) inside `cfmid_runner/myout_PI/` and `cfmid_runner/myout_NI/`, each containing predicted fragments at three collision energies (`energy0` = 10 eV, `energy1` = 20 eV, `energy2` = 40 eV).
6. **Parse CFM-ID output → MSP, one energy level at a time** — three near-identical cells each parse all `NS*.txt` files in the CFM-ID output folder for a single energy level, pull metadata (name, formula, SMILES, InChI, InChIKey, CAS#) preferentially from the NORMAN curated CSV (falling back to the CFM-ID file's own `#SMILES=`/`#Formula=` header lines if a field is missing), and write one MSP entry per compound. Produces `cfmid_predicted_10eV_PI_leachate.msp`, `_20eV_`, `_40eV_` (and the NI equivalents).
7. **Merge the three energy-level MSPs into one file** — simple concatenation of the 10/20/40 eV MSPs into `cfmid_predicted_all_energies_PI_leachate.msp` / `_NI_leachate.msp`. **This is the file `fix_cfmid_msp_for_msdial.py` (in the WF3 folder) takes as input.**
8. **Generate MOL blocks from SMILES** (RDKit) — adds a `MOL` column (2D-coordinate MOL block per compound) to the deduplicated suspect list, saved as `..._with_MOL.csv`. Used for an alternate/visual QC path or a CFM-ID input variant that takes MOL/SDF rather than SMILES — check which of the two input formats you actually fed to CFM-ID and remove the unused path if this turns out to be dead-end exploration.

**Dependencies:**
```python
pip install lxml pandas numpy rdkit
```
(`lxml`, `pandas`, `numpy`, `rdkit` — `re` and `os` are standard library.)

**Inputs needed (not included in this repo — see note below):**
- Raw `.mzML` files (converted from vendor raw format via ProteoWizard/MSConvert)
- `susdat_2025-06-03-092022_MSreadySMILES.csv` (NORMAN SusDat MS-ready export)
- CFM-ID predictions in `cfmid_runner/myout_PI/` and `myout_NI/` (produced externally by CFM-ID itself)

---

## `merge_FAIR_TPs_data.ipynb`

Prepares the FAIR TPs (transformation products) compound list before it's run through CFM-ID separately from the NORMAN-suspect list above. Shorter/more exploratory notebook — mostly data wrangling and QC checks rather than a clean linear pipeline.

**What it does:**
1. Merges `FAIR_TPs.csv` (transformation product structures) with `info_FAIR_TPs.csv` (transformation metadata: predecessor compound, transformation type, reaction SMILES, enzyme, evidence DOI, etc.), joining on CID (`successorcid` → `CID`). Flags/reports CIDs with multiple metadata matches (one-to-many joins, which expand row count — 9,435 → 13,171 rows in the run shown). Output: `FAIR_TPs_merged.csv`.
2. Filters to a specific target list of 21 predecessor compounds (pesticides/pharmaceuticals relevant to this study — Acetamiprid, Boscalid, Bupirimate, etc.); reports which predecessors were and weren't found in the data. Output: `filtered_TPs_2.csv`.
3. Sanity-checks that CFM-ID output files exist for the expected compound IDs in the FAIR TPs CFM-ID run folder.
4. **Builds the final FAIR TPs MSP** — same three-collision-energy parsing logic as the leachate library above, but reading from `FAIR_TPs_with_mol.csv` and adding a richer `Comments` field carrying the transformation provenance (predecessor, transformation type, reaction SMILES, enzyme, biosystem, evidence DOI, mass/XLogP differences). Output: `cfmid_predicted_all_energies_FairTPs_PI.msp` / `_NI.msp`.

**Dependencies:**
```python
pip install pandas
```

**Inputs needed (not included in this repo):**
- `FAIR_TPs.csv`, `info_FAIR_TPs.csv` (FAIR TPs database export)
- `FAIR_TPs_with_mol.csv` (output of an earlier, not-yet-uploaded MOL-generation step — same pattern as step 8 above, just applied to the TPs list instead of the NORMAN suspects)
- CFM-ID predictions in `cfmid_runner/myout_FAIR_TPs_PI/` and `myout_FAIR_TPs_NI/`

---

## Not included in this repo (by design)

| Item | Why excluded | Where to get it |
|---|---|---|
| Raw `.mzML` files | Large instrument data | Your local raw data archive |
| `susdat_2025-06-03-092022_MSreadySMILES.csv` | Large third-party database export | [NORMAN SusDat](https://www.norman-network.com/nds/susdat/) |
| `FAIR_TPs.csv` / `info_FAIR_TPs.csv` | Third-party transformation product database | [FAIR TPs database](https://fair-tps.charite.de/) (check current access route) |
| CFM-ID itself, and its raw prediction output folders | CFM-ID is a separate tool run outside these notebooks; its output is large (one file per compound × 3 energies × 2 polarities) | [CFM-ID](https://cfmid.wishartlab.com/) — CLI or web service |

## Suggested next step for this pipeline specifically

The actual CFM-ID invocation (step 5 in `precursor_extrraction.ipynb`) isn't captured in either notebook — it looks like it was run outside Python (command line or the CFM-ID web tool) directly against `PI_CFMID_input.txt`/`NI_CFMID_input.txt`. If you have the exact command or config used to run it, worth adding a short `run_cfmid.sh`/note so the pipeline is fully reproducible end-to-end rather than having a manual gap in the middle.
