# =============================================================================
#  Workflow #3 — Final Confidence Level Assignment
#  PhD Koronaiou — Software Comparison
#
#  Confidence level scheme (Schymanski et al. 2014):
#
#  MS-DIAL levels:
#    2a : MoNA hit  + RDP >= 0.8  + Matched peaks % >= 0.5
#    2b : CFMid hit + RDP >= 0.7  + Matched peaks % >= 0.3
#    3  : anything below thresholds
#
#  SIRIUS level:
#    2b : COSMIC score (ConfidenceScoreExact) >= 0.7
#    3  : COSMIC < 0.7 or no structure
#
#  Final level = best (highest) of MS-DIAL and SIRIUS
#    i.e. Level 2a > 2b > 3
#    SIRIUS can upgrade 3 → 2b but cannot assign 2a
#
#  NS number resolution:
#    CFMid leachate hits with NS00XXXXX names are resolved to
#    proper compound names via NORMAN SusDat lookup CSV.
#
#  Output: workflow3_final_results.xlsx
#    Sheet 1: All_features        — complete table with all scores and flags
#    Sheet 2: Level_2a            — high confidence experimental matches
#    Sheet 3: Level_2b            — predicted / SIRIUS confident matches
#    Sheet 4: Level_3             — tentative identifications
#    Sheet 5: Blank_flagged       — features needing manual blank review
#    Sheet 6: SIRIUS_rescued      — features upgraded from 3→2b by SIRIUS only
# =============================================================================

import pandas as pd
import numpy as np
import re
import os

# ── Paths — UPDATE THESE ──────────────────────────────────────────────────────
MSDIAL_CSV    = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\NI\MsmsIncluded_1_2026_06_03_18_15_52.csv"
SIRIUS_DIR    = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\NI\NI_final_export"
NORMAN_CSV    = r"C:\Users\User\Documents\Python projects\PhD Koronaiou Software comparison\software_comparison\CD4\susdat_2025-06-03-092022_MSreadySMILES.csv"
NORMAN_ID_COL   = "Norman_SusDat_ID"
NORMAN_NAME_COL = "Name"
OUTPUT_XLSX   = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\NI\\workflow3_final_results_NI.xlsx"

# ── Thresholds ────────────────────────────────────────────────────────────────
MONA_RDP_MIN   = 0.8   # reverse dot product for Level 2a (MoNA)
MONA_MPP_MIN   = 0.5   # matched peaks % for Level 2a (MoNA)
CFMID_RDP_MIN  = 0.7   # reverse dot product for Level 2b (CFMid)
CFMID_MPP_MIN  = 0.5   # matched peaks % for Level 2b (CFMid)
COSMIC_2B_MIN  = 0.7   # COSMIC score for SIRIUS Level 2b

# =============================================================================
#  Helpers
# =============================================================================

def extract_peak_id(mapping_id):
    m = re.search(r'PEAKID=(\d+)', str(mapping_id))
    return int(m.group(1)) if m else -1


def get_library(comment):
    if pd.isna(comment):
        return 'Unknown'
    m = re.search(r'Annotation method: ([^;|]+)', comment)
    if not m:
        return 'Unknown'
    method = m.group(1).strip()
    if 'MoNA' in method:
        return 'MoNA'
    elif 'FairTPs' in method:
        return 'CFMid_FairTPs'
    elif 'leachate' in method:
        return 'CFMid_leachate'
    return method


def msdial_confidence(row):
    rdp = row['Reverse dot product']
    mpp = row['Matched peaks percentage']
    mpc = row.get('Matched peaks count', 99)  # absolute matched peaks count
    lib = row['Library_source']
    if lib == 'MoNA':
        if rdp >= MONA_RDP_MIN and mpp >= MONA_MPP_MIN and mpc >= 3:
            return '2a'
        return '3'
    elif lib in ('CFMid_FairTPs', 'CFMid_leachate'):
        if rdp >= CFMID_RDP_MIN and mpp >= CFMID_MPP_MIN and mpc >= 3:
            return '2b'
        return '3'
    return '3'


def sirius_confidence(cosmic):
    if pd.isna(cosmic) or cosmic == -np.inf:
        return '3'
    return '2b' if cosmic >= COSMIC_2B_MIN else '3'


LEVEL_RANK = {'2a': 1, '2b': 2, '3': 3}

def final_confidence(row):
    return min(
        [row['MSDIAL_confidence'], row['SIRIUS_confidence']],
        key=lambda x: LEVEL_RANK[x]
    )


def resolve_ns_name(name, lookup):
    if pd.isna(name):
        return name, False
    if str(name).startswith('NS') and name in lookup:
        return lookup[name], True
    return name, False


# =============================================================================
#  Load data
# =============================================================================

print("Loading MS-DIAL results...")
msdial = pd.read_csv(MSDIAL_CSV, skiprows=4, on_bad_lines='skip')
msdial = msdial.rename(columns={'Alignment ID': 'PeakID'})
print(f"  {len(msdial)} features loaded")

print("Loading SIRIUS structure identifications...")
sirius_struct = pd.read_csv(
    os.path.join(SIRIUS_DIR, 'structure_identifications.tsv'), sep='\t'
)
sirius_struct['PeakID'] = sirius_struct['mappingFeatureId'].apply(extract_peak_id)
sirius_struct['ConfidenceScoreExact'] = sirius_struct['ConfidenceScoreExact'].replace(-np.inf, np.nan)
print(f"  {len(sirius_struct)} structure predictions loaded")

print("Loading SIRIUS formula identifications...")
sirius_formula = pd.read_csv(
    os.path.join(SIRIUS_DIR, 'formula_identifications.tsv'), sep='\t'
)
sirius_formula['PeakID'] = sirius_formula['mappingFeatureId'].apply(extract_peak_id)
print(f"  {len(sirius_formula)} formula predictions loaded")

print("Loading SIRIUS CANOPUS classes...")
canopus = pd.read_csv(
    os.path.join(SIRIUS_DIR, 'canopus_structure_summary.tsv'), sep='\t'
)
canopus['PeakID'] = canopus['mappingFeatureId'].apply(extract_peak_id)
print(f"  {len(canopus)} CANOPUS annotations loaded")

# NORMAN SusDat name lookup
norman_lookup = {}
if os.path.exists(NORMAN_CSV):
    print("Loading NORMAN SusDat name lookup...")
    norman = pd.read_csv(NORMAN_CSV)
    norman_lookup = dict(zip(
        norman[NORMAN_ID_COL].astype(str),
        norman[NORMAN_NAME_COL].astype(str)
    ))
    print(f"  {len(norman_lookup)} NS → compound name mappings loaded")
else:
    print(f"WARNING: NORMAN CSV not found — NS numbers will not be resolved")

# =============================================================================
#  MS-DIAL processing
# =============================================================================

print("\nProcessing MS-DIAL annotations...")

# Keep all relevant MS-DIAL columns
msdial_keep = [
    'PeakID', 'Average Rt(min)', 'Average Mz',
    'Metabolite name', 'Adduct type', 'Formula', 'INCHIKEY', 'SMILES',
    'Total score', 'Weighted dot product', 'Reverse dot product',
    'Matched peaks count', 'Matched peaks percentage', 'Comment',
    'Spectrum reference file name', 'Fill %', 'MS/MS assigned'
]
msdial_keep = [c for c in msdial_keep if c in msdial.columns]
df = msdial[msdial_keep].copy()

# Library source
df['Library_source'] = df['Comment'].apply(get_library)

# Blank flag
df['Blank_flag'] = df['Spectrum reference file name'].str.contains(
    'Blank|blank', na=False
)

# Resolve NS numbers
resolved = df['Metabolite name'].apply(
    lambda n: resolve_ns_name(n, norman_lookup)
)
df['Compound_name'] = resolved.apply(lambda x: x[0])
df['NS_resolved']   = resolved.apply(lambda x: x[1])
df['Is_NS_number']  = df['Metabolite name'].str.startswith('NS', na=False)

# MS-DIAL confidence
df['MSDIAL_confidence'] = df.apply(msdial_confidence, axis=1)

# =============================================================================
#  Merge SIRIUS structure
# =============================================================================

print("Merging SIRIUS structure predictions...")

sirius_cols = [
    'PeakID',
    'molecularFormula', 'adduct', 'name',
    'InChIkey2D', 'smiles', 'xlogp',
    'ConfidenceScoreExact', 'ConfidenceScoreApproximate',
    'CSI:FingerIDScore', 'ZodiacScore',
    'SiriusScoreNormalized', 'explainedIntensity',
    'numExplainedPeaks'
]
# only keep columns that exist
sirius_cols = [c for c in sirius_cols if c in sirius_struct.columns]

# Also pull explainedIntensity from formula if not in structure
formula_extra = ['PeakID', 'explainedIntensity', 'numExplainedPeaks',
                 'ZodiacScore', 'SiriusScoreNormalized']
formula_extra = [c for c in formula_extra if c in sirius_formula.columns]

df = df.merge(
    sirius_struct[sirius_cols].rename(columns={
        'molecularFormula'        : 'SIRIUS_formula',
        'adduct'                  : 'SIRIUS_adduct',
        'name'                    : 'SIRIUS_structure_name',
        'InChIkey2D'              : 'SIRIUS_InChIKey2D',
        'smiles'                  : 'SIRIUS_SMILES',
        'xlogp'                   : 'SIRIUS_XLogP',
        'ConfidenceScoreExact'    : 'COSMIC_score',
        'ConfidenceScoreApproximate': 'COSMIC_score_approx',
        'CSI:FingerIDScore'       : 'CSI_FingerID_score',
        'ZodiacScore'             : 'SIRIUS_ZodiacScore',
        'SiriusScoreNormalized'   : 'SIRIUS_score_norm',
        'explainedIntensity'      : 'SIRIUS_explained_intensity',
        'numExplainedPeaks'       : 'SIRIUS_num_explained_peaks',
    }),
    on='PeakID', how='left'
)

# Fill explainedIntensity from formula file if missing
if 'explainedIntensity' in sirius_formula.columns and 'SIRIUS_explained_intensity' not in df.columns:
    df = df.merge(
        sirius_formula[['PeakID', 'explainedIntensity', 'ZodiacScore']].rename(columns={
            'explainedIntensity': 'SIRIUS_explained_intensity',
            'ZodiacScore'       : 'SIRIUS_ZodiacScore'
        }),
        on='PeakID', how='left'
    )

# =============================================================================
#  Merge CANOPUS classes
# =============================================================================

print("Merging CANOPUS compound classes...")

canopus_keep = [
    'PeakID',
    'ClassyFire#superclass', 'ClassyFire#superclass probability',
    'ClassyFire#class', 'ClassyFire#class Probability',
    'ClassyFire#subclass', 'ClassyFire#subclass Probability',
    'ClassyFire#most specific class',
    'ClassyFire#most specific class Probability',
    'NPC#pathway', 'NPC#pathway Probability',
    'NPC#superclass', 'NPC#superclass Probability',
]
canopus_keep = [c for c in canopus_keep if c in canopus.columns]
df = df.merge(canopus[canopus_keep], on='PeakID', how='left')

# =============================================================================
#  Confidence level assignment
# =============================================================================

print("Assigning confidence levels...")

df['SIRIUS_confidence'] = df['COSMIC_score'].apply(sirius_confidence)
df['Final_confidence']  = df.apply(final_confidence, axis=1)

# Which source drove the final level
def confidence_source(row):
    ml = row['MSDIAL_confidence']
    sl = row['SIRIUS_confidence']
    if LEVEL_RANK[ml] < LEVEL_RANK[sl]:
        return 'MS-DIAL'
    elif LEVEL_RANK[sl] < LEVEL_RANK[ml]:
        return 'SIRIUS'
    return 'Both'

df['Confidence_source'] = df.apply(confidence_source, axis=1)

# Formula agreement between MS-DIAL and SIRIUS
def formula_agreement(row):
    mf = str(row.get('Formula', '')).strip()
    sf = str(row.get('SIRIUS_formula', '')).strip()
    if not mf or mf == 'nan':
        return 'No MS-DIAL formula'
    if not sf or sf == 'nan':
        return 'No SIRIUS formula'
    return 'Yes' if mf == sf else 'No'

df['Formula_agreement'] = df.apply(formula_agreement, axis=1)

# SIRIUS rescued flag (was Level 3 in MS-DIAL, upgraded to 2b by SIRIUS)
df['SIRIUS_rescued'] = (
    (df['MSDIAL_confidence'] == '3') &
    (df['SIRIUS_confidence'] == '2b')
)

# =============================================================================
#  Column ordering for output
# =============================================================================

col_order = [
    # Identity
    'PeakID', 'Average Rt(min)', 'Average Mz', 'Adduct type',
    # Confidence
    'Final_confidence', 'MSDIAL_confidence', 'SIRIUS_confidence',
    'Confidence_source', 'SIRIUS_rescued',
    # MS-DIAL annotation
    'Compound_name', 'Metabolite name', 'Is_NS_number', 'NS_resolved',
    'Library_source', 'Formula', 'INCHIKEY', 'SMILES',
    # MS-DIAL scores
    'Reverse dot product', 'Weighted dot product',
    'Matched peaks percentage', 'Total score',
    # Flags
    'Blank_flag', 'Formula_agreement',
    'Fill %', 'MS/MS assigned',
    # SIRIUS annotation
    'SIRIUS_structure_name', 'SIRIUS_formula', 'SIRIUS_adduct',
    'SIRIUS_InChIKey2D', 'SIRIUS_SMILES', 'SIRIUS_XLogP',
    # SIRIUS scores
    'COSMIC_score', 'COSMIC_score_approx',
    'CSI_FingerID_score', 'SIRIUS_ZodiacScore',
    'SIRIUS_score_norm', 'SIRIUS_explained_intensity',
    'SIRIUS_num_explained_peaks',
    # CANOPUS
    'ClassyFire#superclass', 'ClassyFire#superclass probability',
    'ClassyFire#class', 'ClassyFire#class Probability',
    'ClassyFire#subclass', 'ClassyFire#subclass Probability',
    'ClassyFire#most specific class',
    'ClassyFire#most specific class Probability',
    'NPC#pathway', 'NPC#pathway Probability',
    'NPC#superclass', 'NPC#superclass Probability',
    # Reference
    'Spectrum reference file name',
]
col_order = [c for c in col_order if c in df.columns]
# append any remaining columns not explicitly ordered
remaining = [c for c in df.columns if c not in col_order]
df = df[col_order + remaining]

# =============================================================================
#  Create output subsets
# =============================================================================

level_2a       = df[df['Final_confidence'] == '2a'].copy()
level_2b       = df[df['Final_confidence'] == '2b'].copy()
level_3        = df[df['Final_confidence'] == '3'].copy()
blank_flagged  = df[df['Blank_flag']].copy()
sirius_rescued = df[df['SIRIUS_rescued']].copy()

# =============================================================================
#  Export
# =============================================================================

print(f"\nExporting to {OUTPUT_XLSX}...")
with pd.ExcelWriter(OUTPUT_XLSX, engine='openpyxl') as writer:
    df.to_excel(writer,            sheet_name='All_features',   index=False)
    level_2a.to_excel(writer,      sheet_name='Level_2a',       index=False)
    level_2b.to_excel(writer,      sheet_name='Level_2b',       index=False)
    level_3.to_excel(writer,       sheet_name='Level_3',        index=False)
    blank_flagged.to_excel(writer, sheet_name='Blank_flagged',  index=False)
    sirius_rescued.to_excel(writer,sheet_name='SIRIUS_rescued', index=False)

# =============================================================================
#  Summary
# =============================================================================

print(f"\n{'='*60}")
print(f"  WORKFLOW #3 — FINAL RESULTS SUMMARY")
print(f"{'='*60}")
print(f"  Total features                    : {len(df)}")
print(f"")
print(f"  --- MS-DIAL ---")
print(f"  Level 2a (MoNA, good scores)      : {(df['MSDIAL_confidence']=='2a').sum()}")
print(f"  Level 2b (CFMid, good scores)     : {(df['MSDIAL_confidence']=='2b').sum()}")
print(f"  Level 3  (low scores)             : {(df['MSDIAL_confidence']=='3').sum()}")
print(f"  NS numbers unresolved             : {df['Is_NS_number'].sum() - df['NS_resolved'].sum()}")
print(f"  NS numbers resolved               : {df['NS_resolved'].sum()}")
print(f"")
print(f"  --- SIRIUS ---")
print(f"  Level 2b (COSMIC >= 0.7)          : {(df['SIRIUS_confidence']=='2b').sum()}")
print(f"  Level 3  (COSMIC < 0.7/no struct) : {(df['SIRIUS_confidence']=='3').sum()}")
print(f"  Features rescued by SIRIUS        : {df['SIRIUS_rescued'].sum()}")
print(f"  Formula agreement (DIAL=SIRIUS)   : {(df['Formula_agreement']=='Yes').sum()}")
print(f"  Formula disagreement              : {(df['Formula_agreement']=='No').sum()}")
print(f"")
print(f"  --- Final combined ---")
print(f"  Level 2a                          : {len(level_2a)}")
print(f"  Level 2b                          : {len(level_2b)}")
print(f"  Level 3                           : {len(level_3)}")
print(f"  Blank flagged (needs review)      : {len(blank_flagged)}")
print(f"")
print(f"  --- Output sheets ---")
print(f"  All_features                      : {len(df)}")
print(f"  Level_2a                          : {len(level_2a)}")
print(f"  Level_2b                          : {len(level_2b)}")
print(f"  Level_3                           : {len(level_3)}")
print(f"  Blank_flagged                     : {len(blank_flagged)}")
print(f"  SIRIUS_rescued                    : {len(sirius_rescued)}")
print(f"{'='*60}")
print(f"\nDone. Output: {OUTPUT_XLSX}")
