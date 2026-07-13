# =============================================================================
#  MoNA RAW MSP → MS-DIAL ready MSP
#
#  Filters:
#    1. Spectrum_type = MS2
#    2. >= 3 fragment peaks
#    3. >= 90% of fragment m/z values have >= 4 decimal places (HRMS proxy)
#
#  Then for each passing record:
#    - Derives PrecursorMZ and Precursor_type from existing fields if missing
#      Priority: (a) already in record, (b) from Comments, (c) from ExactMass+Ion_mode
#    - Writes separate files for positive and negative mode
#    - Records with no Ion_mode / unresolvable mode go to a separate skipped log
#
#  Output:
#    MoNA_MSDIAL_positive.msp
#    MoNA_MSDIAL_negative.msp
#    MoNA_MSDIAL_skipped.txt   (summary of dropped records + reason)
#
#  Usage:
#    python mona_to_msdial.py
# =============================================================================

import re
import os
from typing import List, Dict, Tuple, Optional
from collections import Counter

# ── Paths ─────────────────────────────────────────────────────────────────────
INPUT_MSP   = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\MoNA-export-LC-MS-MS_Spectra.msp"
OUT_POS     = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\MoNA_MSDIAL_positive.msp"
OUT_NEG     = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\MoNA_MSDIAL_negative.msp"
OUT_SKIPPED = r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\MoNA_MSDIAL_skipped.txt"

# ── Filter parameters (same as MoNA_database_curation.ipynb) ─────────────────
MIN_PEAKS                 = 3
REQUIRE_MS2               = True
MIN_DECIMAL_PLACES        = 4
MIN_FRACTION_WITH_DECIMALS = 0.90
MZ_OUTPUT_DECIMALS        = 4    # cosmetic rounding of m/z in output

# ── Constants ─────────────────────────────────────────────────────────────────
H_MASS = 1.007276  # proton mass (Da)

# Common ESI adducts and their mass offsets for PrecursorMZ derivation
# Used only when PrecursorMZ is missing but Precursor_type is known
ADDUCT_OFFSETS = {
    "[M+H]+"        :  H_MASS,
    "[M-H]-"        : -H_MASS,
    "[M+Na]+"       :  22.989218,
    "[M+NH4]+"      :  18.034374,
    "[M+K]+"        :  38.963158,
    "[M-H2O+H]+"    :  H_MASS - 18.010565,
    "[M+HCOO]-"     : -H_MASS + 44.997655,  # formate adduct
    "[M+CH3COO]-"   : -H_MASS + 59.013305,  # acetate adduct
    "[M-H+HCOOH]-"  : -H_MASS + 46.005479,
}

# ── Regex helpers ──────────────────────────────────────────────────────────────
QUOTED_TOKEN_RE  = re.compile(r'"([^"]+)"')
COMPUTED_MZ_RE   = re.compile(r'"computed\s+(\[.*?\])=([\d\.Ee+\-]+)"', re.IGNORECASE)


# =============================================================================
#  Parsing helpers
# =============================================================================

def iter_blocks(path: str):
    """Yield one MSP record at a time as a list of raw lines."""
    block = []
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.strip() == "" and block:
                yield block
                block = []
            else:
                block.append(line)
    if block:
        yield block


def parse_block(block: List[str]) -> Tuple[Dict[str, str], List[Tuple[str, str]], List[str]]:
    """
    Parse a single MSP block.
    Returns:
        headers    : dict of field_name -> value (first occurrence wins)
        peaks      : list of (mz_str, intensity_str)
        comment_tokens : raw quoted tokens from the Comments field
    """
    headers        = {}
    peaks          = []
    comment_tokens = []
    in_peaks       = False

    for line in block:
        line = line.rstrip("\n")
        if not in_peaks:
            if re.match(r"^num\s*peaks", line, re.IGNORECASE):
                in_peaks = True
                continue
            if ":" in line:
                key, _, val = line.partition(":")
                key = key.strip()
                val = val.strip()
                if key.lower() == "comments":
                    comment_tokens = QUOTED_TOKEN_RE.findall(val)
                    headers["Comments"] = val
                elif key not in headers:
                    headers[key] = val
        else:
            parts = line.strip().split()
            if len(parts) >= 2:
                peaks.append((parts[0], parts[1]))

    return headers, peaks, comment_tokens


# =============================================================================
#  Quality filters (same logic as curation notebook)
# =============================================================================

def count_decimals(mz_str: str) -> int:
    s = mz_str.strip().rstrip(",;")
    if "e" in s.lower():
        try:
            s = f"{float(s):.10f}".rstrip("0").rstrip(".")
        except Exception:
            pass
    return len(s.split(".", 1)[1]) if "." in s else 0


def passes_decimal_precision(peaks: List[Tuple[str, str]]) -> bool:
    if not peaks:
        return False
    qualified = sum(1 for mz, _ in peaks if count_decimals(mz) >= MIN_DECIMAL_PLACES)
    return (qualified / len(peaks)) >= MIN_FRACTION_WITH_DECIMALS


def passes_quality_filters(headers: Dict, peaks: List) -> Tuple[bool, str]:
    """Returns (passes, reason_if_not)."""
    if len(peaks) < MIN_PEAKS:
        return False, f"too_few_peaks({len(peaks)})"
    if REQUIRE_MS2:
        stype = headers.get("Spectrum_type", headers.get("SPECTRUM_TYPE", "")).upper()
        if "MS2" not in stype and len(peaks) < max(MIN_PEAKS, 2):
            return False, "not_ms2"
    if not passes_decimal_precision(peaks):
        return False, "low_decimal_precision"
    return True, ""


# =============================================================================
#  Precursor derivation
# =============================================================================

def extract_precursor_from_comments(comment_tokens: List[str]) -> Tuple[Optional[str], Optional[str]]:
    """
    Scan comment tokens for 'computed [adduct]=value' patterns.
    Returns (precursor_type, precursor_mz) or (None, None).
    """
    for tok in comment_tokens:
        m = COMPUTED_MZ_RE.search(f'"{tok}"')
        if m:
            adduct = m.group(1).strip()
            mz_val = m.group(2).strip()
            return adduct, mz_val
    return None, None


def derive_precursor(headers: Dict, comment_tokens: List[str]) -> Tuple[Optional[str], Optional[str]]:
    """
    Resolve PrecursorMZ and Precursor_type using this priority:
      1. Already present in headers
      2. Extracted from Comments computed field
      3. Calculated from ExactMass + Ion_mode (proton only: [M+H]+ / [M-H]-)
      4. Calculated from ExactMass + known Precursor_type adduct offset

    Returns (precursor_type, precursor_mz) — either may be None if unresolvable.
    """
    ptype = headers.get("Precursor_type") or headers.get("PRECURSOR_TYPE")
    pmz   = headers.get("PrecursorMZ")    or headers.get("PRECURSORMZ")

    # Already complete — nothing to do
    if ptype and pmz:
        return ptype, pmz

    # Try Comments
    if not (ptype and pmz):
        c_type, c_mz = extract_precursor_from_comments(comment_tokens)
        if c_type and not ptype:
            ptype = c_type
        if c_mz and not pmz:
            pmz = c_mz

    if ptype and pmz:
        return ptype, pmz

    # Try ExactMass + Ion_mode → [M+H]+ or [M-H]-
    ion_mode   = headers.get("Ion_mode", "").strip().upper()
    exact_mass = headers.get("ExactMass", "").strip()

    if exact_mass:
        try:
            em = float(exact_mass)
            if not ptype:
                if ion_mode in ("P", "POSITIVE"):
                    ptype = "[M+H]+"
                elif ion_mode in ("N", "NEGATIVE"):
                    ptype = "[M-H]-"
            if ptype and not pmz:
                offset = ADDUCT_OFFSETS.get(ptype)
                if offset is not None:
                    pmz = f"{em + offset:.6f}"
        except ValueError:
            pass

    return ptype, pmz


def get_ion_mode(headers: Dict, precursor_type: Optional[str]) -> Optional[str]:
    """
    Resolve ionization mode as 'P' or 'N'.
    Uses Ion_mode field first, then falls back to Precursor_type sign.
    """
    ion_mode = headers.get("Ion_mode", "").strip().upper()
    if ion_mode in ("P", "POSITIVE"):
        return "P"
    if ion_mode in ("N", "NEGATIVE"):
        return "N"

    # Fall back to precursor type sign
    if precursor_type:
        if precursor_type.endswith("+"):
            return "P"
        if precursor_type.endswith("-"):
            return "N"

    return None


# =============================================================================
#  Block formatter for MS-DIAL
# =============================================================================

def format_msdial_block(headers: Dict,
                         peaks: List[Tuple[str, str]],
                         precursor_type: str,
                         precursor_mz: str) -> str:
    """
    Write a single MSP block with field order expected by MS-DIAL.
    MS-DIAL required fields: Name, PrecursorMZ, Precursor_type, Num Peaks + peaks.
    Everything else is optional but kept for downstream use.
    """
    out = []

    def put(k: str, override: str = None):
        v = override if override is not None else headers.get(k, "")
        if v and str(v).strip():
            out.append(f"{k}: {v}")

    # MS-DIAL field order (Name must be first)
    put("Name")
    put("Synon")
    put("DB#")
    put("InChIKey")
    put("Spectrum_type")
    put("Instrument_type")
    put("Instrument")
    put("Ion_mode")
    put("Precursor_type", override=precursor_type)
    put("PrecursorMZ",    override=precursor_mz)
    put("Formula")
    put("MW")
    put("ExactMass")
    put("CAS#")
    put("PubChemID")
    put("SMILES")
    put("InChI")
    put("RT")

    out.append(f"Num Peaks: {len(peaks)}")
    for mz, intensity in peaks:
        try:
            out.append(f"{float(mz):.{MZ_OUTPUT_DECIMALS}f} {intensity}")
        except ValueError:
            out.append(f"{mz} {intensity}")

    out.append("")  # blank line separator
    return "\n".join(out) + "\n"


# =============================================================================
#  Main
# =============================================================================

def main():
    if not os.path.exists(INPUT_MSP):
        print(f"ERROR: input file not found:\n  {INPUT_MSP}")
        return

    print(f"Input : {INPUT_MSP}")
    print(f"Output: {OUT_POS}")
    print(f"        {OUT_NEG}")
    print(f"Skipped log: {OUT_SKIPPED}")
    print("Processing...\n")

    counts = Counter()
    skip_reasons = Counter()

    with open(OUT_POS,     "w", encoding="utf-8") as fpos, \
         open(OUT_NEG,     "w", encoding="utf-8") as fneg, \
         open(OUT_SKIPPED, "w", encoding="utf-8") as fskip:

        fskip.write("name\treason\n")

        for i, block in enumerate(iter_blocks(INPUT_MSP)):
            counts["total"] += 1

            headers, peaks, comment_tokens = parse_block(block)
            name = headers.get("Name", f"record_{i+1}")

            # Quality filters
            ok, reason = passes_quality_filters(headers, peaks)
            if not ok:
                counts["dropped"] += 1
                skip_reasons[reason] += 1
                fskip.write(f"{name}\t{reason}\n")
                continue

            # Precursor derivation
            ptype, pmz = derive_precursor(headers, comment_tokens)
            if not pmz:
                counts["dropped"] += 1
                skip_reasons["no_precursor_mz"] += 1
                fskip.write(f"{name}\tno_precursor_mz\n")
                continue

            # Ion mode routing
            mode = get_ion_mode(headers, ptype)
            if mode == "P":
                fpos.write(format_msdial_block(headers, peaks, ptype, pmz))
                counts["positive"] += 1
            elif mode == "N":
                fneg.write(format_msdial_block(headers, peaks, ptype, pmz))
                counts["negative"] += 1
            else:
                counts["dropped"] += 1
                skip_reasons["no_ion_mode"] += 1
                fskip.write(f"{name}\tno_ion_mode\n")
                continue

            counts["kept"] += 1

            if (i + 1) % 20000 == 0:
                print(f"  Processed {i+1:,} records... "
                      f"(kept: {counts['kept']:,}, dropped: {counts['dropped']:,})")

    # Summary
    print(f"\n{'='*55}")
    print(f"  Total records read   : {counts['total']:>10,}")
    print(f"  Kept (positive)      : {counts['positive']:>10,}  → {OUT_POS}")
    print(f"  Kept (negative)      : {counts['negative']:>10,}  → {OUT_NEG}")
    print(f"  Dropped (total)      : {counts['dropped']:>10,}")
    print(f"\n  Drop reasons:")
    for reason, n in skip_reasons.most_common():
        print(f"    {reason:<30}: {n:,}")
    print(f"\n  Skipped log          : {OUT_SKIPPED}")
    print(f"{'='*55}")


if __name__ == "__main__":
    main()
