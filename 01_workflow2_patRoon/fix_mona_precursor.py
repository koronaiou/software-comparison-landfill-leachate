# =============================================================================
#  MoNA Curated MSP -- Add Precursor_type and PrecursorMZ
#  Input:  MoNA_curated.msp  (produced by MoNA_database_curation.ipynb)
#  Output: MoNA_curated_with_precursor.msp  (ready for patRoon loadMSLibrary)
#
#  The curation notebook filters MoNA for high-resolution spectra but does
#  not add Precursor_type / PrecursorMZ fields, which patRoon requires for
#  library matching. This script derives them from Ion_mode + ExactMass:
#
#    Ion_mode: P  ->  Precursor_type: [M+H]+   PrecursorMZ: ExactMass + 1.007276
#    Ion_mode: N  ->  Precursor_type: [M-H]-   PrecursorMZ: ExactMass - 1.007276
#
#  Spectra that already have Precursor_type (from Comments extraction) are
#  left unchanged.
#
#  Usage (run from the tools folder or adjust paths below):
#    python fix_mona_precursor.py
# =============================================================================

import re
import os

# ── Paths ────────────────────────────────────────────────────────────────────
input_msp  = r"C:\Users\User\Documents\R projects\PhD Koronaiou\patRoon\tools\MoNA_curated.msp"
output_msp = r"C:\Users\User\Documents\R projects\PhD Koronaiou\patRoon\tools\MoNA_curated_with_precursor.msp"

# ── Constants ─────────────────────────────────────────────────────────────────
H_MASS = 1.007276  # proton mass (Da)

# ── Helpers ───────────────────────────────────────────────────────────────────
def iter_blocks(path):
    """Yield one MSP record at a time as a list of lines."""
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

def process_block(block):
    """
    Parse one MSP block, add Precursor_type + PrecursorMZ if missing,
    and return the block as a string ready to write.
    """
    headers   = {}   # key -> value (first occurrence wins)
    peak_lines = []
    in_peaks  = False

    for line in block:
        if not in_peaks:
            if line.lower().startswith("num peaks"):
                in_peaks = True
                # recompute peak count later
                continue
            if ":" in line:
                key, _, val = line.partition(":")
                key = key.strip()
                val = val.strip()
                # store first occurrence only
                if key not in headers:
                    headers[key] = val
        else:
            if line.strip():
                peak_lines.append(line.strip())

    # ── Derive Precursor_type / PrecursorMZ if missing ───────────────────────
    ion_mode      = headers.get("Ion_mode", "").strip().upper()
    exact_mass_s  = headers.get("ExactMass", "").strip()
    has_prectype  = "Precursor_type" in headers
    has_precmz    = "PrecursorMZ"    in headers

    if not has_prectype:
        if ion_mode in ("P", "POSITIVE"):
            headers["Precursor_type"] = "[M+H]+"
        elif ion_mode in ("N", "NEGATIVE"):
            headers["Precursor_type"] = "[M-H]-"

    if not has_precmz and exact_mass_s:
        try:
            em = float(exact_mass_s)
            if ion_mode in ("P", "POSITIVE"):
                headers["PrecursorMZ"] = f"{em + H_MASS:.6f}"
            elif ion_mode in ("N", "NEGATIVE"):
                headers["PrecursorMZ"] = f"{em - H_MASS:.6f}"
        except ValueError:
            pass

    # ── Reconstruct block ─────────────────────────────────────────────────────
    # Field order: keep original order for the fields we know, append new ones
    field_order = [
        "Name", "Synon", "DB#", "InChIKey",
        "Spectrum_type", "Instrument_type", "Instrument",
        "Ion_mode", "Formula", "MW", "ExactMass", "RT",
        "CAS#", "PubChemID", "SMILES", "InChI",
        "Precursor_type", "PrecursorMZ",
    ]

    out = []
    written = set()
    for k in field_order:
        if k in headers and headers[k]:
            out.append(f"{k}: {headers[k]}")
            written.add(k)

    # write any remaining header fields not in our fixed order
    for k, v in headers.items():
        if k not in written and v:
            out.append(f"{k}: {v}")

    out.append(f"Num Peaks: {len(peak_lines)}")
    out.extend(peak_lines)
    out.append("")   # blank line separator

    return "\n".join(out)

# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    if not os.path.exists(input_msp):
        print(f"ERROR: input file not found:\n  {input_msp}")
        return

    kept = skipped = 0
    pos_added = neg_added = already_had = 0

    print(f"Reading:  {input_msp}")
    print(f"Writing:  {output_msp}")
    print("Processing...")

    with open(output_msp, "w", encoding="utf-8") as out_fh:
        for i, block in enumerate(iter_blocks(input_msp)):
            # quick check for Ion_mode to count stats
            ion_mode = ""
            had_prec = False
            for line in block:
                if line.lower().startswith("ion_mode:"):
                    ion_mode = line.split(":", 1)[1].strip().upper()
                if line.lower().startswith("precursor_type:"):
                    had_prec = True

            result = process_block(block)
            out_fh.write(result + "\n")
            kept += 1

            if had_prec:
                already_had += 1
            elif ion_mode in ("P", "POSITIVE"):
                pos_added += 1
            elif ion_mode in ("N", "NEGATIVE"):
                neg_added += 1

            if (i + 1) % 10000 == 0:
                print(f"  Processed {i+1:,} spectra...")

    print(f"\nDone!")
    print(f"  Total spectra written : {kept:,}")
    print(f"  Already had Precursor_type: {already_had:,}")
    print(f"  Added [M+H]+ (positive)   : {pos_added:,}")
    print(f"  Added [M-H]- (negative)   : {neg_added:,}")
    print(f"  Skipped (no Ion_mode)     : {kept - already_had - pos_added - neg_added:,}")
    print(f"\nOutput: {output_msp}")

if __name__ == "__main__":
    main()
