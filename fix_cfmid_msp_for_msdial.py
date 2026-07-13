# =============================================================================
#  Fix CFMid MSP files for MS-DIAL compatibility
#
#  Fixes applied:
#    1. Peak separator: tab → space  (MS-DIAL requires "mz intensity" space-separated)
#    2. Adds Precursor_type field if missing, derived from Ion_mode:
#         Ion_mode: P  →  Precursor_type: [M+H]+
#         Ion_mode: N  →  Precursor_type: [M-H]-
#
#  Input/output files defined below — adjust paths as needed.
# =============================================================================

import os

# ── File pairs: (input, output) ───────────────────────────────────────────────
FILES = [
    (
        r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\cfmid_predicted_all_energies_PI_leachate.msp",
        r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\cfmid_predicted_all_energies_PI_leachate_MSDIAL.msp",
    ),
    (
        r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\cfmid_predicted_all_energies_NI_leachate.msp",
        r"C:\Users\User\Documents\MS Dial\PhD Koronaiou\Software Comparison\final\databases\cfmid_predicted_all_energies_NI_leachate_MSDIAL.msp",
    ),
]

# ── Helpers ───────────────────────────────────────────────────────────────────

def iter_blocks(path):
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


def fix_block(block):
    """
    Apply both fixes to a single MSP block and return corrected text.

    Fix 1 — peak lines: replace tab separator with space.
    Fix 2 — add Precursor_type after Ion_mode if not already present.
    """
    header_lines = []
    peak_lines   = []
    in_peaks     = False

    ion_mode       = None
    has_prec_type  = False

    for line in block:
        if not in_peaks:
            low = line.strip().lower()

            # Detect start of peak block
            if low.startswith("num peaks"):
                in_peaks = True
                header_lines.append(line)
                continue

            # Track Ion_mode
            if low.startswith("ion_mode"):
                val = line.split(":", 1)[1].strip().upper()
                if val in ("P", "POSITIVE"):
                    ion_mode = "P"
                elif val in ("N", "NEGATIVE"):
                    ion_mode = "N"

            # Track whether Precursor_type already exists
            if low.startswith("precursor_type"):
                has_prec_type = True

            header_lines.append(line)

        else:
            # Fix 1: replace tab with space in peak lines
            fixed = line.replace("\t", " ")
            peak_lines.append(fixed)

    # Fix 2: inject Precursor_type right before Num Peaks if missing
    if not has_prec_type and ion_mode:
        prec_type = "[M+H]+" if ion_mode == "P" else "[M-H]-"
        insert_line = f"Precursor_type: {prec_type}"

        # Find the index of "Num Peaks" line and insert just before it
        insert_idx = None
        for i, line in enumerate(header_lines):
            if line.strip().lower().startswith("num peaks"):
                insert_idx = i
                break

        if insert_idx is not None:
            header_lines.insert(insert_idx, insert_line)

    all_lines = header_lines + peak_lines
    return "\n".join(all_lines) + "\n"


# ── Main ──────────────────────────────────────────────────────────────────────

def process_file(input_path, output_path):
    if not os.path.exists(input_path):
        print(f"  ERROR: file not found: {input_path}")
        return

    total = fixed_tab = fixed_prec = 0

    with open(output_path, "w", encoding="utf-8") as out_fh:
        for block in iter_blocks(input_path):
            total += 1

            # Count fixes for stats
            has_tab = any("\t" in line for line in block
                          if not any(line.strip().lower().startswith(k)
                                     for k in ("name", "precursor", "formula",
                                               "smiles", "inchi", "ion_mode",
                                               "spectrum", "instrument", "num peaks",
                                               "exact", "mw", "cas", "collision",
                                               "comments", "db#", "synon")))
            has_prec = any(line.strip().lower().startswith("precursor_type")
                           for line in block)

            if has_tab:
                fixed_tab += 1
            if not has_prec:
                fixed_prec += 1

            out_fh.write(fix_block(block) + "\n")

    print(f"  Records processed      : {total:,}")
    print(f"  Tab separators fixed   : {fixed_tab:,}")
    print(f"  Precursor_type added   : {fixed_prec:,}")
    print(f"  Output                 : {output_path}")


def main():
    for input_path, output_path in FILES:
        print(f"\nProcessing: {os.path.basename(input_path)}")
        print("-" * 55)
        process_file(input_path, output_path)
    print("\nDone. Load the _MSDIAL.msp files into MS-DIAL.")


if __name__ == "__main__":
    main()
