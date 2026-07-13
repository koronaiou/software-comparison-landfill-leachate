# =============================================================================
#  Non-Target Analysis of Landfill Leachate -- Data Analysis
#  Script 2 of 2
#
#  INPUT:  NTA_final_merged.rds  (output of NTA_workflow.R / Script 1)
#  OUTPUT: NTA_final_results.csv
#          NTA_high_confidence_unique.csv
#          NTA_level2a.csv
#          NTA_level2b.csv
#          NTA_summary_statistics.csv
#          sessionInfo_analysis.txt
#
#  WORKFLOW
#  1. Load all objects from Script 1
#  2. Calculate fragScore_norm_5ppm (normalized fragment score, 5 ppm filter)
#  3. Assign identification levels (Schymanski 2014)
#  4. Deduplicate high confidence results
#  5. Export
#
#  ID LEVEL SCHEME (Schymanski et al. 2014, adapted)
#  Level 2a : MoNAscore_MF >= 0.7
#             MetFrag internal MoNA spectral similarity >= 0.7
#             (spectral evidence embedded in MetFrag scoring)
#
#  Level 2b : Path 1: libMatch >= 0.7
#                     AND fragScore_norm_5ppm >= 0.50
#             OR
#             Path 2: MetFragScore >= 3
#                     AND explPeaks_MF >= 3
#                     AND formula_match_SIRIUS = YES
#                     AND fragScore_norm_5ppm >= 0.50
#
#  Level 3  : MetFrag hit, does not meet above criteria (tentative)
#  Level 4  : MoNA only, low match (very tentative)
#  Level 5  : No annotation
#
#  fragScore_norm_5ppm:
#    = sum(intensity of MS2 peaks matched within 5 ppm) /
#      sum(all MS2 peak intensities)
#    Recalculates MetFrag fragment matching with proper ppm-based
#    mass accuracy (MetFrag default uses 0.002 Da absolute tolerance
#    which is too lenient for low-mass fragments on Orbitrap data)
#
#  References:
#  Schymanski et al. (2014) Environ Sci Technol 48:2097-2098
#  Lai et al. (2021) Environ Sci Europe 33:43
#  Aurich et al. (2023) Environ Sci Europe 35:94
# =============================================================================


# =============================================================================
# SETTINGS -- adjust here if needed
# =============================================================================

# fragScore_norm_5ppm threshold for Level 2b
# = fraction of total MS2 intensity explained by fragments within 5 ppm
# Level 2a does NOT use this filter (MoNA spectral match is sufficient evidence)
FRAG_THRESHOLD <- 0.50

# RT bin width (minutes) for deduplication
# Compounds within this RT window treated as same compound
RT_BIN_WIDTH <- 1.0


# =============================================================================
# STEP 1 -- Load
# =============================================================================

library(patRoon)
library(data.table)

as.data.table <- patRoon::as.data.table

workPath <- "C:/Users/User/Documents/R projects/PhD Koronaiou/patRoon"
out_dir  <- file.path(workPath, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Step 1: Loading objects from Script 1...")

# Final merged table
final <- readRDS(file.path(workPath, "NTA_final_merged.rds"))
message(sprintf("✔ Final merged table: %d groups, %d columns",
                nrow(final), ncol(final)))

# patRoon objects -- needed for fragScore_norm_5ppm calculation
compounds_lite    <- readRDS(file.path(workPath, "compounds_pubchemlite.rds"))
compounds_pubchem <- readRDS(file.path(workPath, "compounds_pubchem.rds"))
mslists           <- readRDS(file.path(workPath, "mslists.rds"))

message(sprintf("✔ PubChemLite: %d groups", length(groupNames(compounds_lite))))
message(sprintf("✔ PubChem:     %d groups", length(groupNames(compounds_pubchem))))
message(sprintf("✔ MSPeakLists: %d groups", length(groupNames(mslists))))


# =============================================================================
# STEP 2 -- Calculate fragScore_norm_5ppm
# =============================================================================
# For each MetFrag-annotated feature group (top candidate only, index=1):
#   1. Get annotated MS2 peak list
#   2. For each matched fragment: calculate ppm error vs theoretical m/z
#   3. Keep only fragments within 5 ppm (Orbitrap mass accuracy)
#   4. fragScore_norm_5ppm = explained intensity (5ppm) / total MS2 intensity
#
# NOTE: MetFrag default uses fragAbsMzDev = 0.002 Da (absolute tolerance)
# At m/z 100: 0.002 Da = 20 ppm -- too lenient for Orbitrap
# At m/z 400: 0.002 Da = 5 ppm  -- appropriate
# This recalculation enforces 5 ppm uniformly across all fragment masses

message("Step 2: Calculating fragScore_norm_5ppm...")

frag_cache <- file.path(workPath, "fragScore_norm_5ppm.rds")

if (file.exists(frag_cache)) {
  frag_scores <- readRDS(frag_cache)
  message(sprintf("✔ Loaded from cache: %d groups", nrow(frag_scores)))
} else {
  
  calc_fragScore_norm <- function(compounds_obj, grp_names,
                                  mslists, label = "") {
    n <- length(grp_names)
    message(sprintf("  Processing %d %s groups...", n, label))
    
    rbindlist(lapply(seq_along(grp_names), function(i) {
      grp <- grp_names[i]
      if (i %% 200 == 0)
        message(sprintf("    %d / %d...", i, n))
      
      tryCatch({
        # IMPORTANT: always use index=1 (top candidate by score)
        ann <- annotatedPeakList(
          compounds_obj,
          index         = 1,
          groupName     = grp,
          MSPeakLists   = mslists,
          onlyAnnotated = FALSE
        )
        
        if (is.null(ann) || nrow(ann) == 0)
          return(data.table(group=grp, fragScore_norm_5ppm=NA_real_,
                            n_peaks_total=NA_integer_,
                            n_peaks_matched=NA_integer_,
                            n_peaks_5ppm=NA_integer_))
        
        ann_all <- ann[precursor == FALSE]
        ann_ann <- ann[annotated == TRUE]
        
        if (nrow(ann_all) == 0 ||
            sum(ann_all$intensity, na.rm=TRUE) == 0)
          return(data.table(group=grp, fragScore_norm_5ppm=NA_real_,
                            n_peaks_total=nrow(ann_all),
                            n_peaks_matched=nrow(ann_ann),
                            n_peaks_5ppm=NA_integer_))
        
        # Calculate ppm error for matched fragments
        if (nrow(ann_ann) > 0 && "ion_formula" %in% names(ann_ann)) {
          ann_ann[, theo_mz := sapply(ion_formula, function(f) {
            tryCatch(patRoon:::getFormulaMass(f),
                     error = function(e) NA_real_)
          })]
          ann_ann[, ppm_error := abs((mz - theo_mz) / theo_mz * 1e6)]
          ann_5ppm <- ann_ann[!is.na(ppm_error) & ppm_error <= 5]
        } else {
          ann_5ppm <- ann_ann[0]
        }
        
        total_int <- sum(ann_all$intensity, na.rm=TRUE)
        expl_5ppm <- sum(ann_5ppm$intensity, na.rm=TRUE)
        
        data.table(
          group               = grp,
          fragScore_norm_5ppm = round(expl_5ppm / total_int, 4),
          n_peaks_total       = nrow(ann_all),
          n_peaks_matched     = nrow(ann_ann),
          n_peaks_5ppm        = nrow(ann_5ppm)
        )
        
      }, error = function(e) {
        data.table(group=grp, fragScore_norm_5ppm=NA_real_,
                   n_peaks_total=NA_integer_,
                   n_peaks_matched=NA_integer_,
                   n_peaks_5ppm=NA_integer_)
      })
    }), fill = TRUE)
  }
  
  frag_lite    <- calc_fragScore_norm(compounds_lite,
                                      groupNames(compounds_lite), mslists, "PubChemLite")
  frag_pubchem <- calc_fragScore_norm(compounds_pubchem,
                                      groupNames(compounds_pubchem), mslists, "PubChem")
  
  frag_scores <- rbind(frag_lite, frag_pubchem)
  saveRDS(frag_scores, frag_cache)
  message(sprintf("✔ Calculated and cached: %d groups", nrow(frag_scores)))
}

# ── Distribution summary ──────────────────────────────────────────────────────
cat("\n=== fragScore_norm_5ppm distribution ===\n")
summary(frag_scores$fragScore_norm_5ppm)
cat(sprintf("= 0:       %d\n", sum(frag_scores$fragScore_norm_5ppm == 0,   na.rm=TRUE)))
cat(sprintf(">= 0.10:   %d\n", sum(frag_scores$fragScore_norm_5ppm >= 0.10, na.rm=TRUE)))
cat(sprintf(">= 0.20:   %d\n", sum(frag_scores$fragScore_norm_5ppm >= 0.20, na.rm=TRUE)))
cat(sprintf(">= 0.50:   %d\n", sum(frag_scores$fragScore_norm_5ppm >= 0.50, na.rm=TRUE)))

# Histogram
hist(frag_scores$fragScore_norm_5ppm[frag_scores$fragScore_norm_5ppm > 0],
     breaks = 50,
     main   = "fragScore_norm_5ppm (excluding 0)",
     xlab   = "Normalized explained intensity within 5 ppm (0-1)",
     col    = "steelblue")
abline(v = FRAG_THRESHOLD, col = "red", lwd = 2, lty = 2)
legend("topright",
       legend = sprintf("Threshold = %.2f", FRAG_THRESHOLD),
       col = "red", lwd = 2, lty = 2)

# ── Merge into final ──────────────────────────────────────────────────────────
# Remove old version if present
if ("fragScore_norm_5ppm" %in% names(final))
  final[, c("fragScore_norm_5ppm",
            "n_peaks_total", "n_peaks_matched",
            "n_peaks_5ppm") := NULL]

final <- merge(
  final,
  frag_scores[, .(group, fragScore_norm_5ppm,
                  n_peaks_total, n_peaks_matched, n_peaks_5ppm)],
  by    = "group",
  all.x = TRUE
)
message(sprintf("✔ fragScore_norm_5ppm merged into final table"))


# =============================================================================
# STEP 3 -- ID level assignment
# =============================================================================
message(sprintf("\nStep 3: Assigning ID levels (FRAG_THRESHOLD = %.2f)...",
                FRAG_THRESHOLD))

final[, id_level := fcase(
  
  # Level 2a: MoNA spectral similarity >= 0.7
  # MoNA spectral match IS the MS2 evidence -- no additional frag filter needed
  !is.na(MoNAscore_MF) & MoNAscore_MF >= 0.7,
  "Level 2a",
  
  # Level 2b Path 1: direct library match + fragment evidence within 5 ppm
  (!is.na(libMatch)           & libMatch            >= 0.7  &
     !is.na(fragScore_norm_5ppm) & fragScore_norm_5ppm >= FRAG_THRESHOLD) |
    
    # Level 2b Path 2: MetFrag + SIRIUS confirmation + fragment evidence
    (!is.na(MetFragScore)        & MetFragScore        >= 3    &
       !is.na(explPeaks_MF)        & explPeaks_MF        >= 3    &
       formula_match_SIRIUS        == "YES"                       &
       !is.na(fragScore_norm_5ppm) & fragScore_norm_5ppm >= FRAG_THRESHOLD),
  "Level 2b",
  
  # Level 3: MetFrag hit, low confidence (tentative candidate)
  !is.na(compoundName_MF),
  "Level 3",
  
  # Level 4: MoNA only, low match (very tentative)
  !is.na(compoundName_MB),
  "Level 4",
  
  # Level 5: no annotation (exact mass only)
  default = "Level 5"
)]

# Add path explanation for Level 2b
final[id_level == "Level 2b", id_level_path := fcase(
  !is.na(libMatch) & libMatch >= 0.7 &
    !is.na(MetFragScore) & MetFragScore >= 3 &
    !is.na(explPeaks_MF) & explPeaks_MF >= 3 &
    formula_match_SIRIUS == "YES",
  "Both paths",
  
  !is.na(libMatch) & libMatch >= 0.7,
  "Path 1 (libMatch)",
  
  default = "Path 2 (MetFrag+SIRIUS)"
)]

final[id_level != "Level 2b", id_level_path := NA_character_]

# ── Summary ───────────────────────────────────────────────────────────────────
message("\n=== ID level summary (before dedup) ===")
print(table(final$id_level))
message("\n=== Level 2b path breakdown ===")
print(table(final$id_level_path, useNA = "ifany"))


# =============================================================================
# STEP 4 -- Deduplication
# =============================================================================
# Strategy: one unique compound per RT window
# Dedup keys (all three checked simultaneously):
#   1. InChIKey first 14 chars (connectivity layer)
#   2. SMILES
#   3. Molecular formula
# RT bin: round to nearest RT_BIN_WIDTH minutes
# Keep: highest confidence annotation when duplicates found

message("\nStep 4: Deduplicating high confidence results...")

high_conf <- final[id_level %in% c("Level 2a", "Level 2b")]
message(sprintf("High confidence before dedup: %d rows", nrow(high_conf)))

# Dedup keys
high_conf[, InChIKey14 := fcase(
  !is.na(InChIKey_MF) & InChIKey_MF != "NA", substr(InChIKey_MF, 1, 14),
  !is.na(InChIKey_MB) & InChIKey_MB != "NA", substr(InChIKey_MB, 1, 14),
  default = NA_character_)]

high_conf[, formula_best := fcase(
  !is.na(formula_MF) & formula_MF != "NA", formula_MF,
  !is.na(formula_MB) & formula_MB != "NA", formula_MB,
  default = NA_character_)]

high_conf[, SMILES_best := fcase(
  !is.na(SMILES_MF) & SMILES_MF != "NA", SMILES_MF,
  !is.na(SMILES_MB) & SMILES_MB != "NA", SMILES_MB,
  default = NA_character_)]

# RT bin
high_conf[, rt_bin := round(ret_min / RT_BIN_WIDTH) * RT_BIN_WIDTH]

# Sorting scores
high_conf[, .level_score := fcase(
  id_level == "Level 2a", 4L,
  id_level == "Level 2b", 3L,
  default = 0L)]

high_conf[, .ann_score := fcase(
  !is.na(fragScore_norm_5ppm), fragScore_norm_5ppm,
  !is.na(libMatch),            as.numeric(libMatch) / 10,
  !is.na(MoNAscore_MF),        as.numeric(MoNAscore_MF) / 10,
  default = 0)]

high_conf[, .expl_score := fcase(
  !is.na(explPeaks_MF), as.numeric(explPeaks_MF),
  !is.na(explPeaks_MB), as.numeric(explPeaks_MB),
  default = 0)]

setorder(high_conf, -.level_score, -.ann_score, -.expl_score)

# Deduplicate using all three keys simultaneously
seen_ik <- character(0)
seen_sm <- character(0)
seen_fm <- character(0)
keep    <- logical(nrow(high_conf))

for (i in seq_len(nrow(high_conf))) {
  ik <- high_conf$InChIKey14[i]
  sm <- high_conf$SMILES_best[i]
  fm <- high_conf$formula_best[i]
  rt <- high_conf$rt_bin[i]
  
  ik_key <- if (!is.na(ik)) paste(ik, rt, sep = "_") else NA
  sm_key <- if (!is.na(sm)) paste(sm, rt, sep = "_") else NA
  fm_key <- if (!is.na(fm)) paste(fm, rt, sep = "_") else NA
  
  is_dup <- (!is.na(ik_key) & ik_key %in% seen_ik) |
    (!is.na(sm_key) & sm_key %in% seen_sm) |
    (!is.na(fm_key) & fm_key %in% seen_fm)
  
  if (!is_dup) {
    keep[i] <- TRUE
    if (!is.na(ik_key)) seen_ik <- c(seen_ik, ik_key)
    if (!is.na(sm_key)) seen_sm <- c(seen_sm, sm_key)
    if (!is.na(fm_key)) seen_fm <- c(seen_fm, fm_key)
  }
}

high_conf_unique <- high_conf[keep]

# Remove helper columns
high_conf_unique[, c(".level_score", ".ann_score", ".expl_score",
                     "rt_bin", "InChIKey14",
                     "formula_best", "SMILES_best") := NULL]

message(sprintf("High confidence after dedup:  %d rows", nrow(high_conf_unique)))
message(sprintf("Removed:                      %d rows",
                nrow(high_conf) - nrow(high_conf_unique)))

message("\n=== Final ID level summary (after dedup) ===")
print(table(high_conf_unique$id_level))

message("\n=== Level 2b path breakdown (after dedup) ===")
print(table(high_conf_unique$id_level_path, useNA = "ifany"))

# Check remaining formula duplicates (LC-separated isomers -- keep)
dup_check <- high_conf_unique[!is.na(formula_MF),
                              .N, by = formula_MF][N > 1]
if (nrow(dup_check) > 0) {
  message(sprintf("\nFormula duplicates at different RT (LC-separated isomers): %d",
                  nrow(dup_check)))
  print(head(dup_check[order(-N)], 5))
}


# =============================================================================
# STEP 5 -- Export
# =============================================================================
message("\nStep 5: Exporting results...")

# ── Full results (all groups, all levels) ─────────────────────────────────────
write.csv(final,
          file.path(out_dir, "NTA_final_results.csv"),
          row.names = FALSE)

# ── High confidence unique (Level 2a + 2b, deduplicated) ─────────────────────
write.csv(high_conf_unique,
          file.path(out_dir, "NTA_high_confidence_unique.csv"),
          row.names = FALSE)

# ── Level 2a only ─────────────────────────────────────────────────────────────
write.csv(high_conf_unique[id_level == "Level 2a"],
          file.path(out_dir, "NTA_level2a.csv"),
          row.names = FALSE)

# ── Level 2b only ─────────────────────────────────────────────────────────────
write.csv(high_conf_unique[id_level == "Level 2b"],
          file.path(out_dir, "NTA_level2b.csv"),
          row.names = FALSE)

# ── Summary statistics ────────────────────────────────────────────────────────
summary_stats <- data.frame(
  metric = c(
    "Total feature groups (after filtering)",
    "Feature groups with MS2",
    "SIRIUS formulas annotated",
    "MetFrag PubChemLite annotated",
    "MetFrag PubChem annotated",
    "MetFrag total annotated",
    "MoNA library matches",
    "Level 2a (after dedup)",
    "Level 2b (after dedup)",
    "Level 2b Path 1 (libMatch)",
    "Level 2b Path 2 (MetFrag+SIRIUS)",
    "Level 2b Both paths",
    "Level 3",
    "Level 4",
    "Level 5",
    "fragScore_norm_5ppm threshold",
    "RT bin width (min)"
  ),
  value = c(
    nrow(final),
    sum(!is.na(final$compoundName_MF) | !is.na(final$compoundName_MB)),
    sum(!is.na(final$sirius_formula)),
    sum(final$database_MF == "PubChemLite", na.rm=TRUE),
    sum(final$database_MF == "PubChem",     na.rm=TRUE),
    sum(!is.na(final$compoundName_MF)),
    sum(!is.na(final$libMatch)),
    sum(high_conf_unique$id_level == "Level 2a"),
    sum(high_conf_unique$id_level == "Level 2b"),
    sum(high_conf_unique$id_level_path == "Path 1 (libMatch)",    na.rm=TRUE),
    sum(high_conf_unique$id_level_path == "Path 2 (MetFrag+SIRIUS)", na.rm=TRUE),
    sum(high_conf_unique$id_level_path == "Both paths",           na.rm=TRUE),
    sum(final$id_level == "Level 3"),
    sum(final$id_level == "Level 4"),
    sum(final$id_level == "Level 5"),
    FRAG_THRESHOLD,
    RT_BIN_WIDTH
  )
)

write.csv(summary_stats,
          file.path(out_dir, "NTA_summary_statistics.csv"),
          row.names = FALSE)

# ── Session info ──────────────────────────────────────────────────────────────
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_analysis.txt"))

# ── Final workspace ───────────────────────────────────────────────────────────
save.image(file.path(workPath, "workspace_data_analysis.RData"))

# ── Final messages ────────────────────────────────────────────────────────────
message("\n✔ Script 2 complete!")
message(sprintf("  FRAG_THRESHOLD:      %.2f", FRAG_THRESHOLD))
message(sprintf("  RT_BIN_WIDTH:        %.1f min", RT_BIN_WIDTH))
message(sprintf("  Level 2a (unique):   %d",
                sum(high_conf_unique$id_level == "Level 2a")))
message(sprintf("  Level 2b (unique):   %d",
                sum(high_conf_unique$id_level == "Level 2b")))
message(sprintf("  Total high conf:     %d", nrow(high_conf_unique)))
message(sprintf("  Level 3:             %d", sum(final$id_level == "Level 3")))
message(sprintf("  Level 4:             %d", sum(final$id_level == "Level 4")))
message("\nFiles exported:")
message("  NTA_final_results.csv           -- full table, all levels")
message("  NTA_high_confidence_unique.csv  -- Level 2a+2b, deduplicated")
message("  NTA_level2a.csv                 -- Level 2a only")
message("  NTA_level2b.csv                 -- Level 2b only")
message("  NTA_summary_statistics.csv      -- summary counts")
message("  sessionInfo_analysis.txt        -- R session info")




# Save everything before switching projects
save.image(file.path(workPath, "workspace_data_analysis.RData"))

# Make sure corrected frag_scores is saved
saveRDS(frag_scores, file.path(workPath, "fragScore_norm_5ppm.rds"))

# Save final with fragScore_norm_5ppm already merged
saveRDS(final, file.path(workPath, "NTA_final_merged_v2.rds"))

# Save high confidence unique
saveRDS(high_conf_unique, file.path(workPath, "high_conf_unique.rds"))

message("✔ Everything saved -- safe to switch projects")