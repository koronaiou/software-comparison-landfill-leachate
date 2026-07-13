# =============================================================================
#  Non-Target Analysis of Landfill Leachate Samples
#  patRoon 3.0 -- Sets Workflow (Positive + Negative Mode)
#  Reference: Aurich et al., Environ. Sci. Europe (2023) 35:94
#
#  Instrument : Thermo Orbitrap (LC-HRMS)
#  Samples    : 11 landfill leachate + blanks, collected over 11 months
#  Modes      : Positive ([M+H]+) and Negative ([M-H]-)
#
#  WORKFLOW
#  1.  Initialization & tool paths
#  2.  Analysis info setup
#  3.  Feature finding (XCMS centWave, IPO-optimized parameters)
#  4.  Sets combination (pos + neg)
#  5.  Feature grouping (wide bandwidth for RT shifts)
#  6.  Filtering (blank subtraction + replicate filter)
#  7.  MS peak list generation
#  8.  Formula generation (SIRIUS 6, custom wrapper for patRoon 3.0 compatibility)
#  9.  Compound annotation: MetFrag + PubChemLite
#  10. Compound annotation: MetFrag + PubChem (no-hit groups only)
#  11. Compound annotation: MoNA library search
#  12. Add formula scoring to all annotation objects
#  13. Build final results table + identification level assignment
#  14. Add experimental m/z, fragment filter, quality flags
#  15. Export results + HTML report
# =============================================================================


# =============================================================================
# STEP 1 -- Initialization
# =============================================================================

library(patRoon)
library(xcms)
library(BiocParallel)
library(data.table)


# Resolve data.table masking patRoon
as.data.table <- patRoon::as.data.table

# Set working directory
workPath <- "C:/Users/User/Documents/R projects/PhD Koronaiou/patRoon"
setwd(workPath)

# Tool paths -- these should already be in .Rprofile after setup
# If not, uncomment and run once:
# options(patRoon.path.MetFragCL    = "C:/Users/User/Documents/R projects/PhD Koronaiou/patRoon/tools/MetFragCommandLine-2.6.11.jar")
# options(patRoon.path.pwiz         = "C:/Users/User/AppData/Local/Apps/ProteoWizard 3.0.24187.d5e931e 64-bit")
# options(patRoon.path.MetFragPubChemLite = "C:/Users/User/Documents/R projects/PhD Koronaiou/patRoon/tools/PubChemLite_exposomics_20260424.csv")
# options(patRoon.path.SIRIUS = "C:/Users/User/Downloads/sirius-6.3.7-win-x64/sirius")


# Output folder
out_dir <- file.path(workPath, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
message("✔ Working directory set: ", workPath)
message("✔ Output directory ready: ", out_dir)

Sys.setlocale("LC_ALL", "English")
Sys.setenv(JAVA_TOOL_OPTIONS = "-Duser.language=en -Duser.country=US")

# MassBank
message("Loading fixed MoNA library...")
MoNA_lib <- loadMSLibrary(
  file.path(workPath, "tools/MoNA_curated_with_precursor.msp"),
  "msp"
)
message(sprintf("✔ MoNA library loaded: %d spectra", length(MoNA_lib)))

# =============================================================================
# STEP 2 -- Analysis info
# =============================================================================

# Generate analysis info from raw file folders
# groups argument must match the ORDER of files as they appear in the folder
# 11 samples first, then blanks (verify order with list.files() first!)
anaInfoPos <- generateAnalysisInfo(
  file.path(workPath, "raw/PI"),
  groups = c(rep("sample", 11), rep("solvent", 5)),
  blanks = "solvent"
)

anaInfoNeg <- generateAnalysisInfo(
  file.path(workPath, "raw/NI"),
  groups = c(rep("sample", 11), rep("solvent", 3)),
  blanks = "solvent"
)

# Fix 1: replicate column must use group names not individual filenames
# Required for relMinReplicateAbundance filtering to work correctly
anaInfoPos$replicate <- anaInfoPos$groups
anaInfoNeg$replicate <- anaInfoNeg$groups

# Fix 2: blank column must be set explicitly in patRoon 3.0
anaInfoPos$blank <- ifelse(anaInfoPos$groups == "sample", "solvent", NA)
anaInfoNeg$blank <- ifelse(anaInfoNeg$groups == "sample", "solvent", NA)

# Fix 3: path_centroid must point to mzML files
# mzML files are in the same folder as raw files (converted with MSConvert GUI)
anaInfoPos$path_centroid <- anaInfoPos$path_raw
anaInfoNeg$path_centroid <- anaInfoNeg$path_raw

# Verify setup
stopifnot(all(file.exists(file.path(anaInfoPos$path_centroid,
                                    paste0(anaInfoPos$analysis, ".mzML")))))
stopifnot(all(file.exists(file.path(anaInfoNeg$path_centroid,
                                    paste0(anaInfoNeg$analysis, ".mzML")))))
message(sprintf("✔ Positive mode: %d analyses (%d samples, %d blanks)",
                nrow(anaInfoPos),
                sum(anaInfoPos$groups == "sample"),
                sum(anaInfoPos$groups == "solvent")))
message(sprintf("✔ Negative mode: %d analyses (%d samples, %d blanks)",
                nrow(anaInfoNeg),
                sum(anaInfoNeg$groups == "sample"),
                sum(anaInfoNeg$groups == "solvent")))
message(sprintf("✔ Replicate column: %s",
                paste(unique(anaInfoPos$replicate), collapse = ", ")))

# =============================================================================
# STEP 3 -- Feature finding
# =============================================================================
# Parameters optimized with patRoon's optimizeFeatureFinding() (IPO-based):
#   ppm       = 5     (Orbitrap mass accuracy -- kept at instrument spec)
#   peakwidth = 11-120 seconds (from IPO optimization)
#
# Additional parameters tuned for low flow (0.2 mL/min) landfill leachate:
#   noise     = 10000  (removes baseline, appropriate for Orbitrap intensities)
#   prefilter = c(3, 5000) (3 consecutive scans above 5000 -- removes spikes)
#   peakwidth upper = 120s (wide peaks expected at low flow rate)

cwParams <- xcms::CentWaveParam(
  ppm                = 5,        # Orbitrap mass accuracy
  peakwidth          = c(11, 120), # from IPO optimization; wide for low flow
  snthresh           = 10,       # signal-to-noise threshold
  prefilter          = c(3, 5000), # 3 scans above 5000 -- removes noise spikes
  mzCenterFun        = "wMean",
  integrate          = 1,
  mzdiff             = -0.001,
  fitgauss           = FALSE,
  noise              = 10000,    # baseline noise level for landfill leachate
  verboseColumns     = FALSE,
  firstBaselineCheck = TRUE
)

# Find features -- positive mode
message("Finding features -- positive mode...")
fListPos <- findFeatures(anaInfoPos, "xcms3", param = cwParams)

# Find features -- negative mode
message("Finding features -- negative mode...")
fListNeg <- findFeatures(anaInfoNeg, "xcms3", param = cwParams)

# Fix replicate column after findFeatures
# (must be done after findFeatures, as findFeatures resets from anaInfo)
analysisInfo(fListPos)$replicate <- anaInfoPos$groups
analysisInfo(fListNeg)$replicate <- anaInfoNeg$groups

message(sprintf("✔ Positive features: %d", length(fListPos)))
message(sprintf("✔ Negative features: %d", length(fListNeg)))

# =============================================================================
# STEP 4 -- Sets combination (positive + negative)
# =============================================================================

# Combine into Sets workflow
fList <- makeSet(fListPos, fListNeg, adducts = c("[M+H]+", "[M-H]-"))

# Verify
stopifnot(all(c("sample", "solvent") %in% analysisInfo(fList)$replicate))
message(sprintf("✔ Sets combined: %d total analyses (%s)",
                nrow(analysisInfo(fList)),
                paste(table(analysisInfo(fList)$replicate), collapse = " sample / ")))

# =============================================================================
# STEP 5 -- Feature grouping
# =============================================================================
# Notes on parameters:
#   bw = 60 seconds -- covers observed RT shifts of up to 1 minute caused by:
#     - Column replacement mid-campaign
#     - Mobile phase pH variation over 11 months of runs
#     - Low flow rate (0.2 mL/min) causing broader, more variable peaks
#   minFraction = 0.3 -- allows seasonal compounds (not present all year)
#   binSize = 0.02 Da -- tight grouping appropriate for Orbitrap accuracy
#
# NOTE: RT alignment (rtalign = TRUE) is NOT supported in patRoon 3.0
# Sets workflow. The wide bw compensates for systematic RT drift.

BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)

message("Grouping features...")
fGroups <- groupFeatures(fList, "xcms3",
                         groupParam = PeakDensityParam(
                           sampleGroups = analysisInfo(fList)$replicate,
                           minFraction  = 0.3,   # 30% -- allows seasonal compounds
                           minSamples   = 1,
                           binSize      = 0.02,  # tight m/z grouping for Orbitrap
                           bw           = 60     # 60s bandwidth covers RT shifts up to 1 minute
                         )
)

message(sprintf("✔ Feature groups before filtering: %d", length(fGroups)))


# =============================================================================
# STEP 6 -- Filtering
# =============================================================================
# blankThreshold = 5  : sample/blank intensity ratio must exceed 5
# removeBlanks = TRUE : remove blank analyses from object after filtering
# absMinIntensity = 1000 : minimum peak intensity
# relMinReplicateAbundance = 0.3 : feature must appear in >= 30% of samples
#   (i.e. at least 3 out of 11) -- appropriate for seasonal leachate sampling

fGroups <- patRoon::filter(
  fGroups,
  absMinIntensity          = 1000,
  relMinReplicateAbundance = 0.3,
  maxReplicateIntRSD       = NULL,
  blankThreshold           = 5,
  removeBlanks             = TRUE,
  retentionRange           = NULL,
  mzRange                  = NULL
)

message(sprintf("✔ Feature groups after filtering: %d", length(fGroups)))


# =============================================================================
# STEP 7 -- MS peak list generation
# =============================================================================
# clusterMzWindow = 0.005 Da -- tight clustering for Orbitrap data
# maxMSRTWindow = 5 seconds -- only use MS2 spectra within 5s of peak apex
# fixedIsolationWidth = 0.5 Da -- precursor isolation window
# withMSMS = TRUE -- only keep features with MS2 (required for MetFrag)
# topMostPeaks = 25 -- top 25 most intense fragments (as per paper)

message("Generating MS peak lists...")
avgMSListParams <- getDefAvgPListParams(clusterMzWindow = 0.005)

mslists <- generateMSPeakLists(
  fGroups,
  maxMSRTWindow       = 5,
  fixedIsolationWidth = 0.5,
  avgFeatParams       = avgMSListParams,
  avgFGroupParams     = avgMSListParams
)

mslists <- patRoon::filter(
  mslists,
  withMSMS     = TRUE,
  topMostPeaks = 25
)

message(sprintf("✔ Feature groups with MS2: %d", length(groupNames(mslists))))

# Save workspace before long annotation run
save.image(file.path(workPath, "workspace_before_annotation.RData"))
message("✔ Workspace saved")
# =============================================================================
# STEP 8 -- Formula generation (SIRIUS 6 custom wrapper)
# =============================================================================
# BACKGROUND: patRoon 3.0 is incompatible with SIRIUS 6 because:
#   1. SIRIUS 6 requires the output path to be a .sirius FILE, not a directory
#   2. SIRIUS 6 writes results to formula_identifications.tsv (summary format)
#      instead of per-compound formula_candidates.tsv (SIRIUS 5 format)
#   3. patRoon 3.0 still expects the SIRIUS 5 per-compound output structure
#   4. SIRIUS 5 web services have been shut down (404 errors)
#
# SOLUTION: Custom wrapper that calls SIRIUS 6 directly and parses the
# new summary format. Runs positive and negative modes separately
# (single mode) to avoid the Sets workflow adduct restriction.
#
# This function is fully self-contained and handles:
#   - Writing .ms input files for each feature group
#   - Running SIRIUS 6 with correct CLI arguments
#   - Parsing formula_identifications.tsv
#   - Returning a named list compatible with addFormulaScoring()
#
# NOTE: SIRIUS 6 must be logged in before running (token valid 24h)
# Run once in terminal: sirius login --user=... --password=...

generateFormulasSIRIUS6 <- function(fGroups,
                                    mslists,
                                    adduct,
                                    outDir,
                                    profile           = "orbitrap",
                                    elements          = "CHONPSFClBr",
                                    ppmMax            = 5,
                                    nCandidates       = 10,
                                    database          = "pubchem",
                                    cores             = 4,
                                    mzRange           = c(0, 800)) {
  
  sirius_exe <- file.path(getOption("patRoon.path.SIRIUS"), "sirius.exe")
  stopifnot(file.exists(sirius_exe))
  
  adductChr <- as.character(patRoon:::checkAndToAdduct(adduct))
  
  # Apply mz filter
  fGroups_filt <- patRoon::filter(fGroups, mzRange = mzRange)
  mslists_filt <- mslists[, intersect(groupNames(fGroups_filt),
                                      groupNames(mslists))]
  message(sprintf("Feature groups for SIRIUS: %d (mz < %g Da)",
                  length(groupNames(mslists_filt)), mzRange[2]))
  
  # Create output directories -- NO SPACES in path (SIRIUS 6 requirement)
  inDir    <- file.path(outDir, "input")
  projFile <- file.path(outDir, "project.sirius")
  summDir  <- file.path(outDir, "summaries")
  dir.create(inDir,   recursive = TRUE, showWarnings = FALSE)
  dir.create(summDir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(projFile)) unlink(projFile, recursive = TRUE)
  
  # Write .ms input files
  plists    <- patRoon:::averagedPeakLists(mslists_filt)
  grpNames  <- names(plists)
  validGrps <- character()
  
  message(sprintf("Writing %d .ms input files...", length(grpNames)))
  for (grp in grpNames) {
    pl <- plists[[grp]]
    if (is.null(pl$MS) || is.null(pl$MSMS) || !any(pl$MS$precursor)) next
    
    pmz     <- pl$MS$mz[pl$MS$precursor][1]
    ms_file <- file.path(inDir, paste0(grp, ".ms"))
    
    con <- file(ms_file, "w")
    cat(sprintf(">compound %s\n", grp),       file = con)
    cat(sprintf(">parentmass %f\n", pmz),      file = con)
    cat(sprintf(">ionization %s\n", adductChr), file = con)
    cat(">ms1peaks\n",                          file = con)
    write.table(pl$MS[, c("mz", "intensity")],
                con, row.names = FALSE, col.names = FALSE)
    cat("\n>ms2peaks\n",                        file = con)
    write.table(pl$MSMS[, c("mz", "intensity")],
                con, row.names = FALSE, col.names = FALSE)
    close(con)
    validGrps <- c(validGrps, grp)
  }
  message(sprintf("✔ Written %d .ms files", length(validGrps)))
  
  # Run SIRIUS 6
  message("Running SIRIUS 6 -- this will take a while...")
  system2(sirius_exe, args = c(
    "-i",          inDir,
    "-o",          projFile,
    "--cores",     cores,
    "formula",
    "-p",          profile,
    "-e",          elements,
    "--ppm-max",   ppmMax,
    "-c",          nCandidates,
    "-d",          database,
    "-i",          adductChr,
    "write-summaries",
    "--full-summary",
    "--output",    summDir
  ))
  
  # Read results
  summ_file <- file.path(summDir, "formula_identifications.tsv")
  if (!file.exists(summ_file)) {
    warning("No formula_identifications.tsv found -- SIRIUS may have failed")
    return(list())
  }
  
  results <- data.table::fread(summ_file)
  message(sprintf("✔ SIRIUS 6 returned %d formula candidates across all groups",
                  nrow(results)))
  
  if (nrow(results) == 0) return(list())
  
  # Parse group name from mappingFeatureId
  # Format: "{numericID}_{groupName}_{groupName}"  (compoundName = groupName here)
  # since we set >compound {grp} in the .ms file
  results[, grpName := {
    no_id <- sub("^[0-9]+_", "", mappingFeatureId)
    # compound name = group name (we used grp as compound name)
    # mappingFeatureId = "{id}_{grp}_{grp}" so remove trailing "_{grp}"
    # More robust: take everything after first underscore, remove last "_xxx" part
    # Since grp names look like "M116_R370_58", split carefully
    # The format is: numericID _ grp _ grp (grp repeated as compound name)
    # So: remove leading numeric, then the string is grp_grp
    # grp = first half = sub("_[^_]+$", "", no_id) won't work for multi-underscore names
    # Better: since we know the compound name equals the group name,
    # and the format is grp_grp, take the first (n_chars/2) characters
    # Most robust: split on _ , take all but last token
    parts <- strsplit(no_id, "_")[[1]]
    n <- length(parts)
    paste(parts[seq_len(ceiling(n/2))], collapse = "_")
  }, by = seq_len(nrow(results))]
  
  # Build result list -- one data.table per feature group
  ret <- list()
  for (grp in unique(results$grpName)) {
    grp_res <- results[grpName == grp][order(formulaRank)]
    
    dt <- data.table::data.table(
      neutral_formula    = grp_res$molecularFormula,
      ion_formula        = grp_res$precursorFormula,
      neutralMass        = grp_res$ionMass - 1.007276,
      ion_formula_mz     = grp_res$ionMass,
      adduct             = gsub(" ", "", grp_res$adduct, fixed = TRUE),
      score              = grp_res$SiriusScore,
      MSMSScore          = grp_res$TreeScore,
      isoScore           = grp_res$IsotopeScore,
      explainedPeaks     = as.integer(grp_res$numExplainedPeaks),
      explainedIntensity = grp_res$explainedIntensity,
      fragInfo           = vector("list", nrow(grp_res))
    )
    
    # Empty but valid fragInfo (required by patRoon)
    dt[, fragInfo := lapply(seq_len(.N), function(i) {
      data.table::data.table(
        mz             = numeric(0),
        ion_formula    = character(0),
        ion_formula_mz = numeric(0),
        ionization     = character(0)
      )
    })]
    
    ret[[grp]] <- dt
  }
  
  message(sprintf("✔ Formulas parsed for %d feature groups", length(ret)))
  return(ret)
}


# --- Run formula generation for positive mode ---
message("Step 8a: SIRIUS 6 formula generation -- positive mode...")
fGroups_pos <- unset(fGroups, "positive")
mslists_pos <- unset(mslists, "positive")

formulas_pos_raw <- generateFormulasSIRIUS6(
  fGroups   = fGroups_pos,
  mslists   = mslists_pos,
  adduct    = "[M+H]+",
  outDir    = "C:/sirius_pos",
  cores     = 4
)

saveRDS(formulas_pos_raw, file.path(workPath, "formulas_pos_raw.rds"))
message(sprintf("✔ Positive formulas: %d groups annotated", length(formulas_pos_raw)))


# --- Run formula generation for negative mode ---
message("Step 8b: SIRIUS 6 formula generation -- negative mode...")
fGroups_neg <- unset(fGroups, "negative")
mslists_neg <- unset(mslists, "negative")

formulas_neg_raw <- generateFormulasSIRIUS6(
  fGroups   = fGroups_neg,
  mslists   = mslists_neg,
  adduct    = "[M-H]-",
  outDir    = "C:/sirius_neg",
  cores     = 4
)

saveRDS(formulas_neg_raw, file.path(workPath, "formulas_neg_raw.rds"))
message(sprintf("✔ Negative formulas: %d groups annotated", length(formulas_neg_raw)))

# --- Use positive formulas as the primary formula object for scoring ---
# (patRoon addFormulaScoring accepts a named list directly)
# Combine pos + neg into single named list
formulas_raw <- c(formulas_pos_raw, formulas_neg_raw)
message(sprintf("✔ Total formula groups (pos + neg): %d", length(formulas_raw)))

saveRDS(formulas_raw, file.path(workPath, "formulas_sirius6.rds"))
# =============================================================================
# STEP 9 -- Compound annotation: MetFrag + PubChemLite
# =============================================================================
# PubChemLite: curated exposome-focused subset of PubChem
# Faster and more relevant for environmental samples
# adduct not supported in Sets workflow -- remove from generateCompounds

message("Step 9: MetFrag + PubChemLite annotation...")
compounds_lite <- generateCompounds(
  fGroups,
  mslists,
  "metfrag",
  method              = "CL",
  dbRelMzDev          = 5,
  fragRelMzDev        = 5,
  fragAbsMzDev        = 0.002,
  database            = "pubchemlite",
  scoreTypes          = c("individualMoNAScore", "fragScore",
                          "score", "PubMed_Count",
                          "AnnoTypeCount", "Patent_Count"),
  maxCandidatesToStop = 100,
  timeoutRetries      = 20
)

saveRDS(compounds_lite, file.path(workPath, "compounds_pubchemlite.rds"))
message(sprintf("✔ PubChemLite: %d feature groups annotated",
                length(groupNames(compounds_lite))))
# =============================================================================
# STEP 10 -- Compound annotation: MetFrag + PubChem (no-hit groups only)
# =============================================================================

no_hits <- setdiff(groupNames(fGroups), groupNames(compounds_lite))
message(sprintf("Feature groups with no PubChemLite hit: %d", length(no_hits)))

if (length(no_hits) > 0) {
  fGroups_nohit <- fGroups[, no_hits]
  mslists_nohit <- mslists[, no_hits]
  
  compounds_pubchem <- generateCompounds(
    fGroups_nohit,
    mslists_nohit,
    "metfrag",
    method              = "CL",
    dbRelMzDev          = 5,
    fragRelMzDev        = 5,
    fragAbsMzDev        = 0.002,
    database            = "pubchem",
    scoreTypes          = c("individualMoNAScore", "fragScore", "score"),
    maxCandidatesToStop = 100,
    timeoutRetries      = 20
  )
  
  saveRDS(compounds_pubchem, file.path(workPath, "compounds_pubchem.rds"))
  message(sprintf("✔ PubChem: %d additional groups annotated",
                  length(groupNames(compounds_pubchem))))
  
} else {
  message("All groups annotated by PubChemLite -- skipping PubChem")
}

message(sprintf("✔ MetFrag total: %d groups annotated",
                length(groupNames(compounds_MF))))



# =============================================================================
# STEP 11 -- Compound annotation: MoNA library search
# =============================================================================
# Direct spectral matching against 109,278 curated high-resolution spectra
# Gives highest-confidence identifications (Level 2) when a match is found

simParam <- getDefSpecSimParams(absMzDev = 0.02)

message("Running MoNA library search...")
compounds_MB <- generateCompounds(
  fGroups,
  mslists,
  "library",
  MSLibrary     = MoNA_lib,
  minSim        = 0.50,
  absMzDev      = 0.05,
  spectrumType  = "MS2",
  checkIons     = "adduct",
  specSimParams = simParam
)

saveRDS(compounds_MB, file.path(workPath, "compounds_MoNA.rds"))
message(sprintf("✔ MoNA: %d groups matched", length(groupNames(compounds_MB))))

# Combine all annotation results for summary
message(sprintf("SIRIUS formulas:     %d groups (pos + neg)", length(formulas_raw)))
message(sprintf("MetFrag PubChemLite: %d groups", length(groupNames(compounds_lite))))
message(sprintf("MetFrag PubChem:     %d groups", length(groupNames(compounds_pubchem))))
message(sprintf("MoNA library:        %d groups", length(groupNames(compounds_MB))))

# Save workspace
save.image(file.path(workPath, "workspace_after_annotation.RData"))
message("✔ Workspace saved")


# =============================================================================
# STEP 12 -- Add formula scoring
# =============================================================================
message("Step 12: Adding formula scoring...")

# Add SIRIUS formula scoring to MoNA results
compounds_MB <- tryCatch(
  addFormulaScoring(compounds_MB, formulas_raw, updateScore = TRUE),
  error = function(e) {
    message(sprintf("  Formula scoring skipped for MoNA: %s", e$message))
    return(compounds_MB)
  }
)

# Filter MoNA: keep only candidates explaining >= 2 MS2 fragments
compounds_MB <- patRoon::filter(compounds_MB, minExplainedPeaks = 2, topMost = 1)

message(sprintf("✔ MoNA after formula filter: %d groups", 
                length(groupNames(compounds_MB))))

saveRDS(compounds_MB, file.path(workPath, "compounds_MoNA_filtered.rds"))
message("✔ Workspace saved")

# =============================================================================
# STEP 13 -- Build merged results table
# =============================================================================
message("Step 13: Building final results table...")

# MetFrag results -- combine PubChemLite + PubChem
MFsummary <- rbind(
  patRoon::as.data.table(compounds_lite),
  patRoon::as.data.table(compounds_pubchem),
  fill = TRUE
)

# MoNA results
MBsummary <- patRoon::as.data.table(compounds_MB)

# Top MetFrag candidate per group (by individualMoNAScore)

top_MF <- MFsummary[, .SD[which.max(
  pmax(`individualMoNAScore-positive`, `individualMoNAScore-negative`, na.rm = TRUE)
)], by = group]

# Top MoNA candidate per group (by libMatch)

top_MB <- MBsummary[, .SD[which.max(
  pmax(`libMatch-positive`, `libMatch-negative`, na.rm = TRUE)
)], by = group]

message(sprintf("✔ MetFrag top candidates: %d groups", nrow(top_MF)))
message(sprintf("✔ MoNA top candidates: %d groups",    nrow(top_MB)))

# Groups identified by BOTH tools
both <- intersect(top_MF$group, top_MB$group)
message(sprintf("✔ Groups identified by BOTH MetFrag and MoNA: %d", length(both)))

# Groups identified by MoNA only (not in MetFrag)
mona_only <- setdiff(top_MB$group, top_MF$group)
message(sprintf("✔ Groups identified by MoNA only: %d", length(mona_only)))

# Groups identified by MetFrag only
mf_only <- setdiff(top_MF$group, top_MB$group)
message(sprintf("✔ Groups identified by MetFrag only: %d", length(mf_only)))


# =============================================================================
# STEP 14 -- Add exp mz, filter fragments, dedup, flag, export
# =============================================================================

# ── Add best scores to top_MF (if not already done) ──────────────────────────
if (!"MoNAscore_MF" %in% names(top_MF)) {
  top_MF[, MoNAscore_MF  := pmax(`individualMoNAScore-positive`,
                                 `individualMoNAScore-negative`, na.rm = TRUE)]
  top_MF[, MetFragScore   := pmax(`score-positive`,
                                  `score-negative`, na.rm = TRUE)]
  top_MF[, fragScore_best := pmax(`fragScore-positive`,
                                  `fragScore-negative`, na.rm = TRUE)]
  top_MF[, explPeaks_MF  := pmax(`explainedPeaks-positive`,
                                 `explainedPeaks-negative`, na.rm = TRUE)]
  top_MF[, database_MF   := ifelse(group %in% groupNames(compounds_lite),
                                   "PubChemLite", "PubChem")]
}

if (!"libMatch_best" %in% names(top_MB)) {
  top_MB[, libMatch_best := pmax(`libMatch-positive`,
                                 `libMatch-negative`, na.rm = TRUE)]
  top_MB[, explPeaks_MB  := pmax(`explainedPeaks-positive`,
                                 `explainedPeaks-negative`, na.rm = TRUE)]
}

# ── RT and mz from fGroups ────────────────────────────────────────────────────
fg_dt  <- patRoon::as.data.table(fGroups)

fg_info <- unique(fg_dt[, .(
  group,
  ret,
  ret_min     = round(ret / 60, 2),
  neutralMass,
  exp_mz_pos  = `ion_mz-positive`,
  exp_mz_neg  = `ion_mz-negative`
)])

fg_info[, exp_mz := ifelse(!is.na(exp_mz_pos) & exp_mz_pos > 0, exp_mz_pos,
                           ifelse(!is.na(exp_mz_neg) & exp_mz_neg > 0, exp_mz_neg,
                                  NA_real_))]

message(sprintf("✔ Feature info: %d groups, exp_mz populated: %d",
                nrow(fg_info), sum(!is.na(fg_info$exp_mz))))

# ── SIRIUS top formula per group ──────────────────────────────────────────────
sirius_top <- rbindlist(lapply(names(formulas_raw), function(grp) {
  dt <- formulas_raw[[grp]]
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  top <- dt[which.max(score)]
  data.table(group          = grp,
             sirius_formula = top$neutral_formula,
             sirius_score   = round(top$score, 3))
}), fill = TRUE)
message(sprintf("✔ SIRIUS formulas: %d groups", nrow(sirius_top)))

# ── Filter top_MF and top_MB: >= 2 matched fragments ─────────────────────────
top_MF_filt <- top_MF[!is.na(explPeaks_MF) & explPeaks_MF >= 2]
top_MB_filt <- top_MB[!is.na(explPeaks_MB) & explPeaks_MB >= 2]

message(sprintf("MetFrag after >= 2 fragments: %d groups (was %d)",
                nrow(top_MF_filt), nrow(top_MF)))
message(sprintf("MoNA after >= 2 fragments:    %d groups (was %d)",
                nrow(top_MB_filt), nrow(top_MB)))

# ── Merge MetFrag + MoNA + fGroups info + SIRIUS ──────────────────────────────
final <- merge(
  top_MF_filt[, .(group,
                  compoundName_MF  = compoundName,
                  InChIKey_MF      = InChIKey,
                  SMILES_MF        = SMILES,
                  formula_MF       = neutral_formula,
                  MoNAscore_MF     = round(MoNAscore_MF, 4),
                  MetFragScore     = round(MetFragScore, 3),
                  fragScore_MF     = round(fragScore_best, 2),
                  explPeaks_MF,
                  database_MF)],
  top_MB_filt[, .(group,
                  compoundName_MB  = compoundName,
                  InChIKey_MB      = InChIKey,
                  SMILES_MB        = SMILES,
                  formula_MB       = neutral_formula,
                  libMatch         = round(libMatch_best, 4),
                  explPeaks_MB)],
  by = "group", all = TRUE
)

# Add fGroups info
final <- merge(final,
               fg_info[, .(group, ret, ret_min, neutralMass, exp_mz)],
               by = "group", all.x = TRUE)

# Add SIRIUS
final <- merge(final, sirius_top, by = "group", all.x = TRUE)

message(sprintf("✔ Final table: %d groups", nrow(final)))

# ── Quality flags ─────────────────────────────────────────────────────────────

# Formula match: MetFrag vs SIRIUS
final[, formula_match_SIRIUS := fcase(
  is.na(formula_MF) | is.na(sirius_formula), "NA",
  formula_MF == sirius_formula,               "YES",
  default = "NO"
)]

# InChIKey agreement: MetFrag vs MoNA (connectivity layer)
final[, tools_agree := fcase(
  is.na(InChIKey_MF) | is.na(InChIKey_MB),                  "NA",
  substr(InChIKey_MF, 1, 14) == substr(InChIKey_MB, 1, 14), "YES",
  default = "NO"
)]

# Possible isomer: same InChIKey, different RT >= 0.5 min
final[, possible_isomer := "NO"]
ik_rt <- final[!is.na(InChIKey_MF),
               .(group, ik14 = substr(InChIKey_MF, 1, 14), ret_min)]
ik_rt[, rt_range := max(ret_min) - min(ret_min), by = ik14]
ik_rt[, n        := .N,                          by = ik14]
final[group %in% ik_rt[n > 1 & rt_range >= 0.5, group],
      possible_isomer := "YES"]


# Save everything -- end of Script 
saveRDS(fGroups,           file.path(workPath, "fGroups.rds"))
saveRDS(mslists,           file.path(workPath, "mslists.rds"))
saveRDS(compounds_lite,    file.path(workPath, "compounds_pubchemlite.rds"))
saveRDS(compounds_pubchem, file.path(workPath, "compounds_pubchem.rds"))
saveRDS(compounds_MB,      file.path(workPath, "compounds_MoNA_filtered.rds"))
saveRDS(formulas_raw,      file.path(workPath, "formulas_sirius6.rds"))

# Save final merged table -- both RDS (for Script 2) and CSV (for inspection)
saveRDS(final, file.path(workPath, "NTA_final_merged.rds"))
write.csv(final, 
          file.path(out_dir, "NTA_final_merged.csv"),  # in results folder
          row.names = FALSE)

save.image(file.path(workPath, "workspace_after_annotation.RData"))

message("✔ Script complete")
message(sprintf("  Final merged table: %d groups", nrow(final)))
message(sprintf("  Columns: %d", ncol(final)))
message("  Saved: NTA_final_merged.csv")
message("✔ Run NTA_data_analysis.R for ID levels, scoring and export")


#####To be deleted#######


# ── ID level assignment ───────────────────────────────────────────────────────
final[, id_level := fcase(
  # Level 2a: strong library match
  !is.na(libMatch) & libMatch >= 0.7,
  "Level 2a",
  
  # Level 2b: moderate library OR good MetFrag score OR MoNA score in MetFrag
  (!is.na(libMatch)     & libMatch     >= 0.5) |
    (!is.na(MoNAscore_MF) & MoNAscore_MF >= 0.7) |
    (!is.na(MetFragScore) & MetFragScore >= 3),
  "Level 2b",
  
  # Level 3: MetFrag annotation, low confidence
  !is.na(compoundName_MF),
  "Level 3",
  
  # Level 4: MoNA only, low match
  !is.na(compoundName_MB),
  "Level 4"
)]

# Downgrade: MetFragScore <= 3 with 0 fragments = database scores only
final[id_level == "Level 2b" &
        !is.na(MetFragScore) & MetFragScore <= 3 &
        (is.na(fragScore_MF) | fragScore_MF == 0) &
        (is.na(libMatch)     | libMatch < 0.5),
      id_level := "Level 3"]

# ── Summary ───────────────────────────────────────────────────────────────────
message("=== Final ID level summary ===")
print(table(final$id_level))
message(sprintf("Total annotated groups:          %d", nrow(final)))
message(sprintf("exp_mz populated:                %d", sum(!is.na(final$exp_mz))))
message(sprintf("Formula matches SIRIUS:          %d (%.1f%%)",
                sum(final$formula_match_SIRIUS == "YES", na.rm=TRUE),
                100*mean(final$formula_match_SIRIUS == "YES", na.rm=TRUE)))
message(sprintf("MetFrag + MoNA agree (InChIKey): %d",
                sum(final$tools_agree == "YES", na.rm=TRUE)))
message(sprintf("Flagged possible isomers:        %d",
                sum(final$possible_isomer == "YES", na.rm=TRUE)))

# =============================================================================
# STEP 15 -- Export
# =============================================================================
message("Exporting results...")

# Full results
write.csv(final,
          file.path(out_dir, "NTA_final_results.csv"),
          row.names = FALSE)

# High confidence (Level 2a + 2b)
write.csv(final[id_level %in% c("Level 2a", "Level 2b")],
          file.path(out_dir, "NTA_high_confidence.csv"),
          row.names = FALSE)

# Level 2a only
write.csv(final[id_level == "Level 2a"],
          file.path(out_dir, "NTA_level2a.csv"),
          row.names = FALSE)

# Feature intensities across samples
reportCSV(
  fGroups,
  path                     = out_dir,
  reportFeatures           = FALSE,
  compounds                = compounds_lite,
  compoundsNormalizeScores = "max"
)

# Pos/neg feature tables
write.csv(patRoon::as.data.table(unset(fGroups, "positive")),
          file.path(out_dir, "NTA_pos_features.csv"), row.names = FALSE)
write.csv(patRoon::as.data.table(unset(fGroups, "negative")),
          file.path(out_dir, "NTA_neg_features.csv"), row.names = FALSE)

# HTML report
report(
  fGroups,
  MSPeakLists = mslists,
  compounds   = compounds_lite,
  outPath     = file.path(out_dir, "NTA_report.html"),
  openReport  = FALSE
)

# Session info + workspace
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))
save.image(file.path(workPath, "workspace_final.RData"))

message("✔ All results exported!")
message(sprintf("  Level 2a:  %d", sum(final$id_level == "Level 2a", na.rm=TRUE)))
message(sprintf("  Level 2b:  %d", sum(final$id_level == "Level 2b", na.rm=TRUE)))
message(sprintf("  Level 3:   %d", sum(final$id_level == "Level 3",  na.rm=TRUE)))
message(sprintf("  Level 4:   %d", sum(final$id_level == "Level 4",  na.rm=TRUE)))
message("  Files: NTA_final_results.csv, NTA_high_confidence.csv, NTA_level2a.csv")