# ====================================================================
# Threshold selection for bee species distribution models
# Adapted from Multiple threshold-selection methods script
# ====================================================================

rm(list = ls())

# Set working directory
setwd("/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

# Load libraries
library(raster)
library(terra)
library(data.table)
library(readr)
library(dplyr)

# Set directories
base_dir <- "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main"
species_in_dir <- "data/maxent/output_just_ecoregions"
species_out_dir <- "data/multiple_treshold/results"
f_CalcConfMatrix <- "data/multiple_treshold/conf_matrx.R"

# Create output dir if non-existent
dir.create(species_out_dir, showWarnings = FALSE, recursive = TRUE)

# Load function to calculate confusion matrices
source(f_CalcConfMatrix)

# ============ LOGFILE FUNCTIONS ============
OpenLogFile <- function(LogFile){
  write("######################################", LogFile, append = FALSE)
  write("log file", LogFile, append = TRUE)
  write("######################################", LogFile, append = TRUE)
  write("", LogFile, append = TRUE)
  write(paste("start time: ", Sys.time(), sep = ""), LogFile, append = TRUE)
  write("", LogFile, append = TRUE)
  return(LogFile)
}

WriteLogFile <- function(LogFile, ln){
  write(ln, LogFile, append = TRUE)
}

start_time <- Sys.time()
LogFile <- "logfile_cons.txt"
OpenLogFile(paste(species_out_dir, LogFile, sep = "/"))
WriteLogFile(paste(species_out_dir, LogFile, sep = "/"), ln = "")

# ============ THRESHOLD-SELECTION METHODS ============

# Calculate TSS
f_TSS <- function(CM){
  sensitivity <- CM$TP / (CM$TP + CM$FN)
  specificity <- CM$TN / (CM$TN + CM$FP)
  TSS <- sensitivity + specificity - 1
  return(TSS)
}

# Calculate F-measure
f_Fmeasure <- function(CM){
  Fmeasure <- 2 * CM$TP / (CM$FN + 2 * CM$TP + CM$FP)
  return(Fmeasure)
}

# Calculate Matthews correlation coefficient (MCC)
f_MCC <- function(CM){
  MCC <- (CM$TP * CM$TN - CM$FP * CM$FN) /
    sqrt(as.numeric(CM$TP + CM$FP) * as.numeric(CM$TP + CM$FN) *
           as.numeric(CM$TN + CM$FP) * as.numeric(CM$TN + CM$FN))

  if(CM$FN == 0 & CM$FP == 0 & (CM$TP > 0 | CM$TN > 0)) {MCC <- 1}
  if(CM$TN == 0 & CM$TP == 0 & (CM$FP > 0 | CM$FN > 0)) {MCC <- -1}
  if(CM$FP == 0 & CM$TN == 0 & (CM$TP > 0 | CM$FN > 0)) {MCC <- 0}
  if(CM$FN == 0 & CM$TN == 0 & (CM$TP > 0 | CM$FP > 0)) {MCC <- 0}
  if(CM$TP == 0 & CM$FP == 0 & (CM$FN > 0 | CM$TN > 0)) {MCC <- 0}
  if(CM$TP == 0 & CM$FN == 0 & (CM$FP > 0 | CM$TN > 0)) {MCC <- 0}

  return(MCC)
}

# Minimize difference between sensitivity and specificity
f_DSS <- function(CM){
  sensitivity <- CM$TP / (CM$TP + CM$FN)
  specificity <- CM$TN / (CM$TN + CM$FP)
  diffSS <- abs(sensitivity - specificity)
  meanSS <- mean(c(sensitivity, specificity))
  return(list(diffSS = diffSS, meanSS = meanSS))
}

# ============ CREATE SPECIES LIST ============
#Get all species folders
all_folders <- list.dirs(file.path(base_dir, species_in_dir),
                         full.names = FALSE, recursive = FALSE)

#Filter only species that have the .tif file
species_with_tif <- c()
for(sp in all_folders) {
  tif_file <- file.path(base_dir, species_in_dir, sp,
                      paste0(sp, "_ENM_prediction_Colombia_conselev.tif"))
  # tif_file <- file.path(base_dir, species_in_dir, sp,
  #                      paste0(sp, "_ENM_prediction_Colombia.tif"))
  if(file.exists(tif_file)) {
    species_with_tif <- c(species_with_tif, sp)
  }
}


#list_species <- read_csv("./data/spp_remodel2.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
list_species <- species_with_tif
#list_species <- species_with_tif[species_with_tif %in% c("Megachile lanata")]
cat("Total species to process:", length(list_species), "\n")
WriteLogFile(paste(species_out_dir, LogFile, sep = "/"),
             ln = paste("Total species:", length(list_species)))

# ============ MAIN FUNCTION ============

f_TM_BeeModel <- function(SpeciesName, TM){

  tryCatch({
    WriteLogFile(paste(species_out_dir, LogFile, sep = "/"),
                 ln = paste0(SpeciesName, ", ", TM, ", cons"))
    print(paste("Processing:", SpeciesName))

    # ============ STEP 1: Load species distribution map ============
    #map_file <- file.path(base_dir, species_in_dir, SpeciesName,
    #                      paste0(SpeciesName, "_ENM_prediction_Colombia_cons.tif"))
    map_file <- file.path(base_dir, species_in_dir, SpeciesName,
                         paste0(SpeciesName, "_ENM_prediction_Colombia_conselev.tif"))

    if(!file.exists(map_file)) {
      stop("Map file not found")
    }

    map_current <- raster(map_file)

    # ============ STEP 2: Load species occurrence data ============
    data_clean_file <- file.path(base_dir, species_in_dir, SpeciesName,
                                 "data_clean.csv")

    if(!file.exists(data_clean_file)) {
      stop("data_clean.csv not found")
    }

    species_data <- fread(data_clean_file)

    # Ensure correct column names (x, y for coordinates)
    if(!"x" %in% names(species_data) || !"y" %in% names(species_data)) {
      stop("data_clean.csv must have columns 'x' and 'y'")
    }

    # Add observed column (all are presences)
    species_data$observed <- 1

    # Remove any NA coordinates
    species_data <- species_data[complete.cases(species_data[, c("x", "y")])]

    if(nrow(species_data) < 10) {
      stop("Too few occurrence records")
    }

    # ============ STEP 3: Load existing background points ============

    # Define possible background file names
    bg_file_candidates <- c(
      file.path(base_dir, species_in_dir, SpeciesName,
                paste0(SpeciesName, "_background_data.csv")),
      file.path(base_dir, species_in_dir, SpeciesName,
                paste0(SpeciesName, "_background_data_full.csv")),
      file.path(base_dir, species_in_dir, SpeciesName,
                paste0(SpeciesName, "_background_data_simplified.csv"))
    )

    # Find which file exists
    bg_file <- NULL
    for(candidate in bg_file_candidates) {
      if(file.exists(candidate)) {
        bg_file <- candidate
        break
      }
    }

    # Load background points if found
    if(!is.null(bg_file)) {
      cat("Loading existing background points from:", basename(bg_file), "\n")

      bg_data <- fread(bg_file)

      if(!"x" %in% names(bg_data) || !"y" %in% names(bg_data)) {
        stop("Background file must have columns 'x' and 'y'")
      }

      absences_data <- data.table(
        x = bg_data$x,
        y = bg_data$y,
        observed = 0
      )
    }
      absences_data <- absences_data[complete.cases(absences_data[, .(x, y)])]

      cat("Loaded", nrow(absences_data), "background points\n")

      # Combine presences and absences
      all_data <- rbind(species_data[, .(x, y, observed)], absences_data)

     # n_absences <- min(10000, nrow(species_data) * 10)
    #
    # # Create a version of the map with 0 converted to NA for background sampling
    # map_for_background <- map_current
    # map_for_background[map_for_background == 0] <- NA
    #
    # # Check if there are enough non-zero cells
    # n_nonzero_cells <- cellStats(!is.na(map_for_background), sum)
    #
    # if(n_nonzero_cells < n_absences) {
    #   warning(paste("Species", SpeciesName, "has only", n_nonzero_cells,
    #                 "non-zero cells. Reducing background sample size."))
    #   n_absences <- floor(n_nonzero_cells * 0.8)  # Use 80% of available cells
    # }
    #
    # if(n_absences < 100) {
    #   stop("Too few non-zero cells for background sampling")
    # }
    #
    # # Sample background points only from non-zero cells
    # bg_points <- sampleRandom(map_for_background,
    #                           size = n_absences,
    #                           na.rm = TRUE,
    #                           sp = TRUE,
    #                           xy = TRUE)
    #
    # absences_data <- data.table(
    #   x = bg_points@coords[,1],
    #   y = bg_points@coords[,2],
    #   observed = 0
    # )
    #
    # # Combine presences and absences
    # all_data <- rbind(species_data[, .(x, y, observed)], absences_data)

    # ============ STEP 4: Extract predicted values from ORIGINAL map ============
    spdf_obs <- SpatialPointsDataFrame(
      coords = all_data[, .(x, y)],
      data = all_data
    )

    # Extract from the ORIGINAL map (with 0 values, not NA)
    obs_predictions <- extract(map_current, spdf_obs, method = 'simple')

    Fit <- obs_predictions
    Obs <- spdf_obs$observed

    # Remove NA values (should be rare now)
    valid_idx <- !is.na(Fit)
    Fit <- Fit[valid_idx]
    Obs <- Obs[valid_idx]

    if(length(Fit) < 10) {
      stop("Too few valid predictions after removing NAs")
    }

    # Print diagnostic info
    cat("  Presences:", sum(Obs == 1), "\n")
    cat("  Absences:", sum(Obs == 0), "\n")
    cat("  Fit range:", round(range(Fit), 4), "\n")
    cat("  Fit mean (presences):", round(mean(Fit[Obs == 1]), 4), "\n")
    cat("  Fit mean (absences):", round(mean(Fit[Obs == 0]), 4), "\n")

    # ============ STEP 5: Calculate confusion matrix ============
    CM_model <- CalcConfusionMatrix(fit = Fit, obs = Obs, nb.thresh = 100)

    # ============ STEP 6: Determine optimal threshold ============
    CM_model_split <- split(CM_model, seq_len(nrow(CM_model)))

    if(TM == "TSS") {
      TM_values <- sapply(CM_model_split, f_TSS)
      best_rows <- which(TM_values == max(TM_values))
      CutOff <- mean(as.numeric(CM_model$cutoff[best_rows]))
      max_metric <- max(TM_values)
    }

    if(TM == "Fmeasure") {
      TM_values <- sapply(CM_model_split, f_Fmeasure)
      best_rows <- which(TM_values == max(TM_values))
      CutOff <- mean(as.numeric(CM_model$cutoff[best_rows]))
      max_metric <- max(TM_values)
    }

    if(TM == "MCC") {
      TM_values <- sapply(CM_model_split, f_MCC)
      best_rows <- which(TM_values == max(TM_values))
      CutOff <- mean(as.numeric(CM_model$cutoff[best_rows]))
      max_metric <- max(TM_values)
    }

    if(TM == "DSS") {
      TM_values <- sapply(CM_model_split, f_DSS)
      TM_values_dt <- as.data.table(t(TM_values))
      best_rows <- which(TM_values_dt$diffSS == min(TM_values_dt$diffSS))
      CutOff <- mean(as.numeric(CM_model$cutoff[best_rows]))
      max_metric <- min(TM_values_dt$diffSS)
    }

    # CM_model_split <- split(CM_model, seq_len(nrow(CM_model)))

    # if(TM == "TSS") {
    #   TM_values <- sapply(CM_model_split, f_TSS)
    #   rownr <- which.max(TM_values)
    #   CutOff <- CM_model[rownr, cutoff]
    #   CutOff <- mean(CutOff)
    # }
    #
    # if(TM == "Fmeasure") {
    #   TM_values <- sapply(CM_model_split, f_Fmeasure)
    #   rownr <- which.max(TM_values)
    #   CutOff <- CM_model[rownr, cutoff]
    #   CutOff <- mean(CutOff)
    # }
    #
    # if(TM == "MCC") {
    #   TM_values <- sapply(CM_model_split, f_MCC)
    #   rownr <- which.max(TM_values)
    #   CutOff <- CM_model[rownr, cutoff]
    #   CutOff <- mean(CutOff)
    # }
    #
    # if(TM == "DSS") {
    #   TM_values <- sapply(CM_model_split, f_DSS)
    #   TM_values <- as.data.table(TM_values)
    #   rownr <- which.min(TM_values$diffSS)
    #   CutOff <- CM_model[rownr, cutoff]
    #   CutOff <- mean(CutOff)
    # }

    # ============ STEP 7: Calculate AUC ============
    roc1 <- pROC::roc(Obs, Fit, percent = FALSE, direction = "<", levels = c(0, 1))
    AUC <- as.numeric(pROC::auc(roc1))

    # ============ STEP 8: Binarize map ============
    BINmap_current <- map_current
    BINmap_current[BINmap_current >= 0 & BINmap_current <= CutOff] <- 0
    BINmap_current[BINmap_current > CutOff] <- 1

    # Save binarized map
    writeRaster(BINmap_current,
                filename = file.path(base_dir, species_in_dir, SpeciesName,
                                     paste0(SpeciesName, "_", TM, "_binary_cons.tif")),
                overwrite = TRUE)

    # ============ STEP 9: Calculate range size ============
    RangeSize_current <- cellStats(BINmap_current, sum)

    # ============ STEP 10: Calculate error rates ============
    CM_final <- CalcConfusionMatrix(fit = Fit, obs = Obs, threshold = CutOff)

    TP <- CM_final$TP
    TN <- CM_final$TN
    FP <- CM_final$FP
    FN <- CM_final$FN

    OPR <- FP / (TP + FP)  # overprediction rate
    UPR <- FN / (TP + FN)  # underprediction rate
    FPR <- FP / (FP + TN)  # false positive rate
    FOR <- FN / (FN + TN)  # false omission rate

    # Calculate prevalence
    Prev <- sum(Obs == 1) / length(Obs)

    print(paste("SUCCESS:", SpeciesName, "- Threshold:", round(CutOff, 4)))

    return(c(SpeciesName, TM, CutOff, RangeSize_current,
             OPR, UPR, FPR, FOR, AUC, Prev))

  }, error = function(e){
    error_msg <- geterrmessage()
    WriteLogFile(paste(species_out_dir, LogFile, sep = "/"),
                 ln = paste0("ERROR: ", SpeciesName, ", ", TM, ": ", error_msg))
    print(paste("ERROR:", SpeciesName, "-", error_msg))

    return(c(SpeciesName, TM, rep(NA, 8)))
  })
}
# ============ RUN FOR ALL SPECIES ============

# Define column names for output
columnnames <- c("SpeciesName", "TM", "Threshold", "RangeSize",
                 "OPR", "UPR", "FPR", "FOR", "AUC", "Prevalence")

# TSS
cat("\n========================================\n")
cat("Running TSS threshold selection\n")
cat("========================================\n")

TSS_results <- lapply(list_species, f_TM_BeeModel, TM = "TSS")
dt_TSS <- data.table(do.call(rbind, TSS_results))
colnames(dt_TSS) <- columnnames
write.csv(dt_TSS, file.path(base_dir, species_out_dir, "TSS_thresholds_cons.csv"),
          row.names = FALSE)

# MCC
cat("\n========================================\n")
cat("Running MCC threshold selection\n")
cat("========================================\n")

MCC_results <- lapply(list_species, f_TM_BeeModel, TM = "MCC")
dt_MCC <- data.table(do.call(rbind, MCC_results))
colnames(dt_MCC) <- columnnames
write.csv(dt_MCC, file.path(base_dir, species_out_dir, "MCC_thresholds_cons.csv"),
          row.names = FALSE)

# Fmeasure (opcional)
# cat("\n========================================\n")
# cat("Running Fmeasure threshold selection\n")
# cat("========================================\n")
#
# Fmeasure_results <- lapply(list_species, f_TM_BeeModel, TM = "Fmeasure")
# dt_Fmeasure <- data.table(do.call(rbind, Fmeasure_results))
# colnames(dt_Fmeasure) <- columnnames
# write.csv(dt_Fmeasure, file.path(base_dir, species_out_dir, "Fmeasure_thresholds.csv"),
#           row.names = FALSE)

# DSS (opcional)
# cat("\n========================================\n")
# cat("Running DSS threshold selection\n")
# cat("========================================\n")
#
# DSS_results <- lapply(list_species, f_TM_BeeModel, TM = "DSS")
# dt_DSS <- data.table(do.call(rbind, DSS_results))
# colnames(dt_DSS) <- columnnames
# write.csv(dt_DSS, file.path(base_dir, species_out_dir, "DSS_thresholds.csv"),
#           row.names = FALSE)

cat("\n========================================\n")
cat("FINISHED!\n")
cat("Results saved in:", file.path(base_dir, species_out_dir), "\n")
cat("========================================\n")