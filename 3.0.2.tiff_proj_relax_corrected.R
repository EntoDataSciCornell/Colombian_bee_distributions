# ====================================================================
# Projection of best Maxent models to Colombia
# Species distribution modeling for bees
# ====================================================================

# Command line arguments
args <- commandArgs(trailingOnly = TRUE)

# Java memory configuration
options(java.parameters = "-Xmx45g")

# Load libraries
library(fs)
library(readr)
library(dplyr)
library(fuzzySim)
library(ENMeval)
library(magrittr)
library(terra)
library(rJava)

# Set working directory
setwd("/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

# Configure terra memory
terraOptions(tempdir = "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/tmp")
terraOptions(memfrac = 0.4, tempdir = "/tmp")

# ============ LOAD AND PREPARE DATA ============

# Load bee occurrence data
data<- read_csv("data/beedata-full_22dic.csv",
                 quote = "\"",
                 show_col_types = FALSE) %>%
  filter(!is.na(species) & species != "" &
           !is.na(decimalLatitude) & decimalLatitude != "" &
           !is.na(decimalLongitude) & decimalLongitude != "")

# Load utility functions
box::use(./sdm/utils)

# Set seed for reproducibility
set.seed(1049)

# ============ FUNCIÓN PARA EXTRAER PARÁMETROS ============
extraer_parametros_mejor_modelo <- function(resultados_enmeval, nombre_especie) {

  # Obtener todos los modelos con delta.AICc = 0
  modelos_delta0 <- resultados_enmeval %>%
    filter(delta.AICc == 0)

  # Aplicar la misma lógica de selección
  if (nrow(modelos_delta0) > 1) {
    # Intentar clases simples (L, H, LQ) con max rm
    modelo_seleccionado <- modelos_delta0 %>%
      filter(fc %in% c("L", "H", "LQ")) %>%
      slice_max(rm, n = 1, with_ties = FALSE) %>%
      slice(1)

    criterio <- "Simple FC (L/H/LQ) + max RM"

    if (nrow(modelo_seleccionado) == 0) {
      # Intentar clases complejas (LQH, LQHP, LQHPT) con max rm
      modelo_seleccionado <- modelos_delta0 %>%
        filter(fc %in% c("LQH", "LQHP", "LQHPT")) %>%
        slice_max(rm, n = 1, with_ties = FALSE) %>%
        slice(1)

      criterio <- "Complex FC (LQH/LQHP/LQHPT) + max RM"

      if (nrow(modelo_seleccionado) == 0) {
        # Usar el primer modelo con delta.AICc = 0
        modelo_seleccionado <- modelos_delta0 %>% slice(1)
        criterio <- "First model with delta.AICc=0"
      }
    }
  } else {
    modelo_seleccionado <- modelos_delta0
    criterio <- "Single best model (delta.AICc=0)"
  }

  # Extraer parámetros
  resultado <- data.frame(
    especie = nombre_especie,
    fc = modelo_seleccionado$fc,
    rm = modelo_seleccionado$rm,
    AICc = modelo_seleccionado$AICc,
    delta_AICc = modelo_seleccionado$delta.AICc,
    AUC_train = ifelse("auc.train" %in% names(modelo_seleccionado),
                       modelo_seleccionado$auc.train, NA),
    AUC_diff = ifelse("auc.diff.avg" %in% names(modelo_seleccionado),
                      modelo_seleccionado$auc.diff.avg, NA),
    or_10p = ifelse("or.10p.avg" %in% names(modelo_seleccionado),
                    modelo_seleccionado$or.10p.avg, NA),
    or_mtp = ifelse("or.mtp.avg" %in% names(modelo_seleccionado),
                    modelo_seleccionado$or.mtp.avg, NA),
    criterio_seleccion = criterio,
    tune_args = as.character(modelo_seleccionado$tune.args),
    stringsAsFactors = FALSE
  )

  return(resultado)
}

# Definir ruta del archivo de reporte
archivo_reporte <- "./data/maxent/reporte_mejores_modelos_enmeval_relax.csv"

# Archivo para registrar especies sin ecorregiones
archivo_especies_fallidas <- "./data/maxent/especies_sin_ecoregion_relax.csv"

# Si existe, cargar; si no, crear nuevo
if (file.exists(archivo_especies_fallidas)) {
  especies_fallidas_df <- read.csv(archivo_especies_fallidas, stringsAsFactors = FALSE)
} else {
  especies_fallidas_df <- data.frame(
    especie = character(),
    num_puntos = integer(),
    fecha_proceso = character(),
    stringsAsFactors = FALSE
  )
}


# Load configuration
config <- config::get()

# Create output directory if needed
base_output <- config$base_output_path %>% as_fs_path()
if(!dir_exists(base_output)) {
  dir_create(base_output)
}

# Load ecoregions shapefile
shapefile_path <- "./Ecoregions_WWF/halfregions.shp"
regional_data <- vect(shapefile_path)

# Create species list
#species_names <- sort(unique(data$species))
species_names<-c("Peponapis citrullina", "Psaenythia diceratops")
#species_names <- read_csv("./data/spp_remodel2.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
cat("Total species:", length(species_names), "\n")
data <- NULL  # Free memory

# Define paths
clean_occ_dir <- "./data/maxent/output_just_ecoregions/"
crs_wgs84 <- "+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0"

# Load Colombia shapefile
colombia_shp <- vect("./data/COLOMBIA/COLOMBIA.shp") %>%
  project("EPSG:4326")
# RECORTAR ECORREGIONES SOLO A COLOMBIA
cat("Recortando ecorregiones a extensión de Colombia...\n")
regional_data_original_size <- nrow(regional_data)

# Crear buffer de Colombia para incluir áreas cercanas (para el buffer de 100 km)
colombia_buffered <- buffer(colombia_shp, width = 1.5)  # 1.5 grados ≈ 165 km

# Recortar ecorregiones solo a Colombia + buffer
regional_data <- crop(regional_data, colombia_buffered)

cat("Ecorregiones originales:", regional_data_original_size, "\n")
cat("Ecorregiones después de recorte:", nrow(regional_data), "\n")

# Load environmental covariates
covar_file_list <- list.files(config$covariables[[1]]$path, full.names = TRUE)
covar_rasters <- terra::rast(covar_file_list)

cat("\nEnvironmental layers loaded:", nlyr(covar_rasters), "\n")
cat("Ready to process species\n\n")

# ============ MAIN FUNCTION ============

runmodel <- function(i) {

  cat("\n========================================\n")
  cat("Processing species", i, ":", species_names[i], "\n")
  cat("========================================\n")

  # Define species folder
  clean_occ_dir2 <- paste0(clean_occ_dir, species_names[i], "/")

  # Load species occurrence data
  sampled_occs_data <- path_join(c(clean_occ_dir2, "data_clean.csv")) %>%
    read_csv(show_col_types = FALSE) %>%
    as.data.frame() %>%
    dplyr::select(species, x, y) %>%
    vect(geom = c("x", "y"), crs = crs_wgs84)

  # Check minimum number of occurrences
  if(nrow(sampled_occs_data) < 30) {
    cat("ERROR: Too few occurrences (<10). Skipping species.\n")
    return(NULL)
  }

  cat("Occurrences loaded:", nrow(sampled_occs_data), "\n")

  # Load region of interest if using regional cutoff
  if (config$regional$use_regional_cutoff) {
    regions_of_interest <- path_join(c(clean_occ_dir2, "region_of_interest.shp")) %>%
      vect()
    cat("Region of interest loaded\n")
  }

  # ============ FILTER COVARIATES TO ECOREGIONS WITH PRESENCE ============

  # Intersect occurrences with ecoregions
  # ============ INTERSECCIÓN CON ECORREGIONES (SOLO BUFFER) ============

  # Intentar intersección directa
  species_ecoregions_intersection <- terra::intersect(sampled_occs_data, regional_data)
  ecoregions_with_presence_ids <- unique(species_ecoregions_intersection$half_regi0)

  # ============ COMPLETAR BANDA INTERMEDIA 1800_2800m ============
  cat("Ecoregiones iniciales con presencia:", length(ecoregions_with_presence_ids), "\n")

  ecoregiones_base_tres_bandas <- c(
    "Cordillera Oriental montane forests_Norte",
    "Cordillera Oriental montane forests_Sur",
    "Magdalena Valley montane forests",
    "Northwestern Andean montane forests",
    "Cauca Valley montane forests",
    "Santa Marta montane forests",
    "Chocó-Darién moist forests",
    "Eastern Cordillera real montane forests",
    "Northern Andean páramo"
  )

  for (base in ecoregiones_base_tres_bandas) {
    tiene_bajo  <- paste0(base, "_bajo_1800m")  %in% ecoregions_with_presence_ids
    tiene_sobre <- paste0(base, "_sobre_2800m") %in% ecoregions_with_presence_ids
    tiene_media <- paste0(base, "_1800_2800m")  %in% ecoregions_with_presence_ids

    if (tiene_bajo && tiene_sobre && !tiene_media) {
      ecoregions_with_presence_ids <- c(ecoregions_with_presence_ids,
                                        paste0(base, "_1800_2800m"))
      cat("✓ Banda intermedia añadida:", paste0(base, "_1800_2800m"), "\n")
    }
  }

  cat("Ecoregiones finales con presencia:", length(ecoregions_with_presence_ids), "\n")

  # ============ FIN COMPLETAR BANDA INTERMEDIA ============

  selected_ecoregions <- regional_data[regional_data$ECO_NAME %in% ecoregions_with_presence_ids, ]

  # Variable para tracking de método usado
  metodo_asignacion <- "interseccion_directa"
  distancia_buffer_km <- NA

  # Si NO hay intersección, aplicar método de buffer
  if (length(ecoregions_with_presence_ids) == 0) {

    cat("⚠️ ADVERTENCIA: No hay intersección directa con ecorregiones\n")
    cat("Aplicando método de buffer...\n")
    cat("Número de puntos totales:", nrow(sampled_occs_data), "\n")

    # Mostrar primeros puntos para debug
    coords_sample <- crds(sampled_occs_data)[1:min(5, nrow(sampled_occs_data)), ]
    cat("Primeros puntos (Lon, Lat):\n")
    print(coords_sample)

    # PASO 1: Intentar con buffer de 55 km en coordenadas PROYECTADAS
    cat("\n  Paso 1: Intentando buffer de 55 km (proyectado)...\n")

    # Proyectar puntos a sistema métrico (EPSG:3116 - Colombia Este)
    sampled_occs_proyectado <- project(sampled_occs_data, "EPSG:3116")
    regional_data_proyectado <- project(regional_data, "EPSG:3116")

    # Crear buffer de 55,000 metros (55 km) en coordenadas proyectadas
    buffer_55km <- buffer(sampled_occs_proyectado, width = 55000)

    cat("  Buffer creado: 55 km en coordenadas proyectadas\n")

    # Intersectar buffer con ecorregiones proyectadas
    species_ecoregions_buffer <- terra::intersect(buffer_55km, regional_data_proyectado)

    if (nrow(species_ecoregions_buffer) > 0) {
      ecoregions_with_presence_ids <- unique(species_ecoregions_buffer$half_regi0)
      metodo_asignacion <- "buffer_55km_proyectado"
      distancia_buffer_km <- 55

      cat("  ✓ Éxito con buffer de 55 km proyectado\n")
      cat("  Ecorregiones encontradas:", length(ecoregions_with_presence_ids), "\n")
      cat("  Ecorregiones: ", paste(ecoregions_with_presence_ids, collapse = ", "), "\n")

    } else {
      cat("  ✗ Buffer de 55 km no encontró ecorregiones\n")

      # PASO 2: Intentar con buffer más grande (100 km)
      cat("\n  Paso 2: Intentando buffer de 100 km...\n")

      buffer_100km <- buffer(sampled_occs_proyectado, width = 100000)
      species_ecoregions_buffer_100 <- terra::intersect(buffer_100km, regional_data_proyectado)

      if (nrow(species_ecoregions_buffer_100) > 0) {
        ecoregions_with_presence_ids <- unique(species_ecoregions_buffer_100$half_regi0)
        metodo_asignacion <- "buffer_100km_proyectado"
        distancia_buffer_km <- 100

        cat("  ✓ Éxito con buffer de 100 km\n")
        cat("  Ecorregiones encontradas:", length(ecoregions_with_presence_ids), "\n")
        cat("  Ecorregiones: ", paste(ecoregions_with_presence_ids, collapse = ", "), "\n")

      } else {
        # NO SE ENCONTRARON ECORREGIONES - FALLAR Y REPORTAR
        cat("  ✗ Buffer de 100 km tampoco encontró ecorregiones\n")
        cat("  ❌ ERROR: No se pudieron asignar ecorregiones para esta especie\n")
        cat("  Los puntos probablemente están fuera del área de estudio (Colombia)\n")

        metodo_asignacion <- "sin_ecoregion"

        # Retornar NULL para saltar esta especie
        cat("  Saltando especie...\n\n")
        return(NULL)
      }
    }

    cat("  📝 Especie con asignación especial registrada\n")
  }

  # Seleccionar ecorregiones finales
  selected_ecoregions <- regional_data[regional_data$half_regi0 %in% ecoregions_with_presence_ids, ]

  cat("Ecorregiones con presencia:", length(ecoregions_with_presence_ids),
      "(método:", metodo_asignacion)
  if (!is.na(distancia_buffer_km)) {
    cat(", buffer:", distancia_buffer_km, "km")
  }
  cat(")\n")
  cat("Ecorregiones asignadas:", paste(ecoregions_with_presence_ids, collapse = ", "), "\n")

  ########################################################################################



  # Crop covariates to selected ecoregions and Colombia
  covar_rasters_colombia <- terra::crop(covar_rasters, selected_ecoregions, mask = TRUE)
  covar_rasters_colombia <- terra::crop(covar_rasters_colombia, colombia_shp, mask = TRUE)

  cat("Covariates cropped to Colombia and ecoregions extent\n")

  # Extract covariate values at occurrence points
  sampled_occs_data_covar <- terra::extract(covar_rasters,
                                            sampled_occs_data,
                                            bind = TRUE)

  # Add presence column
  sampled_occs_data_covar$presence <- 1

  # Remove rows with NA values in environmental variables
  cols_omit <- grep("^wc2.1", names(sampled_occs_data_covar), value = TRUE)
  rows_to_keep <- complete.cases(as.data.frame(sampled_occs_data_covar)[, cols_omit])
  sampled_occs_data_covar <- sampled_occs_data_covar[rows_to_keep, ]

  cat("Occurrences after removing NAs:", nrow(sampled_occs_data_covar), "\n")

  # ============ LOAD MODELS AND SELECT BEST ============

  # Load saved models
  sp_models_models <- readRDS(path_join(c(clean_occ_dir2,
                                          paste0(species_names[i], "_Maxent_models.Rds"))))

  # Load ENMeval results
  resultados_enmeval <- read_csv(path_join(c(clean_occ_dir2,
                                             paste0(species_names[i], "_enmeval_results.csv"))),
                                 show_col_types = FALSE)

  cat("Models and results loaded\n")

  # ============ SELECT BEST MODEL BY AICc ============

  # Get all models with delta.AICc = 0
  model_bestAICc <- resultados_enmeval %>%
    filter(delta.AICc == 0) %>%
    pull(tune.args) %>%
    as.character()

  # If multiple models, select based on feature class and regularization
  if (length(model_bestAICc) > 1) {

    # Try simple feature classes (L, H, LQ) with max rm
    model_candidate <- resultados_enmeval %>%
      filter(delta.AICc == 0, fc %in% c("L", "H", "LQ")) %>%
      slice_max(rm, n = 1, with_ties = FALSE) %>%
      slice(1) %>%
      pull(tune.args) %>%
      as.character()

    if (length(model_candidate) > 0) {
      model_bestAICc <- model_candidate
      cat("Best model selected: Simple feature classes (L/H/LQ)\n")
    } else {

      # Try complex feature classes (LQH, LQHP, LQHPT) with max rm
      model_candidate2 <- resultados_enmeval %>%
        filter(delta.AICc == 0, fc %in% c("LQH", "LQHP", "LQHPT")) %>%
        slice_max(rm, n = 1, with_ties = FALSE) %>%
        slice(1) %>%
        pull(tune.args) %>%
        as.character()

      if (length(model_candidate2) > 0) {
        model_bestAICc <- model_candidate2
        cat("Best model selected: Complex feature classes (LQH/LQHP/LQHPT)\n")
      } else {
        # Use first available model with delta.AICc = 0
        warning(paste("Species", species_names[i],
                      "- Using first model with delta.AICc=0"))
        model_bestAICc <- model_bestAICc[1]
      }
    }
  }

  cat("Best model:", model_bestAICc, "\n")




  # # ===============REPORTE DE PARAMETROS USADOS PARA SELECCIONAR MEJOR MODELO =========
  #
  # # Capturar parámetros del mejor modelo
  # parametros_especie <- extraer_parametros_mejor_modelo(
  #   resultados_enmeval = resultados_enmeval,
  #   nombre_especie = species_names[i]
  # )
  #
  # # AGREGAR INFORMACIÓN DE MÉTODO DE ASIGNACIÓN DE ECORREGIONES
  # parametros_especie$metodo_asignacion_ecoregion <- metodo_asignacion
  # parametros_especie$num_ecoregiones <- length(ecoregions_with_presence_ids)
  # parametros_especie$num_presencias <- nrow(sampled_occs_data_covar)
  #
  # # Agregar al reporte CSV usando rbind
  # if (file.exists(archivo_reporte)) {
  #   reporte_existente <- read.csv(archivo_reporte, stringsAsFactors = FALSE)
  #   reporte_actualizado <- bind_rows(reporte_existente, parametros_especie)
  #   write.csv(reporte_actualizado, archivo_reporte, row.names = FALSE)
  #   cat("Parámetros agregados al reporte existente\n")
  # } else {
  #   write.csv(parametros_especie, archivo_reporte, row.names = FALSE)
  #   cat("Reporte creado con primera especie\n")
  # }

  # =============== REPORTE DE PARAMETROS (CORREGIDO) =========

  # Capturar parámetros del mejor modelo
  parametros_especie <- extraer_parametros_mejor_modelo(
    resultados_enmeval = resultados_enmeval,
    nombre_especie = species_names[i]
  )

  parametros_especie$metodo_asignacion_ecoregion <- metodo_asignacion
  parametros_especie$num_ecoregiones <- length(ecoregions_with_presence_ids)
  parametros_especie$num_presencias <- nrow(sampled_occs_data_covar)

  # Asegurar que los parámetros nuevos tengan los tipos correctos
  parametros_especie$AICc <- as.numeric(as.character(parametros_especie$AICc))

  # Agregar al reporte CSV
  if (file.exists(archivo_reporte)) {
    # Leer forzando a que AICc sea numeric para evitar el conflicto
    reporte_existente <- read.csv(archivo_reporte, stringsAsFactors = FALSE)

    # FORZAR CONVERSIÓN: Esto soluciona el error de bind_rows
    reporte_existente$AICc <- as.numeric(as.character(reporte_existente$AICc))

    reporte_actualizado <- bind_rows(reporte_existente, parametros_especie)
    write.csv(reporte_actualizado, archivo_reporte, row.names = FALSE)
    cat("Parámetros agregados al reporte existente\n")
  } else {
    write.csv(parametros_especie, archivo_reporte, row.names = FALSE)
    cat("Reporte creado con primera especie\n")
  }



  cat("Reporte actualizado en:", archivo_reporte, "\n")

  # ============ EXTRACT BEST MODEL AND VARIABLES ============

  # Get best model
  best_model <- sp_models_models[[model_bestAICc]]

  # Extract variables used in the model
  vars_used <- names(best_model@presence)
  cat("Variables used in best model:", length(vars_used), "\n")

  # Filter Colombia covariates to only variables used in model
  env_colombia <- covar_rasters_colombia[[vars_used]]

  # ============ PROJECT MODEL TO COLOMBIA ============

  cat("Projecting model to Colombia...\n")

  # Predict distribution
  colombia_prediction <- predict(best_model, env_colombia)

  cat("Prediction extent:", as.character(ext(colombia_prediction)), "\n")

  # ============ SAVE PREDICTION ============

  output_file <- file.path(clean_occ_dir2,
                           paste0(species_names[i], "_ENM_prediction_Colombia_relax.tif"))

  terra::writeRaster(colombia_prediction,
                     filename = output_file,
                     overwrite = TRUE)

  cat("Prediction saved:", basename(output_file), "\n")
  cat("SUCCESS: Processing completed for", species_names[i], "\n")

  return(species_names[i])
}

# ============ EXECUTE ============

species_number <- as.numeric(args)

if(length(species_number) == 0 || is.na(species_number)) {
  stop("ERROR: No species number provided as argument")
}

if(species_number < 1 || species_number > length(species_names)) {
  stop(paste("ERROR: Species number out of range (1 -", length(species_names), ")"))
}

cat("\n====================================================================\n")
cat("STARTING PROJECTION FOR SPECIES", species_number, "\n")
cat("====================================================================\n\n")

result <- runmodel(species_number)

if(!is.null(result)) {
  cat("\n====================================================================\n")
  cat("FINISHED SUCCESSFULLY\n")
  cat("====================================================================\n")
} else {
  # Registrar especie fallida
  cat("\n====================================================================\n")
  cat("ESPECIE SIN ECORREGIONES - NO SE GENERÓ PROYECCIÓN\n")
  cat("====================================================================\n")

  # Agregar a registro de especies fallidas
  nueva_fila <- data.frame(
    especie = species_names[species_number],
    num_puntos = "N/A",  # No tenemos esta info aquí
    fecha_proceso = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )

  especies_fallidas_df <- rbind(especies_fallidas_df, nueva_fila)
  write.csv(especies_fallidas_df,
            archivo_especies_fallidas,
            row.names = FALSE)

  cat("Especie registrada en:", archivo_especies_fallidas, "\n")
}


#========== REPORTE DE SELECCION DE MODELO =============
# Mostrar resumen del reporte actualizado
if(file.exists(archivo_reporte)) {
  cat("\n============================================\n")
  cat("RESUMEN DEL REPORTE ACTUALIZADO\n")
  cat("============================================\n")

  reporte_actual <- read.csv(archivo_reporte, stringsAsFactors = FALSE)

  cat("Total de especies en el reporte:", nrow(reporte_actual), "\n")
  cat("\nÚltimas 5 especies procesadas:\n")
  print(tail(reporte_actual[, c("especie", "fc", "rm", "AICc")], 5))

  cat("\n============================================\n")
}