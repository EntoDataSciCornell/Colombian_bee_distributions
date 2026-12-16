
args <-
  commandArgs(trailingOnly=TRUE) ####adicion MElissa 24/9/25

# Aumentar memoria de Java a 10GB (dejando 6GB para el sistema) modificar el
#numero en Xmx a el numero de gigas de ram asignadas a java
options(java.parameters = "-Xmx180g")


library("fs")
library("readr")
library("dplyr")
library("purrr")
library("stringr")
library("fuzzySim")
library("ENMeval")
library("ecospat")
library("magrittr")
library("terra")
library("parallel")
library("rJava")
library("tidyr")

setwd("/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")


# Configurar paralelización correctamente
# num_cores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", "1")) ###linea de CLaude porblem oom

terraOptions(tempdir = "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/tmp")

# Configuración de memoria para terra
terraOptions(memfrac=0.5, tempdir="/tmp") ###linea de Claude problem oom



data <- read_csv("data/beedata-full_22dic.csv",
                 quote = "\"",
                 show_col_types = FALSE)
data <- data%>%
  filter(!is.na(species) & species != "" &
           !is.na(decimalLatitude) & decimalLatitude != "" &
           !is.na(decimalLongitude) & decimalLongitude != "")

#######PREPROCESSING CODE

#install.packages("box")
#install.packages("config")

box::use(./sdm/utils)

# Environment config ----
set.seed(1049)

# Load config
config <- config::get()


input_folder <- "/output_just_ecoregions"  # path with species folders

base_output <- config$base_output_path %>%
  as_fs_path()

if(!dir_exists(base_output)) {
  dir_create(base_output)
}

shapefile_path <- "./Ecoregions_WWF/wwf_terr_ecos_divided_by_elev2.shp"
regional_data <- vect(shapefile_path)

#species_names <- read_csv("./data/species_issue.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
#species_names <- read_csv("./data/spp_remodel.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
species_names <- sort(unique(data$species))

length(species_names)
data <- NULL

clean_occ_dir <- "./data/maxent/output_just_ecoregions/"

crs_wgs84 <- "+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0"

colombia_shp <- vect("./data/COLOMBIA/COLOMBIA.shp")
colombia_shp <- project(colombia_shp, "EPSG:4326")

species_done2 <- data.frame()

######Cargo los rasters afuera por recomendacionde chatgpt

## Load covars ----
#covar_file_list <- c()
covar_file_list <- list.files(config$covariables[[1]]$path, full.names=T)

covar_rasters <- terra::rast(covar_file_list)

print(paste("

 aqui cargue los rasters sin recortar lo deje asi nada mas

             "))


runmodel <- function(i) {

  print(paste(i, species_names[i]))

  clean_occ_dir2 <- paste(clean_occ_dir, species_names[i], "/", sep = "")

  sampled_occs_data <- path_join(c(clean_occ_dir2, "data_clean.csv")) %>%
    read_csv() %>%
    as.data.frame() %>%
    dplyr::select(species, x, y) %>%
    vect(geom = c("x", "y"), crs = crs_wgs84)

  if(nrow(sampled_occs_data) < 30) {
    cat("Saltando especie", species_names[i], "con", nrow(sampled_occs_data), "registros\n")
    return(NULL)
  }

  if (config$regional$use_regional_cutoff) {
    regions_of_interest <- path_join(c(clean_occ_dir2, "region_of_interest.shp")) %>%
      vect()
  }

  # Crear rasters recortados
  species_ecoregions_intersection <- terra::intersect(sampled_occs_data, regional_data)



  ecoregions_with_presence_ids <- unique(species_ecoregions_intersection$ECO_NAME)
  selected_ecoregions <- regional_data[regional_data$ECO_NAME %in% ecoregions_with_presence_ids, ]

  print(paste("SELECTED ECOREGIONS"))

  covar_rasters_colombia <- terra::crop(covar_rasters, selected_ecoregions, mask = TRUE)
  covar_rasters_colombia <- terra::crop(covar_rasters_colombia, colombia_shp, mask = TRUE)

  covar_rasters_region <- covar_rasters
  if (!is.null(regions_of_interest)) {
    covar_rasters_region <- crop(covar_rasters, regions_of_interest, mask = FALSE)
  }

  # ============================================
  # FUNCIÓN INTERNA: Preparar datos y correr modelo
  # ============================================
  run_enm_with_config <- function(covars_to_use, n_bg_points, tune_args, config_name) {

    cat("\n========================================\n")
    cat("Configuración:", config_name, "\n")
    cat("Variables:", nlyr(covars_to_use), "\n")
    cat("Background points:", n_bg_points, "\n")
    cat("========================================\n")

    # Extraer covariables en puntos de ocurrencia
    sampled_occs_data_covar <- terra::extract(covars_to_use, sampled_occs_data, bind = TRUE)

    # Limpiar NAs
    cols_omit <- grep(paste0("^", "wc2.1"), names(sampled_occs_data_covar), value = TRUE)
    rows_to_keep <- complete.cases(as.data.frame(sampled_occs_data_covar)[, cols_omit])
    sampled_occs_data_covar <- sampled_occs_data_covar[rows_to_keep, ]

    if(nrow(sampled_occs_data_covar) < 30) {
      cat("ERROR: Muy pocas ocurrencias después de limpiar NAs\n")
      cat("Especie:", species_names[i], "- Registros después de limpiar NAs:", nrow(sampled_occs_data_covar), "\n")

      # Guardar especie en species_sub30.csv
      write_csv(
        data.frame(species = species_names[i], registros_post_NA = nrow(sampled_occs_data_covar)),
        "species_sub10.csv",
        append = file.exists("species_sub30.csv")
      )

      return(NULL)
    }

    # Variable selection
    presence_col <- "presence"
    sampled_occs_data_covar[, presence_col] <- 1

    # 1. Definimos la variable que siempre queremos
    var_forzada <- "wc2.1_30s_elev"
    covar_names <- names(covars_to_use)

    # 2. Corremos la selección con TODAS las variables
    covar_selection <- corSelect(
      data = sampled_occs_data_covar,
      sp.cols = presence_col,
      var.cols = covar_names  # Incluye todas, incluyendo elevación
    )

    # 3. Generamos el reporte
    utils$create_report(covar_selection,
                        path_join(c(clean_occ_dir2,
                                    paste(species_names[i],
                                          "_selection_variables_report_", config_name, ".md",
                                          sep = ""))))

    # 4. Forzar que elevación esté en el resultado final (SOLO UNA VEZ)
    selected_vars <- unique(c(covar_selection$selected.vars, var_forzada))

    # 5. Usar las variables seleccionadas (incluye la forzada)
    selected_covar_rasters_local <- covars_to_use[[selected_vars]]
    selected_covar_rasters_colombia_local <- covar_rasters_colombia[[selected_vars]]

    # Guardar datos
    utils$write_points(
      sampled_occs_data_covar,
      path_join(c(clean_occ_dir2,
                  paste(species_names[i],
                        "_data_clean_covar_", config_name, ".csv",
                        sep = "")))
    )

    # Background points
    background_points <- spatSample(
      selected_covar_rasters_local,
      n_bg_points,
      "random",
      na.rm = TRUE,
      as.points = TRUE
    )


    utils$write_points(
      background_points,
      path_join(c(clean_occ_dir2,
                  paste(species_names[i],
                        "_background_data_", config_name, ".csv",
                        sep = "")))
    )

    # Preparar datos para ENMevaluate
    occs <- as.data.frame(sampled_occs_data_covar, geom = "XY") %>%
      dplyr::select(x, y) %>%
      rename("lon" = x, "lat" = y)

    bg <- as.data.frame(background_points, geom = "XY") %>%
      dplyr::select(x, y) %>%
      rename("lon" = x, "lat" = y)

    env_local <- c(selected_covar_rasters_local)
    env_colombia_local <- c(selected_covar_rasters_colombia_local)

    print(paste("Justo ANTES de correr modelo"))

    # Intentar correr ENMevaluate
    # Capturar warnings
    sp_models <- tryCatch({
      cat("Corriendo ENMevaluate...\n")
      warnings_list <- NULL
      withCallingHandlers(
        ENMeval::ENMevaluate(
          occs = occs,
          envs = env_local,
          bg = bg,
          tune.args = tune_args,
          partitions = "randomkfold",
          partition.settings = list(kfolds = 5),
          algorithm = "maxent.jar",
          quiet = TRUE,
          parallel = TRUE,
          numCores = 5
        ),
        warning = function(w) {
          warnings_list <<- c(warnings_list, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
    }, error = function(e) {
      cat("ERROR en ENMevaluate:", e$message, "\n")
      return(NULL)
    })

    # Verificar warnings de coeficientes excesivos
    if(!is.null(warnings_list)) {
      aic_warnings <- grep("more non-zero coefficients.*than occurrence records",
                           warnings_list, value = TRUE)
      if(length(aic_warnings) > 5) {  # Si hay muchos warnings de AIC
        cat("WARNING: Demasiados modelos con coeficientes excesivos (",
            length(aic_warnings), " warnings)\n")
        cat("Se recomienda usar configuración simplificada\n")
        return(list(status = "too_many_coefficients"))  # Código especial
      }
    }
    # Verificar que hay resultados válidos
    if(is.null(sp_models@results) || nrow(sp_models@results) == 0) {
      cat("FALLO: No hay resultados en sp_models@results\n")
      return(NULL)
    }

    cat("SUCCESS: Modelo generado exitosamente con", config_name, "\n")

    return(list(
      status = "success",
      sp_models = sp_models,
      env_colombia = env_colombia_local,
      config_name = config_name
    ))
  }

  # ============================================
  # INTENTAR DIFERENTES CONFIGURACIONES
  # ============================================

  # Configuración 1: Original con todas las variables
  tune_args_full <- list(
    fc = c("L", "LQ", "H", "LQH", "LQHP", "LQHPT"),
    rm = seq(0.5, 4, 0.5)
  )

  # Configuración 1: Original
  result <- run_enm_with_config(
    covars_to_use = covar_rasters_region,
    n_bg_points = 5000,
    tune_args = tune_args_full,
    config_name = "full"
  )

  # Verificar si hay problemas de coeficientes o fallo completo
  if(is.null(result) || result$status == "too_many_coefficients") {

    if(!is.null(result) && result$status == "too_many_coefficients") {
      cat("\n⚠️ Modelos con demasiados coeficientes detectados\n")
    }

    cat("\n==========================================\n")
    cat("INTENTANDO CONFIGURACIÓN SIMPLIFICADA\n")
    cat("==========================================\n\n")

    # Cargar solo 3 covariables desde el principio
    covar_rasters_simple <- terra::rast(covar_file_list) %>%
      terra::subset(c("wc2.1_30s_bio_1", "wc2.1_30s_bio_12", "wc2.1_30s_elev"))

    # Recortar a ecoregiones
    covar_rasters_simple <- terra::crop(covar_rasters_simple, selected_ecoregions, mask = TRUE)

    # Recortar a región de interés si existe
    if (!is.null(regions_of_interest)) {
      covar_rasters_simple <- crop(covar_rasters_simple, regions_of_interest, mask = FALSE)
    }

    # Actualizar covar_rasters_colombia con las 3 variables
    covar_rasters_colombia <- terra::crop(covar_rasters_simple, selected_ecoregions, mask = TRUE)
    covar_rasters_colombia <- terra::crop(covar_rasters_colombia, colombia_shp, mask = TRUE)

    result <- run_enm_with_config(
      covars_to_use = covar_rasters_simple,
      n_bg_points = 500,
      tune_args = tune_args_full,
      config_name = "simplified"
    )
    ###Guardando las especies simplificadas

    if (!is.null(result) && result$status == "success") {
      write_csv(
        data.frame(species = species_names[i],
                   razon = "coeficientes_excesivos"),
        "species_simplified.csv",
        append = file.exists("species_simplified.csv")
      )
    }
  }


  # ============================================
  # VERIFICACIÓN FINAL
  # ============================================

  if(is.null(result) || result$status != "success") {
    cat("\n========================================\n")
    cat("ERROR CRÍTICO: No se pudo generar modelo\n")
    cat("========================================\n\n")
    return(NULL)
  }

  # Extraer resultados
  sp_models <- result$sp_models
  env_colombia <- result$env_colombia
  config_used <- result$config_name

  cat("\n\n========================================\n")
  cat("MODELO GENERADO EXITOSAMENTE\n")
  cat("Configuración utilizada:", config_used, "\n")
  cat("========================================\n\n")

  # Guardar modelos y resultados
  base::saveRDS(sp_models@models,
                file = path_join(c(clean_occ_dir2,
                                   paste(species_names[i],
                                         "_Maxent_models.Rds",
                                         sep = ""))))

  resultados_enmeval <- sp_models@results
  write_csv(resultados_enmeval,
            file = path_join(c(clean_occ_dir2,
                               paste(species_names[i],
                                     "_enmeval_results.csv",
                                     sep = ""))))

  print(paste("!!!!!!!!!!!!!FINISHED!!!!!!!!!!!!!!!", i, species_names[i]))

  return(species_names[i])
}

# Ejecutar
species_number <- as.numeric(args)
runmodel(species_number)