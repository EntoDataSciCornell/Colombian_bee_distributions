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
library("rJava")
##cleaning
####no na in lat lon data for Jillian script

#setwd("C:/Users/Usuario/OneDrive/Desktop/COLOMBIA BEES FOLDER/maps_2.0/BeeTool-SDM-main")
#setwd("C:/Users/PC/OneDrive/Desktop/COLOMBIA BEES FOLDER/maps_2.0/BeeTool-SDM-main")

data <- read.csv("data/beedata-full_22dic.csv")

#species <- sort(unique(data$species))
species <-c("Peponapis citrullina", "Psaenythia diceratops")
#species <- read_csv("./data/spp_remodel2.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
for(i in 1:length(species)){
#for(i in 96:96){

  print(paste(i, species[i]))

  # just species, lat, long
  temp <- data[which(data$species == species[i]),c("species","decimalLatitude","decimalLongitude")]
  temp <- temp[!duplicated(temp),]
  write.csv(temp,
            file = paste("data/maxent/species/",
                         species[i],
                         ".csv",
                         sep = ""))
}


  box::use(./sdm/utils)

  # Environment config ----
  set.seed(1049)

  # Load config
  config <- config::get()

  # Specify the input folder and shapefile path directly ----
  input_folder <- "./data/maxent/species/"
  shapefile_path <- "./Ecoregions_WWF/wwf_terr_ecos_divided_by_elev2.shp"

  # Load regional data if necessary ----
  if (config$regional$use_regional_cutoff && !is.null(shapefile_path)) {
    regional_data <- vect(shapefile_path)
  }

  # Create base output dir ----
  base_output <- config$base_output_path

  if(!fs::dir_exists(base_output)) {
    fs::dir_create(base_output)
  }

  # Get list of all .csv files in the folder ----


  #csv_files <- fs::dir_ls(input_folder, glob = "*.csv")
  csv_files <- c("./data/maxent/species/Peponapis citrullina.csv","./data/maxent/species/Psaenythia diceratops.csv")
  #csv_files <- file.path("./data/maxent/species", paste0(species, ".csv"))




     # Dataframes para reportes ----
  results_df <- data.frame(
    number = integer(),
    species = character(),
    original_nrow = integer(),
    sampled_nrow = integer(),
    has_region_file = logical(),
    status = character(),
    stringsAsFactors = FALSE
  )

  # Loop through each .csv file ----
  for (i in 1:length(csv_files)) {
    input_data_file <- csv_files[i]
    file_name <- fs::path_file(input_data_file)
    species_name <- fs::path_ext_remove(file_name)
    output_folder <- file.path(base_output, species_name)

    cat("\n==================================================\n")
    cat(paste("Procesando especie", i, "de", length(csv_files), ":", species_name, "\n"))
    cat("==================================================\n")

    # Check if output already exists ----
    data_clean_file <- file.path(output_folder, "data_clean.csv")
    region_of_interest_file <- file.path(output_folder, "region_of_interest.shp")

    # if (fs::file_exists(data_clean_file)) {
    #   cat("⊙ YA PROCESADO: Saltando archivo ya procesado\n")
    #
    #   # Leer el archivo ya procesado para obtener nrow
    #   tryCatch({
    #     existing_data <- read_csv(data_clean_file, show_col_types = FALSE)
    #
    #     results_df <- rbind(results_df, data.frame(
    #       number = i,
    #       species = species_name,
    #       original_nrow = NA,
    #       sampled_nrow = nrow(existing_data),
    #       has_region_file = fs::file_exists(region_of_interest_file),
    #       status = "Ya procesado"
    #     ))
    #   }, error = function(e) {
    #     results_df <<- rbind(results_df, data.frame(
    #       number = i,
    #       species = species_name,
    #       original_nrow = NA,
    #       sampled_nrow = NA,
    #       has_region_file = fs::file_exists(region_of_interest_file),
    #       status = "Ya procesado (error al leer)"
    #     ))
    #   })
    #   next
    # }

    tryCatch({
      if (!fs::dir_exists(output_folder)) {
        cat("Creando carpeta de salida:", output_folder, "\n")
        fs::dir_create(output_folder)
      }

      # Load occurrence data ----
      crs_wgs84 <- "+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0"
      occs_data_df <- read_csv(input_data_file, show_col_types = FALSE)

      original_nrow <- nrow(occs_data_df)
      cat(paste("Registros originales:", original_nrow, "\n"))

      # Print a sample of data
      cat("Sample data:\n")
      print(head(occs_data_df))

      # Validate coordinate columns
      if (!all(c("decimalLongitude", "decimalLatitude") %in% colnames(occs_data_df))) {
        cat("✗ ERROR: Faltan columnas de coordenadas\n")
        stop("Missing coordinate columns")
      }

      # Check for missing values in coordinates
      if (any(is.na(occs_data_df$decimalLongitude)) || any(is.na(occs_data_df$decimalLatitude))) {
        cat("✗ ERROR: Valores faltantes en coordenadas\n")
        stop("Missing values in coordinate columns")
      }

      # Crear objeto espacial con los nombres originales
      occs_data <- vect(occs_data_df, geom=c("decimalLongitude", "decimalLatitude"), crs=crs_wgs84)
      cat("Data converted to spatial object successfully.\n")

      # RENOMBRAR las columnas de coordenadas después de crear el SpatVector
      names(occs_data)[names(occs_data) == "decimalLongitude"] <- "x"
      names(occs_data)[names(occs_data) == "decimalLatitude"] <- "y"
      cat("Coordinates renamed to x and y.\n")

      # Sample records ----
      # MANEJO ESPECIAL: Si hay muy pocos registros, no aplicar sampling
      sampled_nrow <- original_nrow

      if (original_nrow <= 2) {
        # Con 1-2 registros, simplemente usar los datos sin samplear
        cat(paste("⚠ Muy pocos registros (", original_nrow, "). No se aplicará spatial sampling.\n"))
        sampled_occs_data <- occs_data
        sampled_nrow <- nrow(sampled_occs_data)
      } else {
        # Con 3+ registros, intentar el sampling normal
        tryCatch({
          sampled_occs_data <- utils$sample_occurrences(occs_data, grid_res = config$spatial_resolution)
          sampled_nrow <- nrow(sampled_occs_data)
          cat(paste("Occurrences sampled successfully. Registros después de samplear:", sampled_nrow, "\n"))
        }, error = function(e_sample) {
          # Si falla el sampling, usar los datos originales
          cat(paste("⚠ Error en spatial sampling:", e_sample$message, ". Usando datos sin samplear.\n"))
          sampled_occs_data <<- occs_data
          sampled_nrow <<- nrow(occs_data)
        })
      }

      # Write cleaned data to file ----
      utils$write_points(sampled_occs_data, data_clean_file)
      cat("✓ Data written to file successfully.\n")

      # Variable para trackear si se creó el archivo de región
      region_file_created <- FALSE

      # Select regional data of interest if applicable ----
      if (config$regional$use_regional_cutoff) {
        tryCatch({
          # usar intersect en lugar de extract
          regions_of_interest <- intersect(regional_data, occs_data)

          # Verificar que el resultado sea un SpatVector válido
          if (is.null(regions_of_interest) || nrow(regions_of_interest) == 0) {
            cat("⚠ Warning: No intersection found with regional data. No se creará archivo de región.\n")
            # NO intentar escribir archivo vacío, simplemente saltar
          } else {
            writeVector(regions_of_interest, region_of_interest_file, overwrite=TRUE)
            region_file_created <- TRUE
            cat("✓ Regional data written to file successfully.\n")
          }
        }, error = function(e_region) {
          cat("⚠ Warning: Error creating region of interest file:", e_region$message, "\n")
          # Continuar sin crear el archivo de región
        })
      }

      # Guardar resultado exitoso
      results_df <- rbind(results_df, data.frame(
        number = i,
        species = species_name,
        original_nrow = original_nrow,
        sampled_nrow = sampled_nrow,
        has_region_file = region_file_created,
        status = "Éxito"
      ))

      cat(paste("✓ Especie", species_name, "procesada exitosamente\n"))

    }, error = function(e) {
      cat("✗ ERROR procesando archivo:", input_data_file, "\n")
      cat("   Mensaje de error:", e$message, "\n")

      # Intentar obtener el número original de registros si es posible
      original_n <- tryCatch({
        temp_df <- read_csv(input_data_file, show_col_types = FALSE)
        nrow(temp_df)
      }, error = function(e2) NA)

      results_df <<- rbind(results_df, data.frame(
        number = i,
        species = species_name,
        original_nrow = original_n,
        sampled_nrow = NA,
        has_region_file = FALSE,
        status = paste("Error:", e$message)
      ))
    })
  }

  # Guardar el reporte final ----
  write.csv(results_df, "processing_report.csv", row.names = FALSE)

  # Resumen final ----
  cat("\n==================================================\n")
  cat("RESUMEN FINAL\n")
  cat("==================================================\n")
  cat(paste("Total de especies procesadas:", length(csv_files), "\n"))
  cat(paste("Exitosas:", sum(results_df$status == "Éxito", na.rm = TRUE), "\n"))
  cat(paste("Ya procesadas anteriormente:", sum(results_df$status == "Ya procesado", na.rm = TRUE), "\n"))
  cat(paste("Con errores:", sum(grepl("Error", results_df$status), na.rm = TRUE), "\n"))

  # Estadísticas de archivos de región
  cat(paste("\nEspecies con archivo de región:", sum(results_df$has_region_file, na.rm = TRUE), "\n"))
  cat(paste("Especies sin archivo de región:", sum(!results_df$has_region_file, na.rm = TRUE), "\n"))

  # Mostrar especies con errores
  if(any(grepl("Error", results_df$status))) {
    cat("\nEspecies con errores:\n")
    print(results_df[grepl("Error", results_df$status), c("number", "species", "original_nrow", "status")])
  }

  # Mostrar estadísticas de registros
  cat("\nEstadísticas de registros:\n")
  cat(paste("  Mínimo de registros originales:", min(results_df$original_nrow, na.rm = TRUE), "\n"))
  cat(paste("  Máximo de registros originales:", max(results_df$original_nrow, na.rm = TRUE), "\n"))
  cat(paste("  Promedio de registros originales:", round(mean(results_df$original_nrow, na.rm = TRUE), 2), "\n"))

  # Especies con pocos registros
  especies_pocos_registros <- results_df[!is.na(results_df$original_nrow) & results_df$original_nrow < 5, ]
  if(nrow(especies_pocos_registros) > 0) {
    cat(paste("\n⚠ Especies con menos de 5 registros originales:", nrow(especies_pocos_registros), "\n"))
    cat("Estas especies pueden tener problemas al modelar con MaxEnt\n")
  }

  cat("\nReporte guardado en: processing_report.csv\n")
  cat("\nPrimeras 20 especies del reporte:\n")
  print(head(results_df, 20))