
library(terra)
library(raster)
library(ggplot2)
library(sf)
library(ggspatial)
library(here)
library(dplyr)

# Ruta base
ruta_base <- "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/data/maxent/output_just_ecoregions"

# Leer el CSV con las especies a procesar
especies_csv <- read.csv("data/spp_bin_error_cons.csv", stringsAsFactors = FALSE)

# Asumiendo que la columna con los nombres de especies se llama "species" o similar
# Ajusta el nombre de la columna según tu CSV
nombres_especies <- especies_csv$species  # Cambia "species" por el nombre real de tu columna
nombres_especies <- c(
  "Augochlorella neglectula",
  "Augochloropsis ignita",
  "Centris aenea",
  "Centris fuscata",
  "Exomalopsis similis",
  "Exomalopsis snowi",
  "Megachile concinna",
  "Melipona paraensis",
  "Oxytrigona pallida"
)


cat("Se procesarán", length(nombres_especies), "especies del CSV\n")

# Crear plantilla
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp")
extent_colombia <- ext(vect(colombiacroquis))
plantilla <- rast(extent_colombia, resolution = 0.008333, crs = "EPSG:4326")

# Vectores para registro
especies_procesadas <- c()
especies_error <- c()

# PROCESAR CADA ESPECIE DEL CSV
for(i in 1:length(nombres_especies)) {

  especie_actual <- nombres_especies[i]

  # Construir el nombre del archivo a buscar
  archivo_buscar <- paste0(especie_actual, "_ENM_prediction_Colombia_conselev.tif")

  # Buscar el archivo en la estructura de carpetas
  ruta_archivo <- list.files(path = ruta_base,
                             pattern = paste0("^", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", archivo_buscar), "$"),
                             full.names = TRUE,
                             recursive = TRUE)

  if(length(ruta_archivo) == 0) {
    cat("ERROR: No se encontró el archivo para", especie_actual, "\n")
    especies_error <- c(especies_error, especie_actual)
    next
  }

  if(length(ruta_archivo) > 1) {
    cat("ADVERTENCIA: Se encontraron múltiples archivos para", especie_actual, ". Usando el primero.\n")
    ruta_archivo <- ruta_archivo[1]
  }

  cat("Procesando", i, "de", length(nombres_especies), ":", especie_actual, "\n")

  tryCatch({
    # Leer el raster
    r <- rast(ruta_archivo)

    if(!hasValues(r)) {
      cat("ERROR: El raster no tiene valores para", especie_actual, "\n")
      especies_error <- c(especies_error, especie_actual)
      next
    }

    # Convertir NaN y NA a 0
    r[is.nan(r)] <- 0
    r[is.na(r)] <- 0

    # Convertir a binario (umbral 0.5)
    r_binario <- ifel(r < 0.5, 0, 1)

    # Reproyectar si es necesario
    if (crs(r_binario, describe=TRUE)$code != crs(plantilla, describe=TRUE)$code) {
      r_binario <- project(r_binario, plantilla, method = "near")
    }

    # Resamplear
    r_ajustado <- resample(r_binario, plantilla, method = "near")

    # Construir ruta de salida (en la misma carpeta que el archivo original)
    directorio_especie <- dirname(ruta_archivo)
    nombre_salida <- paste0(especie_actual, "_MCC_binary_cons.tif")
    ruta_salida <- file.path(directorio_especie, nombre_salida)

    # Guardar el raster binarizado
    writeRaster(r_ajustado, ruta_salida, overwrite = TRUE)

    cat("  ✓ Guardado:", ruta_salida, "\n")
    especies_procesadas <- c(especies_procesadas, especie_actual)

  }, error = function(e) {
    cat("ERROR procesando", especie_actual, ":", e$message, "\n")
    especies_error <- c(especies_error, especie_actual)
  })
}

# Resumen final
cat("\n=== RESUMEN ===\n")
cat("Especies procesadas exitosamente:", length(especies_procesadas), "\n")
cat("Especies con error:", length(especies_error), "\n")

if(length(especies_error) > 0) {
  cat("\nEspecies con error:\n")
  print(especies_error)
}

# Guardar log de resultados
resultados <- data.frame(
  especie = c(especies_procesadas, especies_error),
  estado = c(rep("OK", length(especies_procesadas)),
             rep("ERROR", length(especies_error)))
)

write.csv(resultados, "log_binarizacion_cons.csv", row.names = FALSE)
cat("\nLog guardado en: log_binarizacion_cons.csv\n")