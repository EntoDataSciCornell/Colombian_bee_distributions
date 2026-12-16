library("terra")
library("dplyr")
library(sf)
#########Script for bees of certain area according to , potential distribution maps
####separar <10 y >10 y luego unir las dos listas para cada parq
#####

setwd("/local/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

clean_occ_dir <- "data/maxent/output_just_ecoregions"
carpetas_especies <- list.dirs(path = clean_occ_dir,
                               full.names = TRUE,
                               recursive = FALSE)

# species_done<-read.csv("data/species_done.csv")
# species<-species_done$species_names

options(encoding = "UTF-8")
Sys.setlocale("LC_ALL", "Spanish")

areas_cons<-terra::vect("data/COLOMBIA/areas_cons/runap.shp")
#pnn_shp<-areas_cons[areas_cons$ap_categor == "Parque Nacional Natural"]
pnn_shp<-areas_cons

# Crear la nueva columna ap_nombre_id en el shapefile con la estructura ap_nombre (ap_id)
pnn_shp$ap_nombre_id <- paste0(pnn_shp$ap_nombre, " (", pnn_shp$ap_id, ")")

species_pnn_list <- list()

lista_errores <- list() # Aquí guardaremos el nombre de la especie y el error específico

for(i in 1:length(carpetas_especies)){
  especie_actual <- basename(carpetas_especies[i])
  print(paste("Procesando", i, ":", especie_actual))

  # 1. Definir rutas (Igual que antes)
  archivo_relax <- file.path(carpetas_especies[i], paste0(especie_actual, "_MCC_binary_relax.tif"))
  archivo_alphahull <- file.path(carpetas_especies[i], paste0(especie_actual, "_alphahull_ecoregions_binary.tif"))
  archivo_buffer <- file.path(carpetas_especies[i], paste0(especie_actual, "_buffer5km_ecoregions_binary.tif"))

  # 2. Selección de archivo (Lógica de control existente)
  if(file.exists(archivo_relax)) {
    archivo_usar <- archivo_relax
    tipo_archivo <- "MCC_binary_relax"
  } else if(file.exists(archivo_alphahull)) {
    archivo_usar <- archivo_alphahull
    tipo_archivo <- "alphahull"
  } else if(file.exists(archivo_buffer)) {
    archivo_usar <- archivo_buffer
    tipo_archivo <- "buffer"
  } else {
    cat("  ✗ No se encontró archivo para:", especie_actual, "\n")
    next
  }

  # 3. Bloque TRY-CATCH para proteger el proceso pesado
  resultado <- tryCatch({

    raster1 <- rast(archivo_usar)

    # Extracción
    pnn_values <- terra::extract(x=raster1, y=pnn_shp, ID=TRUE)

    pnn_name <- data.frame(
      ID = 1:nrow(pnn_shp),
      ap_nombre_id = pnn_shp$ap_nombre_id
    )

    pnn_values_names <- merge(pnn_values, pnn_name, by = "ID")
    colnames(pnn_values_names)[2] <- "valor_binario"

    pnn_presence <- pnn_values_names %>%
      group_by(ap_nombre_id) %>%
      summarise(
        max_value = max(valor_binario, na.rm = TRUE),
        its_present = any(valor_binario == 1, na.rm = TRUE)
      ) %>%
      filter(its_present == TRUE)

    if(nrow(pnn_presence) > 0) {
      species_pnn_df <- data.frame(
        PNN = pnn_presence$ap_nombre_id,
        Especie = especie_actual,
        Max_Value = pnn_presence$max_value,
        Tipo_Archivo = tipo_archivo
      )
      species_pnn_list[[i]] <- species_pnn_df
    }

    "Éxito"

  }, error = function(e) {
    cat("  ⚠ ERROR en especie:", especie_actual, "\n")
    cat("  Mensaje:", e$message, "\n")
    return(list(status = "Error", msg = e$message))
  })
}

# --- Al final del loop ---
cat("\n--- RESUMEN FINAL ---\n")
cat("Especies procesadas con éxito:", length(species_pnn_list), "\n")

all_species_pnn <- do.call(rbind, species_pnn_list)

pnn_names <- unique(all_species_pnn$PNN)

###############################################
# Matriz de especies potenciales
###############################################
library(dplyr)
library(tidyr)

# 1. Preparar los datos y crear la matriz de presencia
combined_matrix <- all_species_pnn %>%
  dplyr::select(Especie, PNN) %>%
  mutate(presencia = 1) %>%
  distinct() %>%
  pivot_wider(
    names_from = PNN,
    values_from = presencia,
    values_fill = 0
  ) %>%
  arrange(Especie)

# 2. Guardar el archivo único
combined_matrix2 <- as.data.frame(combined_matrix)
colnames(combined_matrix2) <- iconv(colnames(combined_matrix2), from = "UTF-8", to = "UTF-8")
rownames(combined_matrix2) <- combined_matrix2$Especie
combined_matrix2 <- combined_matrix2[, -1]  # Remover columna de Especie


###############################################
# Fusionar con matriz efectiva: si una especie tiene
# intersección real (efectiva) en un área protegida,
# esa combinación también debe quedar en 1 en la matriz potencial
###############################################

matriz_efectiva <- read.csv("./data/maxent/AP_especies/matriz_effective_ap.csv",
                            row.names = 1, check.names = FALSE, encoding = "UTF-8")

# Unir el universo completo de especies (filas) y áreas (columnas) de ambas matrices
todas_especies <- union(rownames(combined_matrix2), rownames(matriz_efectiva))
todas_areas    <- union(colnames(combined_matrix2), colnames(matriz_efectiva))

# Crear matrices "expandidas" con el mismo set de filas/columnas, rellenando con 0
expandir_matriz <- function(mat, especies, areas) {
  mat_exp <- matrix(0, nrow = length(especies), ncol = length(areas),
                    dimnames = list(especies, areas))
  filas_comunes <- intersect(rownames(mat), especies)
  cols_comunes  <- intersect(colnames(mat), areas)
  mat_exp[filas_comunes, cols_comunes] <- as.matrix(mat[filas_comunes, cols_comunes])
  return(mat_exp)
}

potencial_exp <- expandir_matriz(combined_matrix2, todas_especies, todas_areas)
efectiva_exp  <- expandir_matriz(matriz_efectiva, todas_especies, todas_areas)

# Unión (OR): si hay 1 en efectiva o en potencial, queda 1
matriz_union <- pmax(potencial_exp, efectiva_exp)

combined_matrix2 <- as.data.frame(matriz_union)
combined_matrix2 <- combined_matrix2[order(rownames(combined_matrix2)), , drop = FALSE]

###############################################
# Limpiar encoding de nombres ANTES de comparar ap_id
# (debe ir primero: extraer_ap_id() necesita texto ya
# reparado, o truena con bytes crudos inválidos)
###############################################

limpiar_utf8 <- function(x) {
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  Encoding(x) <- "UTF-8"
  return(x)
}

rownames(combined_matrix2) <- limpiar_utf8(rownames(combined_matrix2))
colnames(combined_matrix2) <- limpiar_utf8(colnames(combined_matrix2))


###############################################
# === FIX DE RAÍZ: Fusionar columnas que representan
# la MISMA área protegida (mismo ap_id) pero que quedaron como
# texto distinto por corrupción de encoding
###############################################

extraer_ap_id <- function(nombres) {
  sub(".*\\((\\d+)\\)\\s*$", "\\1", nombres)
}

fusionar_columnas_duplicadas_por_ap_id <- function(matriz) {
  ap_ids <- extraer_ap_id(colnames(matriz))

  if (any(duplicated(ap_ids))) {
    cat("  -> Se encontraron", sum(duplicated(ap_ids)),
        "columnas duplicadas por ap_id (mismo área, texto distinto). Fusionando...\n")

    ap_ids_unicos <- unique(ap_ids)

    matriz_fusionada <- sapply(ap_ids_unicos, function(id) {
      cols_mismo_id <- which(ap_ids == id)
      if (length(cols_mismo_id) > 1) {
        apply(matriz[, cols_mismo_id, drop = FALSE], 1, max, na.rm = TRUE)
      } else {
        matriz[, cols_mismo_id]
      }
    })

    nombres_finales <- sapply(ap_ids_unicos, function(id) {
      cols_mismo_id <- which(ap_ids == id)
      nombres_candidatos <- colnames(matriz)[cols_mismo_id]
      limpios <- nombres_candidatos[!grepl("<U\\+|<[0-9a-f]{2}>", nombres_candidatos)]
      if (length(limpios) > 0) limpios[1] else nombres_candidatos[1]
    })

    filas_originales <- rownames(matriz)
    matriz <- as.data.frame(matriz_fusionada)
    rownames(matriz) <- filas_originales
    colnames(matriz) <- nombres_finales
  } else {
    cat("  -> No se encontraron columnas duplicadas por ap_id.\n")
  }

  return(matriz)
}

cat("\nRevisando columnas duplicadas por ap_id en la matriz potencial...\n")
cat("Columnas ANTES de fusionar:", ncol(combined_matrix2), "\n")
combined_matrix2 <- fusionar_columnas_duplicadas_por_ap_id(combined_matrix2)
cat("Columnas DESPUÉS de fusionar:", ncol(combined_matrix2), "\n")

# === Verificación de seguridad: confirmar que ya no queden duplicados por ap_id ===
ap_ids_check <- extraer_ap_id(colnames(combined_matrix2))
if (any(duplicated(ap_ids_check))) {
  warning("¡Atención! Aún quedan columnas duplicadas por ap_id tras el fix. Revisar manualmente.")
} else {
  cat("Verificación OK: no quedan columnas duplicadas por ap_id.\n")
}


write.csv(combined_matrix2, file="./data/maxent/AP_especies/matriz_potencial_ap_relax.csv", fileEncoding = "UTF-8")

cat("Archivo de matriz completa guardado en:./data/maxent/AP_especies/matriz_potencial_ap_relax.csv \n")

# 3. Resumen por especies
species_summary <- data.frame(
  species = rownames(combined_matrix2),
  total_areas_occupied = rowSums(combined_matrix2),
  percentage_areas = round(rowSums(combined_matrix2) / ncol(combined_matrix2) * 100, 2)
)

print("Especies con más áreas protegidas ocupadas:")
print(head(species_summary[order(-species_summary$total_areas_occupied), ], 10))

# 4. Resumen por áreas protegidas
areas_summary <- data.frame(
  area_protegida = colnames(combined_matrix2),
  total_species = colSums(combined_matrix2),
  percentage_species = round(colSums(combined_matrix2) / nrow(combined_matrix2) * 100, 2)
)

print("Áreas protegidas con más especies:")
print(head(areas_summary[order(-areas_summary$total_species), ], 10))

# 5. Guardar resultados
print("Guardando resultados...")

write.csv(species_summary, "data/maxent/AP_especies/species_summary_potential_relax.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(areas_summary, "data/maxent/AP_especies/protected_areas_summary_potential_relax.csv", row.names = FALSE, fileEncoding = "UTF-8")
