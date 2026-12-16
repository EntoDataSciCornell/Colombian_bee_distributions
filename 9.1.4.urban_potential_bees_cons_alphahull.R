
cat("\n#################CODIGO 9.1.4########################\n")

library("terra")
library("dplyr")
library("sf")
library("tidyr")

######### Script para abejas de áreas urbanas - Matrices Potenciales #########

setwd("/local/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

clean_occ_dir <- "data/maxent/output_just_ecoregions"
species_folders <- list.dirs(path = clean_occ_dir,
                             full.names = TRUE,
                             recursive = FALSE)

options(encoding = "UTF-8")
Sys.setlocale("LC_ALL", "Spanish")

areas_urb <- terra::vect("./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp")
urb_shp <- areas_urb

species_urb_list <- list()
especies_sin_archivo <- c() # <-- Registro inicializado

for(i in 1:length(species_folders)){
  sp_actual <- basename(species_folders[i])

  print(paste(i, sp_actual))

  # Buscar primero el archivo MCC_binary_cons
  archivo_cons <- file.path(species_folders[i],
                            paste0(sp_actual, "_MCC_binary_cons.tif"))
  archivo_alphahull <- file.path(species_folders[i],
                                 paste0(sp_actual, "_alphahull_ecoregions_binary.tif"))
  archivo_buffer <- file.path(species_folders[i],
                              paste0(sp_actual, "_buffer5km_ecoregions_binary.tif"))

  # Selección de archivo (Lógica de control)
  if(file.exists(archivo_cons)) {
    archivo_usar <- archivo_cons
    tipo_archivo <- "MCC_binary_cons"
  } else if(file.exists(archivo_alphahull)) {
    archivo_usar <- archivo_alphahull
    tipo_archivo <- "alphahull"
  } else if(file.exists(archivo_buffer)) {
    archivo_usar <- archivo_buffer
    tipo_archivo <- "buffer"
  } else {
    cat("  ✗ No se encontró archivo para:", sp_actual, "\n")
    especies_sin_archivo <- c(especies_sin_archivo, sp_actual) # <-- Guarda la especie sin mapa
    next
  }

  # Bloque de Control de Errores (tryCatch) para proteger el procesamiento
  tryCatch({
    raster1 <- rast(archivo_usar)

    urb_values <- terra::extract(x=raster1, y=urb_shp, ID=TRUE)

    # Creamos el dataframe de nombres manteniendo el ID_UNICO (con departamento)
    urb_name <- data.frame(
      ID = 1:nrow(urb_shp),
      ID_UNICO = urb_shp$ID_UNICO
    )

    # Unir por la columna ID
    urb_values_names <- merge(urb_values, urb_name, by = "ID")

    # Asegurar nombre de la columna del raster
    colnames(urb_values_names)[2] <- "valor_binario"

    # Agrupar por ID_UNICO y evaluar presencia
    urb_presence <- urb_values_names %>%
      group_by(ID_UNICO) %>%
      summarise(
        max_value = max(valor_binario, na.rm = TRUE),
        its_present = any(valor_binario == 1, na.rm = TRUE)
      ) %>%
      filter(its_present == TRUE)

    # Guardar en la lista si hay presencia
    if(nrow(urb_presence) > 0) {
      species_urb_df <- data.frame(
        URB = urb_presence$ID_UNICO,
        Especie = sp_actual,
        Max_Value = urb_presence$max_value,
        Tipo_Archivo = tipo_archivo
      )
      species_urb_list[[i]] <- species_urb_df
    }

  }, error = function(e) {
    # Captura el error en la especie individual y continúa con la siguiente sin romper el bucle
    cat("  ✗ Error procesando la especie:", sp_actual, "\nDetalle:", e$message, "\n")
  })
}

# Unir todos los dataframes generados
all_species_urb <- do.call(rbind, species_urb_list)
urb_names <- unique(all_species_urb$URB)

######################################################################
# Creación de la matriz de especies potenciales (Usando ID_UNICO)
######################################################################

# 1. Preparar los datos y crear la matriz de presencia
combined_matrix <- all_species_urb %>%
  dplyr::select(Especie, URB) %>%
  mutate(presencia = 1) %>%
  distinct() %>%
  pivot_wider(
    names_from = URB,
    values_from = presencia,
    values_fill = 0  # Rellena ausencias con 0
  ) %>%
  arrange(Especie)

# 2. Guardar el archivo único
combined_matrix2 <- as.data.frame(combined_matrix)
colnames(combined_matrix2) <- iconv(colnames(combined_matrix2), from = "UTF-8", to = "UTF-8")
rownames(combined_matrix2) <- combined_matrix2$Especie
combined_matrix2 <- combined_matrix2[, -1]  # Remover columna de Especie


###############################################
# === FIX DE ORDEN (NUEVO): limpiar encoding de
# ID_UNICO ANTES de fusionar/unir con la matriz
# efectiva. Si no se hace en este orden, dos columnas
# que representan la MISMA zona urbana pero con texto
# corrupto distinto (ej. tildes mal codificadas en el
# nombre del municipio) se tratan como columnas
# distintas durante el union()/intersect(), y la
# especie puede quedar "perdida" en la matriz final
# aunque sí tenga registro efectivo en esa zona.
###############################################

limpiar_utf8 <- function(x) {
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  Encoding(x) <- "UTF-8"
  return(x)
}

fusionar_columnas_duplicadas_texto <- function(matriz) {
  # Normaliza encoding primero
  nombres_limpios <- limpiar_utf8(colnames(matriz))

  if (any(duplicated(nombres_limpios))) {
    cat("  -> Se encontraron", sum(duplicated(nombres_limpios)),
        "columnas duplicadas por ID_UNICO tras limpiar encoding. Fusionando...\n")

    nombres_unicos <- unique(nombres_limpios)

    matriz_fusionada <- sapply(nombres_unicos, function(nombre) {
      cols_iguales <- which(nombres_limpios == nombre)
      if (length(cols_iguales) > 1) {
        apply(matriz[, cols_iguales, drop = FALSE], 1, max, na.rm = TRUE)
      } else {
        matriz[, cols_iguales]
      }
    })

    filas_originales <- rownames(matriz)
    matriz <- as.data.frame(matriz_fusionada)
    rownames(matriz) <- filas_originales
    colnames(matriz) <- nombres_unicos
  } else {
    colnames(matriz) <- nombres_limpios
    cat("  -> No se encontraron columnas duplicadas por ID_UNICO.\n")
  }

  rownames(matriz) <- limpiar_utf8(rownames(matriz))
  return(matriz)
}

cat("\nLimpiando y revisando duplicados en matriz potencial (urbana)...\n")
cat("Columnas ANTES:", ncol(combined_matrix2), "\n")
combined_matrix2 <- fusionar_columnas_duplicadas_texto(combined_matrix2)
cat("Columnas DESPUÉS:", ncol(combined_matrix2), "\n")


###############################################
# Fusionar con matriz efectiva: si una especie tiene
# intersección real (efectiva) en un área determinada,
# esa combinación también debe quedar en 1 en la matriz potencial
###############################################

matriz_efectiva <- read.csv("./data/maxent/URBAN_especies/matriz_effective_urban.csv",
                            row.names = 1, check.names = FALSE, encoding = "UTF-8")

# Aplicar la MISMA limpieza/fusión a la matriz efectiva, para que
# ambas lleguen a la unión ya con identificadores normalizados y comparables
cat("\nLimpiando y revisando duplicados en matriz efectiva (urbana)...\n")
cat("Columnas ANTES:", ncol(matriz_efectiva), "\n")
matriz_efectiva <- fusionar_columnas_duplicadas_texto(matriz_efectiva)
cat("Columnas DESPUÉS:", ncol(matriz_efectiva), "\n")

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

# Ya no hace falta limpiar_utf8 de nuevo aquí: todo llegó normalizado
# desde el paso de fusión previo a la unión.


###############################################
# === VERIFICACIÓN FINAL (NUEVO): confirmar que TODA
# combinación especie-área con presencia efectiva quedó
# también en 1 en la matriz potencial resultante ===
###############################################

especies_comunes_check <- intersect(rownames(matriz_efectiva), rownames(combined_matrix2))
areas_comunes_check    <- intersect(colnames(matriz_efectiva), colnames(combined_matrix2))

eff_check <- as.matrix(matriz_efectiva[especies_comunes_check, areas_comunes_check])
pot_check <- as.matrix(combined_matrix2[especies_comunes_check, areas_comunes_check])

inconsistencias_check <- (eff_check == 1) & (pot_check == 0)
total_inconsistencias <- sum(inconsistencias_check)

if (total_inconsistencias == 0) {
  cat("\n✓ VERIFICACIÓN OK: toda combinación especie-área efectiva está incluida en la matriz potencial.\n")
} else {
  cat("\n⚠ ATENCIÓN: se encontraron", total_inconsistencias,
      "combinaciones especie-área con presencia efectiva SIN respaldo en potencial.\n")
  idx_check <- which(inconsistencias_check, arr.ind = TRUE)
  ejemplos <- data.frame(
    especie = rownames(inconsistencias_check)[idx_check[, "row"]][1:min(10, nrow(idx_check))],
    area    = colnames(inconsistencias_check)[idx_check[, "col"]][1:min(10, nrow(idx_check))]
  )
  print(ejemplos)
}


###############################################
# Limpiar encoding de nombres antes de escribir
# (defensa adicional, por si el merge introdujo algo nuevo)
###############################################

rownames(combined_matrix2) <- limpiar_utf8(rownames(combined_matrix2))
colnames(combined_matrix2) <- limpiar_utf8(colnames(combined_matrix2))


# Crear directorio si no existe
output_dir <- "./data/maxent/URBAN_especies/"
if(!dir.exists(output_dir)) dir.create(output_dir)

write.csv(combined_matrix2, file=file.path(output_dir, "matriz_potencial_urban_cons.csv"), fileEncoding = "UTF-8")
cat("Archivo de matriz completa guardado en:", file.path(output_dir, "matriz_potencial_urban_cons.csv"), "\n")

# 3. Resumen por especies
species_summary <- data.frame(
  species = rownames(combined_matrix2),
  total_areas_occupied = rowSums(combined_matrix2),
  percentage_areas = round(rowSums(combined_matrix2) / ncol(combined_matrix2) * 100, 2)
)

print("Especies con más áreas urbanas ocupadas:")
print(head(species_summary[order(-species_summary$total_areas_occupied), ], 10))

# 4. Resumen por áreas urbanas
areas_summary <- data.frame(
  area_protegida = colnames(combined_matrix2),
  total_species = colSums(combined_matrix2),
  percentage_species = round(colSums(combined_matrix2) / nrow(combined_matrix2) * 100, 2)
)

print("Áreas urbanas con más especies:")
print(head(areas_summary[order(-areas_summary$total_species), ], 10))

# 5. Guardar resúmenes y lista de especies sin mapa
print("Guardando resultados...")
write.csv(species_summary, file.path(output_dir, "species_summary_potential_cons.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(areas_summary, file.path(output_dir, "urban_areas_summary_potential_cons.csv"), row.names = FALSE, fileEncoding = "UTF-8")

if(length(especies_sin_archivo) > 0) {
  write.csv(data.frame(especies = especies_sin_archivo),
            file.path(output_dir, "especies_sin_mapa_potencial.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  cat("Se guardó un reporte con", length(especies_sin_archivo), "especies sin archivos binarios en:", file.path(output_dir, "especies_sin_mapa_potencial.csv"), "\n")
}