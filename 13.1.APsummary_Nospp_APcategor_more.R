cat("\n################# CODIGO 13.1 ########################\n")


#########################################################################
# SCRIPT INDEPENDIENTE: ANÁLISIS DE RIQUEZA POR AP, CATEGORÍA Y DEPTO
#########################################################################

# 1. Cargar librerías necesarias
library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(terra)

# 2. Cargar los insumos
# Matriz base (Filas: Especies, Columnas: Áreas Protegidas en formato "ap_nombre (ap_id)")
matriz_path <- "./data/maxent/AP_especies/matriz_potencial_ap_cons.csv"
matriz<- read.csv(matriz_path, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8")

# Capa de Áreas Protegidas (RUNAP)
runap_shp <- st_read("data/COLOMBIA/areas_cons/runap.shp")

# Capa de Departamentos (para el listado 3)
depto_shp <- st_read("data/COLOMBIA/mpio/MGN_ADM_MPIO_GRAFICO.shp")

# # === CORRECCIÓN CLAVE 1: Crear ap_nombre_id en el shapefile original ===
 runap_shp$ap_nombre_id <- paste0(runap_shp$ap_nombre, " (", runap_shp$ap_id, ")")

# 3. LIMPIEZA CRÍTICA: Corregir geometrías inválidas
cat("Limpiando geometrías... esto puede tardar un momento.\n")
runap_shp <- st_make_valid(runap_shp)
depto_shp <- st_make_valid(depto_shp)



###############################################################################################
###############################################
# Reparar columnas duplicadas conceptualmente por
# corrupción de encoding (mismo ap_id, texto distinto)
###############################################

# Extraer el ap_id (número entre paréntesis al final) de cada nombre de columna
extraer_ap_id <- function(nombres) {
  sub(".*\\((\\d+)\\)\\s*$", "\\1", nombres)
}

ap_ids <- extraer_ap_id(colnames(matriz))

if (any(duplicated(ap_ids))) {
  cat("Se encontraron", sum(duplicated(ap_ids)), "columnas duplicadas por ap_id. Fusionando...\n")

  ap_ids_unicos <- unique(ap_ids)

  matriz_fusionada <- sapply(ap_ids_unicos, function(id) {
    cols_mismo_id <- which(ap_ids == id)
    if (length(cols_mismo_id) > 1) {
      # OR entre columnas del mismo ap_id: si alguna tiene 1, queda 1
      apply(matriz[, cols_mismo_id, drop = FALSE], 1, max, na.rm = TRUE)
    } else {
      matriz[, cols_mismo_id]
    }
  })

  # Para el nombre final de cada columna fusionada, preferir la versión SIN "<U+"
  nombres_finales <- sapply(ap_ids_unicos, function(id) {
    cols_mismo_id <- which(ap_ids == id)
    nombres_candidatos <- colnames(matriz)[cols_mismo_id]
    limpios <- nombres_candidatos[!grepl("<U\\+", nombres_candidatos)]
    if (length(limpios) > 0) limpios[1] else nombres_candidatos[1]
  })

  matriz <- as.data.frame(matriz_fusionada)
  colnames(matriz) <- nombres_finales

  cat("Columnas después de fusionar:", ncol(matriz), "\n")
} else {
  cat("No se encontraron columnas duplicadas por ap_id.\n")
}



# Transformar matriz a formato "Largo" (Tidy) usando la nueva clave ap_nombre_id
matriz_long <- matriz %>%
  mutate(Especie = rownames(.)) %>%
  pivot_longer(cols = -Especie, names_to = "ap_nombre_id", values_to = "presencia") %>%
  filter(presencia == 1)


# =========================================================================
# TAREA 1: NÚMERO DE ESPECIES POR ÁREA PROTEGIDA
# =========================================================================
listado_ap <- matriz_long %>%
  group_by(ap_nombre_id) %>%
  summarise(Numero_Especies = n_distinct(Especie)) %>%
  arrange(desc(Numero_Especies))

write.csv(listado_ap, "./data/maxent/AP_especies/listado_1_especies_por_AP.csv", row.names = FALSE)

# 2. Calcular riqueza directamente de la matriz
riqueza_ap <- data.frame(
  ap_nombre_id = colnames(matriz),
  Numero_Especies = colSums(matriz)
)

# 3. Extraer información del RUNAP usando ap_nombre_id
info_completa_runap <- runap_shp %>%
  st_drop_geometry() %>%
  distinct(ap_nombre_id, .keep_all = TRUE)

# 4. UNIR: Pegar la información por ap_nombre_id
listado_1_completo <- riqueza_ap %>%
  left_join(info_completa_runap, by = "ap_nombre_id") %>%
  arrange(desc(Numero_Especies))

# 5. Guardar el resultado
write.csv(listado_1_completo, "./data/maxent/AP_especies/listado_1_especies_por_AP_FULL_INFO.csv",
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\nTarea 1 finalizada.\n")


# =========================================================================
# TAREA 2: NÚMERO DE ESPECIES POR CATEGORÍA DE ÁREA PROTEGIDA
# =========================================================================
# Extraer categorías usando ap_nombre_id para evitar duplicados
categorias_info <- runap_shp %>%
  as.data.frame() %>%
  dplyr::select(ap_nombre_id, ap_categor) %>%
  distinct()

listado_categoria <- matriz_long %>%
  left_join(categorias_info, by = "ap_nombre_id") %>%
  group_by(ap_categor) %>%
  summarise(Especies_Unicas = n_distinct(Especie)) %>%
  arrange(desc(Especies_Unicas))

write.csv(listado_categoria, "./data/maxent/AP_especies/listado_2_especies_por_categoria.csv", row.names = FALSE)


# =========================================================================
# TAREA 3: RIQUEZA POR DEPTO (DENTRO DE APs Y LÍMITES DPTALES)
# =========================================================================
cat("\nCalculando intersecciones geográficas para Tarea 3...\n")
sf_use_s2(FALSE)

# Intersección de polígonos
ap_cortadas_por_depto <- st_intersection(runap_shp, depto_shp) %>%
  filter(!st_is_empty(.)) %>%
  st_collection_extract("POLYGON") %>%
  select(ap_nombre_id, dpto_cnmbr)

cat("Convirtiendo a SpatVector...\n")
tajadas_vect <- terra::vect(ap_cortadas_por_depto)

# 4. Loop de Procesamiento por Especie
especies_por_depto_list <- list()

clean_occ_dir <- "data/maxent/output_just_ecoregions"
carpetas_especies <- list.dirs(path = clean_occ_dir,
                               full.names = TRUE,
                               recursive = FALSE)

# === CORRECCIÓN CLAVE 2: Reproyectar vector al CRS del primer raster fuera del loop ===
primer_raster_path <- NULL
for(folder in carpetas_especies) {
  esp_name <- basename(folder)
  test_f <- file.path(folder, paste0(esp_name, "_MCC_binary_cons.tif"))
  if(file.exists(test_f)) { primer_raster_path <- test_f; break }
}

if(!is.null(primer_raster_path)) {
  r_ref <- terra::rast(primer_raster_path)
  tajadas_vect <- terra::project(tajadas_vect, terra::crs(r_ref))
}


for(i in 1:length(carpetas_especies)){
  especie_actual <- basename(carpetas_especies[i])
  print(paste("Procesando", i, ":", especie_actual))

  archivo_cons <- file.path(carpetas_especies[i], paste0(especie_actual, "_MCC_binary_cons.tif"))
  archivo_alphahull <- file.path(carpetas_especies[i], paste0(especie_actual, "_alphahull_ecoregions_binary.tif"))
  archivo_buffer <- file.path(carpetas_especies[i], paste0(especie_actual, "_buffer5km_ecoregions_binary.tif"))

  if(file.exists(archivo_cons)) {
    archivo_usar <- archivo_cons
  } else if(file.exists(archivo_alphahull)) {
    archivo_usar <- archivo_alphahull
  } else if(file.exists(archivo_buffer)) {
    archivo_usar <- archivo_buffer
  } else {
    next
  }

  resultado <- tryCatch({
    r <- terra::rast(archivo_usar)

    # Extracción
    ext <- terra::extract(r, tajadas_vect, ID = TRUE)

    # Identificar presencias
    ids_con_presencia <- unique(ext$ID[ext[[2]] == 1 & !is.na(ext[[2]])])

    if(length(ids_con_presencia) > 0) {
      deptos_encontrados <- as.data.frame(tajadas_vect)[ids_con_presencia, "dpto_cnmbr"]

      res_df <- data.frame(
        dpto_cnmbr = deptos_encontrados,
        Especie = especie_actual
      ) %>%
        dplyr::distinct()

      res_df <- res_df[!is.na(res_df$dpto_cnmbr), ]

      if(nrow(res_df) > 0) res_df else NULL

    } else {
      NULL
    }

  }, error = function(e) {
    message(paste("Error en especie", especie_actual, ":", e$message))
    NULL
  })

  if(!is.null(resultado)) {
    especies_por_depto_list[[i]] <- resultado
  }

  if(i %% 10 == 0) cat("Procesadas", i, "especies...\n")
}

# 5. Consolidar y Guardar
cat("Finalizando reporte...\n")
resultado_final_depto <- bind_rows(especies_por_depto_list) %>%
  group_by(dpto_cnmbr) %>%
  summarise(Numero_Especies = n_distinct(Especie)) %>%
  arrange(desc(Numero_Especies))

write.csv(resultado_final_depto, "./data/maxent/AP_especies/listado_3_estricto_depto_APs.csv", row.names = FALSE)

cat("\n¡Proceso finalizado exitosamente!\n")