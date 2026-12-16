########################################################
#AQUI VOY A SACAR EL LISTADO DE ESPECIE REALMENTE ENCONTRADAS EN CADA PARQUE
#########################################################

library(readr)
library(dplyr)
library(terra)
library(tidyr)

setwd("/local/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

rawdata <- read_csv("data/beedata-full_22dic.csv",
                    quote = "\"",
                    show_col_types = FALSE)



data <- rawdata%>%
  filter(!is.na(species) & species != "" &
           !is.na(decimalLatitude) & decimalLatitude != "" &
           !is.na(decimalLongitude) & decimalLongitude != "")%>%select(species, decimalLatitude, decimalLongitude )%>%
  filter(decimalLongitude > -83 & decimalLongitude < -66,
         decimalLatitude > -5 & decimalLatitude < 14)

options(encoding = "UTF-8")
Sys.setlocale("LC_ALL", "Spanish")

areas_cons<-terra::vect("data/COLOMBIA/areas_cons/runap.shp")
#pnn_shp<-areas_cons[areas_cons$ap_categor == "Parque Nacional Natural"]
#pnn_shp<-areas_cons[areas_cons$ap_categor != "Parque Nacional Natural"]
pnn_shp<-areas_cons

# Crear la nueva columna ap_nombre_id en el shapefile con la estructura ap_nombre (ap_id)
pnn_shp$ap_nombre_id <- paste0(pnn_shp$ap_nombre, " (", pnn_shp$ap_id, ")")


colombia_shp <- vect("./data/COLOMBIA/COLOMBIA.shp") %>%
  project("EPSG:4326")
# Crear buffer de Colombia para incluir áreas cercanas (para el buffer de 100 km)
colombia_buffered <- buffer(colombia_shp, width = 1.5)  # 1.5 grados ≈ 165 km


pnn_shp <- terra::makeValid(pnn_shp)

# 1. Convertir los datos de especies a objeto espacial
print("Convirtiendo datos a objeto espacial...")
crs_proj <- crs(pnn_shp)  # Usar el mismo CRS del shapefile



species_spatial <- vect(data,
                        geom = c("decimalLongitude", "decimalLatitude"),
                        crs = "EPSG:4326")
species_spatial <- terra::makeValid(species_spatial)


# Proyectar al mismo CRS si es necesario
if (crs(species_spatial) != crs(pnn_shp)) {
  species_spatial <- project(species_spatial, crs_proj)
}

# 2. Hacer la intersección espacial
print("Realizando intersección espacial...")
intersection_result <- terra::intersect(species_spatial, pnn_shp)

print(paste("Total de registros que intersectan áreas protegidas:", nrow(intersection_result)))

# 3. Crear la matriz de presencia/ausencia
print("Creando matriz de presencia/ausencia...")

# Obtener lista única de especies y áreas protegidas
all_species <- unique(data$species)
all_protected_areas <- unique(pnn_shp$ap_nombre_id)

print(paste("Total especies:", length(all_species)))
print(paste("Total áreas protegidas:", length(all_protected_areas)))

# Crear dataframe con las intersecciones
if (nrow(intersection_result) > 0) {
  intersections_df <- as.data.frame(intersection_result)[, c("species", "ap_nombre_id")]
  
  # Crear combinaciones únicas de especie-área protegida
  presence_combinations <- intersections_df %>%
    distinct(species, ap_nombre_id) %>%
    mutate(presence = 1)
  
} else {
  # Si no hay intersecciones, crear dataframe vacío
  presence_combinations <- data.frame(
    species = character(0),
    ap_nombre_id = character(0),
    presence = numeric(0)
  )
}

# 4. Crear la matriz completa con todos los 0s
print("Construyendo matriz completa...")

# Crear todas las combinaciones posibles
full_combinations <- expand.grid(
  species = all_species,
  ap_nombre_id = all_protected_areas,
  stringsAsFactors = FALSE
) %>%
  left_join(presence_combinations, by = c("species", "ap_nombre_id")) %>%
  mutate(presence = ifelse(is.na(presence), 0, presence))

# 5. Convertir a matriz wide (especies en filas, áreas protegidas en columnas)
species_areas_matrix <- full_combinations %>%
  pivot_wider(names_from = ap_nombre_id,
              values_from = presence,
              values_fill = 0)

# 6. Convertir a matrix/dataframe final
final_matrix <- as.data.frame(species_areas_matrix)
colnames(final_matrix) <- iconv(colnames(final_matrix), from = "UTF-8", to = "UTF-8") ###linea experimental
rownames(final_matrix) <- final_matrix$species
final_matrix <- final_matrix[, -1]  # Remover columna de especies

write.csv(final_matrix, file="./data/maxent/AP_especies/matriz_effective_ap.csv", fileEncoding = "UTF-8")

# 7. Mostrar resumen
print("=== RESUMEN FINAL ===")
print(paste("Dimensiones de la matriz:", nrow(final_matrix), "especies x", ncol(final_matrix), "áreas protegidas"))
print(paste("Total de presencias (1s):", sum(final_matrix == 1)))
print(paste("Porcentaje de ocupación:", round(sum(final_matrix == 1) / (nrow(final_matrix) * ncol(final_matrix)) * 100, 2), "%"))

# 8. Mostrar las primeras filas y columnas
print("Primeras 5 especies y primeras 5 áreas protegidas:")
print(final_matrix[1:min(5, nrow(final_matrix)), 1:min(5, ncol(final_matrix))])

# 9. Resumen por especies (opcional)
species_summary <- data.frame(
  species = rownames(final_matrix),
  total_areas_occupied = rowSums(final_matrix),
  percentage_areas = round(rowSums(final_matrix) / ncol(final_matrix) * 100, 2)
)

print("Especies con más áreas protegidas ocupadas:")
print(head(species_summary[order(-species_summary$total_areas_occupied), ], 10))

# 10. Resumen por áreas protegidas (opcional)
areas_summary <- data.frame(
  area_protegida = colnames(final_matrix),
  total_species = colSums(final_matrix),
  percentage_species = round(colSums(final_matrix) / nrow(final_matrix) * 100, 2)
)

print("Áreas protegidas con más especies:")
print(head(areas_summary[order(-areas_summary$total_species), ], 10))

# 11. Guardar resultados
print("Guardando resultados...")

# Guardar matriz principal
write.csv(final_matrix, "./data/maxent/AP_especies/species_protected_areas_matrix_effective.csv", row.names = TRUE, fileEncoding = "UTF-8")

# Guardar resúmenes
write.csv(species_summary, "./data/maxent/AP_especies/species_summary_effective.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(areas_summary, "./data/maxent/AP_especies/protected_areas_summary_effective.csv", row.names = FALSE, fileEncoding = "UTF-8")



print("¡Proceso completado!")
print("Archivos generados:")
print("- species_protected_areas_matrix.csv (matriz principal)")
print("- species_summary.csv (resumen por especies)")
print("- protected_areas_summary.csv (resumen por áreas protegidas)")
if (nrow(intersection_result) > 0) {
  print("- species_areas_intersections_effective.csv (intersecciones detalladas)")
}