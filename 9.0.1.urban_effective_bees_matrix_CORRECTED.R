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
           !is.na(decimalLongitude) & decimalLongitude != "")%>%dplyr::select(species, decimalLatitude, decimalLongitude )%>%
  filter(decimalLongitude > -83 & decimalLongitude < -66,
          decimalLatitude > -5 & decimalLatitude < 14)

options(encoding = "UTF-8")
Sys.setlocale("LC_ALL", "Spanish")

areas_urb<-terra::vect("./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp")
urb_shp<-areas_urb


colombia_shp <- vect("./data/COLOMBIA/COLOMBIA.shp") %>%
  project("EPSG:4326")
# Crear buffer de Colombia para incluir áreas cercanas (para el buffer de 100 km)
colombia_buffered <- buffer(colombia_shp, width = 1.5)  # 1.5 grados ≈ 165 km

# 1. Convertir los datos de especies a objeto espacial
print("Convirtiendo datos a objeto espacial...")
crs_proj <- crs(urb_shp)  # Usar el mismo CRS del shapefile

species_spatial <- vect(data,
                        geom = c("decimalLongitude", "decimalLatitude"),
                        crs = "EPSG:4326")

urb_shp <- terra::makeValid(urb_shp)
species_spatial <- terra::makeValid(species_spatial)
# Proyectar al mismo CRS si es necesario
if (crs(species_spatial) != crs(urb_shp)) {
  species_spatial <- project(species_spatial, crs_proj)
}

# 2. Hacer la intersección espacial
print("Realizando intersección espacial...")
intersection_result <- terra::intersect(species_spatial, urb_shp)

print(paste("Total de registros que intersectan áreas urbanas:", nrow(intersection_result)))

# 3. Crear la matriz de presencia/ausencia
print("Creando matriz de presencia/ausencia...")

# Obtener lista única de especies y áreas urbanas
all_species <- unique(data$species)
all_urban_areas <- sort(unique(urb_shp$ID_UNICO))

print(paste("Total especies:", length(all_species)))
print(paste("Total áreas urbanas:", length(all_urban_areas)))

# Crear dataframe con las intersecciones
if (nrow(intersection_result) > 0) {
  intersections_df <- as.data.frame(intersection_result)[, c("species", "ID_UNICO")]

  # Crear combinaciones únicas de especie-área urbana
  presence_combinations <- intersections_df %>%
    distinct(species, ID_UNICO) %>%
    mutate(presence = 1)

} else {
  # Si no hay intersecciones, crear dataframe vacío
  presence_combinations <- data.frame(
    species = character(0),
    ID_UNICO = character(0),
    presence = numeric(0)
  )
}

# 4. Crear la matriz completa con todos los 0s
print("Construyendo matriz completa...")

# Crear todas las combinaciones posibles
full_combinations <- expand.grid(
  species = all_species,
  ID_UNICO = all_urban_areas,
  stringsAsFactors = FALSE
) %>%
  left_join(presence_combinations, by = c("species", "ID_UNICO")) %>%
  mutate(presence = ifelse(is.na(presence), 0, presence))

# 5. Convertir a matriz wide (especies en filas, áreas protegidas en columnas)
species_areas_matrix <- full_combinations %>%
  pivot_wider(names_from = ID_UNICO,
              values_from = presence,
              values_fill = 0)

# 6. Convertir a matrix/dataframe final
final_matrix <- as.data.frame(species_areas_matrix)
colnames(final_matrix) <- iconv(colnames(final_matrix), from = "UTF-8", to = "UTF-8") ###linea experimental
rownames(final_matrix) <- final_matrix$species
final_matrix <- final_matrix[, -1]  # Remover columna de especies

write.csv(final_matrix, file="./data/maxent/URBAN_especies/matriz_effective_urban.csv", fileEncoding = "UTF-8")

# 7. Mostrar resumen
print("=== RESUMEN FINAL ===")
print(paste("Dimensiones de la matriz:", nrow(final_matrix), "especies x", ncol(final_matrix), "áreas urbanas"))
print(paste("Total de presencias (1s):", sum(final_matrix == 1)))
print(paste("Porcentaje de ocupación:", round(sum(final_matrix == 1) / (nrow(final_matrix) * ncol(final_matrix)) * 100, 2), "%"))

# 8. Mostrar las primeras filas y columnas
print("Primeras 5 especies y primeras 5 áreas urbanas:")
print(final_matrix[1:min(5, nrow(final_matrix)), 1:min(5, ncol(final_matrix))])

# 9. Resumen por especies (opcional)
species_summary <- data.frame(
  species = rownames(final_matrix),
  total_areas_occupied = rowSums(final_matrix),
  percentage_areas = round(rowSums(final_matrix) / ncol(final_matrix) * 100, 2)
)

print("Especies con más áreas urbanas ocupadas:")
print(head(species_summary[order(-species_summary$total_areas_occupied), ], 10))

# 10. Resumen por áreas protegidas (opcional)
areas_summary <- data.frame(
  area_protegida = colnames(final_matrix),
  total_species = colSums(final_matrix),
  percentage_species = round(colSums(final_matrix) / nrow(final_matrix) * 100, 2)
)

print("Áreas urbanas con más especies:")
print(head(areas_summary[order(-areas_summary$total_species), ], 10))

# 11. Guardar resultados
print("Guardando resultados...")


# Guardar resúmenes
write.csv(species_summary, "./data/maxent/URBAN_especies/species_summary_effective.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(areas_summary, "./data/maxent/URBAN_especies/urban_areas_summary_effective.csv", row.names = FALSE, fileEncoding = "UTF-8")



print("¡Proceso completado!")
print("Archivos generados:")
print("- species_protected_areas_matrix.csv (matriz principal)")
print("- species_summary.csv (resumen por especies)")
print("- protected_areas_summary.csv (resumen por áreas protegidas)")
if (nrow(intersection_result) > 0) {
  print("- species_areas_intersections_effective.csv (intersecciones detalladas)")
}


