library(leaflet)
library(sf)
library(terra)
library(dplyr)
library(htmltools)

# Leer las matrices
matriz_potential <- read.csv("./data/maxent/URBAN_especies/matriz_potencial_urban_cons.csv",
                             row.names = 1, check.names = FALSE)
matriz_effective <- read.csv("./data/maxent/URBAN_especies/matriz_effective_urban.csv",
                             row.names = 1, check.names = FALSE)

# Esto arregla los caracteres tipo \303\255 para que coincidan con el RUNAP
colnames(matriz_potential) <- iconv(colnames(matriz_potential), from = "UTF-8", to = "UTF-8")
colnames(matriz_effective) <- iconv(colnames(matriz_effective), from = "UTF-8", to = "UTF-8")


# Leer shapefile de áreas urbanas
areas_urb <- vect("./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp")
areas_urb_sf <- st_as_sf(areas_urb)

areas_urb_sf <- areas_urb_sf %>%
  mutate(
    ID_UNICO = iconv(ID_UNICO, from = "UTF-8", to = "UTF-8"))%>%
  st_transform(crs = 4326)

# 3. Limpiar también el Shapefile (urbanas) antes del join
areas_urb_sf$ID_UNICO <- iconv(areas_urb_sf$ID_UNICO, from = "UTF-8", to = "UTF-8")

# Asegurar CRS
areas_urb_sf <- st_transform(areas_urb_sf, crs = 4326)

# Calcular riqueza por área urbana
# Sumar columnas (cada columna es un área urbana)
riqueza_potential <- colSums(matriz_potential, na.rm = TRUE)
riqueza_effective <- colSums(matriz_effective, na.rm = TRUE)

# Crear dataframe con riqueza
# 1. Crear dataframes individuales para cada riqueza
df_pot <- data.frame(
  ID_UNICO = names(riqueza_potential),
  n_potential = as.numeric(riqueza_potential)
)

df_eff <- data.frame(
  ID_UNICO = names(riqueza_effective),
  n_effective = as.numeric(riqueza_effective)
)

# 2. Unirlos usando full_join (necesitas la librería dplyr)
riqueza_df <- full_join(df_pot, df_eff, by = "ID_UNICO")

# 3. Reemplazar los NA que surjan de áreas que no estaban en ambas matrices
riqueza_df$n_potential[is.na(riqueza_df$n_potential)] <- 0
riqueza_df$n_effective[is.na(riqueza_df$n_effective)] <- 0

# Función para obtener lista de especies por área urbana
get_species_list <- function(au_name, matriz, tipo) {
  if(au_name %in% colnames(matriz)) {
    especies <- rownames(matriz)[matriz[, au_name] == 1]
    if(length(especies) > 0) {
      return(data.frame(
        especie = especies,
        tipo = tipo,
        stringsAsFactors = FALSE
      ))
    }
  }
  return(NULL)
}

# Crear lista completa de especies por área urbana
especies_por_au <- list()

for(au in riqueza_df$ID_UNICO) {
  pot <- get_species_list(au, matriz_potential, "Potential")
  eff <- get_species_list(au, matriz_effective, "Effective")

  especies_por_au[[au]] <- rbind(pot, eff)
}

# Unir información de riqueza con el shapefile
# Necesitas identificar la columna en areas_urb_sf que contiene los nombres
# Asumiendo que se llama 'ID_UNICO' o similar - ajusta según tu shapefile
print(names(areas_urb_sf))  # Ver nombres de columnas disponibles

# Ajusta este nombre de columna según tu shapefile
nombre_columna_au <- "ID_UNICO"  # CAMBIA ESTO según tu shapefile

# 1. Unión de datos y limpieza de tildes
areas_urb_sf <- areas_urb_sf %>%
  left_join(riqueza_df, by = setNames("ID_UNICO", nombre_columna_au)) %>%
  mutate(
    ID_UNICO = iconv(ID_UNICO, from = "UTF-8", to = "UTF-8"),
    n_potential = coalesce(n_potential, 0),
    n_effective = coalesce(n_effective, 0)
  )

# 2. CALCULAR ÁREA Y ORDENAR (Paso crítico para que las pequeñas queden arriba)
# Convertimos a numérico para que el orden sea exacto y usamos desc()
# para que las filas de áreas GRANDES aparezcan primero en el objeto.
areas_urb_sf <- areas_urb_sf %>%
  mutate(superficie = as.numeric(st_area(.))) %>%
  arrange(desc(superficie))

# 3. Crear paleta de colores (después de ordenar)
pal <- colorNumeric(
  palette = c("white", "yellow", "orange", "red", "darkred"),
  domain = areas_urb_sf$n_potential,
  na.color = "transparent"
)

# Función para crear popup con información detallada
create_popup <- function(ID_UNICO_val, n_pot, n_eff) {

  # Obtener lista de especies
  especies_list <- especies_por_au[[ID_UNICO_val]]

  # Crear HTML para el popup
  html_content <- paste0(
    "<div style='max-width: 400px; max-height: 400px; overflow-y: auto;'>",
    "<h4 style='margin-bottom: 10px;'><b>", ID_UNICO_val, "</b></h4>",
    "<hr style='margin: 5px 0;'>",
    "<p style='margin: 5px 0; color: #FF6B6B;'><b>Especies Efectivas:</b> ", n_eff, "</p>",
    "<p style='margin: 5px 0; color: #4ECDC4;'><b>Especies Potenciales:</b> ", n_pot, "</p>",
    "<hr style='margin: 10px 0;'>"
  )

  if(!is.null(especies_list) && nrow(especies_list) > 0) {

    # Separar por tipo
    spp_eff <- especies_list[especies_list$tipo == "Effective", "especie"]
    spp_pot <- especies_list[especies_list$tipo == "Potential", "especie"]

    html_content <- paste0(html_content, "<div style='margin-top: 10px;'>")

    # Especies efectivas
    if(length(spp_eff) > 0) {
      html_content <- paste0(
        html_content,
        "<p style='margin: 5px 0; font-weight: bold; color: #FF6B6B;'>Efectivas:</p>",
        "<ul style='margin: 5px 0; padding-left: 20px; font-size: 11px;'>"
      )
      for(sp in spp_eff) {
        html_content <- paste0(html_content, "<li><i>", sp, "</i></li>")
      }
      html_content <- paste0(html_content, "</ul>")
    }

    # Especies potenciales
    if(length(spp_pot) > 0) {
      html_content <- paste0(
        html_content,
        "<p style='margin: 5px 0; font-weight: bold; color: #4ECDC4;'>Potenciales:</p>",
        "<ul style='margin: 5px 0; padding-left: 20px; font-size: 11px;'>"
      )
      for(sp in spp_pot) {
        html_content <- paste0(html_content, "<li><i>", sp, "</i></li>")
      }
      html_content <- paste0(html_content, "</ul>")
    }

    html_content <- paste0(html_content, "</div>")
  } else {
    html_content <- paste0(html_content, "<p><i>No hay especies registradas</i></p>")
  }

  html_content <- paste0(html_content, "</div>")

  return(HTML(html_content))
}


# Reordenar por área para que las pequeñas queden arriba
areas_urb_sf <- areas_urb_sf %>%
  mutate(superficie = st_area(.)) %>%
  arrange(desc(superficie))



mapa_leaflet <- leaflet(areas_urb_sf) %>%
  addProviderTiles(providers$Esri.WorldImagery, group = "Sat\u00e9lite") %>%
  addProviderTiles(providers$OpenStreetMap, group = "OpenStreetMap") %>%

  addPolygons(
    data = areas_urb_sf, # Forzamos el uso del objeto ordenado
    fillColor = ~pal(n_potential),
    fillOpacity = 0.6,
    color = "black",      # Cambia a blanco para ver mejor el límite de las pequeñas
    weight = 0.5,
    opacity = 1,
    smoothFactor = 0.5,   # Ayuda a que los polígonos pequeños no se deformen
    highlightOptions = highlightOptions(
      weight = 3,
      color = "white",
      bringToFront = TRUE # Esto hace que la pequeña "salte" al frente al pasar el mouse
    ),
    popup = ~lapply(1:nrow(areas_urb_sf), function(i) {
      create_popup(
        areas_urb_sf$ID_UNICO[i],
        areas_urb_sf$n_potential[i],
        areas_urb_sf$n_effective[i]
      )
    }),
    label = ~paste0(ID_UNICO)
  ) %>%

  addLayersControl(
    baseGroups = c("Sat\u00e9lite", "OpenStreetMap"), # "Claro" eliminado
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  addLegend(pal = pal, values = ~n_potential, title = "Riqueza Potencial") %>%
  addScaleBar(position = "bottomleft") %>%
  addMiniMap(tiles = providers$OpenStreetMap, toggleDisplay = TRUE)
# Mostrar el mapa
#mapa_leaflet

# Guardar el mapa como HTML

# Definir la ruta exacta hacia la versión más reciente en BioHPC
Sys.setenv(RSTUDIO_PANDOC = "/programs/pandoc-3.6.3/bin")

# Verificar que R ahora sí lo detecta (debería devolver la ruta, no NULL)
rmarkdown::find_pandoc()

library(htmlwidgets)
saveWidget(mapa_leaflet,
           file = "./data/maxent/URBAN_especies/mapa_leaflet/mapa_areas_urbanas_especies.html",
           selfcontained = TRUE)

cat("\n✓ Mapa interactivo guardado en: ./data/maxent/URBAN_especies/mapa_leaflet/mapa_areas_urbanas_especies.html\n")

# Estadísticas generales
cat("\n=== ESTADÍSTICAS GENERALES ===\n")
cat("Total de áreas urbanas:", nrow(areas_urb_sf), "\n")
cat("Áreas pot con al menos 1 especie:", sum(areas_urb_sf$n_potential > 0), "\n")
cat("Áreas eff con al menos 1 especie:", sum(areas_urb_sf$n_effective> 0), "\n")
cat("Riqueza máxima pot:", max(areas_urb_sf$n_potential, na.rm = TRUE), "especies\n")
cat("Riqueza máxima eff:", max(areas_urb_sf$n_effective, na.rm = TRUE), "especies\n")
cat("Total especies efectivas:", sum(areas_urb_sf$n_effective, na.rm = TRUE), "\n")
cat("Total especies potenciales:", sum(areas_urb_sf$n_potential, na.rm = TRUE), "\n")