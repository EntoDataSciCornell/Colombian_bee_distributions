library(leaflet)
library(sf)
library(terra)
library(dplyr)
library(htmltools)
library(htmlwidgets)

# --- FUNCIÓN DE NORMALIZACIÓN (Elimina tildes, mayúsculas y limpia espacios) ---
clean_text <- function(x) {
  if (is.null(x)) return(NULL)
  x <- toupper(as.character(x))
  # Reemplazar acentos españoles comunes de forma segura
  x <- chartr("ÁÉÍÓÚÑÜ", "AEIOUNU", x)
  # Limpiar múltiples espacios seguidos y recortar extremos
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  return(x)
}

# 1. Leer las matrices con encoding explícito
matriz_potential <- read.csv("./data/maxent/URBAN_especies/matriz_potencial_urban_cons.csv",
                             row.names = 1, check.names = FALSE, fileEncoding = "UTF-8")
matriz_effective <- read.csv("./data/maxent/URBAN_especies/matriz_effective_urban.csv",
                             row.names = 1, check.names = FALSE, fileEncoding = "UTF-8")

# --- DIAGNÓSTICO DE COLUMNAS EN CONSOLA ---
pot_cols <- colnames(matriz_potential)
eff_cols <- colnames(matriz_effective)
has_dept_pot <- any(grepl("\\(", pot_cols))
has_dept_eff <- any(grepl("\\(", eff_cols))

cat("\n=== DIAGNÓSTICO DE COLUMNAS ===")
cat("\n¿Matriz potencial tiene depto (paréntesis)?:", has_dept_pot)
cat("\n¿Matriz efectiva tiene depto (paréntesis)?:", has_dept_eff)
if(!has_dept_eff && has_dept_pot) {
  cat("\n\n⚠️  ADVERTENCIA CRÍTICA: Tu matriz efectiva NO tiene departamentos en las columnas.")
  cat("\n   Esto significa que se generó con un código antiguo. Aunque este script intentará unirlas,")
  cat("\n   se recomienda volver a correr la matriz efectiva con el 'Código 1 unificado' corregido.\n\n")
} else {
  cat("\n✓ Ambas matrices parecen estar alineadas estructuralmente.\n\n")
}

# 2. Leer shapefile de áreas urbanas
areas_urb <- vect("./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp")
areas_urb_sf <- st_as_sf(areas_urb)
areas_urb_sf <- st_transform(areas_urb_sf, crs = 4326)

# --- CREAR COLUMNAS DE UNIÓN NORMALIZADAS ---
colnames(matriz_potential) <- clean_text(colnames(matriz_potential))
colnames(matriz_effective) <- clean_text(colnames(matriz_effective))
areas_urb_sf$ID_UNICO_CLEAN <- clean_text(areas_urb_sf$ID_UNICO)

# Calcular riqueza por área urbana (columnas ya normalizadas)
riqueza_potential <- colSums(matriz_potential, na.rm = TRUE)
riqueza_effective <- colSums(matriz_effective, na.rm = TRUE)

# Crear dataframes con riqueza usando la columna limpia
df_pot <- data.frame(
  ID_UNICO_CLEAN = names(riqueza_potential),
  n_potential = as.numeric(riqueza_potential)
)

df_eff <- data.frame(
  ID_UNICO_CLEAN = names(riqueza_effective),
  n_effective = as.numeric(riqueza_effective)
)

# Unir riquezas usando full_join por la clave limpia
riqueza_df <- full_join(df_pot, df_eff, by = "ID_UNICO_CLEAN")

# Reemplazar NAs que surjan del join
riqueza_df$n_potential[is.na(riqueza_df$n_potential)] <- 0
riqueza_df$n_effective[is.na(riqueza_df$n_effective)] <- 0

# --- FUNCIÓN DE LISTA DE ESPECIES ---
get_species_list <- function(au_clean, matriz, tipo) {
  if(au_clean %in% colnames(matriz)) {
    especies <- rownames(matriz)[matriz[, au_clean] == 1]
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

# Crear lista completa de especies por área urbana basada en el ID limpio
especies_por_au <- list()
for(au in riqueza_df$ID_UNICO_CLEAN) {
  pot <- get_species_list(au, matriz_potential, "Potential")
  eff <- get_species_list(au, matriz_effective, "Effective")
  especies_por_au[[au]] <- rbind(pot, eff)
}

# Unión final de datos con el Shapefile
areas_urb_sf <- areas_urb_sf %>%
  left_join(riqueza_df, by = "ID_UNICO_CLEAN") %>%
  mutate(
    n_potential = coalesce(n_potential, 0),
    n_effective = coalesce(n_effective, 0)
  )

# Ordenar por tamaño de superficie para renderizado de polígonos
areas_urb_sf <- areas_urb_sf %>%
  mutate(superficie = as.numeric(st_area(.))) %>%
  arrange(desc(superficie))

# Crear paleta de colores
pal <- colorNumeric(
  palette = c("white", "yellow", "orange", "red", "darkred"),
  domain = areas_urb_sf$n_potential,
  na.color = "transparent"
)

# --- FUNCIÓN POPUP MEJORADA ---
create_popup <- function(ID_UNICO_orig, ID_UNICO_clean_val, n_pot, n_eff) {
  especies_list <- especies_por_au[[ID_UNICO_clean_val]]
  
  html_content <- paste0(
    "<div style='max-width: 400px; max-height: 400px; overflow-y: auto;'>",
    "<h4 style='margin-bottom: 10px;'><b>", ID_UNICO_orig, "</b></h4>", # Nombre bonito original
    "<hr style='margin: 5px 0;'>",
    "<p style='margin: 5px 0; color: #FF6B6B;'><b>Especies Efectivas:</b> ", n_eff, "</p>",
    "<p style='margin: 5px 0; color: #4ECDC4;'><b>Especies Potenciales:</b> ", n_pot, "</p>",
    "<hr style='margin: 10px 0;'>"
  )
  
  if(!is.null(especies_list) && nrow(especies_list) > 0) {
    spp_eff <- especies_list[especies_list$tipo == "Effective", "especie"]
    spp_pot <- especies_list[especies_list$tipo == "Potential", "especie"]
    
    html_content <- paste0(html_content, "<div style='margin-top: 10px;'>")
    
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

# --- RENDERIZAR MAPA ---
mapa_leaflet <- leaflet(areas_urb_sf) %>%
  addProviderTiles(providers$Esri.WorldImagery, group = "Satélite") %>%
  addProviderTiles(providers$OpenStreetMap, group = "OpenStreetMap") %>%
  addPolygons(
    data = areas_urb_sf,
    fillColor = ~pal(n_potential),
    fillOpacity = 0.6,
    color = "black",
    weight = 0.5,
    opacity = 1,
    smoothFactor = 0.5,
    highlightOptions = highlightOptions(
      weight = 3,
      color = "white",
      bringToFront = TRUE
    ),
    popup = ~lapply(1:nrow(areas_urb_sf), function(i) {
      create_popup(
        areas_urb_sf$ID_UNICO[i],       # Original con acentos
        areas_urb_sf$ID_UNICO_CLEAN[i], # Limpio para búsqueda
        areas_urb_sf$n_potential[i],
        areas_urb_sf$n_effective[i]
      )
    }),
    label = ~paste0(ID_UNICO)
  ) %>%
  addLayersControl(
    baseGroups = c("Satélite", "OpenStreetMap"),
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  addLegend(pal = pal, values = ~n_potential, title = "Riqueza Potencial") %>%
  addScaleBar(position = "bottomleft") %>%
  addMiniMap(tiles = providers$OpenStreetMap, toggleDisplay = TRUE)

# --- GUARDAR MAPA ---
Sys.setenv(RSTUDIO_PANDOC = "/programs/pandoc-3.6.3/bin")
rmarkdown::find_pandoc()

saveWidget(mapa_leaflet,
           file = "./data/maxent/URBAN_especies/mapa_leaflet/mapa_areas_urbanas_especies.html",
           selfcontained = TRUE)

cat("\n✓ Mapa interactivo guardado en: ./data/maxent/URBAN_especies/mapa_leaflet/mapa_areas_urbanas_especies.html\n")

# Estadísticas en consola
cat("\n=== ESTADÍSTICAS GENERALES ===\n")
cat("Total de áreas urbanas:", nrow(areas_urb_sf), "\n")
cat("Áreas pot con al menos 1 especie:", sum(areas_urb_sf$n_potential > 0), "\n")
cat("Áreas eff con al menos 1 especie:", sum(areas_urb_sf$n_effective > 0), "\n")
cat("Riqueza máxima pot:", max(areas_urb_sf$n_potential, na.rm = TRUE), "especies\n")
cat("Riqueza máxima eff:", max(areas_urb_sf$n_effective, na.rm = TRUE), "especies\n")
cat("Total especies efectivas en mapa:", sum(areas_urb_sf$n_effective, na.rm = TRUE), "\n")
cat("Total especies potenciales en mapa:", sum(areas_urb_sf$n_potential, na.rm = TRUE), "\n")