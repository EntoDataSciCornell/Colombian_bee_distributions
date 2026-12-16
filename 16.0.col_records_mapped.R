# =============================================================================
# MAPA DE OCURRENCIAS/PUNTOS CON LÍMITES DEPARTAMENTALES E INSETS
# =============================================================================

options(bitmapType = 'cairo')

library(sf)
library(dplyr)
library(readr)
library(ggplot2)
library(ggspatial)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. CARGA Y LIMPIEZA DE DATOS DE PRESENCIA (ABEJAS)
# -----------------------------------------------------------------------------

data_bees <- read_csv("data/beedata-full_22dic.csv", quote = "\"", show_col_types = FALSE) %>%
  mutate(
    decimalLatitude  = as.numeric(as.character(decimalLatitude)),
    decimalLongitude = as.numeric(as.character(decimalLongitude))
  ) %>%
  filter(
    !is.na(country) & tolower(country) == "colombia" &
    !is.na(species) & species != "" &
      !is.na(decimalLatitude) & !is.na(decimalLongitude) &
      is.finite(decimalLatitude) & is.finite(decimalLongitude)
  )

# Convertir a objeto espacial sf (EPSG 4326 - WGS84)
bees_sf <- st_as_sf(
  data_bees, 
  coords = c("decimalLongitude", "decimalLatitude"), 
  crs = 4326, 
  remove = FALSE
)

# -----------------------------------------------------------------------------
# 2. CARGA Y PREPARACIÓN DE CAPAS BASE Y DEPARTAMENTALES
# -----------------------------------------------------------------------------

# Croquis continental exterior
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp", quiet = TRUE) %>%
  st_transform(crs = 4326) %>%
  st_make_valid()

# Reconstruir límites departamentales disolviendo municipios
colombia_deptos <- st_read("./data/COLOMBIA/mpio/MGN_ADM_MPIO_GRAFICO.shp", quiet = TRUE) %>%
  st_make_valid() %>%
  group_by(dpto_ccdgo, dpto_cnmbr) %>%
  summarise(.groups = "drop") %>%
  st_transform(crs = 4326)

# -----------------------------------------------------------------------------
# 3. ESTILOS Y ENCUADRE
# -----------------------------------------------------------------------------

xlim_main <- c(-83.0, -66.0)
ylim_main <- c(-5.2, 13.0)

tema_estandar <- theme_bw(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"), # Azul océano
    panel.grid.major = element_line(color = "white", linewidth = 0.2),
    plot.margin      = margin(5, 5, 5, 5)
  )

# Color y tamaño para los puntos de registros
color_puntos <- "#c0392b" # Rojo oscuro/coral accesible (ajustable si prefieres azul o negro)

# -----------------------------------------------------------------------------
# 4. MAPA PRINCIPAL
# -----------------------------------------------------------------------------

mapa_principal <- ggplot() +
  # Fondo continental con división departamental
  geom_sf(data = colombia_deptos, fill = "#f9f9f6", color = "#e0e0e0", linewidth = 0.25) +
  
  # Borde continental exterior más definido
  geom_sf(data = colombiacroquis, fill = NA, color = "#b0b0b0", linewidth = 0.4) +
  
  # CAPA DE PUNTOS DE OCURRENCIA
  geom_sf(data = bees_sf, color = color_puntos, alpha = 0.5, size = 0.8, shape = 16) +
  
  # Elementos cartográficos
  ggspatial::annotation_scale(
    location = "br", width_hint = 0.18, text_cex = 0.55
  ) +
  ggspatial::annotation_north_arrow(
    location = "br", which_north = "true",
    pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
    style = north_arrow_fancy_orienteering(text_size = 5)
  ) +
  
  coord_sf(xlim = xlim_main, ylim = ylim_main, expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  tema_estandar +
  theme(
    axis.text = element_text(size = 7)
  )

# -----------------------------------------------------------------------------
# 5. MAPAS INSETS (SAN ANDRÉS Y PROVIDENCIA)
# -----------------------------------------------------------------------------

# Inset 1: San Andrés
mapa_sa <- ggplot() +
  geom_sf(data = colombia_deptos, fill = "#f9f9f6", color = "#e0e0e0", linewidth = 0.25) +
  geom_sf(data = colombiacroquis, fill = NA, color = "#b0b0b0", linewidth = 0.4) +
  geom_sf(data = bees_sf, color = color_puntos, alpha = 0.7, size = 1.0, shape = 16) +
  coord_sf(xlim = c(-81.75, -81.67), ylim = c(12.47, 12.60), expand = FALSE) +
  labs(title = "San Andrés") +
  tema_estandar +
  theme(
    plot.title      = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 2)),
    axis.title      = element_blank(),
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    plot.background = element_rect(color = "grey30", fill = "white", linewidth = 0.5),
    plot.margin     = margin(2, 2, 2, 2)
  )

# Inset 2: Providencia
mapa_prov <- ggplot() +
  geom_sf(data = colombia_deptos, fill = "#f9f9f6", color = "#e0e0e0", linewidth = 0.25) +
  geom_sf(data = colombiacroquis, fill = NA, color = "#b0b0b0", linewidth = 0.4) +
  geom_sf(data = bees_sf, color = color_puntos, alpha = 0.7, size = 1.0, shape = 16) +
  coord_sf(xlim = c(-81.41, -81.33), ylim = c(13.30, 13.39), expand = FALSE) +
  labs(title = "Providencia") +
  tema_estandar +
  theme(
    plot.title      = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 2)),
    axis.title      = element_blank(),
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    plot.background = element_rect(color = "grey30", fill = "white", linewidth = 0.5),
    plot.margin     = margin(2, 2, 2, 2)
  )

# -----------------------------------------------------------------------------
# 6. COMPOSICIÓN Y EXPORTACIÓN
# -----------------------------------------------------------------------------

mapa_completo <- mapa_principal +
  inset_element(mapa_sa,   left = 0.03, bottom = 0.72, right = 0.19, top = 0.96) +
  inset_element(mapa_prov, left = 0.20, bottom = 0.72, right = 0.36, top = 0.96)

ruta_salida <- "./data/maxent/finalmaps/"
dir.create(ruta_salida, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = paste0(ruta_salida, "col_bee_records_occurrences.pdf"),
  plot = mapa_completo,
  width = 10,
  height = 9,
  useDingbats = FALSE
)

ggsave(
  filename = paste0(ruta_salida, "col_bee_records_occurrences.png"),
  plot = mapa_completo,
  width = 10,
  height = 9,
  dpi = 300
)

cat("\n✓ Mapa de presencia generado exitosamente con divisiones departamentales.\n")