cat("\n################# CODIGO 15.0 ########################\n")

# =============================================================================
# MAPA DE PUBLICACIÓN: RIQUEZA URBANA EN COLOMBIA (CON INSETS DINÁMICOS)
# Versión: Multi-panel (A y B) con Ordenamiento Geográfico (Norte -> Sur)
# =============================================================================

options(bitmapType = 'cairo')

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(scales)
library(ggspatial)
library(patchwork)
library(stringr)
# -----------------------------------------------------------------------------
# 1. CARGA Y PREPARACIÓN DE DATOS
# -----------------------------------------------------------------------------

matriz_potential <- read.csv("./data/maxent/URBAN_especies/matriz_potencial_urban_cons.csv",
                             row.names = 1, check.names = FALSE)
matriz_effective <- read.csv("./data/maxent/URBAN_especies/matriz_effective_urban.csv",
                             row.names = 1, check.names = FALSE)

colnames(matriz_potential) <- iconv(colnames(matriz_potential), from = "UTF-8", to = "UTF-8")
colnames(matriz_effective) <- iconv(colnames(matriz_effective), from = "UTF-8", to = "UTF-8")

areas_urb <- vect("./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp")
areas_urb_sf <- st_as_sf(areas_urb) %>%
  mutate(ID_UNICO = iconv(ID_UNICO, from = "UTF-8", to = "UTF-8")) %>%
  st_make_valid() %>%
  st_transform(crs = 4326)

colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp", quiet = TRUE) %>%
  st_transform(crs = 4326) %>%
  st_make_valid()

# -----------------------------------------------------------------------------
# 2. CÁLCULO DE RIQUEZA DINÁMICA POR MUNICIPIO
# -----------------------------------------------------------------------------

riqueza_potential <- colSums(matriz_potential, na.rm = TRUE)
riqueza_effective <- colSums(matriz_effective, na.rm = TRUE)

riqueza_df <- full_join(
  data.frame(ID_UNICO = names(riqueza_potential), n_potential = as.numeric(riqueza_potential)),
  data.frame(ID_UNICO = names(riqueza_effective), n_effective = as.numeric(riqueza_effective)),
  by = "ID_UNICO"
) %>%
  mutate(
    n_potential = coalesce(n_potential, 0L),
    n_effective = coalesce(n_effective, 0L)
  )

riqueza_df <- full_join(
  data.frame(ID_UNICO = names(riqueza_potential), n_potential = as.numeric(riqueza_potential)),
  data.frame(ID_UNICO = names(riqueza_effective), n_effective = as.numeric(riqueza_effective)),
  by = "ID_UNICO"
) %>%
  mutate(
    n_potential = coalesce(n_potential, 0L),
    n_effective = coalesce(n_effective, 0L)
  )

areas_urb_sf <- areas_urb_sf %>%
  left_join(riqueza_df, by = "ID_UNICO") %>%
  mutate(
    n_potential = coalesce(n_potential, 0),
    n_effective = coalesce(n_effective, 0),

    # --- PROCESAMIENTO DE TEXTO CON STRINGR ---
    ID_UNICO = tolower(ID_UNICO),
    ID_UNICO = stringr::str_replace(ID_UNICO, " \\(([^)]+)\\)", ", \\1"),
    ID_UNICO = stringr::str_to_title(ID_UNICO) # Formatea mayúsculas iniciales respetando tildes
  ) %>%
  arrange(desc(st_area(.)))

# -----------------------------------------------------------------------------
# 3. CONFIGURACIÓN DE COORDENADAS (MARGEN SUR INCLUYE LETICIA)
# -----------------------------------------------------------------------------

xlim_mapa <- c(-85.0, -66.0)
ylim_mapa <- c(-5.2, 13.0)

x_inset_to <- c(-84.5, -80.0)

# Slots de insets asignados de arriba (Norte) hacia abajo (Sur)
y_inset_to_lista <- list(
  c(9.6, 11.6),  # Inset 1: Para el municipio más al Norte
  c(7.1,  9.1),  # Inset 2
  c(4.6,  6.6),  # Inset 3
  c(2.1,  4.1),  # Inset 4
  c(-0.4, 1.6)   # Inset 5: Para el municipio más al Sur
)

paleta_grafico <- colorRampPalette(c("#f7fcf5", "yellow", "orange", "red", "darkred"))

# =============================================================================
# BLOQUE A: GENERACIÓN DINÁMICA - RIQUEZA POTENCIAL (MAPA A)
# =============================================================================

# 1. Extraer los top 5 de riqueza potencial
top_5_pot <- areas_urb_sf %>% arrange(desc(n_potential)) %>% head(5)

# 2. REORDENAR DE NORTE A SUR: Extrae la latitud del centroide y ordena decreciente
top_5_pot <- top_5_pot[order(st_coordinates(suppressWarnings(st_centroid(top_5_pot)))[,2], decreasing = TRUE), ]

max_pot <- max(areas_urb_sf$n_potential, na.rm = TRUE)

mapa_pot_base <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +
  geom_sf(data = areas_urb_sf, aes(fill = n_potential), color = "black", linewidth = 0.005) +
  scale_fill_gradientn(
    colours = paleta_grafico(100), limits = c(0, max_pot), name = "Potential\nRichness",
    guide = guide_colorbar(barwidth = 0.8, barheight = 7, title.position = "top")
  )

for (i in 1:5) {
  ciudad <- top_5_pot[i, ]
  bbox_c <- st_bbox(ciudad)

  buffer_recuadro <- 0.06
  orig_xmin <- as.numeric(bbox_c["xmin"]) - buffer_recuadro
  orig_xmax <- as.numeric(bbox_c["xmax"]) + buffer_recuadro
  orig_ymin <- as.numeric(bbox_c["ymin"]) - buffer_recuadro
  orig_ymax <- as.numeric(bbox_c["ymax"]) + buffer_recuadro

  w_geo <- orig_xmax - orig_xmin
  h_geo <- orig_ymax - orig_ymin
  lat_city_mid <- (orig_ymax + orig_ymin) / 2
  lat_main_mid <- mean(ylim_mapa)

  ratio_city <- (h_geo / w_geo) * (cos(lat_main_mid * pi / 180) / cos(lat_city_mid * pi / 180))

  w_max <- 4.5
  h_max <- 2.0
  x_center <- -82.25
  y_center <- mean(y_inset_to_lista[[i]])

  w_inset <- w_max
  h_inset <- w_inset * ratio_city

  if (h_inset > h_max) {
    h_inset <- h_max
    w_inset <- h_inset / ratio_city
  }

  xmin_to_adj <- x_center - (w_inset / 2)
  xmax_to_adj <- x_center + (w_inset / 2)
  ymin_to_adj <- y_center - (h_inset / 2)
  ymax_to_adj <- y_center + (h_inset / 2)

  mapa_pot_base <- mapa_pot_base +
    annotate("rect", xmin = orig_xmin, xmax = orig_xmax, ymin = orig_ymin, ymax = orig_ymax,
             color = "darkred", fill = NA, linewidth = 0.46)

  mapa_pot_base <- mapa_pot_base +
    annotate("segment", x = orig_xmin, y = orig_ymax, xend = xmax_to_adj, yend = ymax_to_adj,
             color = "grey40", linetype = "solid", linewidth = 0.38) +
    annotate("segment", x = orig_xmin, y = orig_ymin, xend = xmax_to_adj, yend = ymin_to_adj,
             color = "grey40", linetype = "solid", linewidth = 0.38)

  p_mini <- ggplot() +
    geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#e2e2e0", linewidth = 0.3) +
    geom_sf(data = ciudad, aes(fill = n_potential), color = "black", linewidth = 0.4) +
    scale_fill_gradientn(colours = paleta_grafico(100), limits = c(0, max_pot), guide = "none") +
    coord_sf(xlim = c(orig_xmin, orig_xmax), ylim = c(orig_ymin, orig_ymax), expand = FALSE) +
    theme_void() +
    theme(
      panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.6),
      panel.background = element_rect(fill = "#fdfdfb")
    )

  grob_mini <- ggplotGrob(p_mini)
  mapa_pot_base <- mapa_pot_base +
    annotation_custom(grob_mini, xmin = xmin_to_adj, xmax = xmax_to_adj, ymin = ymin_to_adj, ymax = ymax_to_adj)

  mapa_pot_base <- mapa_pot_base +
    annotate("text", x = x_center, y = ymax_to_adj + 0.16,
             label = ciudad$ID_UNICO,
             fontface = "bold", size = 2.6, color = "black")
}

mapa_pot_final <- mapa_pot_base +
  ggspatial::annotation_scale(location = "br", width_hint = 0.18, text_cex = 0.55) +
  ggspatial::annotation_north_arrow(
    location = "br", which_north = "true", pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
    style = north_arrow_fancy_orienteering(text_size = 5)
  ) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE, clip = "off") +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"),
    panel.grid.major = element_line(color = "white", linewidth = 0.2),
    # --- LEYENDA ---
    legend.position  = "right",
    legend.title     = element_text(size = 11, face = "bold"), # Título de la leyenda ("Effective Richness")
    legend.text      = element_text(size = 8),                 # Números/escalas de la leyenda

    # --- EJES ---
    axis.title       = element_text(size = 11, face = "bold"), # Títulos de los ejes ("Longitude" y "Latitude")
    axis.text        = element_text(size = 8)                  # Números de coordenadas en los bordes
  )

# =============================================================================
# BLOQUE B: GENERACIÓN DINÁMICA - RIQUEZA EFECTIVA (MAPA B)
# =============================================================================

# 1. Extraer los top 5 de riqueza efectiva
top_5_eff <- areas_urb_sf %>% arrange(desc(n_effective)) %>% head(5)

# 2. REORDENAR DE NORTE A SUR: Extrae la latitud del centroide y ordena decreciente
top_5_eff <- top_5_eff[order(st_coordinates(suppressWarnings(st_centroid(top_5_eff)))[,2], decreasing = TRUE), ]

max_eff <- max(areas_urb_sf$n_effective, na.rm = TRUE)

mapa_eff_base <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +
  geom_sf(data = areas_urb_sf, aes(fill = n_effective), color = "black", linewidth = 0.005) +
  scale_fill_gradientn(
    colours = paleta_grafico(100), limits = c(0, max_eff), name = "Effective\nRichness",
    guide = guide_colorbar(barwidth = 0.8, barheight = 7, title.position = "top")
  )

for (i in 1:5) {
  ciudad <- top_5_eff[i, ]
  bbox_c <- st_bbox(ciudad)

  buffer_recuadro <- 0.06
  orig_xmin <- as.numeric(bbox_c["xmin"]) - buffer_recuadro
  orig_xmax <- as.numeric(bbox_c["xmax"]) + buffer_recuadro
  orig_ymin <- as.numeric(bbox_c["ymin"]) - buffer_recuadro
  orig_ymax <- as.numeric(bbox_c["ymax"]) + buffer_recuadro

  w_geo <- orig_xmax - orig_xmin
  h_geo <- orig_ymax - orig_ymin
  lat_city_mid <- (orig_ymax + orig_ymin) / 2
  lat_main_mid <- mean(ylim_mapa)

  ratio_city <- (h_geo / w_geo) * (cos(lat_main_mid * pi / 180) / cos(lat_city_mid * pi / 180))

  w_max <- 4.5
  h_max <- 2.0
  x_center <- -82.25
  y_center <- mean(y_inset_to_lista[[i]])

  w_inset <- w_max
  h_inset <- w_inset * ratio_city

  if (h_inset > h_max) {
    h_inset <- h_max
    w_inset <- h_inset / ratio_city
  }

  xmin_to_adj <- x_center - (w_inset / 2)
  xmax_to_adj <- x_center + (w_inset / 2)
  ymin_to_adj <- y_center - (h_inset / 2)
  ymax_to_adj <- y_center + (h_inset / 2)

  mapa_eff_base <- mapa_eff_base +
    annotate("rect", xmin = orig_xmin, xmax = orig_xmax, ymin = orig_ymin, ymax = orig_ymax,
             color = "darkred", fill = NA, linewidth = 0.46)

  mapa_eff_base <- mapa_eff_base +
    annotate("segment", x = orig_xmin, y = orig_ymax, xend = xmax_to_adj, yend = ymax_to_adj,
             color = "grey40", linetype = "solid", linewidth = 0.38) +
    annotate("segment", x = orig_xmin, y = orig_ymin, xend = xmax_to_adj, yend = ymin_to_adj,
             color = "grey40", linetype = "solid", linewidth = 0.38)

  p_mini <- ggplot() +
    geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#e2e2e0", linewidth = 0.3) +
    geom_sf(data = ciudad, aes(fill = n_effective), color = "black", linewidth = 0.4) +
    scale_fill_gradientn(colours = paleta_grafico(100), limits = c(0, max_eff), guide = "none") +
    coord_sf(xlim = c(orig_xmin, orig_xmax), ylim = c(orig_ymin, orig_ymax), expand = FALSE) +
    theme_void() +
    theme(
      panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.6),
      panel.background = element_rect(fill = "#fdfdfb")
    )

  grob_mini <- ggplotGrob(p_mini)
  mapa_eff_base <- mapa_eff_base +
    annotation_custom(grob_mini, xmin = xmin_to_adj, xmax = xmax_to_adj, ymin = ymin_to_adj, ymax = ymax_to_adj)

  mapa_eff_base <- mapa_eff_base +
    annotate("text", x = x_center, y = ymax_to_adj + 0.16,
             label = ciudad$ID_UNICO,
             fontface = "bold", size = 2.6, color = "black")
}

mapa_eff_final <- mapa_eff_base +
  ggspatial::annotation_scale(location = "br", width_hint = 0.18, text_cex = 0.55) +
  ggspatial::annotation_north_arrow(
    location = "br", which_north = "true", pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
    style = north_arrow_fancy_orienteering(text_size = 5)
  ) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE, clip = "off") +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"),
    panel.grid.major = element_line(color = "white", linewidth = 0.2),
    # --- LEYENDA ---
    legend.position  = "right",
    legend.title     = element_text(size = 11, face = "bold"), # Título de la leyenda ("Effective Richness")
    legend.text      = element_text(size = 8),                 # Números/escalas de la leyenda

    # --- EJES ---
    axis.title       = element_text(size = 11, face = "bold"), # Títulos de los ejes ("Longitude" y "Latitude")
    axis.text        = element_text(size = 8)                  # Números de coordenadas en los bordes
  )

# =============================================================================
# 4. COMPOSICIÓN MULTI-PANEL CON PATCHWORK (DISEÑO INTEGRADO)
# =============================================================================

mapa_final_publicacion <- mapa_eff_final + mapa_pot_final +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = 'A',
    tag_suffix = '.',
    theme = theme(
      plot.tag = element_text(face = "bold", size = 14, hjust = 0, vjust = 1)
    )
  )

# -----------------------------------------------------------------------------
# 5. EXPORTACIÓN DEL LIENZO COMBINADO (PDF Y PNG)
# -----------------------------------------------------------------------------

ruta_base <- "./data/maxent/URBAN_especies/mapa_leaflet/"
dir.create(ruta_base, recursive = TRUE, showWarnings = FALSE)

# Guardar en PDF Vectorial
ggsave(
  filename = paste0(ruta_base, "Figura_Riqueza_Urbana.pdf"),
  plot = mapa_final_publicacion,
  width = 18,
  height = 9,
  useDingbats = FALSE
)

# Guardar en PNG de alta resolución (300 DPI)
ggsave(
  filename = paste0(ruta_base, "Figura_Riqueza_Urbana.png"),
  plot = mapa_final_publicacion,
  width = 18,
  height = 9,
  dpi = 300
)

cat("\n✓ ¡Proceso completado! Municipios reordenados de Norte a Sur. Líneas suavizadas y paralelas.\n")