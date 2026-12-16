# =============================================================================
# MAPA DE PUBLICACIÓN MULTI-PANEL (A y B) - ÁREAS PROTEGIDAS CONTINENTALES
# Formato: Sin territorio marítimo, ap_nombre_id, fuentes agrandadas
# =============================================================================

cat("\n################# CODIGO 14.5 ########################\n")

options(bitmapType = 'cairo')

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(scales)
library(ggspatial)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. LECTURA Y PREPARACIÓN DE DATOS
# -----------------------------------------------------------------------------

matriz_potential <- read.csv("./data/maxent/AP_especies/matriz_potencial_ap_cons.csv",
                             row.names = 1, check.names = FALSE)
matriz_effective <- read.csv("./data/maxent/AP_especies/matriz_effective_ap.csv",
                             row.names = 1, check.names = FALSE)

# Corregir encoding de las matrices
colnames(matriz_potential) <- iconv(colnames(matriz_potential), from = "UTF-8", to = "UTF-8")
colnames(matriz_effective) <- iconv(colnames(matriz_effective), from = "UTF-8", to = "UTF-8")

# Leer croquis de Colombia para el fondo continental y filtro
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp", quiet = TRUE) %>%
  st_transform(crs = 4326) %>%
  st_make_valid()

# Leer shapefile de áreas protegidas (RUNAP)
areas_cons <- vect("data/COLOMBIA/areas_cons/runap.shp")
areas_cons_sf <- st_as_sf(areas_cons)
areas_cons_sf$ap_nombre <- iconv(areas_cons_sf$ap_nombre, from = "UTF-8", to = "UTF-8")

# Crear identificador único ap_nombre_id
areas_cons_sf$ap_nombre_id <- paste0(areas_cons_sf$ap_nombre, " (", areas_cons_sf$ap_id, ")")

areas_cons_sf <- st_make_valid(areas_cons_sf)
areas_cons_sf <- st_transform(areas_cons_sf, crs = 4326)

# Filtro continental mediante intersección
sf_use_s2(FALSE)
areas_cons_sf <- st_intersection(areas_cons_sf, colombiacroquis) %>%
  filter(!st_is_empty(.)) %>%
  st_collection_extract("POLYGON")

# -----------------------------------------------------------------------------
# 2. CÁLCULO DE RIQUEZA POR ÁREA PROTEGIDA
# -----------------------------------------------------------------------------

riqueza_potential <- colSums(matriz_potential, na.rm = TRUE)
riqueza_effective <- colSums(matriz_effective, na.rm = TRUE)

df_pot <- data.frame(ap_nombre_id = names(riqueza_potential),
                     n_potential = as.numeric(riqueza_potential))
df_eff <- data.frame(ap_nombre_id = names(riqueza_effective),
                     n_effective = as.numeric(riqueza_effective))

riqueza_df <- full_join(df_pot, df_eff, by = "ap_nombre_id") %>%
  mutate(
    n_potential = coalesce(n_potential, 0L),
    n_effective = coalesce(n_effective, 0L)
  )

areas_cons_sf <- areas_cons_sf %>%
  left_join(riqueza_df, by = "ap_nombre_id") %>%
  mutate(
    ap_nombre   = iconv(ap_nombre,   from = "UTF-8", to = "UTF-8"),
    ap_categor  = iconv(ap_categor, from = "UTF-8", to = "UTF-8"),
    n_potential = coalesce(n_potential, 0),
    n_effective = coalesce(n_effective, 0)
  ) %>%
  mutate(superficie = as.numeric(st_area(.))) %>%
  arrange(desc(superficie))

# -----------------------------------------------------------------------------
# 3. CONFIGURACIÓN DE ENCUADRE GEOGRÁFICO Y ESCALAS
# -----------------------------------------------------------------------------

xlim_mapa <- c(-83.0, -66.0)
ylim_mapa <- c(-5.2, 13.0)

paleta_grafico <- colorRampPalette(c("#f7fcf5", "yellow", "orange", "red", "darkred"))
max_pot <- max(areas_cons_sf$n_potential, na.rm = TRUE)
max_eff <- max(areas_cons_sf$n_effective, na.rm = TRUE)

# Estilo global de temas para los paneles (Letras AGRANDADAS aquí)
tema_mapa_publicacion <- theme_bw(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"),
    panel.grid.major = element_line(color = "white", linewidth = 0.2),
    
    # Ejes 
    axis.title         = element_text(size = 15, face = "bold"),
    axis.text          = element_text(size = 11, color = "black"),
    
    # Leyendas 
    legend.position    = "right",
    legend.title       = element_text(size = 15, face = "bold"),
    legend.text        = element_text(size = 12),
    legend.key.height  = unit(1.2, "cm"),
    legend.key.width   = unit(0.5, "cm")
  )

# =============================================================================
# PANEL A: RIQUEZA POTENCIAL
# =============================================================================

mapa_potencial <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +
  geom_sf(data = areas_cons_sf, aes(fill = n_potential), color = "grey20", linewidth = 0.25, alpha = 0.9) +
  scale_fill_gradientn(
    colours  = paleta_grafico(100),
    limits   = c(0, max_pot),
    na.value = "transparent",
    name     = "Potential\nrichness"
  ) +
  ggspatial::annotation_scale(location = "br", width_hint = 0.18, text_cex = 0.75) +
  ggspatial::annotation_north_arrow(location = "br", which_north = "true", pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
                                    style = north_arrow_fancy_orienteering(text_size = 7)) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  tema_mapa_publicacion +
  theme(plot.margin = margin(10, 5, 10, 10))

# =============================================================================
# PANEL B: RIQUEZA EFECTIVA
# =============================================================================

mapa_efectivo <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +
  geom_sf(data = areas_cons_sf, aes(fill = n_effective), color = "grey20", linewidth = 0.25, alpha = 0.9) +
  scale_fill_gradientn(
    colours  = paleta_grafico(100),
    limits   = c(0, max_eff),
    na.value = "transparent",
    name     = "Effective\nrichness"
  ) +
  ggspatial::annotation_scale(location = "br", width_hint = 0.18, text_cex = 0.75) +
  ggspatial::annotation_north_arrow(location = "br", which_north = "true", pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
                                    style = north_arrow_fancy_orienteering(text_size = 7)) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  tema_mapa_publicacion +
  theme(plot.margin = margin(10, 10, 10, 5))

# =============================================================================
# 4. COMPOSICIÓN MULTI-PANEL Y EXPORTACIÓN
# =============================================================================

mapa_final_ap_publicacion <- mapa_efectivo + mapa_potencial +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = 'A',
    tag_suffix = '.',
    theme = theme(
      # El tamaño de las letras A y B se mantiene en 16 (sin cambios)
      plot.tag = element_text(face = "bold", size = 16, hjust = 0, vjust = 1)
    )
  )

ruta_base <- "./data/maxent/AP_especies/mapa_leaflet/"
dir.create(ruta_base, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = paste0(ruta_base, "Figura_Riqueza_AP.pdf"),
  plot = mapa_final_ap_publicacion,
  width = 20,
  height = 9,
  useDingbats = FALSE
)

ggsave(
  filename = paste0(ruta_base, "Figura_Riqueza_AP.png"),
  plot = mapa_final_ap_publicacion,
  width = 20,
  height = 9,
  dpi = 300
)

cat("\n✓ Mapa exportado con tipografías agrandadas (A y B sin modificar).\n")