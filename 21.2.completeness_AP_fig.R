# =============================================================================
# MAPA DE PUBLICACIÓN MULTI-PANEL (A: mapa completeness | B: doble anillo)
# Panel A: mapa de áreas protegidas coloreado por 'completeness'
# Panel B: anillo doble (interno = N_species_AP, externo = per_N_records)
#         por categoría de área protegida (AP_cat), en gama de color única
# =============================================================================

cat("\n################# MAPA COMPLETENESS + DONUT AP_cat ########################\n")

options(bitmapType = 'cairo')

library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(ggspatial)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. PANEL A: MAPA DE COMPLETENESS POR ÁREA PROTEGIDA
# -----------------------------------------------------------------------------

# --- 1.1 Leer tabla de completeness ---
completeness_table <- read.csv("./data/maxent/AP_especies/AP_completeness_table.csv",
                               check.names = FALSE, encoding = "UTF-8")

# Aseguramos nombres de columnas esperados: "AP" y "completeness"
completeness_table$AP <- iconv(completeness_table$AP, from = "UTF-8", to = "UTF-8")

# --- 1.2 Leer croquis de Colombia (fondo continental / filtro) ---
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp", quiet = TRUE) %>%
  st_transform(crs = 4326) %>%
  st_make_valid()

# --- 1.3 Leer shapefile de áreas protegidas (RUNAP) ---
areas_cons <- vect("data/COLOMBIA/areas_cons/runap.shp")
areas_cons_sf <- st_as_sf(areas_cons)
areas_cons_sf$ap_nombre <- iconv(areas_cons_sf$ap_nombre, from = "UTF-8", to = "UTF-8")

# Crear identificador único ap_nombre_id, igual estructura que la columna "AP"
# de la tabla de completeness: "nombre del area protegida (id)"
areas_cons_sf$ap_nombre_id <- paste0(areas_cons_sf$ap_nombre, " (", areas_cons_sf$ap_id, ")")

areas_cons_sf <- st_make_valid(areas_cons_sf)
areas_cons_sf <- st_transform(areas_cons_sf, crs = 4326)

# --- 1.4 Filtro continental mediante intersección (elimina territorio marítimo) ---
sf_use_s2(FALSE)
areas_cons_sf <- st_intersection(areas_cons_sf, colombiacroquis) %>%
  filter(!st_is_empty(.)) %>%
  st_collection_extract("POLYGON")

# --- 1.5 Unir completeness al shapefile ---
extraer_ap_id <- function(nombres) {
  as.character(sub(".*\\((\\d+)\\)\\s*$", "\\1", nombres))
}

areas_cons_sf$ap_id_match <- extraer_ap_id(areas_cons_sf$ap_nombre_id)
completeness_table$ap_id_match <- extraer_ap_id(completeness_table$AP)

if (any(duplicated(completeness_table$ap_id_match))) {
  cat("  ⚠ Atención: hay ap_id duplicados en AP_completeness_table.csv. Revisar antes de continuar.\n")
}

areas_cons_sf <- areas_cons_sf %>%
  left_join(completeness_table %>% select(ap_id_match, completeness),
            by = "ap_id_match") %>%
  mutate(
    ap_nombre  = iconv(ap_nombre,  from = "UTF-8", to = "UTF-8"),
    ap_categor = iconv(ap_categor, from = "UTF-8", to = "UTF-8")
  ) %>%
  mutate(superficie = as.numeric(st_area(.))) %>%
  arrange(desc(superficie))

n_sin_match <- sum(is.na(areas_cons_sf$completeness))
if (n_sin_match > 0) {
  cat("  ⚠ Atención:", n_sin_match, "áreas protegidas sin valor de completeness (no encontraron match por ap_id).\n")
}

# --- 1.6 Configuración de encuadre geográfico y tema idéntico al otro mapa ---
xlim_mapa <- c(-83.0, -66.0)
ylim_mapa <- c(-5.2, 13.0)

paleta_grafico <- colorRampPalette(c("#f7fcf5", "yellow", "orange", "red", "darkred"))
max_comp <- max(areas_cons_sf$completeness, na.rm = TRUE)

tema_mapa_publicacion <- theme_bw(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"),
    panel.grid.major = element_line(color = "white", linewidth = 0.2),
    
    # Ejes (igual al mapa anterior)
    axis.title         = element_text(size = 15, face = "bold"),
    axis.text          = element_text(size = 11, color = "black"),
    
    # Leyendas (igual al mapa anterior)
    legend.position    = "right",
    legend.title       = element_text(size = 15, face = "bold"),
    legend.text        = element_text(size = 12),
    legend.key.height  = unit(1.2, "cm"),
    legend.key.width   = unit(0.5, "cm")
  )

mapa_completeness <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +
  geom_sf(data = areas_cons_sf, aes(fill = completeness), color = "grey20", linewidth = 0.25, alpha = 0.9) +
  scale_fill_gradientn(
    colours  = paleta_grafico(100),
    limits   = c(0, max_comp),
    na.value = "transparent",
    name     = "Completeness"
  ) +
  ggspatial::annotation_scale(location = "br", width_hint = 0.18, text_cex = 0.75) +
  ggspatial::annotation_north_arrow(location = "br", which_north = "true",
                                    pad_x = unit(0.4, "cm"), pad_y = unit(0.8, "cm"),
                                    style = north_arrow_fancy_orienteering(text_size = 7)) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  tema_mapa_publicacion +
  theme(plot.margin = margin(10, 5, 10, 10))

# -----------------------------------------------------------------------------
# 2. PANEL B: ANILLO DOBLE POR CATEGORÍA DE ÁREA PROTEGIDA
# -----------------------------------------------------------------------------
ap_cat_data <- data.frame(
  AP_cat        = c("Distritos Regionales de Manejo Integrado",
                    "Parques Naturales Regionales",
                    "Parque Nacional Natural",
                    "Reservas Forestales Protectoras Nacionales",
                    "Reservas Forestales Protectoras Regionales",
                    "Reserva Natural de la Sociedad Civil",
                    "Santuario de Fauna y Flora",
                    "Distritos de Conservación de Suelos",
                    "Áreas de Recreación",
                    "Reserva Natural"),
  per_N_records = c(0.34399002, 0.22465438, 0.18221966, 0.11587942,
                    0.04589094, 0.04281874, 0.01977727, 0.01459293,
                    0.00950461, 0.00067204),
  N_species_AP  = c(177, 85, 224, 161, 29, 60, 33, 40, 18, 5)
)

ap_cat_data <- ap_cat_data %>%
  arrange(desc(per_N_records)) %>%
  mutate(AP_cat = factor(AP_cat, levels = AP_cat))

plot_data_ap <- ap_cat_data %>%
  pivot_longer(cols = c(N_species_AP, per_N_records),
               names_to = "typo", values_to = "valores") %>%
  mutate(
    ring = if_else(typo == "N_species_AP", 2, 3),
    typo = recode(typo,
                  "N_species_AP"  = "Species",
                  "per_N_records" = "% Records")
  ) %>%
  group_by(ring) %>%
  mutate(
    pct   = valores / sum(valores),
    label = if_else(pct >= 0.01, paste0(round(pct * 100), "%"), "")
  ) %>%
  ungroup() %>%
  mutate(label2  = if_else(pct >= 0.02, paste0(valores), "")) %>%
  mutate(label3  = if_else(typo == "Species", label2, label))

n_cat <- nlevels(plot_data_ap$AP_cat)
paleta_ap <- colorRampPalette(c("#08306b", "#4292c6", "#9ecae1", "#f7fbff"))(n_cat)
names(paleta_ap) <- levels(plot_data_ap$AP_cat)

donut_ap <- ggplot(plot_data_ap, aes(x = ring, y = valores, fill = AP_cat)) +
  geom_col(
    position  = "fill",
    width     = 1,
    color     = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(label = label3),
    position = position_fill(vjust = 0.5),
    size     = 3.5,
    color    = "white",
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = paleta_ap, 
    name = "Protected area/ category"
  ) +
  scale_x_continuous(
    breaks = NULL,
    limits = c(0.5, 3.5)
  ) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(
    # Textos de la leyenda y título de leyenda alineados en tamaño con el Panel A
    legend.title = element_text(size = 15, face = "bold", color = "black"),
    legend.text  = element_text(size = 12, color = "black"),
    legend.position = "right"
  )

# -----------------------------------------------------------------------------
# 3. COMPOSICIÓN MULTI-PANEL Y EXPORTACIÓN
# -----------------------------------------------------------------------------

mapa_final_ap_publicacion <- mapa_completeness + donut_ap +
  plot_layout(ncol = 2, widths = c(1.2, 1)) +
  plot_annotation(
    tag_levels = 'A',
    tag_suffix = '.',
    theme = theme(
      plot.tag = element_text(face = "bold", size = 16, hjust = 0, vjust = 1)
    )
  )

ruta_base <- "./data/maxent/AP_especies/mapa_leaflet/"
dir.create(ruta_base, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = paste0(ruta_base, "Figura_Completeness_AP.pdf"),
  plot = mapa_final_ap_publicacion,
  width = 20,
  height = 9,
  useDingbats = FALSE
)

ggsave(
  filename = paste0(ruta_base, "Figura_Completeness_AP.png"),
  plot = mapa_final_ap_publicacion,
  width = 20,
  height = 9,
  dpi = 300
)

cat("\n✓ Mapa de completeness + anillo doble exportado con tipografías unificadas.\n")