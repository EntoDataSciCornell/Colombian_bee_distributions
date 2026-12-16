# =============================================================================
# MAPA DE RIQUEZA CON ENCUADRE AMPLIADO Y INSETS EN EL MARGEN OCEÁNICO
# Estilo de publicación unificado con capas continentales y de áreas protegidas
# =============================================================================

options(bitmapType = 'cairo')

# -----------------------------------------------------------------------------
# 1. LIBRERÍAS Y CONFIGURACIÓN INICIAL
# -----------------------------------------------------------------------------

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(scales)
library(ggspatial)
library(patchwork) # Requerido para superponer los insets en el margen

dir.create("./data/maxent/finalmaps", recursive = TRUE, showWarnings = FALSE)

ruta_base <- "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/data/maxent/output_just_ecoregions"

# Leer croquis / departamentos de Colombia
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp", quiet = TRUE) %>%
  st_transform(crs = 4326) %>%
  st_make_valid()

# Plantilla raster ajustada al área total
extent_colombia <- ext(vect(colombiacroquis))
plantilla <- rast(extent_colombia, resolution = 0.008333, crs = "EPSG:4326")

# -----------------------------------------------------------------------------
# 2. PROCESAMIENTO RÁPIDO DE RIQUEZA (ACUMULACIÓN POR MATRIZ)
# -----------------------------------------------------------------------------

carpetas_especies <- list.dirs(path = ruta_base, full.names = TRUE, recursive = FALSE)
cat("Se encontraron", length(carpetas_especies), "carpetas de especies\n")

riqueza_matrix <- matrix(0, nrow = nrow(plantilla), ncol = ncol(plantilla))

for(i in 1:length(carpetas_especies)) {
  especie_actual <- basename(carpetas_especies[i])

  archivo_relax     <- file.path(carpetas_especies[i], paste0(especie_actual, "_MCC_binary_relax.tif"))
  archivo_alphahull <- file.path(carpetas_especies[i], paste0(especie_actual, "_alphahull_ecoregions_binary.tif"))
  archivo_buffer    <- file.path(carpetas_especies[i], paste0(especie_actual, "_buffer5km_ecoregions_binary.tif"))

  if(file.exists(archivo_relax)) {
    archivo_usar <- archivo_relax
  } else if(file.exists(archivo_alphahull)) {
    archivo_usar <- archivo_alphahull
  } else if(file.exists(archivo_buffer)) {
    archivo_usar <- archivo_buffer
  } else {
    next
  }

  tryCatch({
    r <- rast(archivo_usar)
    if(!hasValues(r)) next

    r[is.nan(r)] <- NA
    r_binario <- ifel(r == 1, 1, 0)

    if (crs(r_binario, describe=TRUE)$code != crs(plantilla, describe=TRUE)$code) {
      r_binario <- project(r_binario, plantilla, method = "near")
    }

    r_ajustado <- resample(r_binario, plantilla, method = "near")
    r_matrix <- as.matrix(r_ajustado, wide = TRUE)
    r_matrix[is.na(r_matrix)] <- 0

    riqueza_matrix <- riqueza_matrix + r_matrix

    if(i %% 20 == 0) cat("✓ Procesadas", i, "de", length(carpetas_especies), "especies\n")
    if(i %% 50 == 0) gc()

  }, error = function(e) {})
}

# Convertir matriz a raster y enmascarar
riqueza_final <- rast(plantilla)
values(riqueza_final) <- as.vector(t(riqueza_matrix))

colombia_vect <- vect(colombiacroquis)
mascara_colombia <- rasterize(colombia_vect, plantilla, field = 1)
riqueza_masked <- mask(riqueza_final, mascara_colombia)

# Guardar GeoTIFF
writeRaster(riqueza_masked, "./data/maxent/finalmaps/map_spp_richness_relax.tif", overwrite = TRUE)

# -----------------------------------------------------------------------------
# 3. PREPARACIÓN DE DATOS Y ESTILOS PARA GGPLOT
# -----------------------------------------------------------------------------

df_riqueza <- as.data.frame(riqueza_masked, xy = TRUE, na.rm = TRUE)
colnames(df_riqueza)[3] <- "Riqueza"
df_riqueza <- df_riqueza %>% filter(Riqueza > 0 & is.finite(Riqueza))

paleta_grafico <- colorRampPalette(c("#f7fcf5", "yellow", "orange", "red", "darkred"))
max_riqueza <- max(df_riqueza$Riqueza, na.rm = TRUE)

# Tema estándar para mantener coherencia estricta con el mapa de áreas protegidas
tema_estandar <- theme_bw(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#eef4f8"), # Azul del océano
    panel.grid.major = element_line(color = "white", linewidth = 0.2), # Retícula
    plot.margin      = margin(5, 5, 5, 5)
  )

# -----------------------------------------------------------------------------
# 4. MAPA PRINCIPAL (ENCUADRE AMPLIADO A 83° W)
# -----------------------------------------------------------------------------

xlim_main <- c(-83.0, -66.0) # Ampliado a -83.0 para dar margen oceánico libre
ylim_main <- c(-5.2, 13.0)

mapa_principal <- ggplot() +
  # CONTINENTE: Fondo claro con bordes grises suaves
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.5) +

  # CAPA RASTER DE RIQUEZA
  geom_raster(data = df_riqueza, aes(x = x, y = y, fill = Riqueza), alpha = 0.9) +

  # ESCALA DE COLOR CONTINUA Y UNIFICADA
  scale_fill_gradientn(
    colours = paleta_grafico(100),
    limits = c(0, max_riqueza),
    na.value = "transparent",
    name = "Potential\nspecies\nrichness"
  ) +

  # ELEMENTOS CARTOGRÁFICOS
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
    legend.position  = "right",
    legend.title     = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 9),
    axis.title       = element_text(size = 11, face = "bold"),
    axis.text        = element_text(size = 9)
  )

# -----------------------------------------------------------------------------
# 5. MAPAS INSETS (SAN ANDRÉS Y PROVIDENCIA)
# -----------------------------------------------------------------------------

# Inset 1: San Andrés
mapa_sa <- ggplot() +
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.4) +
  geom_raster(data = df_riqueza, aes(x = x, y = y, fill = Riqueza), alpha = 0.9) +
  scale_fill_gradientn(colours = paleta_grafico(100), limits = c(0, max_riqueza), na.value = "transparent", guide = "none") +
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
  geom_sf(data = colombiacroquis, fill = "#f9f9f6", color = "#dcdcdc", linewidth = 0.4) +
  geom_raster(data = df_riqueza, aes(x = x, y = y, fill = Riqueza), alpha = 0.9) +
  scale_fill_gradientn(colours = paleta_grafico(100), limits = c(0, max_riqueza), na.value = "transparent", guide = "none") +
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
# 6. COMPOSICIÓN FINAL (INSETS EN EL MARGEN OCEÁNICO OESTE)
# -----------------------------------------------------------------------------

# Al ampliar a -83.0° W, los insets se ubican entre el 2% y el 36% del ancho del mapa,
# quedando completamente suspendidos sobre el océano sin tocar la masa continental ni la costa.
mapa_completo <- mapa_principal +
  inset_element(mapa_sa,   left = 0.03, bottom = 0.72, right = 0.19, top = 0.96) +
  inset_element(mapa_prov, left = 0.20, bottom = 0.72, right = 0.36, top = 0.96)

# -----------------------------------------------------------------------------
# 7. EXPORTACIÓN
# -----------------------------------------------------------------------------

ruta_salida <- "./data/maxent/finalmaps/"

ggsave(
  filename = paste0(ruta_salida, "map_spp_richness_relax+sub30spp_cleaned.pdf"),
  plot = mapa_completo,
  width = 10,
  height = 9,
  useDingbats = FALSE
)

ggsave(
  filename = paste0(ruta_salida, "map_spp_richness_relax+sub30spp_cleaned.png"),
  plot = mapa_completo,
  width = 10,
  height = 9,
  dpi = 300
)

cat("\n✓ Mapa generado con encuadre ampliado e insets completamente despejados del continente.\n")