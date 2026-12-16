library(terra)
library(raster)
library(ggplot2)
library(sf)
library(ggspatial)
library(here)
library(dplyr)
library(readr)

ruta_base <- "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/data/maxent/output_just_ecoregions"

# Crear plantilla
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp")
colombiacroquis <- st_transform(colombiacroquis, crs = 4326)  # Asegurar CRS correcto

extent_colombia <- ext(vect(colombiacroquis))
plantilla <- rast(extent_colombia, resolution = 0.008333, crs = "EPSG:4326")

mpio <- st_read("./data/COLOMBIA/mpio/MGN_ADM_MPIO_GRAFICO.shp")

san_andres <- mpio %>%
  filter(grepl("SAN ANDRÉS", dpto_cnmbr, ignore.case = TRUE)) %>%
  filter(grepl("SAN ANDRÉS", mpio_cnmbr, ignore.case = TRUE)) %>%
  st_transform(crs=4326) %>%
  st_union
san_andres_shp <- san_andres %>% vect()

providencia <- mpio %>%
  filter(grepl("SAN ANDRÉS", dpto_cnmbr, ignore.case = TRUE)) %>%
  filter(grepl("PROVIDENCIA", mpio_cnmbr, ignore.case = TRUE)) %>%
  st_transform(crs=4326) %>%
  st_union
providencia_shp <- providencia %>% vect()

# Obtener lista de carpetas de especies
carpetas_especies <- read_csv("./data/spp_productive_meliponini.csv", col_names = FALSE, show_col_types = FALSE) %>%
  pull(1)%>%                 # Extrae la primera columna como vector
  file.path(ruta_base, .)

cat("Se encontraron", length(carpetas_especies), "carpetas de especies\n")

# CREAR MATRIZ EN MEMORIA
riqueza_matrix <- matrix(0, nrow = nrow(plantilla), ncol = ncol(plantilla))

especies_procesadas <- c()
especies_error <- c()
especies_sin_archivo <- c()

# PROCESAR CADA ESPECIE
for(i in 1:length(carpetas_especies)) {
  # Extraer nombre de la especie desde el nombre de la carpeta
  especie_actual <- basename(carpetas_especies[i])
  
  # Buscar primero el archivo MCC_binary_cons
  archivo_cons <- file.path(carpetas_especies[i],
                            paste0(especie_actual, "_MCC_binary_cons.tif"))
  
  # Si no existe, buscar el archivo ENM_ecoregions_1
  # archivo_alphahull <- file.path(carpetas_especies[i],
  #                                paste0(especie_actual, "_ENM_ecoregions_1.tif"))
  archivo_alphahull <- file.path(carpetas_especies[i],
                                 paste0(especie_actual, "_alphahull_ecoregions_binary.tif"))
  
  archivo_buffer <- file.path(carpetas_especies[i],
                              paste0(especie_actual, "_buffer5km_ecoregions_binary.tif"))
  
  # Determinar qué archivo usar
  if(file.exists(archivo_cons)) {
    archivo_usar <- archivo_cons
    tipo_archivo <- "MCC_binary_cons"
  } else if(file.exists(archivo_alphahull)) {
    archivo_usar <- archivo_alphahull
    tipo_archivo <- "alphahull"
  } else if(file.exists(archivo_buffer)) {
    archivo_usar <- archivo_buffer
    tipo_archivo <- "buffer"
  } else {
    cat("✗ No se encontró archivo para:", especie_actual, "\n")
    especies_sin_archivo <- c(especies_sin_archivo, especie_actual)
    next
  }
  
  tryCatch({
    # Leer el raster (ya está en binario)
    r <- rast(archivo_usar)
    
    if(!hasValues(r)) {
      cat("✗ Sin valores:", especie_actual, "\n")
      especies_error <- c(especies_error, especie_actual)
      next
    }
    
    # DIAGNÓSTICO: Ver valores únicos del raster original
    if(i <= 3) {  # Solo para las primeras 3 especies
      cat("Especie:", especie_actual, "- Valores únicos:",
          paste(unique(values(r))[1:10], collapse=", "), "\n")
    }
    
    # NO convertir NA a 0 todavía - mantener NA para que no se sumen
    # Solo convertir NaN a NA
    r[is.nan(r)] <- NA
    
    # Asegurar que el raster sea binario (0 o 1)
    # Si tiene valores diferentes, convertirlos
    r_binario <- ifel(r == 1, 1, 0)
    
    # Reproyectar si es necesario
    if (crs(r_binario, describe=TRUE)$code != crs(plantilla, describe=TRUE)$code) {
      r_binario <- project(r_binario, plantilla, method = "near")
    }
    
    # Resamplear
    r_ajustado <- resample(r_binario, plantilla, method = "near")
    
    # CONVERTIR A MATRIZ Y SUMAR
    # AQUÍ está el cambio clave: solo convertir NA a 0 DESPUÉS de resamplear
    r_matrix <- as.matrix(r_ajustado, wide = TRUE)
    r_matrix[is.na(r_matrix)] <- 0
    
    # Verificar que hay presencias
    n_presencias <- sum(r_matrix == 1)
    if(n_presencias == 0) {
      cat("⚠ Advertencia:", especie_actual, "no tiene presencias (todo ceros)\n")
    }
    
    riqueza_matrix <- riqueza_matrix + r_matrix
    
    especies_procesadas <- c(especies_procesadas, especie_actual)
    
    if(i %% 10 == 0) {
      cat("✓ Procesadas", i, "de", length(carpetas_especies), "especies\n")
      cat("  Riqueza actual - Min:", min(riqueza_matrix), "Max:", max(riqueza_matrix), "\n")
      cat("  Último archivo usado:", tipo_archivo, "\n")
    }
    
    # Limpiar memoria cada 50 especies
    if(i %% 50 == 0) {
      gc()
    }
    
  }, error = function(e) {
    cat("✗ Error en:", especie_actual, "-", e$message, "\n")
    especies_error <- c(especies_error, especie_actual)
  })
}

# CONVERTIR LA MATRIZ FINAL A RASTER
cat("\n=== Convirtiendo matriz a raster ===\n")
riqueza_final <- rast(plantilla)
values(riqueza_final) <- as.vector(t(riqueza_matrix))

# DIAGNÓSTICO DETALLADO
cat("\n=== DIAGNÓSTICO DETALLADO ===\n")
cat("Especies procesadas:", length(especies_procesadas), "\n")
cat("Especies sin archivo:", length(especies_sin_archivo), "\n")
cat("Especies con error:", length(especies_error), "\n")

# Ver distribución de valores
valores_riqueza <- values(riqueza_final)
cat("\nEstadísticas de riqueza ANTES de máscara:\n")
cat("Min:", min(valores_riqueza, na.rm = TRUE), "\n")
cat("Max:", max(valores_riqueza, na.rm = TRUE), "\n")
cat("Media:", mean(valores_riqueza, na.rm = TRUE), "\n")
cat("Celdas con riqueza > 0:", sum(valores_riqueza > 0, na.rm = TRUE), "\n")
cat("Celdas totales:", length(valores_riqueza), "\n")

# Ver tabla de frecuencias
tabla_freq <- table(valores_riqueza)
cat("\nDistribución de valores de riqueza:\n")
print(head(tabla_freq, 20))

# Aplicar máscara de Colombia
# IMPORTANTE: Convertir ceros fuera de Colombia a NA
colombia_vect <- vect(colombiacroquis)

# Crear máscara donde Colombia = 1, fuera = NA
mascara_colombia <- rasterize(colombia_vect, plantilla, field = 1)

# Aplicar la máscara: mantener valores dentro de Colombia, NA fuera
riqueza_masked <- mask(riqueza_final, mascara_colombia)

cat("\nEstadísticas de riqueza DESPUÉS de máscara:\n")
riqueza_vals <- values(riqueza_masked)
cat("Min:", min(riqueza_vals, na.rm = TRUE), "\n")
cat("Max:", max(riqueza_vals, na.rm = TRUE), "\n")
cat("Media:", mean(riqueza_vals, na.rm = TRUE), "\n")
cat("Celdas con datos:", sum(!is.na(riqueza_vals)), "\n")
cat("Celdas con riqueza > 0:", sum(riqueza_vals > 0, na.rm = TRUE), "\n")

# Guardar versión final
writeRaster(riqueza_masked, "./data/maxent/finalmaps/map_prod_meliponini_cons.tif", overwrite = TRUE)

# Estadísticas solo de celdas con riqueza > 0
riqueza_vals_positivos <- riqueza_vals[riqueza_vals > 0 & !is.na(riqueza_vals)]
if(length(riqueza_vals_positivos) > 0) {
  cat("\nEstadísticas de celdas CON riqueza (>0):\n")
  cat("Min:", min(riqueza_vals_positivos), "Max:", max(riqueza_vals_positivos),
      "Media:", round(mean(riqueza_vals_positivos), 2), "\n")
  cat("Distribución (primeros 20 valores únicos):\n")
  print(table(riqueza_vals_positivos)[1:20])
} else {
  cat("\n⚠️ ADVERTENCIA: No hay celdas con riqueza > 0\n")
}

# Guardar log de especies procesadas
log_especies <- data.frame(
  especie = c(especies_procesadas, especies_sin_archivo, especies_error),
  estado = c(rep("Procesada", length(especies_procesadas)),
             rep("Sin archivo", length(especies_sin_archivo)),
             rep("Error", length(especies_error)))
)
write.csv(log_especies, "./data/maxent/finalmaps/log_map_prod_meliponini_cons.csv", row.names = FALSE)

# ===== CREAR MAPA CON GGPLOT2 =====

df2 <- stack("./data/mapindata/sas/col_sat8.tif") %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = col_sat8_1, Green = col_sat8_2, Blue = col_sat8_3)

# Convertir riqueza a dataframe
df_riqueza <- as.data.frame(riqueza_masked, xy = TRUE, na.rm = TRUE)  # na.rm = TRUE para eliminar NAs
colnames(df_riqueza)[3] <- "Riqueza"

# Filtrar solo valores > 0
df_riqueza <- df_riqueza %>%
  filter(Riqueza > 0 & is.finite(Riqueza))

cat("\n=== DATOS PARA GRÁFICO ===\n")
cat("Filas en df_riqueza:", nrow(df_riqueza), "\n")
if(nrow(df_riqueza) > 0) {
  cat("Rango de riqueza para graficar:", range(df_riqueza$Riqueza, na.rm = TRUE), "\n")
  cat("Primeras 10 filas:\n")
  print(head(df_riqueza, 10))
} else {
  stop("ERROR: df_riqueza está vacío - no hay datos para graficar")
}

# San Andrés y Providencia
dfsa_or <- stack(paste0(here(), r"(/data/mapindata/sas/sa_sat14.tif)"))
dfsa <- dfsa_or %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = sa_sat14_1, Green = sa_sat14_2, Blue = sa_sat14_3)

dfpr_or <- stack(paste0(here(), r"(/data/mapindata/sas/pr_sat14.tif)"))
dfpr <- dfpr_or %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = pr_sat14_1, Green = pr_sat14_2, Blue = pr_sat14_3)

df_riqueza_SA <- mask(riqueza_final, san_andres_shp) %>%
  as.data.frame(xy = TRUE, na.rm = TRUE)
colnames(df_riqueza_SA)[3] <- "Riqueza"
df_riqueza_SA <- df_riqueza_SA %>%
  filter(Riqueza > 0 & is.finite(Riqueza))

df_riqueza_PR <- mask(riqueza_final, providencia_shp) %>%
  as.data.frame(xy = TRUE, na.rm = TRUE)
colnames(df_riqueza_PR)[3] <- "Riqueza"
df_riqueza_PR <- df_riqueza_PR %>%
  filter(Riqueza > 0 & is.finite(Riqueza))

# Calcular midpoint dinámicamente
midpoint_val <- max(df_riqueza$Riqueza, na.rm = TRUE) / 2

sa_map <- ggplot() +
  geom_raster(data = dfsa,
              aes(x = x, y = y),
              fill = rgb(r = dfsa$Red,
                         g = dfsa$Green,
                         b = dfsa$Blue,
                         maxColorValue = 255),
              show.legend = FALSE) +
  {if(nrow(df_riqueza_SA) > 0) {
    geom_raster(data = df_riqueza_SA,
                aes(x = x, y = y, fill = Riqueza),
                alpha = 0.5,
                show.legend = FALSE)
  }} +
  scale_fill_gradient2(name = "Número de especies",
                       low = "yellow",
                       mid = "orange",
                       high = "red",
                       midpoint = midpoint_val,
                       space = "Lab",
                       na.value = "transparent",
                       guide = "colourbar",
                       aesthetics = "fill") +
  coord_sf(crs = crs(dfsa_or), expand = FALSE) +
  scale_x_continuous(n.breaks = 3) +
  scale_y_continuous(n.breaks = 3) +
  annotation_scale(location = "bl",
                   pad_x = unit(0.2, "cm"),
                   pad_y = unit(0.05, "cm"),
                   text_family = "serif",
                   height = unit(0.07, "cm"),
                   text_cex = 0.5) +
  theme_void(base_family = "serif") +
  theme(panel.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
        plot.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
        axis.text = element_text(size = 4),
        axis.title = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        plot.margin = margin(5, 5, 5, 5, "pt"))

sa_grob <- ggplotGrob(sa_map)

pr_map <- ggplot() +
  geom_raster(data = dfpr,
              aes(x = x, y = y),
              fill = rgb(r = dfpr$Red,
                         g = dfpr$Green,
                         b = dfpr$Blue,
                         maxColorValue = 255),
              show.legend = FALSE) +
  {if(nrow(df_riqueza_PR) > 0) {
    geom_raster(data = df_riqueza_PR,
                aes(x = x, y = y, fill = Riqueza),
                alpha = 0.5,
                show.legend = FALSE)
  }} +
  scale_fill_gradient2(name = "Número de especies",
                       low = "yellow",
                       mid = "orange",
                       high = "red",
                       midpoint = midpoint_val,
                       space = "Lab",
                       na.value = "transparent",
                       guide = "colourbar",
                       aesthetics = "fill") +
  coord_sf(crs = crs(dfpr_or), expand = FALSE) +
  scale_x_continuous(n.breaks = 3) +
  scale_y_continuous(n.breaks = 3) +
  annotation_scale(location = "bl",
                   pad_x = unit(0.2, "cm"),
                   pad_y = unit(0.05, "cm"),
                   text_family = "serif",
                   height = unit(0.07, "cm"),
                   text_cex = 0.5) +
  theme_void(base_family = "serif") +
  theme(panel.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
        plot.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
        axis.text = element_text(size = 4),
        axis.title = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        plot.margin = margin(5, 5, 5, 5, "pt"))

pr_grob <- ggplotGrob(pr_map)

# Crear el mapa principal
mapa_riqueza <- ggplot() +
  geom_raster(data = df2,
              aes(x = x, y = y),
              fill = rgb(r = df2$Red, g = df2$Green, b = df2$Blue, maxColorValue = 255),
              show.legend = FALSE) +
  geom_sf(data = colombiacroquis,
          color = "darkgray",
          fill = NA,
          linewidth = 0.5) +
  geom_raster(data = df_riqueza,
              aes(x = x, y = y, fill = Riqueza),
              alpha = 0.5) +
  scale_fill_gradient2(name = "Número de especies",
                       low = "yellow",
                       mid = "orange",
                       high = "red",
                       midpoint = midpoint_val,
                       space = "Lab",
                       na.value = "transparent",
                       guide = "colourbar",
                       aesthetics = "fill") +
  theme_classic(base_family = "serif") +
  xlab("Longitud") +
  ylab("Latitud") +
  labs(title = paste("Mapa de Riqueza potencial de", length(especies_procesadas),
                     "especies de Abejas sin aguijon productivas en Colombia")) +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
  annotation_north_arrow(location = "tl",
                         which_north = "true",
                         pad_x = unit(15, "cm"),
                         pad_y = unit(2, "cm"),
                         style = north_arrow_fancy_orienteering(text_family = "serif"),
                         width = unit(1.2, "cm"),
                         height = unit(1.2, "cm")) +
  annotation_scale(pad_x = unit(0.8, "cm"),
                   pad_y = unit(1, "cm")) +
  annotation_custom(grob = sa_grob,
                    xmin = -81,
                    xmax = -78,
                    ymin = 9,
                    ymax = 12) +
  annotation_custom(grob = pr_grob,
                    xmin = -81,
                    xmax = -78,
                    ymin = 11.1,
                    ymax = 14.1) +
  annotate("text", x = -79.35, y = 9, label = "San Andrés, Providencia\ny Santa Catalina",
           size = 3, family = "serif", hjust = 0.5)

ggsave(mapa_riqueza,
       file = "./data/maxent/finalmaps/map_prod_meliponini_cons.pdf",
       width = 3000,
       height = 3000,
       units = "px")

cat("\n✓ Mapa guardado en ./data/maxent/finalmaps/mapa_riqueza_abejas_binarios.pdf\n")
