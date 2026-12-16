library(terra)
library(raster)
library(ggplot2)
library(sf)
library(ggspatial)
library(here)
library(dplyr)
library(readr)

# ===== CARGAR ESPECIES =====
data <- read_csv("data/beedata-full_22dic.csv",
                 quote = "\"",
                 show_col_types = FALSE)

data <- data %>%
  filter(!is.na(species) & species != "" &
           !is.na(decimalLatitude) & decimalLatitude != "" &
           !is.na(decimalLongitude) & decimalLongitude != "")

species_names <- sort(unique(data$species))
#species_names <- read_csv("./data/spp_remodel.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
#species_names <- c("Rhathymus atitlanicus")
cat("Total de especies a procesar:", length(species_names), "\n")
cat("Especies:", paste(species_names, collapse = ", "), "\n\n")

# ===== CONFIGURACIÓN GLOBAL =====
ruta_base <- "/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main/data/maxent/output_just_ecoregions"

# Cargar datos geográficos una sola vez (fuera del loop)
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp")
colombiacroquis <- st_transform(colombiacroquis, crs = 4326)

colombia_buffered <- st_buffer(colombiacroquis, dist = 0.32)

mpio <- st_read("./data/COLOMBIA/mpio/MGN_ADM_MPIO_GRAFICO.shp")

san_andres <- mpio %>%
  filter(grepl("SAN ANDRÉS", dpto_cnmbr, ignore.case = TRUE)) %>%
  filter(grepl("SAN ANDRÉS", mpio_cnmbr, ignore.case = TRUE)) %>%
  st_transform(crs = 4326) %>%
  st_union()
san_andres_shp <- san_andres %>% vect()

providencia <- mpio %>%
  filter(grepl("SAN ANDRÉS", dpto_cnmbr, ignore.case = TRUE)) %>%
  filter(grepl("PROVIDENCIA", mpio_cnmbr, ignore.case = TRUE)) %>%
  st_transform(crs = 4326) %>%
  st_union()
providencia_shp <- providencia %>% vect()

df2 <- stack("./data/mapindata/sas/col_sat8.tif") %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = col_sat8_1, Green = col_sat8_2, Blue = col_sat8_3)

dfsa_or <- stack(paste0(here(), r"(/data/mapindata/sas/sa_sat14.tif)"))
dfsa <- dfsa_or %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = sa_sat14_1, Green = sa_sat14_2, Blue = sa_sat14_3)

dfpr_or <- stack(paste0(here(), r"(/data/mapindata/sas/pr_sat14.tif)"))
dfpr <- dfpr_or %>%
  as.data.frame(xy = TRUE) %>%
  rename(Red = pr_sat14_1, Green = pr_sat14_2, Blue = pr_sat14_3)

# ===== LOOP PRINCIPAL =====
resultados <- data.frame(especie = character(), estado = character(), mensaje = character(), stringsAsFactors = FALSE)

for (i in 1:length(species_names)) {
#for (i in 430:430) {
#for (i in 611:611) {
  sp <- species_names[i]
  cat(sprintf("\n[%d/%d] Procesando: %s\n", i, length(species_names), sp))

  # 1. Definir los tres sufijos posibles en orden de prioridad
  end_file_1 <- "_ENM_prediction_Colombia_conselev.tif"
  end_file_2 <- "_alphahull_ecoregions_binary.tif"
  end_file_3 <- "_buffer5km_ecoregions_binary.tif"

  # 2. Construir las rutas completas para cada opción
  path_1 <- file.path(ruta_base, sp, paste0(sp, end_file_1))
  path_2 <- file.path(ruta_base, sp, paste0(sp, end_file_2))
  path_3 <- file.path(ruta_base, sp, paste0(sp, end_file_3))

  # 3. Evaluar en cascada cuál archivo existe realmente en el disco
  if (file.exists(path_1)) {
    end_file   <- end_file_1
    raster_path <- path_1
    consorelax <- "Conservative"
    cat("  ✓ Encontrado: Predicción modelada (MaxEnt)\n")

  } else if (file.exists(path_2)) {
    end_file   <- end_file_2
    raster_path <- path_2
    consorelax <- "Polygon"
    cat("  ⚠ No hay MaxEnt. Usando Alpha-hull ecorregiones\n")

  } else if (file.exists(path_3)) {
    end_file   <- end_file_3
    raster_path <- path_3
    consorelax <- "Buffer"
    cat("  ⚠ No hay MaxEnt ni Alpha-hull. Usando Buffer 5km ecorregiones\n")

  } else {
    cat("  ✗ Ninguno de los 3 archivos raster fue encontrado para:", sp, "\n")
    resultados <- bind_rows(resultados, data.frame(especie = sp, estado = "OMITIDA", mensaje = "No tiene ENM, Alpha-hull ni Buffer"))
    next
  }

  # Verificar que existe el archivo raster
  raster_path <- file.path(ruta_base, sp, paste0(sp, end_file))

  if (!file.exists(raster_path)) {
    cat("  ⚠ Archivo no encontrado, omitiendo:", raster_path, "\n")
    resultados <- bind_rows(resultados, data.frame(especie = sp, estado = "OMITIDA", mensaje = "Archivo raster no encontrado"))
    next
  }

  # Usar tryCatch para que un error en una especie no detenga el loop
  tryCatch({

    # Filtrar coordenadas de la especie actual y añadir un ID temporal
    puntos_sp <- data %>%
      filter(species == sp) %>%
      mutate(tmp_id = row_number())

    puntos_sf <- st_as_sf(puntos_sp, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

    # === NUEVO: Filtrar para dejar estrictamente los puntos DENTRO de Colombia ===
    puntos_sf <- st_filter(puntos_sf, colombia_buffered)

    # Filtrar puntos por islas y evaluar presencia real
    puntos_sa <- st_filter(puntos_sf, san_andres)
    en_san_andres <- nrow(puntos_sa) > 0

    puntos_pr <- st_filter(puntos_sf, providencia)
    en_providencia <- nrow(puntos_pr) > 0

    # Excluir los puntos insulares para dejar SOLO el continente
    puntos_continente <- puntos_sf %>%
      filter(!tmp_id %in% c(puntos_sa$tmp_id, puntos_pr$tmp_id))

    # Cargar raster
    riqueza_masked <- rast(raster_path)

    # Convertir a dataframe
    df_riqueza <- as.data.frame(riqueza_masked, xy = TRUE, na.rm = TRUE)
    colnames(df_riqueza)[3] <- "Riqueza"
    df_riqueza <- df_riqueza %>% filter(Riqueza > 0 & is.finite(Riqueza))

    if (nrow(df_riqueza) == 0) {
      cat("  ⚠ Sin datos válidos para graficar, omitiendo.\n")
      resultados <- bind_rows(resultados, data.frame(especie = sp, estado = "OMITIDA", mensaje = "df_riqueza vacío"))
      next
    }

    cat("  ✓ Filas en df_riqueza:", nrow(df_riqueza), "| Rango:", paste(round(range(df_riqueza$Riqueza), 4), collapse = " - "), "\n")

    midpoint_val <- max(df_riqueza$Riqueza, na.rm = TRUE) / 2

    # ----- Mapa San Andrés (Solo si tiene puntos) -----
    if (en_san_andres) {
      df_riqueza_SA <- mask(riqueza_masked, san_andres_shp) %>%
        as.data.frame(xy = TRUE, na.rm = TRUE)
      colnames(df_riqueza_SA)[3] <- "Riqueza"
      df_riqueza_SA <- df_riqueza_SA %>% filter(Riqueza > 0 & is.finite(Riqueza))

      sa_map <- ggplot() +
        geom_raster(data = dfsa,
                    aes(x = x, y = y),
                    fill = rgb(r = dfsa$Red, g = dfsa$Green, b = dfsa$Blue, maxColorValue = 255),
                    show.legend = FALSE) +
        {if (nrow(df_riqueza_SA) > 0)
          geom_raster(data = df_riqueza_SA, aes(x = x, y = y, fill = Riqueza), alpha = 0.5, show.legend = FALSE)} +
        # === MODIFICADO: Puntos color gris oscuro y tamaño 0.6 ===
        geom_sf(data = puntos_sa, color = "black", size = 0.4, alpha = 0.8, show.legend = FALSE) +
        scale_fill_gradient2(name = "Probability",
                             low = "yellow", mid = "orange", high = "red",
                             midpoint = midpoint_val, na.value = "transparent") +
        coord_sf(crs = crs(dfsa_or), expand = FALSE) +
        scale_x_continuous(n.breaks = 3) +
        scale_y_continuous(n.breaks = 3) +
        annotation_scale(location = "bl", pad_x = unit(0.2, "cm"), pad_y = unit(0.05, "cm"),
                         text_family = "serif", height = unit(0.07, "cm"), text_cex = 0.5) +
        theme_void(base_family = "serif") +
        theme(panel.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
              plot.background  = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
              axis.text = element_text(size = 4), axis.title = element_blank(),
              axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
              plot.margin = margin(5, 5, 5, 5, "pt"))

      sa_grob <- ggplotGrob(sa_map)
    }

    # ----- Mapa Providencia (Solo si tiene puntos) -----
    if (en_providencia) {
      df_riqueza_PR <- mask(riqueza_masked, providencia_shp) %>%
        as.data.frame(xy = TRUE, na.rm = TRUE)
      colnames(df_riqueza_PR)[3] <- "Riqueza"
      df_riqueza_PR = df_riqueza_PR %>% filter(Riqueza > 0 & is.finite(Riqueza))

      pr_map <- ggplot() +
        geom_raster(data = dfpr,
                    aes(x = x, y = y),
                    fill = rgb(r = dfpr$Red, g = dfpr$Green, b = dfpr$Blue, maxColorValue = 255),
                    show.legend = FALSE) +
        {if (nrow(df_riqueza_PR) > 0)
          geom_raster(data = df_riqueza_PR, aes(x = x, y = y, fill = Riqueza), alpha = 0.5, show.legend = FALSE)} +
          geom_sf(data = puntos_pr, color = "black", size = 0.4, alpha = 0.8, show.legend = FALSE) +
        scale_fill_gradient2(name = "Número de especies",
                             low = "yellow", mid = "orange", high = "red",
                             midpoint = midpoint_val, na.value = "transparent") +
        coord_sf(crs = crs(dfpr_or), expand = FALSE) +
        scale_x_continuous(n.breaks = 3) +
        scale_y_continuous(n.breaks = 3) +
        annotation_scale(location = "bl", pad_x = unit(0.2, "cm"), pad_y = unit(0.05, "cm"),
                         text_family = "serif", height = unit(0.07, "cm"), text_cex = 0.5) +
        theme_void(base_family = "serif") +
        theme(panel.background = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
              plot.background  = element_rect(fill = "transparent", color = "transparent", linewidth = 0.5),
              axis.text = element_text(size = 4), axis.title = element_blank(),
              axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
              plot.margin = margin(5, 5, 5, 5, "pt"))

      pr_grob <- ggplotGrob(pr_map)
    }

    # ----- Mapa principal -----
    mapa_riqueza <- ggplot() +
      geom_raster(data = df2,
                  aes(x = x, y = y),
                  fill = rgb(r = df2$Red, g = df2$Green, b = df2$Blue, maxColorValue = 255),
                  show.legend = FALSE) +
      geom_sf(data = colombiacroquis, color = "darkgray", fill = NA, linewidth = 0.5) +
      geom_raster(data = df_riqueza, aes(x = x, y = y, fill = Riqueza), alpha = 0.5) +
      geom_sf(data = puntos_continente, color = "black", size = 0.4, alpha = 0.7, show.legend = FALSE) +
      scale_fill_gradient2(name = "Probability",
                           low = "yellow", mid = "orange", high = "red",
                           midpoint = midpoint_val, na.value = "transparent",
                           guide = "colourbar") +
      theme_classic(base_family = "serif") +
      xlab("Longitud") + ylab("Latitud") +
      # labs(title = paste("Predicted Distribution of ", sp,
      #                    "\nin Colombia (", consorelax, ")")) +
      labs(title = bquote(atop("Predicted Distribution of " ~ italic(.(sp)),
                               "in Colombia ("*.(consorelax)*")")))+
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
      annotation_north_arrow(location = "tl", which_north = "true",
                             pad_x = unit(15, "cm"), pad_y = unit(2, "cm"),
                             style = north_arrow_fancy_orienteering(text_family = "serif"),
                             width = unit(1.2, "cm"), height = unit(1.2, "cm")) +
      annotation_scale(pad_x = unit(0.8, "cm"), pad_y = unit(1, "cm"))

    # Agregar los minimapas e inscripción de texto condicionalmente
    if (en_san_andres) {
      mapa_riqueza <- mapa_riqueza +
        annotation_custom(grob = sa_grob, xmin = -81, xmax = -78, ymin = 9, ymax = 12)
    }

    if (en_providencia) {
      mapa_riqueza <- mapa_riqueza +
        annotation_custom(grob = pr_grob, xmin = -81, xmax = -78, ymin = 11.1, ymax = 14.1)
    }

    if (en_san_andres | en_providencia) {
      mapa_riqueza <- mapa_riqueza +
        annotate("text", x = -79.35, y = 9,
                 label = "San Andrés, Providencia\nand Santa Catalina",
                 size = 3, family = "serif", hjust = 0.5)
    }

    # Guardar
    out_path <- paste0("./data/maxent/finalmaps/map_pot_", sp, "_", consorelax, ".pdf")
    ggsave(mapa_riqueza, file = out_path, width = 3000, height = 3000, units = "px")

    cat("  ✓ Mapa guardado:", out_path, "\n")
    resultados <- bind_rows(resultados, data.frame(especie = sp, estado = "OK", mensaje = out_path))

  }, error = function(e) {
    cat("  ✗ ERROR en", sp, ":", conditionMessage(e), "\n")
    resultados <<- bind_rows(resultados, data.frame(especie = sp, estado = "ERROR", mensaje = conditionMessage(e)))
  })

} # fin loop

# ===== RESUMEN FINAL =====
cat("\n========== RESUMEN ==========\n")
cat("Total especies procesadas:", nrow(resultados), "\n")
cat("Exitosas : ", sum(resultados$estado == "OK"),      "\n")
cat("Omitidas : ", sum(resultados$estado == "OMITIDA"), "\n")
cat("Con error: ", sum(resultados$estado == "ERROR"),   "\n\n")
print(resultados)

# Guardar log
write_csv(resultados, "./data/maxent/finalmaps/log_mapas.csv")
cat("\n✓ Log guardado en: ./data/maxent/finalmaps/log_mapas.csv\n")