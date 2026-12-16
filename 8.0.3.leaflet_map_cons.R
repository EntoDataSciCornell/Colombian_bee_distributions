cat("\n#################CODIGO 8.0.2 preview########################\n")

library(terra)
library(dplyr)

setwd("/local/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

clean_occ_dir <- "data/maxent/output_just_ecoregions"
carpetas_especies <- list.dirs(clean_occ_dir, full.names = TRUE, recursive = FALSE)

areas_cons <- terra::vect("data/COLOMBIA/areas_cons/runap.shp")
ap_id_chr  <- as.character(areas_cons$ap_id)   # misma llave que usa el leaflet

lista_media <- list()
lista_tipo  <- list()

for (i in seq_along(carpetas_especies)) {
  sp <- basename(carpetas_especies[i])
  cat("Procesando", i, ":", sp, "\n")

  f_cons_bin  <- file.path(carpetas_especies[i], paste0(sp, "_MCC_binary_cons.tif"))
  f_alphahull <- file.path(carpetas_especies[i], paste0(sp, "_alphahull_ecoregions_binary.tif"))
  f_buffer    <- file.path(carpetas_especies[i], paste0(sp, "_buffer5km_ecoregions_binary.tif"))
  f_continuo  <- file.path(carpetas_especies[i], paste0(sp, "_ENM_prediction_Colombia_conselev.tif"))

  if (file.exists(f_cons_bin)) {
    tipo <- "modelo"
  } else if (file.exists(f_alphahull)) {
    tipo <- "poligono"
  } else if (file.exists(f_buffer)) {
    tipo <- "buffer"
  } else {
    next
  }

  lista_tipo[[length(lista_tipo) + 1]] <- data.frame(especie = sp, tipo = tipo)

  # Solo las especies con modelo tienen valor continuo
  if (tipo == "modelo" && file.exists(f_continuo)) {
    tryCatch({
      r <- rast(f_continuo)
      vals <- terra::extract(r, areas_cons, ID = TRUE)
      colnames(vals)[2] <- "valor"
      vals$ap_id_chr <- ap_id_chr[vals$ID]

      # Se agrupa por ap_id (no por fila) por si un mismo ap_id tiene varios polígonos
      media_ap <- vals %>%
        group_by(ap_id_chr) %>%
        summarise(media = mean(valor, na.rm = TRUE), .groups = "drop") %>%
        filter(!is.nan(media))

      if (nrow(media_ap) > 0) {
        media_ap$especie <- sp
        lista_media[[length(lista_media) + 1]] <- media_ap
      }
    }, error = function(e) cat("  ERROR en", sp, ":", e$message, "\n"))
  }
}

media_df <- bind_rows(lista_media) %>%
  mutate(media = round(media, 3)) %>%
  select(especie, ap_id_chr, media)
tipo_df <- bind_rows(lista_tipo)

write.csv(media_df, "data/maxent/AP_especies/media_potencial_por_ap_cons.csv",
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tipo_df, "data/maxent/AP_especies/tipo_modelo_por_especie_cons.csv",
          row.names = FALSE, fileEncoding = "UTF-8")

cat("Listo. Especies con media:", length(unique(media_df$especie)), "\n")



cat("\n#################CODIGO 8.0.2########################\n")


library(leaflet)
library(sf)
library(terra)
library(dplyr)
library(htmltools)

# 1. Leer las matrices
matriz_potential <- read.csv("./data/maxent/AP_especies/matriz_potencial_ap_cons.csv",
                             row.names = 1, check.names = FALSE)
matriz_effective <- read.csv("./data/maxent/AP_especies/matriz_effective_ap.csv",
                             row.names = 1, check.names = FALSE)

# Arreglar caracteres (nota: esto NO repara duplicados por encoding, solo evita
# problemas de marca de encoding; el fix real de duplicados va abajo)
colnames(matriz_potential) <- iconv(colnames(matriz_potential), from = "UTF-8", to = "UTF-8")
colnames(matriz_effective) <- iconv(colnames(matriz_effective), from = "UTF-8", to = "UTF-8")

###############################################
# === CORRECCIÓN CLAVE 0 (NUEVO): Fusionar columnas
# duplicadas conceptualmente (mismo ap_id, texto distinto
# por corrupción de encoding, ej "<U+2013>" vs "–") en
# AMBAS matrices, ANTES de calcular cualquier riqueza ===
###############################################

extraer_ap_id <- function(nombres) {
  sub(".*\\((\\d+)\\)\\s*$", "\\1", nombres)
}

fusionar_columnas_duplicadas <- function(matriz) {
  ap_ids <- extraer_ap_id(colnames(matriz))

  if (any(duplicated(ap_ids))) {
    ap_ids_unicos <- unique(ap_ids)

    matriz_fusionada <- sapply(ap_ids_unicos, function(id) {
      cols_mismo_id <- which(ap_ids == id)
      if (length(cols_mismo_id) > 1) {
        apply(matriz[, cols_mismo_id, drop = FALSE], 1, max, na.rm = TRUE)
      } else {
        matriz[, cols_mismo_id]
      }
    })

    filas_originales <- rownames(matriz)
    matriz <- as.data.frame(matriz_fusionada)
    rownames(matriz) <- filas_originales
    colnames(matriz) <- ap_ids_unicos   # colnames = ap_id puro, se usa como llave estable
  } else {
    colnames(matriz) <- ap_ids   # también normalizamos a ap_id puro aunque no haya duplicados
  }

  return(matriz)
}

cat("Columnas ANTES de fusionar - Potencial:", ncol(matriz_potential),
    " Efectiva:", ncol(matriz_effective), "\n")

matriz_potential <- fusionar_columnas_duplicadas(matriz_potential)
matriz_effective <- fusionar_columnas_duplicadas(matriz_effective)

cat("Columnas DESPUÉS de fusionar - Potencial:", ncol(matriz_potential),
    " Efectiva:", ncol(matriz_effective), "\n")


####################################################################################################
cat("AÑADIDO PARA MEDIA POR MODELO EN AREAS PROT.")
# === NUEVO: media de la distribución potencial por especie y área protegida ===
media_df <- read.csv("./data/maxent/AP_especies/media_potencial_por_ap_cons.csv",
                     colClasses = c(especie = "character", ap_id_chr = "character", media = "numeric"),
                     encoding = "UTF-8")
tipo_df  <- read.csv("./data/maxent/AP_especies/tipo_modelo_por_especie_cons.csv",
                     stringsAsFactors = FALSE, encoding = "UTF-8")

tipo_sp   <- setNames(tipo_df$tipo, tipo_df$especie)
media_key <- setNames(media_df$media, paste(media_df$especie, media_df$ap_id_chr, sep = "||"))

etiqueta_potencial <- function(sp, ap_id_val) {
  tipo <- unname(tipo_sp[sp])
  if (is.na(tipo)) return("")
  if (tipo == "modelo") {
    m <- unname(media_key[paste(sp, ap_id_val, sep = "||")])
    if (is.na(m)) return("media modelo=NA")
    return(paste0("media modelo=", sprintf("%.2f", m)))
  }
  if (tipo == "poligono") return("poligono")
  if (tipo == "buffer")   return("buffer")
  ""
}
cat("FINAL--AÑADIDO PARA MEDIA POR MODELO EN AREAS PROT.")



# A partir de aquí, colnames(matriz_potential) y colnames(matriz_effective)
# son el ap_id puro (texto numérico), NO el ap_nombre_id completo.

# 2. Leer shapefile de áreas protegidas
areas_cons <- vect("data/COLOMBIA/areas_cons/runap.shp")
areas_cons_sf <- st_as_sf(areas_cons)

# Limpiar texto del Shapefile
areas_cons_sf$ap_nombre <- iconv(areas_cons_sf$ap_nombre, from = "UTF-8", to = "UTF-8")

# === CORRECCIÓN CLAVE 1: Crear ap_nombre_id en el shapefile (SOLO para mostrar) ===
areas_cons_sf$ap_nombre_id <- paste0(areas_cons_sf$ap_nombre, " (", areas_cons_sf$ap_id, ")")

# === NUEVO: ap_id como texto, misma llave usada en las matrices ===
areas_cons_sf$ap_id_chr <- as.character(areas_cons_sf$ap_id)

# Asegurar CRS
areas_cons_sf <- st_transform(areas_cons_sf, crs = 4326)

# 3. Calcular riqueza por área protegida
riqueza_potential <- colSums(matriz_potential, na.rm = TRUE)
riqueza_effective <- colSums(matriz_effective, na.rm = TRUE)

# === CORRECCIÓN CLAVE 2 (MODIFICADO): dataframes con ap_id como llave, no ap_nombre_id ===
df_pot <- data.frame(
  ap_id_chr = names(riqueza_potential),
  n_potential = as.numeric(riqueza_potential)
)

df_eff <- data.frame(
  ap_id_chr = names(riqueza_effective),
  n_effective = as.numeric(riqueza_effective)
)

# === CORRECCIÓN CLAVE 2b: Unir por ap_id_chr (estable), NO por ap_nombre_id (texto) ===
riqueza_df <- full_join(df_pot, df_eff, by = "ap_id_chr")

riqueza_df$n_potential[is.na(riqueza_df$n_potential)] <- 0
riqueza_df$n_effective[is.na(riqueza_df$n_effective)] <- 0

# Función para obtener lista de especies por área protegida
# === MODIFICADO: recibe ap_id_chr, no ap_nombre_id, para buscar en las matrices ===
get_species_list <- function(ap_id_val, matriz, tipo) {
  if(ap_id_val %in% colnames(matriz)) {
    especies <- rownames(matriz)[matriz[, ap_id_val] == 1]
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

# Crear lista completa de especies usando ap_id_chr como llave del listado
# === MODIFICADO: la lista ahora se indexa por ap_id_chr, no por ap_nombre_id ===
especies_por_ap <- list()

for(ap_id_val in riqueza_df$ap_id_chr) {
  pot <- get_species_list(ap_id_val, matriz_potential, "Potential")
  eff <- get_species_list(ap_id_val, matriz_effective, "Effective")

  especies_por_ap[[ap_id_val]] <- rbind(pot, eff)
}

# === CORRECCIÓN CLAVE 3 (MODIFICADO): Unión final con el Shapefile usando ap_id_chr ===
areas_cons_sf <- areas_cons_sf %>%
  left_join(riqueza_df, by = c("ap_id_chr" = "ap_id_chr")) %>%
  mutate(
    ap_nombre = iconv(ap_nombre, from = "UTF-8", to = "UTF-8"),
    ap_categor = iconv(ap_categor, from = "UTF-8", to = "UTF-8"),
    n_potential = coalesce(n_potential, 0),
    n_effective = coalesce(n_effective, 0)
  )

# 4. Ordenar por superficie
areas_cons_sf <- areas_cons_sf %>%
  mutate(superficie = as.numeric(st_area(.))) %>%
  arrange(desc(superficie))

# 5. Crear paleta de colores
pal <- colorNumeric(
  palette = c("white", "yellow", "orange", "red", "darkred"),
  domain = areas_cons_sf$n_potential,
  na.color = "transparent"
)

# Función para crear popup
# === MODIFICADO: recibe ap_id_chr en vez de ap_nombre_id para buscar en la lista de especies ===
create_popup <- function(ap_id_val, ap_nombre_val, ap_categor_val, n_pot, n_eff) {

  especies_list <- especies_por_ap[[ap_id_val]]

  html_content <- paste0(
    "<div style='max-width: 400px; max-height: 400px; overflow-y: auto;'>",
    "<h4 style='margin-bottom: 10px;'><b>", ap_nombre_val, "</b></h4>",
    "<p style='margin: 0; color: #666; font-size: 13px;'><b>Categor&iacute;a:</b> ", ap_categor_val, "</p>",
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
        etiqueta <- etiqueta_potencial(sp, ap_id_val)
        html_content <- paste0(
          html_content, "<li><i>", sp, "</i>",
          if (nzchar(etiqueta)) paste0(" &nbsp;<span style='color:#555;'>(", etiqueta, ")</span>") else "",
          "</li>"
        )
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

# 6. Generar mapa Leaflet
mapa_leaflet <- leaflet(areas_cons_sf) %>%
  addProviderTiles(providers$Esri.WorldImagery, group = "Sat\u00e9lite") %>%
  addProviderTiles(providers$OpenStreetMap, group = "OpenStreetMap") %>%

  addPolygons(
    data = areas_cons_sf,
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
    # === MODIFICADO: se pasa ap_id_chr en vez de ap_nombre_id ===
    popup = ~lapply(1:nrow(areas_cons_sf), function(i) {
      create_popup(
        areas_cons_sf$ap_id_chr[i],
        areas_cons_sf$ap_nombre[i],
        areas_cons_sf$ap_categor[i],
        areas_cons_sf$n_potential[i],
        areas_cons_sf$n_effective[i]
      )
    }),
    label = ~paste0(ap_nombre, " [", ap_categor, "]")
  ) %>%

  addLayersControl(
    baseGroups = c("Sat\u00e9lite", "OpenStreetMap"),
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  addLegend(pal = pal, values = ~n_potential, title = "Riqueza Potencial") %>%
  addScaleBar(position = "bottomleft") %>%
  addMiniMap(tiles = providers$OpenStreetMap, toggleDisplay = TRUE)

# 7. Guardar widget
Sys.setenv(RSTUDIO_PANDOC = "/programs/pandoc-3.6.3/bin")

library(htmlwidgets)
saveWidget(mapa_leaflet,
           file = "./data/maxent/AP_especies/mapa_leaflet/mapa_areas_protegidas_especies_cons.html",
           selfcontained = TRUE)

cat("\n✓ Mapa interactivo guardado en: ./data/maxent/AP_especies/mapa_leaflet/mapa_areas_protegidas_especies_cons.html\n")

# Estadísticas generales
cat("\n=== ESTADÍSTICAS GENERALES ===\n")
cat("Total de áreas protegidas:", nrow(areas_cons_sf), "\n")
cat("Áreas pot con al menos 1 especie:", sum(areas_cons_sf$n_potential > 0), "\n")
cat("Áreas eff con al menos 1 especie:", sum(areas_cons_sf$n_effective > 0), "\n")
cat("Riqueza máxima pot:", max(areas_cons_sf$n_potential, na.rm = TRUE), "especies\n")
cat("Riqueza máxima eff:", max(areas_cons_sf$n_effective, na.rm = TRUE), "especies\n")
cat("Total especies efectivas:", sum(areas_cons_sf$n_effective, na.rm = TRUE), "\n")
cat("Total especies potenciales:", sum(areas_cons_sf$n_potential, na.rm = TRUE), "\n")

# === NUEVO: diagnóstico de cobertura del join, para confirmar que ya no se pierden áreas ===
cat("\n=== DIAGNÓSTICO DE COBERTURA DEL JOIN (ap_id) ===\n")
cat("ap_id del shapefile sin match en matriz_potential:",
    sum(!areas_cons_sf$ap_id_chr %in% colnames(matriz_potential)), "\n")
cat("ap_id del shapefile sin match en matriz_effective:",
    sum(!areas_cons_sf$ap_id_chr %in% colnames(matriz_effective)), "\n")