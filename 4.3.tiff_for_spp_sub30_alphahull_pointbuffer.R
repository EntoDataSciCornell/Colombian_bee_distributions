################## CODIGO ALPHAHULL POLYGONS CROPPED BY ECOREGION FOR UNDER 30 RECORDS SPP########################
library(alphahull)
library(sf)
library(terra)
library(dplyr)
library(readr)

####FUNCION PARA PASAR COVNEX HULL SI ALPHA HULL FALLA

ahull_to_sf <- function(x) {
  tryCatch({
    arcs <- as.data.frame(x$arcs)
    # Usamos v1 y v2 que son los índices correctos que provee alphahull
    p1 <- x$x[arcs$v1, , drop = FALSE]
    p2 <- x$x[arcs$v2, , drop = FALSE]

    lines <- lapply(1:nrow(arcs), function(i) {
      st_linestring(rbind(p1[i,], p2[i,]))
    })

    # Convertimos las líneas en un polígono cerrado
    poly <- st_multilinestring(lines) %>%
      st_sfc(crs = 4326) %>%
      st_cast("LINESTRING") %>%
      st_union() %>%
      st_polygonize() %>%
      st_as_sf()

    return(poly)
  }, error = function(e) return(st_sf(geometry = st_sfc(), crs = 4326)))
}



# Parámetros
crs_wgs84 <- "EPSG:4326"
clean_occ_dir <- "./data/maxent/output_just_ecoregions/"

# Leer especies con pocos registros
data <- read_csv("data/beedata-full_22dic.csv",
                 quote = "\"",
                 show_col_types = FALSE) %>%
  filter(!is.na(species) & species != "" &
           !is.na(decimalLatitude) & decimalLatitude != "" &
           !is.na(decimalLongitude) & decimalLongitude != "")

#species_names <- sort(unique(data$species))
species_names <- c("Peponapis citrullina", "Psaenythia diceratops")
#species_names <- read_csv("./data/spp_remodel2.csv", col_names = FALSE, show_col_types = FALSE) %>% pull(1)
cat("Total species:", length(species_names), "\n")
data <- NULL  # Free memory
# 1. Leer y transformar el croquis
colombiacroquis <- st_read("./data/COLOMBIA/COLOMBIA.shp")
colombiacroquis <- st_transform(colombiacroquis, crs = 4326)

# 2. Crear el área de estudio EXTENDIDA (1.5 grados)
# Esto asegura que Gorgona y otras islas entren en el análisis
colombia_sf <- st_as_sf(colombiacroquis)
area_estudio <- st_buffer(st_union(colombia_sf), dist = 1.5)
area_estudio <- st_make_valid(st_union(area_estudio))
# 3. Definir la extensión basada en el área extendida, no solo en el mapa base
# Esto evita que los rasters salgan cortados en las islas
extent_estudio <- ext(vect(area_estudio))

# 4. Crear la plantilla con la extensión amplia
plantilla <- rast(extent_estudio, resolution = 0.008333, crs = "EPSG:4326")

# 5. Cargar y recortar ecoregiones usando el área extendida
shapefile_path <- "./Ecoregions_WWF/wwf_terr_ecos_divided_by_elev2.shp"
regional_data <- vect(shapefile_path)
# Crop usando vect(area_estudio) asegura que las ecoregiones marinas/insulares se mantengan
ecoregions_col <- st_as_sf(crop(regional_data, vect(area_estudio)))
ecoregions_col <- st_make_valid(ecoregions_col)

cat("Se procesarán", length(species_names), "especies\n")
cat("- Alpha hull + ecoregiones para especies con ≥3 registros\n")
cat("- Buffer 5km + ecoregiones para especies con <3 registros\n\n")

# Vectores para registro
especies_procesadas_alphahull <- c()
especies_procesadas_buffer <- c()
especies_error <- c()


# Loop para cada especie
for(i in 1:length(species_names)) {
 #for(i in 1:675) {
  sp_actual <- species_names[i]
  cat("###############
      Procesando", i, "de", length(species_names), ":", sp_actual, "\n")

  # Ruta de datos limpios
  clean_occ_dir2 <- paste0(clean_occ_dir, sp_actual, "/")
  data_file <- file.path(clean_occ_dir2, "data_clean.csv")

  if(!file.exists(data_file)) {
    cat("  ✗ No se encontró data_clean.csv\n")
    especies_error <- c(especies_error, sp_actual)
    next
  }

  tryCatch({
    # ===== PASO 1: FILTRO GEOGRÁFICO DE SEGURIDAD =====
    occs <- read_csv(data_file, show_col_types = FALSE) %>%
      dplyr::select(species, x, y) %>%
      filter(!is.na(x) & !is.na(y))

    n_occs <- nrow(occs)
    cat("  • Puntos de ocurrencia:", n_occs, "\n")

    # if(n_occs == 0 | n_occs > 30) {
    if(n_occs == 0 | n_occs > 40) {
      # Personalizamos el mensaje según el caso
      motivo <- ifelse(n_occs == 0, "No hay puntos válidos", "Demasiados puntos (>= 30)")

      cat(paste0("  ✗ Saltando: ", sp_actual, " - ", motivo, " (n = ", n_occs, ")\n"))

      # Guardamos en la lista de errores o saltados
      especies_error <- c(especies_error, sp_actual)
      next
    }

    # ===== PASO 2: IDENTIFICAR ECOREGIONES CON PRESENCIA =====
    # Obtener los límites (Bounding Box) de tu área de estudio
    #limites <- st_bbox(area_estudio)
    # 1. Crear el buffer de 50km (0.45 grados aprox) sobre el shape de Colombia
    # st_union lo convierte en una sola pieza, st_buffer le da el grosor
    colombia_buffer <- st_buffer(st_union(colombiacroquis), dist = 0.45) %>%
      st_make_valid()
    # Filtrar puntos que estén DENTRO de la caja de Colombia + Buffer
    # occs <- occs %>%
    #   filter(x >= limites$xmin, x <= limites$xmax,
    #          y >= limites$ymin, y <= limites$ymax)

    occs_sf <- st_as_sf(occs, coords = c("x", "y"), crs = 4326)

    occs_sf <- st_filter(occs_sf, colombia_buffer)

    n_occs <- nrow(occs_sf)

    cat("  • Puntos de ocurrencia en Colombia:", n_occs, "\n")
    # 1. Intento normal (el que ya tienes)
    occs_ecoregion <- st_join(occs_sf, ecoregions_col)
    ecoregions_with_presence <- unique(occs_ecoregion$ECO_NAME)
    ecoregions_with_presence <- ecoregions_with_presence[!is.na(ecoregions_with_presence)]

    # 2. SALVAVIDAS: Solo si lo anterior falló (como en Gorgona)
    if(length(ecoregions_with_presence) == 0) {
      cat("  ⚠ Puntos en el mar. Buscando ecoregión más cercana...\n")

      # Buscamos el índice del polígono más cercano
      # st_nearest_feature no depende de si el punto está 'dentro' o 'fuera'
      idx <- st_nearest_feature(occs_sf, ecoregions_col)
      ecoregions_with_presence <- unique(ecoregions_col$ECO_NAME[idx])
      ecoregions_with_presence <- ecoregions_with_presence[!is.na(ecoregions_with_presence)]
    }

    # -----------------------------------------------------------------------

    if(length(ecoregions_with_presence) == 0) {
      cat("  ✗ No se identificaron ecoregiones ni siquiera por proximidad\n")
      especies_error <- c(especies_error, sp_actual)
      next
    }
    # Crear polígono de ecoregiones con presencia
    ecoregions_presence <- ecoregions_col %>%
      filter(ECO_NAME %in% ecoregions_with_presence) %>%
      st_union()

    # Transformar a WGS84
    ecoregions_presence_wgs84 <- st_transform(ecoregions_presence, crs = 4326)

    # ===== DECISIÓN: ALPHA HULL O BUFFER SEGÚN NÚMERO DE REGISTROS =====

    if(n_occs < 3) {
      # ========== MÉTODO BUFFER (para <3 registros) ==========
      cat("  • Método: BUFFER de 15 km (registros < 3)\n")

      occs_sf_metric <- st_transform(occs_sf, crs = 3116)
      buffer_union <- st_buffer(occs_sf_metric, dist = 15000) %>% st_union()### aqui puedo cambiar la distancia en metros del buffer de los puntos
      buffer_wgs84 <- st_transform(buffer_union, crs = 4326)

      # Intersectar buffer con ecoregiones
      final_polygon <- st_intersection(buffer_wgs84, ecoregions_presence_wgs84)

      if(nrow(st_as_sf(final_polygon)) == 0) {
        cat("  ✗ Intersección buffer vacía\n")
        especies_error <- c(especies_error, sp_actual); next
      }

      output_suffix <- "_buffer5km_ecoregions_binary.tif"
      poly_suffix <- "_buffer5km_ecoregions_polygon.shp"
      especies_procesadas_buffer <- c(especies_procesadas_buffer, sp_actual)


    } else {
      # ========== MÉTODO ALPHA HULL CORREGIDO ver 2 ==========
      cat("  • Método: ALPHA HULL (registros ≥ 3)\n")

      coords <- sf::st_coordinates(occs_sf)   # solo puntos dentro de Colombia + buffer
      coords <- unique(coords)#elimina duplicadas coordenadas
      colnames(coords) <- c("x", "y")

      # >>> AQUÍ VA EL PUNTO 2 <<<
      if (nrow(coords) < 3) {
        cat("  ⚠ <3 puntos únicos tras filtrar. Saltando especie...\n")
        especies_error <- c(especies_error, sp_actual)
        next
      }

      alpha_value <- 0.5

      ahull_result <- try(ahull(coords, alpha = alpha_value), silent = TRUE)

      if(inherits(ahull_result, "try-error")) {
        cat("  ⚠ Error matemático en Alpha Hull. Usando Convex Hull...\n")
        # Asegurar puntos únicos para el Convex Hull
        alpha_poly_sf <- st_convex_hull(st_union(st_combine(occs_sf)))
      } else {
        alpha_poly_sf <- ahull_to_sf(ahull_result)

        if(nrow(alpha_poly_sf) == 0) {
          cat("  ⚠ Alpha Hull no cerró. Usando Convex Hull...\n")
          alpha_poly_sf <- st_convex_hull(st_union(st_combine(occs_sf)))
        }
      }

      # --- TRATAMIENTO CRÍTICO DE GEOMETRÍA ANTES DE INTERSECCIÓN ---
      # 1. Hacer válida, 2. Eliminar duplicados, 3. Corregir precisión
      alpha_poly_sf <- st_make_valid(alpha_poly_sf) %>%
        st_set_precision(1e6) # Ayuda a redondear errores de coma flotante

      # Intersección con ecoregiones (asegurando geometría válida)
      final_polygon <- st_intersection(alpha_poly_sf, st_make_valid(ecoregions_presence_wgs84))

      if(nrow(st_as_sf(final_polygon)) == 0) {
        cat("  ✗ Intersección vacía\n")
        especies_error <- c(especies_error, sp_actual); next
      }

      # Al usar st_buffer con un valor muy pequeño para suavizar,
      # a veces se crean duplicados. Volvemos a validar.
      final_polygon <- st_buffer(final_polygon, dist = 0.005) %>% st_make_valid()

      output_suffix <- "_alphahull_ecoregions_binary.tif"
      poly_suffix <- "_alphahull_ecoregions_polygon.shp"
      especies_procesadas_alphahull <- c(especies_procesadas_alphahull, sp_actual)
    }


    # ===== PASO 3: RASTERIZAR EL POLÍGONO FINAL (común para ambos métodos) =====
    final_vect <- vect(final_polygon)

    # Crear raster binario
    raster_final <- plantilla
    values(raster_final) <- 0

    # Rasterizar con valor 1
    raster_final <- rasterize(final_vect, raster_final, field = 1, background = 0)

    # Asegurar valores binarios
    raster_final[is.na(raster_final)] <- 0

    # Verificar que el raster tiene valores
    if(max(values(raster_final), na.rm = TRUE) == 0) {
      cat("  ✗ El raster final está vacío\n")
      especies_error <- c(especies_error, sp_actual)
      next
    }

    # ===== PASO 4: GUARDAR RESULTADOS =====

    # Asegurar que la carpeta existe
    if (!dir.exists(clean_occ_dir2)) {
      dir.create(clean_occ_dir2, recursive = TRUE)
    }

    # Limpiar la ruta para evitar dobles barras
    output_file <- file.path(clean_occ_dir2, paste0(sp_actual, output_suffix))
    output_file <- normalizePath(output_file, mustWork = FALSE) # Esto arregla las barras

    # Guardar el raster
    writeRaster(raster_final, output_file, overwrite = TRUE)
    cat("  ✓ Raster guardado\n")

    # Guardar polígono
    poly_output <- file.path(clean_occ_dir2, paste0(sp_actual, poly_suffix))
    poly_output <- normalizePath(poly_output, mustWork = FALSE)

    st_write(final_polygon, poly_output, delete_dsn = TRUE, quiet = TRUE)
    cat("  ✓ Polígono guardado\n")

    # Estadísticas
    n_cells_presence <- sum(values(raster_final) == 1, na.rm = TRUE)
    cat("  • Celdas con presencia:", n_cells_presence, "\n")

  }, error = function(e) {
    cat("  ✗ Error:", e$message, "\n")
    especies_error <- c(especies_error, sp_actual)
  })

  cat("\n")
}

# ===== RESUMEN FINAL =====

cat("=== RESUMEN FINAL ===\n")

cat("Especies procesadas con ALPHA HULL:", length(especies_procesadas_alphahull), "\n")
cat("Especies procesadas con BUFFER 5km:", length(especies_procesadas_buffer), "\n")
cat("Especies con error:", length(especies_error), "\n\n")

if(length(especies_error) > 0) {
  cat("Especies con error:\n")
  for(sp in especies_error) {
    cat("  -", sp, "\n")
  }
}

# Guardar log
log_df <- data.frame(
  especie = c(especies_procesadas_alphahull, especies_procesadas_buffer, especies_error),
  metodo = c(rep("AlphaHull", length(especies_procesadas_alphahull)),
             rep("Buffer5km", length(especies_procesadas_buffer)),
             rep("ERROR", length(especies_error)))
)

write.csv(log_df, "./data/maxent/log_alphahull_buffer_ecoregions.csv", row.names = FALSE)
cat("\n✓ Log guardado en: ./data/maxent/log_alphahull_buffer_ecoregions.csv\n")