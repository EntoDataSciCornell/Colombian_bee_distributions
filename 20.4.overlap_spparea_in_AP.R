library("terra")
library("dplyr")
library("sf")

#########################################################################
# % de solapamiento de la distribución potencial binarizada (cons y relax)
# con áreas protegidas (RUNAP) y con áreas urbanas, más el número de
# áreas protegidas y urbanas, incluyendo los PUNTOS EFECTIVOS DE PRESENCIA
# estrictamente recortados para Colombia.
#########################################################################

setwd("/local/workdir/judmaldonadoce/beemapscol/BeeTool-SDM-main")

clean_occ_dir <- "data/maxent/output_just_ecoregions"
carpetas_especies <- list.dirs(path = clean_occ_dir, full.names = TRUE, recursive = FALSE)

options(encoding = "UTF-8")
Sys.setlocale("LC_ALL", "Spanish")

# --- CONFIGURACIÓN ---
urban_path     <- "./data/COLOMBIA/cobertura/Zonas_Urbanas_Municipios.shp"
sufijo_cons    <- "_MCC_binary_cons.tif"
sufijo_relax   <- "_MCC_binary_relax.tif"
contar_urbanas <- TRUE   # TRUE = agrega N_URB_* (zonas urbanas distintas por ID_UNICO)
# ---------------------

lista_errores <- list()

###############################################
# 1. Cargar capas
###############################################
areas_cons <- terra::vect("data/COLOMBIA/areas_cons/runap.shp")
ap_id_chr  <- as.character(areas_cons$ap_id)

cat("Disolviendo áreas protegidas...\n")
pa_union <- terra::aggregate(areas_cons)

cat("Cargando y disolviendo áreas urbanas...\n")
urban <- terra::vect(urban_path)
urban_id <- as.character(urban$ID_UNICO)   # llave única
urban_union <- terra::aggregate(urban)

cat("Cargando shapefile de referencia de Colombia...\n")
colombia_shp <- terra::vect("./data/COLOMBIA/COLOMBIA.shp")
colombia_shp <- terra::project(colombia_shp, "EPSG:4326")

# Cache de capas proyectadas al CRS del raster
cache <- new.env()
vec_en_crs <- function(nombre, v, r) {
  if (terra::same.crs(v, r)) return(v)
  clave <- paste(nombre, terra::crs(r, proj = TRUE))
  if (is.null(cache[[clave]])) cache[[clave]] <- terra::project(v, terra::crs(r))
  cache[[clave]]
}

###############################################
# 2. Funciones de análisis (con integración de puntos efectivos y filtro estricto Colombia)
###############################################
analizar <- function(archivo, sp, carpeta_especie) {
  r <- terra::rast(archivo)[[1]]
  
  vacio <- data.frame(pct_pa = NA_real_, n_pa = NA_integer_,
                      pct_urban = NA_real_, n_urb = NA_integer_)
  
  # --- INCORPORAR PUNTOS EFECTIVOS DE PRESENCIA (RECORTADOS A COLOMBIA) ---
  f_occ1 <- file.path(carpeta_especie, paste0(sp, ".csv"))
  f_occ2 <- file.path("data/clean_occ", paste0(sp, ".csv"))
  
  archivo_occ <- NULL
  if (file.exists(f_occ1)) {
    archivo_occ <- f_occ1
  } else if (file.exists(f_occ2)) {
    archivo_occ <- f_occ2
  }
  
  if (!is.null(archivo_occ)) {
    occ_df <- tryCatch(read.csv(archivo_occ, fileEncoding = "UTF-8"), error = function(e) NULL)
    
    if (!is.null(occ_df) && nrow(occ_df) > 0) {
      col_lon <- intersect(c("decimalLongitude", "longitude", "x", "Longitud", "lon"), colnames(occ_df))
      col_lat <- intersect(c("decimalLatitude", "latitude", "y", "Latitud", "lat"), colnames(occ_df))
      
      if (length(col_lon) > 0 && length(col_lat) > 0) {
        occ_coords <- occ_df[, c(col_lon[1], col_lat[1])]
        colnames(occ_coords) <- c("x", "y")
        occ_coords <- occ_coords[complete.cases(occ_coords), ]
        
        if (nrow(occ_coords) > 0) {
          # Crear objeto vectorial terra en WGS84
          pts <- terra::vect(occ_coords, geom = c("x", "y"), crs = "EPSG:4326")
          
          # FILTRO ESTRICTO: Conservar solo puntos que caigan dentro del shapefile de Colombia
          pts_validos <- terra::intersect(pts, colombia_shp)
          
          if (length(pts_validos) > 0) {
            # Reproyectar al CRS del ráster si difieren
            if (!terra::same.crs(pts_validos, r)) {
              pts_validos <- terra::project(pts_validos, terra::crs(r))
            }
            
            # Rasterizar los puntos válidos (valor 1 donde caigan, 0 en el resto)
            r_pts <- terra::rasterize(pts_validos, r, fun = max, background = 0)
            
            # Combinar ráster del modelo y puntos efectivos (Unión lógica: si modelo=1 o punto=1 -> 1)
            r <- terra::app(c(r, r_pts), fun = max, na.rm = TRUE)
          }
        }
      }
    }
  }
  # --------------------------------------------------------------------
  
  total <- terra::global(r, "sum", na.rm = TRUE)[1, 1]
  if (is.na(total) || total == 0) return(vacio)
  
  pa_r  <- vec_en_crs("pa_union", pa_union, r)
  urb_r <- vec_en_crs("urban_union", urban_union, r)
  
  en_pa  <- terra::global(terra::mask(r, pa_r, touches=FALSE),  "sum", na.rm = TRUE)[1, 1]
  en_urb <- terra::global(terra::mask(r, urb_r, touches=FALSE), "sum", na.rm = TRUE)[1, 1]
  if (is.na(en_pa))  en_pa  <- 0
  if (is.na(en_urb)) en_urb <- 0
  
  # Número de áreas protegidas (ap_id distintos) con al menos un píxel = 1 (incluyendo puntos)
  ap_r <- vec_en_crs("areas_cons", areas_cons, r)
  mx <- terra::extract(r, ap_r, fun = max, na.rm = TRUE)
  presente <- is.finite(mx[[2]]) & mx[[2]] == 1
  n_pa <- length(unique(ap_id_chr[mx$ID[presente]]))
  
  # Número de zonas urbanas (ID_UNICO distintos) con al menos un píxel = 1 (incluyendo puntos)
  n_urb <- NA_integer_
  if (contar_urbanas) {
    ub_r <- vec_en_crs("urban", urban, r)
    mu <- terra::extract(r, ub_r, fun = max, na.rm = TRUE)
    pu <- is.finite(mu[[2]]) & mu[[2]] == 1
    n_urb <- length(unique(urban_id[mu$ID[pu]]))
  }
  
  data.frame(
    pct_pa    = round(100 * en_pa  / total, 2),
    n_pa      = n_pa,
    pct_urban = round(100 * en_urb / total, 2),
    n_urb     = n_urb
  )
}

# Prioridad: modelo > alphahull > buffer
elegir_archivo <- function(carpeta, sp, sufijo_modelo) {
  f_mod <- file.path(carpeta, paste0(sp, sufijo_modelo))
  f_ah  <- file.path(carpeta, paste0(sp, "_alphahull_ecoregions_binary.tif"))
  f_buf <- file.path(carpeta, paste0(sp, "_buffer5km_ecoregions_binary.tif"))
  if (file.exists(f_mod)) return(list(f = f_mod, tipo = "model"))
  if (file.exists(f_ah))  return(list(f = f_ah,  tipo = "polygon"))
  if (file.exists(f_buf)) return(list(f = f_buf, tipo = "buffer"))
  NULL
}

analizar_escenario <- function(carpeta, sp, sufijo_modelo) {
  sel <- elegir_archivo(carpeta, sp, sufijo_modelo)
  if (is.null(sel)) {
    return(data.frame(metodo = NA_character_, pct_pa = NA_real_, n_pa = NA_integer_,
                      pct_urban = NA_real_, n_urb = NA_integer_))
  }
  res <- tryCatch(analizar(sel$f, sp, carpeta), error = function(e) {
    cat("  ERROR en", sp, "(", sel$tipo, "):", e$message, "\n")
    lista_errores[[paste(sp, sufijo_modelo)]] <<- e$message
    data.frame(pct_pa = NA_real_, n_pa = NA_integer_,
               pct_urban = NA_real_, n_urb = NA_integer_)
  })
  cbind(data.frame(metodo = sel$tipo, stringsAsFactors = FALSE), res)
}

###############################################
# 3. Loop por especie
###############################################
lista <- vector("list", length(carpetas_especies))

for (i in seq_along(carpetas_especies)) {
  sp <- basename(carpetas_especies[i])
  print(paste("Procesando", i, ":", sp))
  
  cons  <- analizar_escenario(carpetas_especies[i], sp, sufijo_cons)
  relax <- analizar_escenario(carpetas_especies[i], sp, sufijo_relax)
  
  fila <- data.frame(
    Especie                       = sp,
    Metodo_cons                   = cons$metodo,
    Pct_Solapamiento_AP_cons      = cons$pct_pa,
    N_AP_cons                     = cons$n_pa,
    Pct_Solapamiento_Urbano_cons  = cons$pct_urban,
    Metodo_relax                  = relax$metodo,
    Pct_Solapamiento_AP_relax     = relax$pct_pa,
    N_AP_relax                    = relax$n_pa,
    Pct_Solapamiento_Urbano_relax = relax$pct_urban,
    stringsAsFactors = FALSE
  )
  if (contar_urbanas) {
    fila$N_URB_cons  <- cons$n_urb
    fila$N_URB_relax <- relax$n_urb
  }
  lista[[i]] <- fila
}

###############################################
# 4. Consolidar y exportar
###############################################
overlap_summary <- bind_rows(lista) %>%
  arrange(desc(Pct_Solapamiento_AP_cons))

cat("\n--- RESUMEN FINAL ---\n")
cat("Especies analizadas:", nrow(overlap_summary), "\n")
cat("Sin resultado cons (NA):", sum(is.na(overlap_summary$Pct_Solapamiento_AP_cons)), "\n")
cat("Sin resultado relax (NA):", sum(is.na(overlap_summary$Pct_Solapamiento_AP_relax)), "\n")
cat("Errores:", length(lista_errores), "\n")

write.csv(overlap_summary,
          file = "data/maxent/porcentaje_solapamiento_ap_urbano.csv",
          row.names = FALSE, fileEncoding = "UTF-8")
cat("Guardado: data/maxent/porcentaje_solapamiento_ap_urbano.csv\n")

if (length(lista_errores) > 0) {
  write.csv(data.frame(Caso = names(lista_errores), Error = unlist(lista_errores)),
            file = "data/maxent/errores_solapamiento_ap_urbano.csv",
            row.names = FALSE, fileEncoding = "UTF-8")
}

print(head(overlap_summary, 10))
print(tail(overlap_summary, 10))