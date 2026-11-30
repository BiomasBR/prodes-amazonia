# Load required libraries
library(sf)
library(segmetric)
library(openxlsx)
library(dplyr)

# ============================================================
# Define parameters and paths
# ============================================================

ref_path <- "data/raw/auxiliary/prodes_2026_piori.gpkg"

tiles <- c("015006")

# Folder of the classifications and of the comparison table
class_path <- "data/class"
plots_path <- "data/plots/accuracy"

# ============================================================
# Define intersection metrics function (with polygon disaggregation)
# ============================================================

compute_metrics <- function(pol_ref, class_files, tile_id = "PRODES_Metrics", overwrite = TRUE) {
  
  old_s2_state <- sf::sf_use_s2()
  sf::sf_use_s2(FALSE) # Disable spherical geometry (S2), use planar (GEOS)
  on.exit(sf::sf_use_s2(old_s2_state), add = TRUE)
  
  # --- Helper: secure reading with correction (only for classification) --------
  safe_read_sf <- function(path, layer_name, extract_polygons = FALSE) {
    layer <- sf::read_sf(path)
    layer <- sf::st_make_valid(layer)
    
    if (extract_polygons) {
      # Only extract if necessary, avoiding warning "x is already of type POLYGON"
      geom_types <- unique(as.character(sf::st_geometry_type(layer)))
      if (any(grepl("MULTI|COLLECTION", geom_types))) {
        layer <- sf::st_collection_extract(layer, "POLYGON")
      }
    }
    
    valid_mask <- sf::st_is_valid(layer) & !sf::st_is_empty(layer)
    n_dropped  <- sum(!valid_mask)
    if (n_dropped > 0) {
      warning(sprintf("[%s] %d invalid geometry(ies) removed after correction.",
                      layer_name, n_dropped))
      layer <- layer[valid_mask, ]
    }
    return(layer)
  }
  
  # --- Clean & Disaggregate PRODES (Reference) --------------------------------
  pol_ref <- sf::st_make_valid(pol_ref)
  pol_ref <- pol_ref[sf::st_is_valid(pol_ref) & !sf::st_is_empty(pol_ref), ]
  
  geom_types_ref <- unique(as.character(sf::st_geometry_type(pol_ref)))
  if (any(grepl("MULTI|COLLECTION", geom_types_ref))) {
    pol_ref <- sf::st_cast(pol_ref, "POLYGON")
    pol_ref <- sf::st_make_valid(pol_ref)
    message(sprintf("PRODES disaggregated into %d individual polygons.", nrow(pol_ref)))
  } else {
    message(sprintf("PRODES already contains %d simple polygons.", nrow(pol_ref)))
  }

  # --- Load SITS classification (extract polygons) ---
  if (length(class_files) > 1)
    warning(sprintf("[SITS] %d files found; using the first one.", length(class_files)))
  pol_class <- safe_read_sf(class_files[1], "SITS", extract_polygons = TRUE)
  
  # --- Align CRS -----------------------------------------
  if (!sf::st_crs(pol_ref) == sf::st_crs(pol_class)) {
    message("[CRS] Reprojecting pol_class to match CRS of pol_ref.")
    pol_class <- sf::st_transform(pol_class, sf::st_crs(pol_ref))
  }
  
  # --- Project to a equal-area coordinate system for correct area calculation ----
  equal_area_crs <- "PROJCRS[\"unknown\",\n    BASEGEOGCRS[\"unknown\",\n        DATUM[\"Unknown based on GRS80 ellipsoid\",\n            ELLIPSOID[\"GRS 1980\",6378137,298.257222101004,\n                LENGTHUNIT[\"metre\",1],\n                ID[\"EPSG\",7019]]],\n        PRIMEM[\"Greenwich\",0,\n            ANGLEUNIT[\"degree\",0.0174532925199433,\n                ID[\"EPSG\",9122]]]],\n    CONVERSION[\"Albers Equal Area\",\n        METHOD[\"Albers Equal Area\",\n            ID[\"EPSG\",9822]],\n        PARAMETER[\"Latitude of false origin\",-12,\n            ANGLEUNIT[\"degree\",0.0174532925199433],\n            ID[\"EPSG\",8821]],\n        PARAMETER[\"Longitude of false origin\",-54,\n            ANGLEUNIT[\"degree\",0.0174532925199433],\n            ID[\"EPSG\",8822]],\n        PARAMETER[\"Latitude of 1st standard parallel\",-2,\n            ANGLEUNIT[\"degree\",0.0174532925199433],\n            ID[\"EPSG\",8823]],\n        PARAMETER[\"Latitude of 2nd standard parallel\",-22,\n            ANGLEUNIT[\"degree\",0.0174532925199433],\n            ID[\"EPSG\",8824]],\n        PARAMETER[\"Easting at false origin\",5000000,\n            LENGTHUNIT[\"metre\",1],\n            ID[\"EPSG\",8826]],\n        PARAMETER[\"Northing at false origin\",10000000,\n            LENGTHUNIT[\"metre\",1],\n            ID[\"EPSG\",8827]]],\n    CS[Cartesian,2],\n        AXIS[\"easting\",east,\n            ORDER[1],\n            LENGTHUNIT[\"metre\",1,\n                ID[\"EPSG\",9001]]],\n        AXIS[\"northing\",north,\n            ORDER[2],\n            LENGTHUNIT[\"metre\",1,\n                ID[\"EPSG\",9001]]]]"
  
  pol_ref_proj <- sf::st_transform(pol_ref, equal_area_crs)
  pol_class_proj <- sf::st_transform(pol_class, equal_area_crs)
  
  # --- Segmetric Object (uses original CRS) ---
  seg_obj <- segmetric::sm_read(ref_sf = pol_ref, seg_sf = pol_class)
  
  # --- Calculate metrics ---
  metricas <- seg_obj %>%
    segmetric::sm_compute("OS2") %>%
    segmetric::sm_compute("US2") %>%
    segmetric::sm_compute("AFI") %>%
    segmetric::sm_compute("D_index") %>%
    segmetric::sm_compute("precision") %>%
    segmetric::sm_compute("recall") %>%
    segmetric::sm_compute("M") %>%
    segmetric::sm_compute("IoU") %>%
    segmetric::sm_compute("Dice")
  
  # --- Summarize only the intended metrics ---
  wanted_metrics <- c("OS2", "US2", "AFI", "D_index", "precision", 
                      "recall", "M", "IoU", "Dice")
  r_df <- data.frame()
  
  metrics_evaluation <- function(x) {
    data.frame(
      Minimo        = round(min(x,    na.rm = TRUE), 4),
      Maximo        = round(max(x,    na.rm = TRUE), 4),
      Media         = round(mean(x,   na.rm = TRUE), 4),
      Mediana       = round(median(x, na.rm = TRUE), 4),
      Desvio_Padrao = round(ifelse(length(x) > 1, sd(x, na.rm = TRUE), NA), 4)
    )
  }
  
  for (m in wanted_metrics) {
    if (!m %in% names(metricas)) next
    vals <- unlist(metricas[[m]])
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0) next
    r <- metrics_evaluation(vals)
    row.names(r) <- m
    r_df <- rbind(r_df, r)
  }
  
  # --- Calculate areas (in hectares) using projected data ---
  area_ref_ha   <- sum(as.numeric(sf::st_area(pol_ref_proj)),   na.rm = TRUE) / 10000
  area_class_ha <- sum(as.numeric(sf::st_area(pol_class_proj)), na.rm = TRUE) / 10000
  
  intersec_sf  <- sf::st_intersection(pol_ref_proj, pol_class_proj)
  areas_m2     <- as.numeric(sf::st_area(intersec_sf))
  areas_ha     <- areas_m2 / 10000
  total_area_ha <- sum(areas_ha, na.rm = TRUE)
  
  pct_ref   <- (total_area_ha / area_ref_ha)   * 100
  pct_class <- (total_area_ha / area_class_ha) * 100
  
  area_df <- data.frame(
    polygon_id      = seq_along(areas_ha),
    area_intersecao_ha = areas_ha
  )
  
  summary_area_df <- data.frame(
    descricao = c(
      "PRODES area (ha)",
      "Total Classification Area (ha)",
      "Total Intersection Area (ha)",
      "Intersection / PRODES (%)",
      "Intersection / Classification (%)"
    ),
    valor = c(
      area_ref_ha,
      area_class_ha,
      total_area_ha,
      pct_ref,
      pct_class
    )
  )
  
  message(sprintf("Total area of PRODES:  %.4f ha", area_ref_ha))
  message(sprintf("Total area of classification: %.4f ha", area_class_ha))
  message(sprintf("Total area of intersection: %.4f ha", total_area_ha))
  message(sprintf("Intersection / PRODES:  %.2f %%", pct_ref))
  message(sprintf("Intersection / Class.:  %.2f %%", pct_class))
  
  # --- Export to Excel ---------------------------------
  class_filename <- tools::file_path_sans_ext(basename(class_files[1]))
  metrics_filename <- sub("^class", "metrics", class_filename)
  
  wb <- openxlsx::createWorkbook()
  sheet_name <- paste0("prodes_2025_", tile_id)
  openxlsx::addWorksheet(wb, sheet_name)
  openxlsx::writeData(wb, sheet_name, r_df, rowNames = TRUE)
  
  openxlsx::addWorksheet(wb, "Polygons_Intersection")
  openxlsx::writeData(wb, "Polygons_Intersection", area_df)
  
  openxlsx::addWorksheet(wb, "Summary_Intersection")
  openxlsx::writeData(wb, "Summary_Intersection", summary_area_df)
  
  out_path <- file.path(
    dirname(class_files[1]),
    paste0(metrics_filename, ".xlsx")
  )
  
  if (!overwrite && file.exists(out_path)) {
    stop(sprintf("File already exists and overwrite = FALSE: %s", out_path))
  }
  
  openxlsx::saveWorkbook(wb, out_path, overwrite = overwrite)
  message(sprintf("[OK] File saved in: %s", out_path))
  
  invisible(list(
    metricas        = r_df,
    area_intersecao = area_df,
    total_area_ha   = total_area_ha,
    out_path        = out_path
  ))
}

rows <- list()
for (tile in tiles) {

  query   <- sprintf("SELECT * FROM prodes_2026_piori WHERE tile = '%s'", tile)
  pol_ref <- read_sf(ref_path, query = query)
  if (nrow(pol_ref) == 0) {
    message("Tile ", tile, ": no PRODES polygons")
    next
  }
  n_ref   <- nrow(sf::st_cast(sf::st_make_valid(pol_ref), "POLYGON"))

  # Every version of the tile in the post_processed folder
  for (class_dir in list.dirs(file.path(class_path, tile, "post_processed"), recursive = FALSE)) {

    # Post-processed polygons (older runs used "rascunho-sits_t<tile>_<date>.gpkg")
    class_files <- list.files(class_dir, pattern = paste0("^rascunho[-_]sits_t", tile, ".*\\.gpkg$"),
                              full.names = TRUE)
    if (length(class_files) == 0) next
    message("\n#### ", tile, " | ", basename(class_dir))

    metrics_results <- tryCatch(
      compute_metrics(pol_ref = pol_ref, class_files = class_files, tile_id = tile, overwrite = TRUE),
      error = function(e) { message("ERRO: ", conditionMessage(e)); NULL }
    )
    if (is.null(metrics_results)) next

    summ <- openxlsx::read.xlsx(metrics_results$out_path, sheet = "Summary_Intersection")
    m    <- setNames(metrics_results$metricas$Media, paste0(rownames(metrics_results$metricas), "_media"))
    rows[[length(rows) + 1]] <- data.frame(
      tile                 = tile,
      versao               = basename(class_dir),
      n_poligonos_class    = nrow(sf::read_sf(class_files[1])),
      n_poligonos_prodes   = n_ref,
      area_prodes_ha       = summ$valor[1],
      area_class_ha        = summ$valor[2],
      intersecao_ha        = summ$valor[3],
      pct_prodes_detectado = summ$valor[4],
      pct_class_confirmado = summ$valor[5],
      t(m),
      check.names = FALSE
    )
  }
}

# Comparison table (one row per test/tile/version)
if (length(rows) == 0) stop("No classification file found.")
comparison <- dplyr::bind_rows(rows)
comparison <- comparison[order(comparison$tile, comparison$versao), ]
print(comparison)

dir.create(plots_path, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(plots_path, paste0("comparacao_", length(tiles), "-tiles_",
                                       format(Sys.time(), "%Y-%m-%d_%Hh%M"), ".xlsx"))
openxlsx::write.xlsx(comparison, out_file, overwrite = TRUE)
write.csv(comparison, sub("xlsx$", "csv", out_file), row.names = FALSE)
message("Comparison saved to: ", out_file)
