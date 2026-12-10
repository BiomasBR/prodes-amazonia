# ============================================================
# Vector Data Cube Classification
# ============================================================

# Load required libraries
library(sits)
library(tibble)
library(ggplot2)
library(terra)
library(RColorBrewer)

# Define the parameters: These are user-defined variables
tiles           <- c('015006')
model_type      <- "tcnn"           # "tcnn" or "ltae"
model_tag       <- "vsits2"
seg_version     <- "lsmm-snic-spac10-comp03-pad0-rectangular" #SITS recognizes the underscore (_) character as a separator.
label_method    <- "mean"
compute_uncertainty <- FALSE     # FALSE skips the uncertainty

sheet_id        <- "1qBLMgn-zZTKQLy-9wUXMn7gtJEX4WRtfACHiNZdEG58"

# File and folder paths 
models <- c("rf"   = "random_forest",
            "xgb"  = "xgboost",
            "ltae" = "ltae",
            "tcnn" = "temp_cnn",
            "rnet" = "res_net",
            "lstm" = "ltsm")
vector_path  <- "data/segments"
class_path   <- "data/class"
plots_path   <- "data/plots/accuracy"
log_path     <- "data/logs"
n_cores      <- 28
memsize      <- 180

dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_path, paste0("erros_classificacao_",
                                       format(Sys.time(), "%Y-%m-%d_%Hh%Mm"),
                                       ".txt"))

# Function to read the image date and the eco of each tile from the Google sheet::IMPORTANT
read_tile_sheet <- function(tiles, sheet_id) {
  
  eco_codes <- c(roraima = "eco-1-rr", acre = "eco-2-ac", mato_grosso = "eco-3-mt", para = "eco-4-pa")
  
  read_tab <- function(tab, cols) {
    norm <- function(x) {
      x <- iconv(as.character(x), from = "UTF-8", to = "ASCII//TRANSLIT")
      x[is.na(x)] <- ""
      trimws(gsub("[^a-z0-9]+", " ", tolower(x)))
    }
    raw <- tryCatch(
      as.data.frame(suppressMessages(googlesheets4::read_sheet(
        sheet_id, sheet = tab, col_names = FALSE, col_types = "c", .name_repair = "minimal"))),
      error = function(e) stop("Could not read the tab ", tab, ": ", conditionMessage(e), call. = FALSE)
    )
    for (i in seq_len(min(10, nrow(raw)))) {
      header <- norm(unlist(raw[i, ]))
      idx    <- lapply(norm(cols), function(x) which(startsWith(header, x)))
      if (all(lengths(idx) == 1)) {
        values <- lapply(idx, function(k) trimws(as.character(raw[-seq_len(i), k])))
        return(as.data.frame(setNames(values, names(cols))))
      }
    }
    stop("Columns not found in the tab ", tab, ": ", paste(cols, collapse = ", "), call. = FALSE)
  }
  
  googlesheets4::gs4_deauth()
  sits_tab <- read_tab("SITS", c(tile = "Tile", eco = "Eco", date = "PRINCIPAL"))
  pdi_tab  <- read_tab("PDI",  c(tile = "Tile BDC", id = "ID_IMAGEM_2026 - PRINCIPAL"))
  
  problems <- character(0)
  info     <- NULL
  for (t in unique(tiles)) {
    s  <- sits_tab[which(sits_tab$tile == t), ]
    id <- pdi_tab$id[which(pdi_tab$tile == t)]
    if (nrow(s) == 1 && length(id) == 1 && is.na(s$date) && !is.na(id)) {
      s$date <- sub(paste0("^.*_", t, "_(\\d{4})(\\d{2})(\\d{2})_.*$"), "\\1-\\2-\\3", id)
    }
    if (nrow(s) != 1 || length(id) != 1) {
      problems <- c(problems, sprintf("%s: %d row(s) in SITS and %d in PDI (expected 1)", t, nrow(s), length(id)))
    } else if (is.na(s$date) || !grepl("^\\d{4}-\\d{2}-\\d{2}$", s$date)) {
      problems <- c(problems, sprintf("%s: no main image date", t))
    } else if (is.na(id) || !grepl(paste0("_", t, "_", gsub("-", "", s$date), "_"), id, fixed = TRUE)) {
      problems <- c(problems, sprintf("%s: %s in SITS, but image '%s' in PDI", t, s$date, id))
    } else if (is.na(s$eco) || !s$eco %in% names(eco_codes)) {
      problems <- c(problems, sprintf("%s: unknown eco '%s'", t, s$eco))
    } else {
      doy     <- as.integer(format(as.Date(s$date), "%j")) - 1L
      n_dates <- 34L + doy %/% 16L
      if (doy %% 16 != 0) problems <- c(problems, sprintf("%s: %s is not a BDC 16-day date", t, s$date))
      info <- rbind(info, data.frame(tile = t, date = s$date, eco = eco_codes[[s$eco]], n_dates = n_dates,
                                     var = paste0(eco_codes[[s$eco]], "-", n_dates, "d")))
    }
  }
  if (length(problems) > 0) {
    stop("Google sheet check failed:\n", paste(" -", problems, collapse = "\n"), call. = FALSE)
  }
  message(paste(sprintf("Tile %s | image %s | %s", info$tile, info$date, info$var), collapse = "\n"))
  info
}

# Function to find the most recent model of the eco::IMPORTANT
find_model <- function(model_type, var, model_tag) {
  files <- list.files("data/rds/model", full.names = TRUE, recursive = TRUE,
                      pattern = paste0("^", model_type, "-model_.*_", var, "-", model_tag, "_\\d{4}-.*\\.rds$"))
  if (length(files) == 0) {
    stop("No ", model_type, " model of ", var, "-", model_tag, " found in data/rds/model", call. = FALSE)
  }
  created <- sub(".*_(\\d{4}-\\d{2}-\\d{2}_\\d{2}h\\d{2}m)\\.rds$", "\\1", basename(files))
  files[order(created, decreasing = TRUE)][1]
}

tile_info <- read_tile_sheet(tiles, sheet_id)
tile_info$model    <- vapply(tile_info$var, find_model, character(1), model_type = model_type, model_tag = model_tag)
tile_info$segments <- NA
for (i in seq_len(nrow(tile_info))) {
  segs <- list.files(vector_path, full.names = TRUE,
                     pattern = paste0("_", tile_info$tile[i], "_\\d{4}-\\d{2}-\\d{2}_", tile_info$date[i],
                                      "_segments_", seg_version, ".*\\.gpkg$"))
  if (length(segs) == 0) {
    stop("No segments of tile ", tile_info$tile[i], " ending on ", tile_info$date[i], ". Run 01_segmentation.R.")
  }
  tile_info$segments[i] <- sort(segs, decreasing = TRUE)[1]
  message(sprintf("Tile %s\n  model:    %s\n  segments: %s", tile_info$tile[i],
                  basename(tile_info$model[i]), basename(tile_info$segments[i])))
}

sits_parallel(workers = n_cores)

# ============================================================
# 1. Helper function: logs errors to the log file and the console
# ============================================================

log_erro <- function(tile, etapa, cond) {
  msg <- sprintf(
    "[%s] TILE: %s | ETAPA: %s | ERRO: %s\n",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), tile, etapa, conditionMessage(cond)
  )
  cat(msg)
  cat(msg, file = log_file, append = TRUE)
}

# ============================================================
# 1.1 Uncertainty
# ============================================================

# Step 3.1 -- Define function to calculate entropy, rasterize and exclude .gpkg
compute_uncertainty_raster <- function(
    vector_cube,
    tile_period_dir,
    version,
    multicores = n_cores,
    memsize    = 180,
    delete_gpkg = TRUE
) {
  
  # Calculate uncertainty vector cube
  sits_uncertainty(
    vector_cube,
    type       = "entropy",
    multicores = n_cores,
    memsize    = memsize,
    output_dir = tile_period_dir,
    version    = version,
    progress   = TRUE
  )
  
  # List entropy .gpkg files and get the most recent one
  uncertainty_files <- list.files(
    path      = tile_period_dir,
    pattern   = "entropy.*\\.gpkg$",
    full.names = TRUE
  )
  
  # sits 2.0 writes the entropy directly as .tif
  if (length(uncertainty_files) == 0) {
    tif_path <- list.files(tile_period_dir, pattern = paste0("entropy_", version, "\\.tif$"), full.names = TRUE)
    if (length(tif_path) == 0) stop("No entropy file found in: ", tile_period_dir)
    tif_path <- tif_path[which.max(file.info(tif_path)$mtime)]
    message("Uncertainty raster saved: ", tif_path)
    return(invisible(tif_path))
  }
  uncertainty_file <- uncertainty_files[which.max(file.info(uncertainty_files)$mtime)]
  
  # Read the segment polygons file with entropy
  uncertainty_polygons <- terra::vect(uncertainty_file)
  
  # Create a raster template based on uncertainty_polygons
  raster_template <- terra::rast(
    terra::ext(uncertainty_polygons),
    res = terra::res(terra::rast(vector_cube$file_info[[1]]$path[1])),
    crs = terra::crs(uncertainty_polygons)
  )
  
  # Rasterize entropy values and scale to UINT16
  uncertainty_raster       <- terra::rasterize(uncertainty_polygons, raster_template, field = "entropy")
  uncertainty_raster_uint16 <- round(uncertainty_raster * 10000)
  
  # Plot
  plot(
    uncertainty_raster_uint16,
    col     = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "Spectral")))(100),
    maxcell = terra::ncell(uncertainty_raster_uint16),
    main    = "Uncertainty Map - Full Resolution"
  )
  
  # Save as .tif (UINT16, DEFLATE compressed)
  tif_path <- file.path(
    tile_period_dir,
    paste0(tools::file_path_sans_ext(basename(uncertainty_file)), ".tif")
  )
  
  terra::writeRaster(
    uncertainty_raster_uint16,
    filename  = tif_path,
    datatype  = "INT2U",
    overwrite = TRUE,
    gdal      = c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=9"),
    progress  = TRUE
  )
  
  # Delete the source .gpkg files (optional)
  if (delete_gpkg) {
    removed <- file.remove(uncertainty_files)
    message("Deleted .gpkg files: ", paste(uncertainty_files[removed], collapse = ", "))
  }
  
  message("Uncertainty raster saved: ", tif_path)
  invisible(tif_path)
}

# Step 4.1 -- Define function to plot uncertainty by class box-plots
plot_uncertainty_boxplot <- function(
    output_dir,
    band_uncertainty  = "entropy",
    class_column      = "class",
    tile,
    version,
    high_uncert_perc  = 0.90,
    scale_factor      = 10000,
    save_plot         = TRUE,
    plots_path,
    segments_file     = NULL,   # used when the class map is .tif
    labels            = NULL,
    width             = 12,
    height            = 6,
    dpi               = 150,
    verbose           = TRUE
)
{
  
  # ---------------------------------------------------------------------------
  # Helper: robust conversion of class_map to an sf object
  # ---------------------------------------------------------------------------
  read_class_map <- function(x) {
    if (inherits(x, "sf")) return(x)
    if (is.character(x) && file.exists(x)) return(sf::st_read(x, quiet = TRUE))
    stop("class_map must be a file path (.gpkg) or an sf object.")
  }
  
  # ---------------------------------------------------------------------------
  # 0. Find entropy .tif and class .gpkg from output_dir
  # ---------------------------------------------------------------------------
  ent_files <- list.files(output_dir, pattern = paste0(tile, ".*entropy.*", version, "\\.tif$"),
                          full.names = TRUE, ignore.case = TRUE)
  if (length(ent_files) == 0) stop("No entropy .tif found for tile '", tile, "' version '", version, "' in: ", output_dir)
  raster_uncertainty <- ent_files[which.max(file.info(ent_files)$mtime)]
  if (verbose) message("  Using entropy raster: ", basename(raster_uncertainty))
  
  cls_files <- list.files(output_dir, pattern = paste0(tile, ".*class.*", version, "\\.gpkg$"),
                          full.names = TRUE, ignore.case = TRUE)
  cls_tif   <- NULL
  if (length(cls_files) == 0) {
    # sits 2.0 writes the class map as .tif
    cls_tif <- list.files(output_dir, pattern = paste0(tile, ".*class.*", version, ".*\\.tif$"),
                          full.names = TRUE, ignore.case = TRUE)
    if (length(cls_tif) == 0 || is.null(segments_file)) {
      stop("No class .gpkg found for tile '", tile, "' version '", version, "' in: ", output_dir)
    }
    cls_tif   <- cls_tif[which.max(file.info(cls_tif)$mtime)]
    class_map <- segments_file
    if (verbose) message("  Using class map: ", basename(cls_tif))
  } else {
    class_map <- cls_files[which.max(file.info(cls_files)$mtime)]
    if (verbose) message("  Using class map: ", basename(class_map))
  }
  
  # ---------------------------------------------------------------------------
  # 1. Read entropy raster
  # ---------------------------------------------------------------------------
  if (verbose) message("[1/3] Reading entropy raster...")
  r_ent <- terra::rast(raster_uncertainty)
  idx   <- grep(band_uncertainty, names(r_ent), ignore.case = TRUE)
  if (length(idx) == 0 && terra::nlyr(r_ent) == 1) idx <- 1   # sits 2.0 names the band "uncert_value"
  if (length(idx) == 0)
    stop("Band '", band_uncertainty, "' not found. Available bands: ",
         paste(names(r_ent), collapse = ", "))
  r_ent        <- r_ent[[idx[1]]]
  names(r_ent) <- "entropy"
  
  # ---------------------------------------------------------------------------
  # 2. Read classification map using the robust helper
  # ---------------------------------------------------------------------------
  if (verbose) message("[2/3] Reading classification map...")
  sf_cls <- read_class_map(class_map)
  if (!is.null(cls_tif)) {
    ids <- terra::extract(terra::rast(cls_tif), terra::vect(sf::st_centroid(sf_cls)))[[2]]
    sf_cls[[class_column]] <- labels[ids]
  }
  
  if (verbose) message("  Class column: '", class_column, "'")
  
  sf_cls <- sf_cls |>
    dplyr::rename(class = dplyr::all_of(class_column)) |>
    dplyr::mutate(class = as.character(class))
  
  if (verbose) {
    unique_classes <- sort(unique(sf_cls$class))
    message("  Classes: ", paste(unique_classes, collapse = ", "))
    message("  Total segments: ", nrow(sf_cls))
  }
  
  # ---------------------------------------------------------------------------
  # 3. Extraction of entropy at segment centroids
  # ---------------------------------------------------------------------------
  if (verbose) message("[3/3] Extracting entropy at segment centroids...")
  centroids <- sf::st_centroid(sf_cls)
  ent_vals  <- terra::extract(
    r_ent,
    terra::vect(centroids)
  )
  sf_cls$entropy_raw <- ent_vals$entropy
  
  sf_cls <- sf_cls[!is.na(sf_cls$entropy_raw), ]
  if (verbose) message("  Segments with valid entropy: ", nrow(sf_cls))
  
  # ---------------------------------------------------------------------------
  # 4. Scale entropy values if necessary
  # ---------------------------------------------------------------------------
  max_val <- max(sf_cls$entropy_raw, na.rm = TRUE)
  if (max_val > 10 && scale_factor != 1) {
    if (verbose) message("  Entropy values appear scaled (max = ", max_val,
                         "), dividing by ", scale_factor, "...")
    sf_cls$entropy <- sf_cls$entropy_raw / scale_factor
  } else {
    sf_cls$entropy <- sf_cls$entropy_raw
  }
  
  # ---------------------------------------------------------------------------
  # 5. Prepare data for plotting
  # ---------------------------------------------------------------------------
  pts <- sf_cls |>
    sf::st_drop_geometry() |>
    dplyr::select(class, entropy) |>
    dplyr::mutate(class = as.factor(class))
  
  threshold <- stats::quantile(pts$entropy, high_uncert_perc, na.rm = TRUE)
  
  n_cls <- nlevels(pts$class)
  colors <- scales::hue_pal()(n_cls)
  
  p <- pts |>
    dplyr::mutate(
      class = forcats::fct_reorder(class, entropy, .fun = stats::median, .desc = TRUE)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = class, y = entropy, fill = class)) +
    ggplot2::geom_violin(alpha = 0.35, color = NA) +
    ggplot2::geom_boxplot(width = 0.3, outlier.size = 0.4, outlier.alpha = 0.3) +
    ggplot2::geom_hline(
      yintercept = threshold, linetype = "dashed",
      color = "red", linewidth = 0.8
    ) +
    ggplot2::annotate(
      "text", x = Inf, y = threshold, hjust = 1.05, vjust = -0.5,
      label = paste0("P", high_uncert_perc * 100),
      color = "red", size = 3.2
    ) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::labs(
      title    = "Entropy Distribution by Class",
      subtitle = "Red dashed line = high uncertainty threshold",
      x        = NULL,
      y        = "Entropy distribution"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      plot.title  = ggplot2::element_text(face = "bold")
    )
  
  # ---------------------------------------------------------------------------
  # 5. Save plot
  # ---------------------------------------------------------------------------
  if (save_plot) {
    dir.create(plots_path, showWarnings = FALSE, recursive = TRUE)
    file_name <- paste0("bxplt-uncertainty-by-class_", tile, "_", version, ".png")
    file_path <- file.path(plots_path, file_name)
    ggplot2::ggsave(file_path, p, width = width, height = height, dpi = dpi, bg = "white")
    if (verbose) message("Plot saved to: ", normalizePath(file_path))
  }
  print(p)
  invisible(p)
}

# ============================================================
# 1.2 Cube with the same dates of the model, ending on the image date
# ============================================================

build_cube <- function(tile, end_date, model_timeline) {
  n        <- length(model_timeline)
  probe    <- sits_cube(source = "BDC", collection = "SENTINEL-2-16D", bands = "B02", tiles = tile,
                        start_date = as.Date(end_date) - 366 * 3, end_date = end_date, progress = FALSE)
  timeline <- sits_timeline(probe)
  if (max(timeline) != as.Date(end_date)) stop("no image on ", end_date, " in the BDC")
  if (length(timeline) < n) stop("only ", length(timeline), " dates available; the model needs ", n)
  
  cube <- sits_cube(
    source     = "BDC",
    collection = "SENTINEL-2-16D",
    bands      = c('B02', 'B03', 'B04', 'B05', 'B06', 'B07', 'B08', 'B8A',
                   'B11', 'B12', 'NDVI', 'NBR', 'EVI', 'CLOUD'),
    tiles      = tile,
    start_date = timeline[length(timeline) - n + 1],
    end_date   = end_date,
    progress   = TRUE
  )
  timeline <- sits_timeline(cube)
  shift    <- abs(as.numeric(format(timeline, "%j")) - as.numeric(format(model_timeline, "%j")))
  if (length(timeline) != n || any(pmin(shift, 365 - shift) > 3)) {
    stop("the dates of the cube do not match the dates of the model")
  }
  cube
}

# ============================================================
# 2. Loop: a complete classification for each tile
# ============================================================

resultados <- list()
for (tile in tiles) {
  
  cat("\n==============================\n")
  cat("Iniciando tile:", tile, "\n")
  cat("==============================\n")
  
  # tryCatch wraps the entire tile pipeline.
  # If any step (cube, segmentation, classification, or labeling)
  # fails, it goes to the "error =" handler, logs the issue, and the for() loop continues to the next tile.
  resultado_tile <- tryCatch({
    
    info     <- tile_info[tile_info$tile == tile, ]
    model    <- readRDS(info$model)
    var      <- paste(info$var, model_tag, sep = "-")
    no.years <- "2y"
    
    # --- 2.1 Raw tile cube ---
    cube <- build_cube(tile, info$date, sits_timeline(model))
    
    # Folder with only the segments of the image date
    segs_dir <- file.path(tempdir(), tools::file_path_sans_ext(basename(info$segments)))
    dir.create(segs_dir, showWarnings = FALSE)
    file.symlink(normalizePath(info$segments), file.path(segs_dir, basename(info$segments)))
    
    # --- 2.2 Local segmented cube (based on previous segmentation) ---
    local_segs_cube <- sits_cube(
      source      = "BDC",
      collection  = "SENTINEL-2-16D",
      raster_cube = cube,
      vector_dir  = segs_dir,
      vector_band = "segments",
      version     = seg_version,
      parse_info  = c("satellite", "sensor", "tile", "start_date",
                      "end_date", "band", "version", "X1")
    )
    
    # --- 2.3 Tile output directory ---
    tile_period_dir <- file.path(class_path, tile, "original_class",
                                 models[model_type],
                                 paste(no.years, var, sep = "-"))
    dir.create(tile_period_dir, recursive = TRUE, showWarnings = FALSE)
    
    # --- 2.4 Probability file version ---
    version <- paste(model_type, no.years, var, sep = "-")
    
    # --- 2.5 Seed for reproducibility ---
    set.seed(88)
    
    cat("Classifing...")
    # --- 2.6 Classification ---
    class_prob <- sits_classify(
      data       = local_segs_cube,
      ml_model   = model,
      multicores = n_cores,
      memsize    = memsize,
      output_dir = tile_period_dir,
      version    = version,
      verbose    = TRUE,
      progress   = TRUE
    )
    gc()
              
    cat("Labeling...")
    # --- 2.7 Final labeling ---
    class_map <- sits_label_classification(
      cube         = class_prob,
      output_dir   = tile_period_dir,
      label_method = label_method,
      version      = paste(version, label_method, sep = "-"),
      multicores   = n_cores,
      memsize      = memsize,
      max_cells_in_memory = 01e+09,
      progress     = TRUE
    )
    # --- 2.8 Uncertainty ---
    if (compute_uncertainty) {
      cat("Uncertainty...")
      compute_uncertainty_raster(
        vector_cube     = class_prob,
        tile_period_dir = tile_period_dir,
        version         = version,
        multicores      = n_cores,
        memsize         = memsize,
        delete_gpkg     = TRUE  # Keep the .gpkg file if you want to inspect it beforehand
      )
      plot_uncertainty_boxplot(
        output_dir        = tile_period_dir,
        tile              = tile,
        version           = version,
        high_uncert_perc  = 0.90,
        plots_path        = plots_path,
        segments_file     = info$segments,
        labels            = sits_labels(model),
        verbose           = TRUE
      )
    }
    cat("Tile", tile, "finalizada com sucesso!\n")

    # Clean up large objects before returning the status list,
    # so the list() call stays the last (returned) expression.
    rm(class_prob)
    rm(class_map)
    gc()

    list(status = "ok", tile = tile)

  }, error = function(e) {
    log_erro(tile, "pipeline_completa", e)

    # Only remove objects that actually exist at the point of failure,
    # so a partial pipeline doesn't throw a second error inside the handler.
    if (exists("class_prob")) rm(class_prob)
    if (exists("class_map"))  rm(class_map)
    gc()

    list(status = "erro", tile = tile, mensagem = conditionMessage(e))
  })
  
  # Store the result indexed by tile name, so the summary below can
  # look tiles up by name.
  resultados[[tile]] <- resultado_tile
}

status_vec <- vapply(resultados, function(x) x$status, character(1))
cat("\n================ RESUMO FINAL ================\n")
cat("Tiles processadas com sucesso:",
    paste(names(status_vec[status_vec == "ok"]), collapse = ", "), "\n")
cat("Tiles com erro:",
    paste(names(status_vec[status_vec == "erro"]), collapse = ", "), "\n")
if (any(status_vec == "erro")) {
  cat("Detalhes dos erros disponíveis em:", log_file, "\n")
}
cat("================================================\n")
print("Classificação de múltiplos tiles finalizada!")
