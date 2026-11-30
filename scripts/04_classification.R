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
model_tag       <- "vsits2"         # end of the model name
seg_version     <- "lsmm-snic-spac10-comp03-pad0-rectangular" #SITS recognizes the underscore (_) character as a separator.
label_method    <- "mean"
compute_uncertainty <- TRUE

sheet_id        <- "1Wj9-NSBR-bzhro38a2YhqufL1agvfcpHy8DeFACHt-4"   # Google sheet (tabs SITS and PDI)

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

# Function to read the main image date and the eco of the tiles from the Google sheet::IMPORTANT
# Stops listing every problem: tile missing or repeated, no date, tabs that disagree, unknown eco
read_tile_sheet <- function(tiles, sheet_id) {
  
  eco_codes <- c(roraima = "eco-1-rr", acre = "eco-2-ac", mato_grosso = "eco-3-mt", para = "eco-4-pa")
  
  # Read one tab as text (the header row is found by the column names)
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
    # Empty date in SITS: date of the image ID in PDI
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
      # Number of 16-day dates of the 2-year cube that ends on the image date (46, 47, 48...)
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

# Function to find the model of an eco and number of dates (the most recent one with the same tag)::IMPORTANT
find_model <- function(model_type, var, model_tag) {
  files <- list.files("data/rds/model", full.names = TRUE, recursive = TRUE,
                      pattern = paste0("^", model_type, "-model_.*_", var, "-", model_tag, "_\\d{4}-.*\\.rds$"))
  if (length(files) == 0) {
    stop("No ", model_type, " model of ", var, "-", model_tag, " found in data/rds/model", call. = FALSE)
  }
  created <- sub(".*_(\\d{4}-\\d{2}-\\d{2}_\\d{2}h\\d{2}m)\\.rds$", "\\1", basename(files))
  files[order(created, decreasing = TRUE)][1]
}

# Image date, model and segments of each tile, checked before any processing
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
# 1.1 Uncertainty: entropy raster and box-plots
# ============================================================

# Step 1.1.1 -- Entropy of the probabilities (x 10000, UINT16), by blocks of rows
compute_uncertainty_raster <- function(probs_file, tif_path, block_rows = 256) {
  probs   <- terra::rast(probs_file)
  entropy <- terra::rast(probs, nlyrs = 1)
  terra::readStart(probs)
  on.exit(terra::readStop(probs), add = TRUE)
  terra::writeStart(entropy, tif_path, datatype = "INT2U", overwrite = TRUE,
                    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=9"))
  for (row in seq(1, terra::nrow(probs), by = block_rows)) {
    n <- min(block_rows, terra::nrow(probs) - row + 1)
    p <- terra::readValues(probs, row = row, nrows = n, mat = TRUE) / 10000
    h <- p * log(p)
    h[!is.na(p) & p <= 0] <- 0
    terra::writeValues(entropy, round(-rowSums(h) * 10000), row, n)
  }
  terra::writeStop(entropy)
  message("Uncertainty raster saved: ", tif_path)
  invisible(tif_path)
}

# Step 1.1.2 -- Box-plots of the uncertainty by class (sample of pixels)
plot_uncertainty_boxplot <- function(class_file, entropy_file, labels, tile, version, plots_path,
                                     high_uncert_perc = 0.90, n_sample = 200000) {
  pts <- terra::spatSample(c(terra::rast(class_file), terra::rast(entropy_file)), n_sample,
                           method = "regular", na.rm = TRUE)
  names(pts)  <- c("id", "entropy")
  pts$class   <- as.factor(labels[pts$id])
  pts$entropy <- pts$entropy / 10000
  threshold   <- stats::quantile(pts$entropy, high_uncert_perc, na.rm = TRUE)
  
  p <- pts |>
    dplyr::mutate(class = forcats::fct_reorder(class, entropy, .fun = stats::median, .desc = TRUE)) |>
    ggplot2::ggplot(ggplot2::aes(x = class, y = entropy, fill = class)) +
    ggplot2::geom_violin(alpha = 0.35, color = NA) +
    ggplot2::geom_boxplot(width = 0.3, outlier.size = 0.4, outlier.alpha = 0.3) +
    ggplot2::geom_hline(yintercept = threshold, linetype = "dashed", color = "red", linewidth = 0.8) +
    ggplot2::scale_fill_manual(values = scales::hue_pal()(nlevels(pts$class)), guide = "none") +
    ggplot2::labs(title = "Entropy Distribution by Class", x = NULL, y = "Entropy distribution",
                  subtitle = "Red dashed line = high uncertainty threshold") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                   plot.title  = ggplot2::element_text(face = "bold"))
  
  dir.create(plots_path, showWarnings = FALSE, recursive = TRUE)
  file_path <- file.path(plots_path, paste0("bxplt-uncertainty-by-class_", tile, "_", version, ".png"))
  ggplot2::ggsave(file_path, p, width = 12, height = 6, dpi = 150, bg = "white")
  message("Plot saved to: ", file_path)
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
    
    # Folder with only the segments of the image date (link), so SITS cannot mix other dates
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
      files        <- list.files(tile_period_dir, full.names = TRUE)
      probs_file   <- grep(paste0("_", tile, "_.*_", info$date, "_probs_", version, "\\.tif$"), files, value = TRUE)
      class_file   <- grep(paste0("_", tile, "_.*_", info$date, "_class_", version, "-", label_method, "\\.tif$"), files, value = TRUE)
      entropy_file <- sub("_probs_", "_entropy_", probs_file)
      compute_uncertainty_raster(probs_file, entropy_file)
      plot_uncertainty_boxplot(class_file, entropy_file, sits_labels(model), tile, version, plots_path)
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
