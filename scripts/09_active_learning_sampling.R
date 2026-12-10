# ============================================================
#  Creation of uncertainty samples
# ============================================================

# Load required libraries
library(sits)
library(sf)
library(purrr)
library(dplyr)

# Define the parameters: These are user-defined variables
n_samples    <- 100
min_uncert   <- 0.7
tiles        <- c("015006")
model_type   <- "tcnn"           # "tcnn" or "ltae" (the same of 04_classification.R)
model_tag    <- "vsits2"         # end of the model name
seg_version  <- "lsmm-snic-spac10-comp03-pad0-rectangular"
n_cores      <- 28
memsize      <- 180
sheet_id     <- "1qBLMgn-zZTKQLy-9wUXMn7gtJEX4WRtfACHiNZdEG58"   # Google sheet (tabs SITS and PDI)
sits_parallel(workers = n_cores)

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

tile_info    <- read_tile_sheet(tiles, sheet_id)

# Date and time of the start of processing
date_process    <- format(Sys.Date(), "%Y-%m-%d")

# File and folder paths
samples_dir       <- "data/raw/samples/uncertainty_samples"
uncertainty_dir   <- "data/class"
dir.create(samples_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. Uncertainty points and polygons samples of each tile
# ============================================================
for (i in seq_len(nrow(tile_info))) {
  
  tile    <- tile_info$tile[i]
  version <- paste(model_type, "2y", tile_info$var[i], model_tag, sep = "-")
  
  # 1.1 -- Entropy raster (04_classification.R) and segments of the image date (01_segmentation.R)
  entropy_file <- list.files(file.path(uncertainty_dir, tile), full.names = TRUE, recursive = TRUE,
                             pattern = paste0("_", tile, "_.*_entropy_", version, "\\.tif$"))
  seg_path     <- list.files("data/segments", full.names = TRUE,
                             pattern = paste0("_", tile, "_\\d{4}-\\d{2}-\\d{2}_", tile_info$date[i],
                                              "_segments_", seg_version, ".*\\.gpkg$"))
  if (length(entropy_file) != 1) stop("Tile ", tile, ": ", length(entropy_file), " entropy rasters of ", version)
  if (length(seg_path) == 0)     stop("Tile ", tile, ": no segments ending on ", tile_info$date[i])
  seg_path <- sort(seg_path, decreasing = TRUE)[1]
  
  uncert_cube <- sits_cube(
    source      = "BDC",
    collection  = "SENTINEL-2-16D",
    bands       = "entropy",
    tiles       = tile,
    data_dir    = dirname(entropy_file),
    version     = version,
    parse_info  = c("satellite", "sensor", "tile", "start_date", "end_date",
                    "band", "version")
  )
  
  # 1.2 -- Points samples
  uncert_sf <- sits_uncertainty_sampling(
    uncert_cube,
    n = n_samples,
    min_uncert = min_uncert,
    sampling_window = 10L,
    multicores = n_cores,
    memsize = memsize
  )
  uncert_sf <- st_as_sf(uncert_sf, coords = c("longitude", "latitude"), crs = "EPSG:4326")
  
  sf::st_write(uncert_sf,
               file.path(samples_dir, paste0("uncertainty-samples_all-classes_", tile, "_", version, "_",
                                             date_process, ".gpkg")),
               delete_dsn = TRUE, append = FALSE)
  
  # 1.3 -- Polygons samples: segments that contain the points
  polygons <- read_sf(seg_path)
  uncertainty_polygons <- st_filter(polygons, st_transform(uncert_sf, st_crs(polygons)))
  
  sf::st_write(uncertainty_polygons,
               file.path(samples_dir, paste0("uncertainty-samples-polygons_all-classes_", tile, "_", version, "_",
                                             date_process, ".gpkg")),
               delete_dsn = TRUE, append = FALSE)
}
