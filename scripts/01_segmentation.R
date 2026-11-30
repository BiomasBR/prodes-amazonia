# ============================================================
# Simple Non-Iterative Clustering (SNIC) Algorithm
# ============================================================

# Load required libraries
library(sits)
library(tibble)
library(sf, lib.loc = "/opt/r/R/x86_64-pc-linux-gnu-library/4.4")

# Define the parameters: These are user-defined variables
tiles           <- c('004010','026004')
n_cores         <- 28     # adapt to your computer CPU core availability
memsize         <- 180    # adapt to your computer memory availability

sheet_id        <- "1Wj9-NSBR-bzhro38a2YhqufL1agvfcpHy8DeFACHt-4"   # Google sheet (tabs SITS and PDI)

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

# Image date of each tile (the segments always end on the date of the main image)
tile_info       <- read_tile_sheet(tiles, sheet_id)

sits_parallel(workers = n_cores)

# Parameters for SNIC segmentation
grid_seeding    <- "rectangular"
spacing         <- 10
compactness     <- 0.3
padding         <- 0

# Tolerance (in pixels) between segments BBOX and tile feature BBOX
bbox_tol_px     <- 1

# File and folder paths
mixture_path    <- "data/raw/mixture_model"
segments_path   <- "data/segments"
tiles_bdc_path  <- "~/grupos/biomasbr-amazonia/dados-auxiliares/tiles-bdc-amz.gpkg"
tiles_id_col    <- "tile"   # column with the tile identifier in the gpkg

# Store processing date
date_process    <- format(Sys.Date(), "%Y-%m-%d")

# Spectral bands of the mixture model cube (without CLOUD)
bands_mm        <- c('B02', 'B03', 'B04', 'B05', 'B06', 'B07',
                     'B08', 'B8A', 'B11', 'B12')

# Spectral bands of the segmentation cube (with CLOUD)
bands_seg       <- c(bands_mm, 'CLOUD')

# Endmember values (class names cannot contain numbers)
endmembers <- tibble::tribble(
  ~class,    ~B02, ~B03, ~B04, ~B05, ~B06, ~B07, ~B08, ~B8A, ~B11, ~B12,
  "soil",    1799, 2154, 3028, 3303, 3472, 3656, 3566, 3686, 5097, 4736,
  "veg",      827,  892,  410, 1070, 4206, 5646, 5495, 6236, 2101,  775,
  "dark",     946,  739,  280,  208,  180,  167,  135,  129,   26,   14,
)
fraction_bands  <- toupper(endmembers$class)

# Version of the segmentation files
version <- paste0(
  "LSMM-SNIC-spac", spacing,
  "-comp", gsub("[.]", "", as.character(compactness)),
  "-pad", padding,
  "-", grid_seeding,
  "_", date_process
)

# ============================================================
# 1. BDC Tiles Grid and Utilities
# ============================================================

# Step 1.1 -- Load the BDC tiles grid (tile identifiers as 6 digits)
tiles_bdc <- sf::st_read(tiles_bdc_path, quiet = TRUE)

if (!tiles_id_col %in% names(tiles_bdc)) {
  stop(sprintf("Column '%s' not found in %s. Available columns: %s",
               tiles_id_col, tiles_bdc_path, paste(names(tiles_bdc), collapse = ", ")))
}
tiles_bdc$tile_id <- formatC(as.integer(gsub("\\D", "", tiles_bdc[[tiles_id_col]])),
                             width = 6, flag = "0")

missing_tiles <- setdiff(tiles, tiles_bdc$tile_id)
if (length(missing_tiles) > 0) {
  warning(sprintf("Tiles not found in the BDC grid: %s", paste(missing_tiles, collapse = ", ")))
}

# Step 1.2 -- Start date: the 16-day date before the image date
get_start_date <- function(tile, end_date) {
  probe    <- sits_cube(source = "BDC", collection = "SENTINEL-2-16D", bands = "B02", tiles = tile,
                        start_date = as.Date(end_date) - 40, end_date = end_date, progress = FALSE)
  timeline <- sits_timeline(probe)
  if (max(timeline) != as.Date(end_date)) stop("no image on ", end_date, " in the BDC")
  format(timeline[length(timeline) - 1])
}

# Step 1.3 -- Retrieve the most recent segmentation file for a tile and image date
get_latest_segment_file <- function(segments_path, tile_number, end_date) {
  seg_files <- list.files(
    segments_path,
    pattern    = paste0("_", tile_number, "_\\d{4}-\\d{2}-\\d{2}_", end_date, "_segments_.*\\.gpkg$"),
    full.names = TRUE,
    recursive  = FALSE
  )
  
  if (length(seg_files) == 0) return(NULL)
  
  seg_files[order(file.mtime(seg_files), decreasing = TRUE)][1]
}

# Step 1.4 -- Find the tile of the BDC layer where the segments BBOX is located
#             and compare it with the expected tile
check_bbox_location <- function(seg_file, tile_number, tolerance) {
  segments <- sf::st_read(seg_file, quiet = TRUE)
  seg_bbox <- sf::st_bbox(segments)
  seg_poly <- sf::st_as_sfc(seg_bbox)
  grid     <- sf::st_transform(tiles_bdc, sf::st_crs(segments))
  
  # Tile with the largest overlap with the segments BBOX
  idx <- sf::st_intersects(seg_poly, grid)[[1]]
  if (length(idx) == 0) {
    return(list(status  = "mismatch",
                message = "segments BBOX does not intersect any tile in the BDC tiles layer"))
  }
  overlap  <- vapply(idx, function(i) {
    as.numeric(sf::st_area(sf::st_intersection(sf::st_geometry(grid)[i], seg_poly)))
  }, numeric(1))
  found    <- idx[which.max(overlap)]
  found_id <- grid$tile_id[found]
  
  # Largest offset between the BBOX sides (xmin, ymin, xmax, ymax)
  offset <- max(abs(as.numeric(seg_bbox) - as.numeric(sf::st_bbox(grid[found, ]))))
  
  if (found_id != tile_number) {
    list(status  = "mismatch",
         message = sprintf("segments BBOX is located on tile %s in the BDC tiles layer, not on tile %s",
                           found_id, tile_number))
  } else if (offset > tolerance) {
    list(status  = "partial",
         message = sprintf("segments BBOX is located on tile %s in the BDC tiles layer, but does not cover its full extent (max offset: %.1f m)",
                           found_id, offset))
  } else {
    list(status  = "ok",
         message = sprintf("segments BBOX matches the location of tile %s in the BDC tiles layer",
                           found_id))
  }
}

# ============================================================
# 2. Loop: LSMM + segmentation + BBOX check for each tile
# ============================================================

tile_status  <- setNames(character(length(tiles)), tiles)
tile_message <- setNames(character(length(tiles)), tiles)

for (tile in tiles) {
  
  cat(sprintf("\n============================================================\n"))
  cat(sprintf("Processing tile: %s\n", tile))
  cat(sprintf("============================================================\n"))
  
  tile_result <- tryCatch({
    
    end_date   <- tile_info$date[tile_info$tile == tile]
    start_date <- get_start_date(tile, end_date)
    cat(sprintf("Period: %s -> %s\n", start_date, end_date))
    
    # ------------------------------------------------------------
    # 2.1 Load Data Cube and Create Fraction Images (LSMM)
    # ------------------------------------------------------------
    
    # Step 2.1.1 -- Create the cube of the mixture model (without CLOUD)
    cube_mm <- sits_cube(
      source     = "BDC",
      collection = "SENTINEL-2-16D",
      bands      = bands_mm,
      tiles      = tile,
      start_date = start_date,
      end_date   = end_date,
      progress   = TRUE
    )
    
    # Step 2.1.2 -- Generate the mixture model cube and calculate the process duration
    sits_mixture_model_start <- Sys.time()
    sits_mixture_model(
      data       = cube_mm,
      endmembers = endmembers,
      multicores = n_cores,
      memsize    = memsize,
      output_dir = mixture_path
    )
    sits_mixture_model_time <- as.numeric(Sys.time() - sits_mixture_model_start, units = "secs")
    cat(sprintf("SITS LSMM process duration (HH:MM): %02d:%02d\n",
                as.integer(sits_mixture_model_time / 3600),
                as.integer((sits_mixture_model_time %% 3600) / 60)))
    cat("Linear Spectral Mixture Model created successfully.\n")
    
    # Step 2.1.3 -- Create the cube of the segmentation (with CLOUD)
    cube <- sits_cube(
      source     = "BDC",
      collection = "SENTINEL-2-16D",
      bands      = bands_seg,
      tiles      = tile,
      start_date = start_date,
      end_date   = end_date,
      progress   = TRUE
    )
    
    # Step 2.1.4 -- Retrieve the Mixture Model Cube and merge it with the spectral cube
    mm_cube <- sits_cube(
      source     = "BDC",
      collection = "SENTINEL-2-16D",
      bands      = fraction_bands,
      tiles      = tile,
      data_dir   = mixture_path,
      start_date = start_date,
      end_date   = end_date,
      progress   = TRUE
    )
    mm_cube_fraction <- sits_merge(mm_cube, cube)
    
    # ------------------------------------------------------------
    # 2.2 Image Segmentation
    # ------------------------------------------------------------
    
    # Own folder of the tile and date: SITS reuses temporary blocks without checking the tile,
    # so blocks of another tile (interrupted or simultaneous run) must never be in the same folder
    tile_path <- file.path(segments_path, paste0("tmp_", tile, "_", end_date))
    dir.create(tile_path, recursive = TRUE, showWarnings = FALSE)
    
    sits_segment(
      cube      = mm_cube_fraction,
      seg_fn    = sits_snic(
        grid_seeding = grid_seeding,
        spacing      = spacing,
        compactness  = compactness,
        padding      = padding
      ),
      memsize    = memsize,
      multicores = n_cores,
      output_dir = tile_path,
      version    = version
    )
    
    # Check the location before moving the file to the segments folder
    seg_file  <- get_latest_segment_file(tile_path, tile, end_date)
    if (is.null(seg_file)) stop("no segment file ending on ", end_date, " found")
    
    cat(sprintf("Generated file: %s\n", basename(seg_file)))
    
    # ------------------------------------------------------------
    # 2.3 Segments BBOX vs Tile Feature (BDC grid)
    # ------------------------------------------------------------
    
    pixel_res <- suppressWarnings(max(cube$file_info[[1]]$xres, na.rm = TRUE))
    if (!is.finite(pixel_res)) pixel_res <- 10
    
    result <- check_bbox_location(seg_file, tile, bbox_tol_px * pixel_res)
    if (result$status == "ok") {
      if (!file.rename(seg_file, file.path(segments_path, basename(seg_file)))) stop("could not move ", seg_file)
      unlink(tile_path, recursive = TRUE)
    }
    result
    
  }, error = function(e) {
    list(status = "error", message = conditionMessage(e))
  })
  
  tile_status[tile]  <- tile_result$status
  tile_message[tile] <- tile_result$message
  
  label <- c(ok = "OK", partial = "WARNING", mismatch = "WARNING", error = "ERROR")[[tile_result$status]]
  cat(sprintf("[%s] Tile %s: %s.\n", label, tile, tile_result$message))
}

# ============================================================
# 3. File Naming Standardization and Final Report
# ============================================================

# Step 3.1 -- Rename segmentation files to standardize the file naming convention
version_date_regex <- paste0(grid_seeding, "-(\\d{4}-\\d{2}-\\d{2})")
arqs <- list.files(segments_path, pattern = version_date_regex, full.names = TRUE)

if (length(arqs) > 0) {
  renamed <- file.rename(arqs, sub(version_date_regex, paste0(grid_seeding, "_\\1"), arqs))
  if (!all(renamed)) {
    warning(sprintf("Could not rename: %s", paste(basename(arqs[!renamed]), collapse = ", ")))
  }
}

# Step 3.2 -- Report only tiles with errors or problems
problems <- tile_status != "ok"
if (any(problems)) {
  cat("\nTiles with problems:\n")
  cat(sprintf("  - Tile %s [%s]: %s\n", tiles[problems], tile_status[problems], tile_message[problems]),
      sep = "")
}

print("Segmentation complete.")
