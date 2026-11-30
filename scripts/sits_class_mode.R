library(terra)
library(sf)
library(sits)
library(exactextractr)

# Define the parameters: These are user-defined variables
tile            <- "015006"
model_type      <- "tcnn"           # "tcnn" or "ltae" (the same of 04_classification.R)
model_tag       <- "vsits2"         # end of the model name
seg_version     <- "lsmm-snic-spac10-comp03-pad0-rectangular"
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

# Probabilities, segments and labels of the tile
tile_info       <- read_tile_sheet(tile, sheet_id)
version         <- paste(model_type, "2y", tile_info$var, model_tag, sep = "-")
class_sits_path <- list.files(file.path("data/class", tile), full.names = TRUE, recursive = TRUE,
                              pattern = paste0("_", tile, "_.*_probs_", version, "\\.tif$"))
segs_path       <- list.files("data/segments", full.names = TRUE,
                              pattern = paste0("_", tile, "_\\d{4}-\\d{2}-\\d{2}_", tile_info$date,
                                               "_segments_", seg_version, ".*\\.gpkg$"))
if (length(class_sits_path) != 1) stop(length(class_sits_path), " probabilities rasters of ", version, " found")
if (length(segs_path) == 0)       stop("No segments ending on ", tile_info$date, " found")
segs_path       <- sort(segs_path, decreasing = TRUE)[1]
labels          <- sits_labels(readRDS(find_model(model_type, tile_info$var, model_tag)))

class_sits <- rast(class_sits_path)
segs <- read_sf(segs_path)

segs <- st_transform(segs, crs(class_sits))

if (nlyr(class_sits) != length(labels)) stop("The labels of the model do not match the probabilities")
names(class_sits) <- labels

class_seg <- exact_extract(class_sits,
                           segs,
                           fun = "mean",
                           append_cols = "pol_id",
                           force_df = TRUE)

names(class_seg) <- c("pol_id", labels)
means <- as.matrix(class_seg[, labels])
empty <- rowSums(is.finite(means)) == 0
means[!is.finite(means)] <- -Inf
class_seg$class <- labels[max.col(means, ties.method = "first")]
class_seg$class[empty] <- NA

class_seg <- dplyr::left_join(segs, class_seg, by = "pol_id")

sf::st_write(
  class_seg,
  paste0(tools::file_path_sans_ext(class_sits_path),
         "_mean",
         ".gpkg"),
  delete_dsn = TRUE)
