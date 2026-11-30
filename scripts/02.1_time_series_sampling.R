# ============================================================
# Time series extraction from the training samples
# ============================================================

# Load required libraries
library(sits)
library(tibble)
library(dplyr)
library(ggplot2)

# Define the parameters: These are user-defined variables
tiles           <- c('015006')    # tiles that will be classified
n_cores         <- 28

sheet_id        <- "1Wj9-NSBR-bzhro38a2YhqufL1agvfcpHy8DeFACHt-4"   # Google sheet (tabs SITS and PDI)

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

tile_info       <- read_tile_sheet(tiles, sheet_id)

# The tiles must have the same eco and number of dates (same training set)
if (length(unique(tile_info$var)) > 1) {
  stop("The tiles belong to more than one training set: ", paste(unique(tile_info$var), collapse = ", "))
}

# Identifier (eco and number of dates) and training period: 2 years ending one year before the image date
var             <- tile_info$var[1]
eco             <- tile_info$eco[1]
image_year      <- as.integer(substr(tile_info$date[1], 1, 4))
end_date        <- paste0(image_year - 1, substr(tile_info$date[1], 5, 10))
start_date      <- paste0(image_year - 3, "-08-01")

# Function to read class names and their colors::IMPORTANT
read_class_config <- function(config_file = "class_config.txt") {
  
  if (!file.exists(config_file)) {
    stop(paste("Configuration file not found:", config_file))
  }
  
  lines <- readLines(config_file, encoding = "UTF-8", warn = FALSE)
  
  # Remove empty lines and comments
  lines <- trimws(lines)
  lines <- lines[nchar(lines) > 0 & !startsWith(lines, "#")]
  
  # Identify sections and populate lists
  current_section  <- NULL
  class_trans_list <- list()
  colors_list      <- list()
  
  for (line in lines) {
    if (startsWith(line, "[") && endsWith(line, "]")) {
      current_section <- gsub("\\[|\\]", "", line)
      next
    }
    
    if (!is.null(current_section) && grepl("=", line)) {
      parts <- strsplit(line, "=", fixed = TRUE)[[1]]
      key   <- trimws(parts[1])
      value <- trimws(paste(parts[-1], collapse = "=")) # preserves '=' in hex codes
      
      if (current_section == "CLASS_TRANSLATION") {
        class_trans_list[[key]] <- value
      } else if (current_section == "COLORS") {
        colors_list[[key]] <- value
      }
    }
  }
  
  class_translation <- unlist(class_trans_list)
  my_colors         <- unlist(colors_list)
  
  message(sprintf("Config loaded: %d class translations | %d colors",
                  length(class_translation), length(my_colors)))
  
  return(list(
    class_translation = class_translation,
    my_colors         = my_colors
  ))
}

# File and folder paths
sample_path   <- "data/raw/samples"
ts_path       <- "data/rds/time_series/"
plots_dir     <- "data/plots/time_series"
config_dir    <- ".."

# Most recent samples file of the eco; the tiles of the training cube come from it
samples_file  <- list.files(sample_path, pattern = paste0("^training-samples_", eco, "(-\\d+d)?_\\d{4}-\\d{2}-\\d{2}\\.gpkg$"))
if (length(samples_file) == 0) stop("No training samples of ", eco, " found in ", sample_path)
samples_file  <- samples_file[order(sub(".*_(\\d{4}-\\d{2}-\\d{2})\\.gpkg$", "\\1", samples_file), decreasing = TRUE)][1]
samples_train <- sf::st_read(file.path(sample_path, samples_file), quiet = TRUE)
message("Samples: ", samples_file)
tiles         <- sort(unique(samples_train$tile))
tiles_train   <- paste0(length(tiles), "-tiles")
dir.create(ts_path, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. Define and Load Data Cubes
# ============================================================

# Step 1.1 -- Create a training cube from a collection
cube <- sits_cube(
  source      = "BDC",
  collection  = "SENTINEL-2-16D",
  bands       = c('B02', 'B03', 'B04', 'B05', 'B06', 'B07', 'B08', 'B8A', 
                  'B11', 'B12', 'NDVI', 'NBR', 'EVI', 'CLOUD'),
  tiles       = tiles,
  start_date  = start_date,
  end_date    = end_date,
  progress    = TRUE)

# Step 1.1.1 -- Check the number of dates
timeline <- sits_timeline(cube)
if (length(timeline) != tile_info$n_dates[1] || format(max(timeline)) != end_date) {
  stop(sprintf("The cube has %d dates (until %s), but %d dates until %s were expected.",
               length(timeline), max(timeline), tile_info$n_dates[1], end_date))
}

# Step 1.2 -- Calculate the number of years in the training cube
no.years <- paste0(floor(lubridate::year(end_date) - lubridate::year(start_date)), "y")

# ============================================================
# 2. Load and Explore Training Sample Data
# ============================================================

# Step 2.1 -- Load class translation from external config file
config     <- read_class_config(file.path(config_dir, "class_config.txt"))
class_translation <- config$class_translation

# Step 2.1.1 -- Apply translation: keep the original label if no translation is found
samples_train$label <- ifelse(
  samples_train$label %in% names(class_translation),
  class_translation[samples_train$label],
  samples_train$label
)

print(table(samples_train$label))

# ============================================================
# 3. Time Series Extraction
# ============================================================

# Step 3.1 -- Set a seed of random number generator (RNG) for reproducibility
set.seed(88)

# Step 3.2 -- Extract Time Series from samples_train and calculate the process duration
sits_get_data_start <- Sys.time()
samples <- sits_get_data(
  cube        = cube,
  samples     = samples_train,
  n_sam_pol   = 16,
  pol_avg     = FALSE,
  label       = "label",
  multicores  = n_cores,       
  progress    = TRUE)
sits_get_data_end <- Sys.time()
sits_get_data_time <- as.numeric(sits_get_data_end - sits_get_data_start, units = "secs")
message(sprintf("SITS get data process duration (HH:MM): %02d:%02d",
        as.integer(sits_get_data_time / 3600),
        as.integer((sits_get_data_time %% 3600) / 60)))
print("Time series extracted successfully!")

# Step 3.3 -- Save the samples Time Series to a R file
saveRDS(samples, 
        paste0(ts_path,
               paste(paste0("TS-", tiles_train),
                     no.years, start_date,
                     end_date, var, format(Sys.Date(), "%Y-%m-%d"), 
                     format(Sys.time(), "%Hh%Mm", tz = "America/Sao_Paulo"),
                     sep = "_"),
               ".rds"))

# ============================================================
# 4. Plotting Time Series Patterns
# ============================================================

# Step 4.1 -- Define function to visualize and save the plot of the time-spectral patterns of all features
save_sits_patterns_plot <- function(samples,
                                    start_date,
                                    end_date,
                                    plots_dir,
                                    tiles,
                                    var,
                                    labels          = NULL,
                                    bands           = NULL,
                                    vline_dates     = NULL,   # ex: c("08-01") → mouth/day in each year
                                    legend_text_size = NULL,  # font size band legend
                                    class_text_size  = NULL,  # font size class name
                                    line_width       = NULL,  # width of the band lines
                                    vline_width      = 0.6,   # width of the vertical line
                                    width            = 1200,
                                    height           = 800,
                                    res              = 150) {
  
  # Filter only if specified
  s <- samples
  if (!is.null(labels)) s <- sits_select(s, labels = labels)
  if (!is.null(bands))  s <- sits_select(s, bands  = bands)
  
  # It calculates the pattern only once
  p <- sits_patterns(s)
  
  # Captures the ggplot object without rendering it to the screen yet
  g <- plot(p)
  
  # --- Vertical dotted line indicating the year ---
  if (!is.null(vline_dates)) {
    years <- seq(
      as.integer(format(as.Date(start_date), "%Y")),
      as.integer(format(as.Date(end_date),   "%Y"))
    )
    vlines <- as.Date(paste0(years, "-", vline_dates))
    vlines <- vlines[vlines >= as.Date(start_date) & vlines <= as.Date(end_date)]
    
    g <- g + ggplot2::geom_vline(
      xintercept = vlines,
      linetype   = "dashed",
      color      = "gray40",
      linewidth  = vline_width
    )
  }
  
  # Optional theme customizations
  theme_args <- list()
  
  if (!is.null(legend_text_size))
    theme_args$legend.text <- ggplot2::element_text(size = legend_text_size)
  
  if (!is.null(class_text_size))
    theme_args$strip.text <- ggplot2::element_text(size = class_text_size)
  
  if (length(theme_args) > 0)
    g <- g + do.call(ggplot2::theme, theme_args)
  
  # --- Grossura das linhas das bandas ---
  if (!is.null(line_width))
    g <- g + ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(linewidth = line_width)
      )
    ) + ggplot2::geom_line(linewidth = line_width) +
    ggplot2::labs(color = "Bands")              # forces the correct title
  
  # Renders on screen
  print(g)
  
  # Set file name
  suffix <- ""
  
  if (!is.null(labels) && length(labels) == 1) {
    suffix <- paste0("_", labels[1])
    if (!is.null(bands))
      suffix <- paste0(suffix, "-", paste(tolower(bands), collapse = "-"))
  } else if (!is.null(labels) || !is.null(bands)) {
    if (!is.null(labels))
      suffix <- paste0("_", length(labels), "classes")
    if (!is.null(bands))
      suffix <- paste0(suffix, "-", paste(tolower(bands), collapse = "-"))
  }
  
  tiles_str <- paste(tiles, collapse = "-")
  file_name <- paste0("sits-patterns",
                      "_tiles-", tiles_str,
                      "_", start_date,
                      "_", end_date,
                      "_", var,
                      suffix,
                      ".png")
  
  dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
  
  full_path <- file.path(plots_dir, file_name)
  ggplot2::ggsave(full_path, plot = g, width = width, height = height,
                  units = "px", dpi = res)
  
  message("Plot saved in: ", full_path)
  invisible(full_path)
}

# Step 4.2 -- Run function to visualize and save the plot of the time-spectral patterns of all features
save_sits_patterns_plot(
  samples          = samples,
  start_date       = min(timeline),
  end_date         = max(timeline),
  plots_dir        = plots_dir,
  tiles            = tiles_train,
  var              = var,
  bands            = c('B11','EVI','NDVI'), # NULL to plot and save all bands patterns
  #labels          = c('DESMAT_ARVORE_REMANESCE'), # NULL to plot and save all classes patterns
  vline_dates      = "08-01",   # vertical doted line on August 1st of each year
  legend_text_size = 10, 
  class_text_size  = 12,
  line_width       = 1.5, # line width of each spectral band
  vline_width      = 0.6  # vertical line width
)
