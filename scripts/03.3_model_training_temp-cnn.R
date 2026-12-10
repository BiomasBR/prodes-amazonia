# ============================================================
# Train a Temporal Convolution Neural Network
# ============================================================

# Load required libraries
library(sits)
library(ggplot2)
library(torch)
library(luz)
library(stringr)

# Define the parameters: These are user-defined variables
tiles             <- c('015006')
model_tag         <- "vsits2"
run_kfold         <- TRUE

sheet_id          <- "1qBLMgn-zZTKQLy-9wUXMn7gtJEX4WRtfACHiNZdEG58"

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

tile_info <- read_tile_sheet(tiles, sheet_id)

if (length(unique(tile_info$var)) > 1) {
  stop("The tiles belong to more than one training set: ", paste(unique(tile_info$var), collapse = ", "))
}

find_time_series <- function(var, ts_path) {
  files <- list.files(ts_path, pattern = paste0("^TS-\\d+-tiles_.*_", var, "_\\d{4}-.*\\.rds$"))
  if (length(files) == 0) stop("No time series of ", var, " found in ", ts_path, call. = FALSE)
  files[order(sub(paste0(".*_", var, "_"), "", files), decreasing = TRUE)][1]
}
time_series_name <- find_time_series(tile_info$var[1], "data/rds/time_series")
message("Time series: ", time_series_name)

# Extract the dates and the number of tiles of the string separated by "_"
start_date <- stringr::str_split_i(time_series_name, "_", 3)
end_date   <- stringr::str_split_i(time_series_name, "_", 4)

# Calculate the number of years in the training cube
no.years    <- paste0(floor(lubridate::year(end_date) - lubridate::year(start_date)), "y")
no.tiles    <- paste0(stringr::str_split_i(time_series_name, "-", 2), "t")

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

# Date and time of the start of processing
date_process    <- format(Sys.Date(), "%Y-%m-%d_")
time_process    <- format(Sys.time(), "%Hh%Mm", tz = "America/Sao_Paulo")
process_version <- paste0(date_process, time_process)

# File and folder paths
time_series_path  <- file.path("data/rds/time_series/", time_series_name)
rds_path          <- "data/rds/"
plots_dir         <- "data/plots/tcnn"
config_dir        <- ".."
n_cores           <- 28
sits_parallel(workers = n_cores)
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

# Identifier to distinguish this model run from previous versions
var <- paste(stringr::str_split_i(time_series_name, "_", 5), model_tag, sep = "-")
var <- paste(stringr::str_split_i(time_series_name, "_", 6), var, sep = "_")


# ============================================================
# 1. Cross-validation of training data
# ============================================================

# Step 1.1 -- Reading training samples
train_samples <- readRDS(time_series_path)

# Step 1.1.1 -- Check the number of dates against the sheet
n_dates_file <- length(sits_timeline(train_samples))
message("Number of dates in the time series: ", n_dates_file)
if (n_dates_file != tile_info$n_dates[1]) {
  stop(sprintf("The time series has %d dates, but the tiles need %d: %s",
               n_dates_file, tile_info$n_dates[1], time_series_name))
}

# Step 1.2 -- Load color palette from external config file
config     <- read_class_config(file.path(config_dir, "class_config.txt"))
my_colors  <- config$my_colors
my_colors  <- my_colors[names(my_colors) %in% unique(train_samples$label)]

# Step 1.3 -- Using k-fold validation
if (run_kfold) {
  sits_kfold_validate_start <- Sys.time()
  kfold_validate <- sits_kfold_validate(
    samples = train_samples,
    folds = 5, # how many times to split the data (default = 5)
    ml_method = sits_tempcnn(
      
      # Convolutional layers configuration
      cnn_layers = c(64, 64, 64),              # number of filters per layer
      cnn_kernels = c(3, 3, 3),                # kernel size for each convolution
      cnn_dropout_rates = c(0.2, 0.2, 0.2),    # dropout rate to reduce overfitting
      
      # Fully connected (dense) layer configuration
      dense_layer_nodes = 256,                 # number of neurons in dense layer
      dense_layer_dropout_rate = 0.5,          # dropout for dense layer
      
      # Training configuration
      epochs = 150,                            # number of training epochs
      batch_size = 128,                        # batch size for training
      validation_split = 0.2,                  # proportion of data used for validation
      
      # Optimizer configuration (AdamW)
      optimizer = torch::optim_adamw,
      opt_hparams = list(
        lr = 5e-04,                            # learning rate
        eps = 1e-08,                           # numerical stability term
        weight_decay = 1e-06                   # L2 regularization
      ),
      
      # Learning rate scheduling
      lr_decay_epochs = 1,                     # frequency of decay (in epochs)
      lr_decay_rate = 0.95,                    # decay factor
      
      # Early stopping configuration
      patience = 20,                           # epochs to wait without improvement
      min_delta = 0.01,                        # minimum improvement threshold
      verbose = FALSE                          # disable training logs
    ),
    multicores = n_cores,
    progress = TRUE) # adapt to your computer CPU core availability
  sits_kfold_validate_end <- Sys.time()
  sits_kfold_validate_time <- as.numeric(sits_kfold_validate_end - sits_kfold_validate_start, units = "secs")
  message(sprintf("SITS kfold_validate process duration (HH:MM): %02d:%02d",
          as.integer(sits_kfold_validate_time / 3600),
          as.integer((sits_kfold_validate_time %% 3600) / 60)))
  print(kfold_validate)
  
  # Step 1.4 -- Plot and save the confusion matrix and the metrics by class
  for (type in c("confusion_matrix", "metrics")) {
    g <- plot(kfold_validate, type = type)
    print(g)
    ggplot2::ggsave(
      filename = file.path(
        plots_dir,
        paste0("Kfold-", gsub("_", "-", type), "_", no.tiles, "_",
               start_date, "_", end_date, "_", var, "_", format(Sys.Date(), "%Y-%m-%d"), ".png")
      ),
      plot = g, width = 1600, height = 1000, units = "px", dpi = 200
    )
  }
}

# ============================================================
# 2. Training and saving model
# ============================================================

# Step 2.1 -- Set random seed to ensure reproducibility
set.seed(88)

# Step 2.2 -- Train TempCNN model using training samples
tempcnn_model <- sits_train(
  samples = train_samples,
  ml_method = sits_tempcnn(
    
    # Convolutional layers configuration
    cnn_layers = c(64, 64, 64),              # number of filters per layer
    cnn_kernels = c(3, 3, 3),                # kernel size for each convolution
    cnn_dropout_rates = c(0.2, 0.2, 0.2),    # dropout rate to reduce overfitting
    
    # Fully connected (dense) layer configuration
    dense_layer_nodes = 256,                 # number of neurons in dense layer
    dense_layer_dropout_rate = 0.5,          # dropout for dense layer
    
    # Training configuration
    epochs = 150,                            # number of training epochs
    batch_size = 128,                        # batch size for training
    validation_split = 0.2,                  # proportion of data used for validation
    
    # Optimizer configuration (AdamW)
    optimizer = torch::optim_adamw,
    opt_hparams = list(
      lr = 5e-04,                            # learning rate
      eps = 1e-08,                           # numerical stability term
      weight_decay = 1e-06                   # L2 regularization
    ),
    
    # Learning rate scheduling
    lr_decay_epochs = 1,                     # frequency of decay (in epochs)
    lr_decay_rate = 0.95,                    # decay factor
    
    # Early stopping configuration
    patience = 20,                           # epochs to wait without improvement
    min_delta = 0.01,                        # minimum improvement threshold
    verbose = FALSE                          # disable training logs
  )
)

# Step 2.2.1 -- Plot model diagnostics (e.g., training history or feature relevance)
print(plot(tempcnn_model))

dir.create(paste0(rds_path, "model/temp_cnn/"), showWarnings = FALSE, recursive = TRUE)

# Step 2.3 -- Save trained model to disk (RDS format)
saveRDS(
  tempcnn_model,
  paste0(
    rds_path, "model/temp_cnn/",
    paste(
      "tcnn-model",
      no.years,
      start_date, end_date,
      var, process_version,sep = "_"),
    ".rds"))

print("Model trained successfully!")

# ============================================================
# Step 3 -- Save model parameters to txt
# ============================================================

# Folder: same as the model RDS
model_dir <- file.path(rds_path, "model/temp_cnn/")
dir.create(model_dir, showWarnings = FALSE, recursive = TRUE)

# File name uses same pattern as model
params_filename <- paste0(
  "TCNN-parameters_",
  no.tiles, "_",
  no.years, "-period-",
  start_date, "_", end_date,
  "_", var, "_", process_version, ".txt"
)

# Parameters used in training
params_lines <- c(
  "# ============================================================",
  "# TempCNN Model Parameters",
  "# ============================================================",
  "",
  "# --- General information ---",
  paste0("process_version         : ", process_version),
  paste0("var                     : ", var),
  paste0("tiles                   : ", no.tiles),
  paste0("period_years            : ", no.years),
  paste0("time_series             : ", time_series_name),
  paste0("time_steps              : ", length(sits_timeline(tempcnn_model))),
  paste0("bands                   : ", paste(sits_bands(tempcnn_model), collapse = ", ")),
  paste0("labels                  : ", paste(sits_labels(tempcnn_model), collapse = ", ")),
  paste0("n_samples               : ", nrow(train_samples)),
  paste0("start_date              : ", start_date),
  paste0("end_date                : ", end_date),
  "",
  "# --- CNN architecture ---",
  paste0("cnn_layers              : ", paste(c(64, 64, 64), collapse = ", ")),
  paste0("cnn_kernels             : ", paste(c(3, 3, 3), collapse = ", ")),
  paste0("cnn_dropout_rates       : ", paste(c(0.2, 0.2, 0.2), collapse = ", ")),
  "",
  "# --- Dense layer ---",
  paste0("dense_layer_nodes       : ", 256),
  paste0("dense_dropout_rate      : ", 0.5),
  "",
  "# --- Training configuration ---",
  paste0("epochs                  : ", 150),
  paste0("batch_size              : ", 1024),
  paste0("validation_split        : ", 0.2),
  paste0("random_seed             : ", 88),
  "",
  "# --- Optimizer (AdamW) ---",
  paste0("optimizer               : AdamW"),
  paste0("learning_rate           : ", 5e-04),
  paste0("eps                     : ", 1e-08),
  paste0("weight_decay            : ", 1e-06),
  "",
  "# --- Learning rate decay ---",
  paste0("lr_decay_epochs         : ", 1),
  paste0("lr_decay_rate           : ", 0.95),
  "",
  "# --- Early stopping ---",
  paste0("patience                : ", 20),
  paste0("min_delta               : ", 0.01),
  "",
  "# --- Execution info ---",
  paste0("training_datetime       : ", Sys.time())
)
# Save txt file
writeLines(
  params_lines,
  file.path(model_dir, params_filename)
)
message("Parameters saved: ", params_filename)
