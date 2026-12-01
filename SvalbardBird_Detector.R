# Find calls of Svalbard bird species in a folder of AudioMoth recordings using BirdNET.
# The first run is slow: birdnetR downloads its Python backend automatically.

# Install necessary packages if missing
if (!requireNamespace("birdnetR", quietly = TRUE)) install.packages("birdnetR")
if (!requireNamespace("tuneR", quietly = TRUE)) install.packages("tuneR")
if (!requireNamespace("seewave", quietly = TRUE)) install.packages("seewave")

# Call packages
library(birdnetR)
library(tuneR)
library(seewave)

# Set directory with WAV files to analyse (e.g. one AudioMoth folder)
wav_dir <- "C:/Users/barbara/Desktop/Barbara/Kittiwakes_Exploration_2026/EXPLORATION/AudioMoth_10"

# Settings
min_confidence <- 0.25 # Increase this to decrease false positives

# Load BirdNET model
model <- birdnet_model_tflite()

# Svalbard species to look for. Labels must match BirdNET exactly:
# "Scientific name_Common name", using BirdNET's (American) common names.
# Note, apparently it was never trained to detect Little auks, so they're not in here
svalbard_species <- c(
  "Fratercula arctica_Atlantic Puffin",
  "Fulmarus glacialis_Northern Fulmar",
  "Larus hyperboreus_Glaucous Gull",
  "Sterna paradisaea_Arctic Tern",
  "Stercorarius parasiticus_Parasitic Jaeger",   # Arctic Skua
  "Plectrophenax nivalis_Snow Bunting",
  "Uria aalge_Common Murre",                     # Common Guillemot
  "Uria lomvia_Thick-billed Murre",              # Brunnich's Guillemot
  "Rissa tridactyla_Black-legged Kittiwake"
)

# Find all the WAV files in the folder to analyse
files <- list.files(
  path = wav_dir,
  pattern = "^\\d{8}_\\d{6}\\.wav$",  # Standard format for AudioMoth files
  recursive = TRUE,
  full.names = TRUE,  # Keep full file paths
  ignore.case = TRUE
)

# Removing incomplete or truncated files (AudioMoth makes these when running out
# of battery)
sizes <- file.size(files)
bad <- is.na(sizes) | sizes <= 44
if (any(bad)) {
  message("Skipping ", sum(bad), " empty file(s): ",
          paste(basename(files[bad]), collapse = ", "))
}

files <- files[!bad] # New set of good files

if (length(files) == 0) stop("No usable WAV files found in ", wav_dir)

# Save a log of every file analysed and its length, so the plotting script
# knows which times were recorded (including times with no detections)
recorded <- data.frame(
  file       = basename(files),
  duration_s = sapply(files, function(f) {
    h <- readWave(f, header = TRUE)   # reads length only, not the audio
    h$samples / h$sample.rate
  }),
  row.names = NULL
)
write.csv(recorded, "recorded_files.csv", row.names = FALSE)

# Apply model
results <- do.call(rbind, lapply(files, function(f) {
  p <- predict_species_from_audio_file(
    model, f,
    filter_species = svalbard_species,
    min_confidence = min_confidence,
    keep_empty     = FALSE
  )
  # keep the full path too, so the spectrogram section can find the file
  if (nrow(p) > 0) cbind(file = basename(f), path = f, p) else NULL
}))

# Get results and save
print(results)
write.csv(results, "seabird_detections.csv", row.names = FALSE)
if (is.null(results)) cat("No detections\n") else print(table(results$common_name))


# ---- Spectrogram panels of detected calls -----------------------------------
# One PNG per species per set of up to 8 calls (2 rows x 4 columns),
# best-scoring detections first. Saved in a "spectrograms" folder.

max_freq_hz <- 8000   # top of the frequency axis
per_page    <- 8      # spectrograms per image
dir.create("spectrograms", showWarnings = FALSE)

plot_call <- function(det) {
  wav <- readWave(det$path, from = det$start, to = det$end, units = "seconds")
  if (wav@stereo) wav <- mono(wav, "left")
  
  # ~40 ms window: fine frequency detail for low calls at any sample rate
  wl <- 2^ceiling(log2(0.04 * wav@samp.rate))
  s  <- spectro(wav, wl = wl, ovlp = 85, plot = FALSE)
  
  keep <- s$freq * 1000 <= max_freq_hz                 # seewave gives kHz
  amp  <- pmax(s$amp[keep, , drop = FALSE], -60)       # floor at -60 dB
  
  image(s$time, s$freq[keep] * 1000, t(amp),
        col = hcl.colors(64, "viridis"), ylim = c(0, max_freq_hz), useRaster = TRUE,
        xlab = "Time (s)", ylab = "Frequency (Hz)",
        main = sprintf("%s  %.0f-%.0f s\nconfidence %.2f",
                       det$file, det$start, det$end, det$confidence),
        cex.main = 1)
}

if (!is.null(results)) {
  for (sp in unique(results$common_name)) {
    dets  <- results[results$common_name == sp, ]
    dets  <- dets[order(-dets$confidence), ]
    pages <- split(seq_len(nrow(dets)), ceiling(seq_len(nrow(dets)) / per_page))
    
    for (i in seq_along(pages)) {
      out <- file.path("spectrograms",
                       sprintf("%s_set%d.png", gsub(" ", "_", sp), i))
      png(out, width = 1600, height = 800, res = 110)
      par(mfrow = c(2, 4), mar = c(4, 4, 3, 1))
      for (r in pages[[i]]) plot_call(dets[r, ])
      dev.off()
      cat("Saved", out, "\n")
    }
  }
}