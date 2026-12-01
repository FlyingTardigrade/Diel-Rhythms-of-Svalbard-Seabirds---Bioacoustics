# These are exploratory visualisations of unedited AudioMoth data and 
# initial tests of various acoustic metrics.

# Install necessary packages if missing
if (!requireNamespace("tuneR", quietly = TRUE)) install.packages("tuneR")
if (!requireNamespace("seewave", quietly = TRUE)) install.packages("seewave")
if (!requireNamespace("soundecology", quietly = TRUE)) install.packages("soundecology")

# Call packages
library(tuneR)
library(seewave)
library(soundecology)

# Set directory with WAV files to analyse (e.g. one AudioMoth folder)
wav_dir <- "C:/Users/barbara/Desktop/Barbara/Kittiwakes_Exploration_2026/EXPLORATION/AudioMoth15_Sample"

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

# Put files in chronological order (should already be like this by default)

# That just extracted timestamps based on file name
file_stamps <- as.POSIXct(
  sub("\\.wav$", "", basename(files), ignore.case = TRUE),
  format = "%Y%m%d_%H%M%S",
  tz = "UTC"
)  

ord <- order(file_stamps)  # index of where each file should be based on file_stamp
files <- files[ord]  # Reorder files so they match
file_stamps <- file_stamps[ord]  # Reorder times tamps so they match


# BASIC SPECTROGRAM

spectro_file <- sample(files, 1)                               # random file
# spectro_file <- file.path(wav_dir, "20260811_070001.WAV")    # specific file

spectro_wav <- readWave(spectro_file)
spectro(spectro_wav, tlim = c(2, 6), main = basename(spectro_file),
        fastdisp=TRUE)  # Set "fastdisp=FALSE" for more accurate but slower display


# 1-MINUTE LONG-TERM SPECTROGRAM (Memory-safe loop over 1-hour files)
# For every minute of recording, this averages the amplitude in every frequency 
# bin and outputs a spectrogram.


# Get frequency axis from the first file - only works if ALL recordings made at
# same sampling frequency (i.e. nobody reprogrammed the AudioMoth partway through 
# deployment)
# meanspec() outputs a matrix with two columns: frequency bin centers, and 
# mean amplitude within each one across the whole recording. Here used to extract
# relevant frequencies (column 1 of the matrix).
first_wav <- readWave(files[1], from = 0, to = 1, units = "seconds")
freq_axis <- meanspec(first_wav, wl = 512, norm = FALSE, dB = NULL, plot = FALSE)[, 1]


lts_blocks <- lapply(seq_along(files), function(i) {
  wav <- readWave(files[i])
  sr <- wav@samp.rate
  n_samples <- length(wav@left)
  step <- sr * 60  # number of samples in 60 seconds
  
  # Start indices for each full 60-second chunk in the 1-hour file
  starts <- seq(1, n_samples - step + 1, by = step)
  
  # Compute un-normalized 1-minute spectra
  mins_mat <- t(sapply(starts, function(s) {
    chunk <- wav[s:(s + step - 1)]
    ms <- meanspec(chunk, wl = 512, norm = FALSE, dB = NULL, plot = FALSE)
    20 * log10(ms[, 2] + 1e-10)
  }))
  
  times <- file_stamps[i] + seq(0, by = 60, length.out = length(starts))
  list(mat = mins_mat, times = times)
})

# Combine all 1-hour blocks into one deployment-wide matrix and timestamp vector
lts_matrix <- do.call(rbind, lapply(lts_blocks, `[[`, "mat"))
lts_times  <- do.call(c, lapply(lts_blocks, `[[`, "times"))

# Optional: Subtract deployment-wide 10th-percentile noise floor so 0 dB = quietest deployment baseline
lts_matrix_rel <- lts_matrix - quantile(lts_matrix, 0.10)

# Reset graphics layout
par(mfrow = c(1, 1))
par(mfcol = c(1, 1))
par(mar = c(5, 4, 4, 2) + 0.1)

# Plot the 1-minute deployment-wide Long-Term Spectrogram
image(
  x = as.numeric(lts_times),
  y = freq_axis,
  z = lts_matrix_rel,
  col = hcl.colors(100, "Viridis"),
  xaxt = "n",
  xlab = "Date & Time (UTC)",
  ylab = "Frequency (kHz)",
  main = paste("1-Min Long-Term Spectrogram (dB above deployment floor):", basename(wav_dir))
)
axis.POSIXct(1, at = pretty(lts_times, n = 8), format = "%b %d %H:%M")


################################################################################
# POWER SPECTRAL DENSITY (PSD)
# Frequency range: 1500-4000 Hz


# Calculate average spectrum for each recording

psd_list <- lapply(seq_along(files), function(i) {
  
  wav <- readWave(files[i])
  
  spec <- meanspec(
    wav,
    f = wav@samp.rate,
    wl = 2048,
    wn = "hanning",
    norm = FALSE,
    dB = NULL,
    plot = FALSE
  )
  
  data.frame(
    frequency = spec[, 1],
    power = spec[, 2]
  )
})

# Combine spectra
psd_df <- do.call(rbind, psd_list)

# Average power across recordings
mean_psd <- aggregate(
  power ~ frequency,
  data = psd_df,
  FUN = mean,
  na.rm = TRUE
)

# Restrict frequency range
mean_psd_band <- mean_psd[
  mean_psd$frequency >= 1500 &
    mean_psd$frequency <= 4000,
]

# Convert to dB
mean_psd_band$power_db <- 10 * log10(
  mean_psd_band$power + 1e-20
)

# Remove invalid values
mean_psd_band <- mean_psd_band[
  is.finite(mean_psd_band$power_db),
]

# Plot
par(mfrow = c(1, 1))
par(mar = c(5, 5, 4, 2) + 0.1)

plot(
  mean_psd_band$frequency,
  mean_psd_band$power_db,
  type = "l",
  col = "darkgreen",
  lwd = 1.5,
  xlim = c(1500, 4000),
  xlab = "Frequency (Hz)",
  ylab = "Mean Power (dB)",
  main = paste(
    "Average Power Spectrum (1500-4000 Hz):",
    basename(wav_dir)
  )
)

abline(
  v = c(1500, 4000),
  col = "grey50",
  lty = 2
)

# Export
write.csv(
  mean_psd_band,
  "Average_PSD_1500-4000Hz.csv",
  row.names = FALSE
)
################################################################################


# RELATIVE SOUND PRESSURE LEVEL (Leq)
# THREE FREQUENCY BANDS
# 1. All frequencies
# 2. 1500-4000 Hz
# 3. 50-500 Hz

leq_list <- lapply(seq_along(files), function(i) {
  
  wav <- readWave(files[i])
  sr <- wav@samp.rate
  
  # Check that sampling rate is sufficient
  if (sr / 2 <= 4000) {
    stop(paste("Sampling rate too low for 4000 Hz band:", files[i]))
  }
  
  # 1. ALL FREQUENCIES
  leq_all <- wav2leq(
    wav,
    dt = 60,
    gain = 0
  )
  
  # 2. HIGH FREQUENCY BAND (1500-4000 Hz)
  wav_high <- seewave::bwfilter(
    wav,
    f = sr,
    n = 4,
    from = 1500,
    to = 4000,
    bandpass = TRUE,
    output = "Wave"
  )
  
  leq_high <- wav2leq(
    wav_high,
    dt = 60,
    gain = 0
  )
  
  # 3. LOW FREQUENCY BAND (50-500 Hz)
  wav_low <- seewave::bwfilter(
    wav,
    f = sr,
    n = 4,
    from = 50,
    to = 500,
    bandpass = TRUE,
    output = "Wave"
  )
  
  leq_low <- wav2leq(
    wav_low,
    dt = 60,
    gain = 0
  )
  
  # Generate timestamps
  chunk_times <- file_stamps[i] +
    seq(0, by = 60, length.out = length(leq_all))
  
  # Combine results
  data.frame(
    timestamp = chunk_times,
    leq_all = as.numeric(leq_all),
    leq_high = as.numeric(leq_high),
    leq_low = as.numeric(leq_low)
  )
})

# Combine all recordings
diel_df <- do.call(rbind, leq_list)

# Sort chronologically
diel_df <- diel_df[order(diel_df$timestamp), ]

# Remove missing values
diel_df <- diel_df[complete.cases(diel_df), ]

# Set plotting layout
par(mfrow = c(3, 1))
par(mar = c(3, 5, 3, 2) + 0.1)

# 1. All frequencies
plot(
  diel_df$timestamp,
  diel_df$leq_all,
  type = "l",
  col = "black",
  xaxt = "n",
  xlab = "",
  ylab = "Relative SPL (dB Leq)",
  main = "All Frequencies"
)

# 2. High frequencies (1500-4000 Hz)
plot(
  diel_df$timestamp,
  diel_df$leq_high,
  type = "l",
  col = "red3",
  xaxt = "n",
  xlab = "",
  ylab = "Relative SPL (dB Leq)",
  main = "High Frequencies (1500-4000 Hz)"
)

# 3. Low frequencies (50-500 Hz)
plot(
  diel_df$timestamp,
  diel_df$leq_low,
  type = "l",
  col = "blue3",
  xaxt = "n",
  xlab = "Date & Time (UTC)",
  ylab = "Relative SPL (dB Leq)",
  main = "Low Frequencies (50-500 Hz)"
)

# Add time axis to bottom plot
axis.POSIXct(
  1,
  at = pretty(diel_df$timestamp, n = 8),
  format = "%b %d %H:%M"
)

# Reset plotting layout
par(mfrow = c(1, 1))


# BIOACOUSTIC INDEX (BI)
# Frequency range: 1500-8000 Hz
# Temporal resolution: 1 minute
# This calculates mean amplitude for each frequency bin in the specified frequency
# range. Then identifies the frequency bin with lowest mean amplitude. Subtracts that bin's
# mean amplitude from each of the other bins' mean amplitudes. Then sums all bins'
# updated amplitudes - that is the BI.

# Warning: BI needs a "quiet band" to use as a baseline. There is no really quiet 
# band in the kittiwake recordings - the harmonics stretch across all frequencies.
# But higher frequencies are quieter than the rest.

bi_list <- lapply(seq_along(files), function(i) {

  wav <- readWave(files[i])

  sr <- wav@samp.rate
  n_samples <- length(wav@left)
  step <- sr * 60

  # Check sampling frequency
  if (sr / 2 <= 8000) {
    stop(paste("Sampling rate too low for 8000 Hz BI:", files[i]))
  }

  # Start indices for complete 60-second chunks
  starts <- seq(1, n_samples - step + 1, by = step)

  # Calculate Bioacoustic Index for each minute
  bi_vals <- sapply(starts, function(s) {

    chunk <- wav[s:(s + step - 1)]

    bi <- soundecology::bioacoustic_index(
      chunk,
      min_freq = 1500,
      max_freq = 8000,
      fft_w = 512
    )

    # Mono recordings: use left channel
    # Stereo recordings: average the two channel indices
    if (isTRUE(wav@stereo)) {
      mean(c(bi$left_area, bi$right_area), na.rm = TRUE)
    } else {
      bi$left_area
    }
  })

  # Generate timestamps
  chunk_times <- file_stamps[i] +
    seq(0, by = 60, length.out = length(bi_vals))

  # Return dataframe
  data.frame(
    timestamp = chunk_times,
    bioacoustic_index = as.numeric(bi_vals)
  )
})

# Combine all recordings
bi_df <- do.call(rbind, bi_list)

# Sort chronologically
bi_df <- bi_df[order(bi_df$timestamp), ]

# Remove missing values
bi_df <- bi_df[complete.cases(bi_df), ]

# Plot Bioacoustic Index
par(mfrow = c(1, 1))
par(mar = c(5, 4, 4, 2) + 0.1)

plot(
  x = bi_df$timestamp,
  y = bi_df$bioacoustic_index,
  type = "l",
  col = "darkgreen",
  xaxt = "n",
  xlab = "Date & Time (UTC)",
  ylab = "Bioacoustic Index",
  main = paste(
    "1-Min Bioacoustic Index (1500-8000 Hz):",
    basename(wav_dir)
  )
)

# Add date/time axis
axis.POSIXct(
  1,
  at = pretty(bi_df$timestamp, n = 8),
  format = "%b %d %H:%M"
)


# ACOUSTIC ENERGY DUTY CYCLE (AEDC)
# 1-second resolution within each 1-minute chunk
# Threshold: deployment (10th, 50th, 90th) percentile + 3 dB (10th = background,
# 50th = median acoustic level of deployment, 90th = strong acoustic events)
# This calculates what percentage of each minute is above a set amplitude threshold.
# Minutes are split into seconds, so for each minute it is : (seconds above threshold/60)*100

# Settings
frame_duration <- 1
background_percentile <- 0.50
threshold_margin_db <- 3

# Calculate 1-second RMS levels for every recording
aedc_blocks <- lapply(seq_along(files), function(i) {
  
  wav <- readWave(files[i])
  
  sr <- wav@samp.rate
  frame_samples <- round(sr * frame_duration)
  minute_samples <- frame_samples * 60
  
  n_samples <- length(wav@left)
  
  # Start indices for complete 60-second chunks
  starts <- seq(
    1,
    n_samples - minute_samples + 1,
    by = minute_samples
  )
  
  # Calculate dB RMS for each second
  frame_db <- t(vapply(starts, function(s) {
    
    vapply(0:59, function(j) {
      
      first_sample <- s + j * frame_samples
      last_sample <- first_sample + frame_samples - 1
      
      left_samples <- wav@left[first_sample:last_sample]
      
      if (isTRUE(wav@stereo)) {
        
        right_samples <- wav@right[first_sample:last_sample]
        
        rms <- sqrt(
          (mean(left_samples^2) +
             mean(right_samples^2)) / 2
        )
        
      } else {
        
        rms <- sqrt(mean(left_samples^2))
        
      }
      
      # Convert RMS to relative dB
      20 * log10(rms + 1e-10)
      
    }, numeric(1))
    
  }, numeric(60)))
  
  # Generate minute timestamps
  times <- file_stamps[i] +
    seq(0, by = 60, length.out = length(starts))
  
  list(
    frame_db = frame_db,
    times = times
  )
})

# Combine all one-second measurements
all_frame_db <- do.call(
  rbind,
  lapply(aedc_blocks, `[[`, "frame_db")
)

# Calculate deployment-wide background noise percentiles
background_levels <- quantile(
  all_frame_db,
  probs = c(0.10, 0.50, 0.90),
  na.rm = TRUE
)

# Calculate activity thresholds (+3 dB)
threshold_10 <- background_levels["10%"] + 3
threshold_50 <- background_levels["50%"] + 3
threshold_90 <- background_levels["90%"] + 3

# Calculate AEDC for each minute using all three thresholds
aedc_10 <- rowMeans(
  all_frame_db > threshold_10,
  na.rm = TRUE
) * 100

aedc_50 <- rowMeans(
  all_frame_db > threshold_50,
  na.rm = TRUE
) * 100

aedc_90 <- rowMeans(
  all_frame_db > threshold_90,
  na.rm = TRUE
) * 100

# Combine timestamps and AEDC values
aedc_df <- data.frame(
  timestamp = do.call(
    c,
    lapply(aedc_blocks, `[[`, "times")
  ),
  AEDC_10th = aedc_10,
  AEDC_50th = aedc_50,
  AEDC_90th = aedc_90
)

# Sort chronologically
aedc_df <- aedc_df[
  order(aedc_df$timestamp),
]

# Remove missing values
aedc_df <- aedc_df[complete.cases(aedc_df), ]

# Display threshold information
cat("10th percentile background:", background_levels["10%"], "dB\n")
cat("50th percentile background:", background_levels["50%"], "dB\n")
cat("90th percentile background:", background_levels["90%"], "dB\n")

cat("10th percentile threshold:", threshold_10, "dB\n")
cat("50th percentile threshold:", threshold_50, "dB\n")
cat("90th percentile threshold:", threshold_90, "dB\n")


# PLOT ALL THREE AEDC TIME SERIES

par(mfrow = c(1, 1))
par(mar = c(5, 4, 4, 2) + 0.1)

plot(
  x = aedc_df$timestamp,
  y = aedc_df$AEDC_10th,
  type = "l",
  col = "darkgreen",
  lwd = 1,
  ylim = c(0, 100),
  xaxt = "n",
  xlab = "Date & Time (UTC)",
  ylab = "Acoustic Energy Duty Cycle (%)",
  main = paste(
    "1-Min Acoustic Energy Duty Cycle:",
    basename(wav_dir)
  )
)

# Add 50th percentile
lines(
  aedc_df$timestamp,
  aedc_df$AEDC_50th,
  col = "darkorange",
  lwd = 1
)

# Add 90th percentile
lines(
  aedc_df$timestamp,
  aedc_df$AEDC_90th,
  col = "blue3",
  lwd = 1
)

# Add date/time axis
axis.POSIXct(
  1,
  at = pretty(aedc_df$timestamp, n = 8),
  format = "%b %d %H:%M"
)

# Add legend
legend(
  "topright",
  legend = c(
    "10th percentile + 3 dB",
    "50th percentile + 3 dB",
    "90th percentile + 3 dB"
  ),
  col = c("darkgreen", "darkorange", "blue3"),
  lty = 1,
  lwd = 1,
  bty = "n"
)





