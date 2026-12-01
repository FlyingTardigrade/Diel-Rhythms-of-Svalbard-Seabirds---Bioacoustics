# Plot BirdNET detections over time from seabird_detections.csv

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

det      <- read.csv("seabird_detections.csv")
recorded <- read.csv("recorded_files.csv")   # every file analysed, from the detection script

# Clock time of each call = time in the AudioMoth file name (UTC) + start within file
file_time <- as.POSIXct(substr(det$file, 1, 15), format = "%Y%m%d_%H%M%S", tz = "UTC")
det$time  <- file_time + det$start

# Graph 1: every detection over time, coloured by species
p1 <- ggplot(det, aes(x = time, y = common_name, colour = common_name)) +
  geom_point(alpha = 0.6) +
  labs(x = "Time (UTC)", y = NULL, title = "BirdNET detections") +
  theme_bw() +
  theme(legend.position = "none")
print(p1)
ggsave("detections_over_time.png", p1, width = 10, height = 5)

# Graph 2: detections per 10 minutes, split by species
det$bin <- as.POSIXct(floor(as.numeric(det$time) / 600) * 600,   # round down to 10 min
                      origin = "1970-01-01", tz = "UTC")
counts  <- aggregate(file ~ bin + common_name, data = det, FUN = length)
names(counts)[3] <- "detections"

# Add zero counts: every species gets a value in every 10-min block that was recorded
rec_start <- as.numeric(as.POSIXct(substr(recorded$file, 1, 15),
                                   format = "%Y%m%d_%H%M%S", tz = "UTC"))
rec_end   <- rec_start + recorded$duration_s

recorded_bins <- unique(unlist(mapply(function(start, end) {
  seq(floor(start / 600) * 600, floor(max(start, end - 1) / 600) * 600, by = 600)
}, rec_start, rec_end)))

all_blocks <- expand.grid(
  bin         = as.POSIXct(recorded_bins, origin = "1970-01-01", tz = "UTC"),
  common_name = unique(det$common_name),
  stringsAsFactors = FALSE
)
counts <- merge(all_blocks, counts, all = TRUE)
counts$detections[is.na(counts$detections)] <- 0

p2 <- ggplot(counts, aes(x = bin, y = detections, colour = common_name)) +
  geom_line() +    # one line per species, joining its points in time order
  geom_point() +
  # Uncomment the next line if points overlap and hide each other (one panel per species)
  # facet_wrap(~ common_name, ncol = 1) +
  labs(x = "Time (UTC)", y = "Detections per 10 min", colour = "Species",
       title = "Detections per 10 minutes") +
  theme_bw()
print(p2)
ggsave("detections_per_10min.png", p2, width = 10, height = 5)