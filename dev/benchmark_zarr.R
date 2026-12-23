# Benchmark: levels of zarr-backed ImageArray inputs read in C++ with Rcppz5,
# against realized in R (options(Rmonia.rcppz5 = FALSE)).
#
#   Rscript dev/benchmark_zarr.R [work dir] [repetitions]
#
# Needs Rmonia (installed, not load_all()), ImageArray and Rcppz5. Writes
# two pairs of zarr-backed ImageArrays (moving, fixed) into the work dir (about
# 3 GB), then runs every measurement in a new R process, so that its peak
# resident memory, from /usr/bin/time, is its own. Results are written to
# <work dir>/results.csv and summarised on the console.

# --- the data -------------------------------------------------------------------
# An RGB image as EBImage makes it (float64), and a gray integer image (int32 at
# full resolution, as from a 16 bit microscopy file). The moving image is the
# fixed one turned by 10 degrees. Each ImageArray has 4 levels.
datasets <- list(
  rgb = list(width = 8000, height = 5336, gray_int = FALSE),
  gray_int = list(width = 12000, height = 8000, gray_int = TRUE)
)

make_dataset <- function(dir, name, spec) {
  base <- EBImage::readImage(system.file("images", "sample-color.png", package = "EBImage"))
  base <- EBImage::resize(base, w = spec$width, h = spec$height)
  if (spec$gray_int) base <- EBImage::channel(base, "gray")
  images <- list(fixed = base,
                 moving = EBImage::rotate(base, angle = 10, output.dim = dim(base)[1:2]))
  for (role in names(images)) {
    x <- images[[role]]
    if (spec$gray_int) {
      x <- array(as.integer(round(EBImage::imageData(x) * 65535)), dim(x)[1:2])
      ia <- ImageArray::ImageArray(x, axes = c("x", "y"), n.levels = 4)
    } else {
      ia <- ImageArray::ImageArray(x, n.levels = 4)
    }
    z <- ImageArray::writeImageArray(ia, output = file.path(dir, paste0(name, "_", role, ".zarr")),
                                     replace = TRUE)
    saveRDS(z, file.path(dir, paste0(name, "_", role, ".rds")))
  }
}

# --- one measurement, in its own process -----------------------------------------
worker <- function(mode, dir, dataset, reader, level, detector) {
  suppressPackageStartupMessages({
    library(Rmonia)
    loadNamespace("ImageArray")
    loadNamespace("Rcppz5")
  })
  options(Rmonia.rcppz5 = reader == "cpp")
  moving <- readRDS(file.path(dir, paste0(dataset, "_moving.rds")))
  fixed <- readRDS(file.path(dir, paste0(dataset, "_fixed.rds")))
  level <- if (level == "auto") NULL else as.integer(level)
  if (mode == "register") {
    Rmonia:::ensure_lantern()
    utils::capture.output(elapsed <- system.time(
      res <- suppressMessages(register_images(moving, fixed, detector = detector, level = level))
    )[["elapsed"]])
    cat("RESULT", elapsed, res$stats$runtime_sec, res$stats$n_inliers, "\n")
  } else if (mode == "baseline") {
    Rmonia:::ensure_lantern()
    cat("RESULT", NA, NA, NA, "\n")
  }
}

# peak resident memory, in MB, from the output of /usr/bin/time -l (macOS) or -v
# (GNU time)
max_rss_mb <- function(lines) {
  mac <- grep("maximum resident set size", lines, value = TRUE)
  if (length(mac)) return(as.numeric(sub("^\\s*(\\d+).*", "\\1", mac[1])) / 2^20)
  gnu <- grep("Maximum resident set size \\(kbytes\\)", lines, value = TRUE)
  if (length(gnu)) return(as.numeric(sub(".*:\\s*(\\d+).*", "\\1", gnu[1])) / 2^10)
  NA_real_
}

measure <- function(script, mode, dir, dataset = "rgb", reader = "r", level = "1",
                    detector = "sift") {
  flag <- if (Sys.info()[["sysname"]] == "Darwin") "-l" else "-v"
  out <- suppressWarnings(system2("/usr/bin/time",
    c(flag, file.path(R.home("bin"), "Rscript"), shQuote(script), "--worker", mode,
      shQuote(dir), dataset, reader, level, detector),
    stdout = TRUE, stderr = TRUE))
  res <- grep("^RESULT", out, value = TRUE)
  if (length(res) != 1L) {
    stop("The measurement failed:\n", paste(out, collapse = "\n"))
  }
  v <- suppressWarnings(as.numeric(strsplit(trimws(res), " +")[[1]][-1]))
  data.frame(mode = mode, dataset = dataset, reader = reader, level = level,
             detector = if (mode == "register") detector else NA_character_,
             seconds = v[1], registration_seconds = v[2], inliers = v[3],
             max_rss_mb = max_rss_mb(out))
}

# --- main -------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "--worker") {
  do.call(worker, as.list(args[2:7]))
  quit(save = "no")
}

script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
dir <- if (length(args) >= 1) args[1] else file.path(tempdir(), "zarr-benchmark")
reps <- if (length(args) >= 2) as.integer(args[2]) else 3L
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
dir <- normalizePath(dir)

for (name in names(datasets)) {
  if (!file.exists(file.path(dir, paste0(name, "_moving.rds")))) {
    message("Writing the ", name, " dataset to ", dir, " ...")
    make_dataset(dir, name, datasets[[name]])
  }
}

runs <- list()
add <- function(...) {
  for (i in seq_len(reps)) runs[[length(runs) + 1L]] <<- measure(script, ...)
}
add("baseline", dir)
for (name in names(datasets)) {
  for (reader in c("r", "cpp")) {
    message("Measuring ", name, " read in ", reader, " ...")
    add("register", dir, name, reader, "2", "sift")
    add("register", dir, name, reader, "auto", "superpoint")
  }
}
results <- do.call(rbind, runs)
utils::write.csv(results, file.path(dir, "results.csv"), row.names = FALSE)

# medians over the repetitions, the two readers side by side
key <- c("mode", "dataset", "level", "detector")
med <- stats::aggregate(cbind(seconds, registration_seconds, max_rss_mb) ~ mode + dataset +
                          level + detector + reader,
                        data = transform(results, detector = ifelse(is.na(detector), "-", detector)),
                        FUN = stats::median, na.action = stats::na.pass)
wide <- merge(med[med$reader == "r", ], med[med$reader == "cpp", ], by = key,
              suffixes = c("_r", "_cpp"))
wide <- wide[order(wide$mode, wide$dataset, wide$detector, wide$level), ]
wide$speedup <- round(wide$seconds_r / wide$seconds_cpp, 2)
wide$memory_saved_mb <- round(wide$max_rss_mb_r - wide$max_rss_mb_cpp)
print(wide[c(key, "seconds_r", "seconds_cpp", "speedup", "max_rss_mb_r", "max_rss_mb_cpp",
             "memory_saved_mb")], row.names = FALSE, digits = 3)
base <- stats::aggregate(max_rss_mb ~ mode, data = results[grepl("baseline", results$mode), ],
                         FUN = stats::median)
cat("\nPeak memory of a process that reads nothing (MB):\n")
print(base, row.names = FALSE)
