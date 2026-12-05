.emp_root <- function(...) system.file("empirical", ..., package = "PathwiseRL", mustWork = TRUE)

.emp_read_setting <- function(file) {
  jsonlite::fromJSON(.emp_root("settings", file), simplifyVector = FALSE)
}

.emp_block_ols <- function(x, y) {
  p <- ncol(x)
  if (nrow(x) <= p + 20L) stop("A pilot block requires more than p + 20 training rows")
  norms <- sqrt(colSums(x^2))
  if (any(norms == 0)) stop("Constant factor in pilot block")
  design <- qr(sweep(x, 2L, norms, "/"), LAPACK = TRUE)
  R <- qr.R(design)
  spectrum <- eigen(crossprod(R), symmetric = TRUE, only.values = TRUE)$values
  if (min(spectrum) <= 0 || max(spectrum) / min(spectrum) > 2e9) {
    stop("Unstable pilot block design")
  }
  Q <- qr.Q(design)
  Ri <- backsolve(R, diag(1, p))[order(design$pivot), , drop = FALSE]
  Ri <- sweep(Ri, 1L, norms, "/")
  influence <- Q %*% t(Ri)
  list(beta = c(crossprod(influence, y)), influence = influence,
       inverse_factor = Ri, leverage = rowSums(Q^2))
}

.emp_partial <- function(x, y, blocks, train, controls) {
  if (length(train) != nrow(x) || !is.logical(train) || anyNA(train)) stop("Invalid training mask")
  all <- cbind(x, y)
  clipped <- all[train, , drop = FALSE]
  med <- apply(clipped, 2L, stats::median)
  mad <- 1.4826 * apply(abs(sweep(clipped, 2L, med)), 2L, stats::median)
  pop_sd <- function(m) sqrt(colMeans(sweep(m, 2L, colMeans(m))^2))
  mad[mad == 0 | mad < .01 * pop_sd(clipped)] <- Inf
  for (j in seq_along(med)) clipped[, j] <- pmin(pmax(clipped[, j], med[j] - 5 * mad[j]), med[j] + 5 * mad[j])
  centers <- colMeans(clipped)
  scales <- pop_sd(clipped[, seq_len(ncol(x)), drop = FALSE])
  if (any(scales <= 0)) stop("Zero training scale")
  raw <- sweep(all, 2L, centers)
  fitted <- raw
  fitted[train, ] <- sweep(clipped, 2L, centers)
  columns <- setdiff(seq_len(ncol(x)), controls)
  target <- c(columns, ncol(all))
  residual <- fitted[, target, drop = FALSE]
  xe <- raw[, columns, drop = FALSE]
  baseline <- rep(centers[ncol(all)], nrow(x))
  projections <- vector("list", max(blocks))
  for (b in seq_len(max(blocks))) {
    rows <- blocks == b
    use <- train & rows
    projection <- qr.solve(fitted[use, controls, drop = FALSE], fitted[use, target, drop = FALSE])
    residual[rows, ] <- residual[rows, , drop = FALSE] - fitted[rows, controls, drop = FALSE] %*% projection
    xe[rows, ] <- xe[rows, , drop = FALSE] - raw[rows, controls, drop = FALSE] %*% projection[, seq_along(columns), drop = FALSE]
    baseline[rows] <- baseline[rows] + as.numeric(raw[rows, controls, drop = FALSE] %*% projection[, ncol(projection)])
    projections[[b]] <- projection
  }
  list(x = sweep(residual[, seq_along(columns), drop = FALSE], 2L, scales[columns], "/"),
       y = residual[, ncol(residual)], columns = columns, scales = scales,
       baseline = baseline, centers = centers, control_design = fitted[, controls, drop = FALSE],
       projections = projections, test_x = sweep(xe, 2L, scales[columns], "/"))
}

.emp_hash_ok <- function(path, item) {
  file.exists(path) && file.size(path) == item$bytes &&
    identical(digest::digest(file = path, algo = "sha256", serialize = FALSE), item$sha256)
}

.emp_fetch <- function(path, item) {
  if (.emp_hash_ok(path, item)) return(invisible(NULL))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  urls <- item$url
  if (grepl("drive.usercontent", urls, fixed = TRUE)) {
    id <- sub(".*id=([^&]*).*", "\\1", urls)
    urls <- c(urls, paste0("https://drive.google.com/uc?export=download&confirm=t&id=", id))
  }
  for (url in urls) {
    status <- try(utils::download.file(url, tmp, mode = "wb", quiet = TRUE), silent = TRUE)
    if (identical(status, 0L) && .emp_hash_ok(tmp, item)) {
      if (!file.copy(tmp, path, overwrite = TRUE)) stop("Cannot publish ", path)
      return(invisible(NULL))
    }
  }
  stop("Could not download and verify ", basename(path), ". Source: ", item$url)
}

.emp_stocks <- c("NVDA", "AMZN", "GOOGL", "MSFT", "META")

.emp_quotes <- function(path) {
  columns <- names(utils::read.csv(path, nrows = 0L, check.names = FALSE))
  classes <- ifelse(columns %in% c("date", "1. open", "4. close"), "character", "NULL")
  raw <- utils::read.csv(path, colClasses = classes, check.names = FALSE)
  if (!all(c("date", "1. open", "4. close") %in% names(raw))) stop("Unrecognized stock columns in ", path)
  day <- substr(raw$date, 1L, 10L)
  hm <- substr(raw$date, 12L, 16L)
  take <- which(day >= "2015-10-01" & day <= "2020-12-31" & hm >= "09:30" & hm <= "15:59")
  if (anyDuplicated(raw$date[take])) stop("Duplicate quotes in ", path)
  minute <- as.integer(substr(hm[take], 1L, 2L)) * 60L + as.integer(substr(hm[take], 4L, 5L)) - 570L
  opening <- which(minute == 0L)
  price <- data.frame(day = c(day[take], day[take[opening]]),
                      minute = c(minute + 1L, rep(0L, length(opening))),
                      value = as.numeric(c(raw[["4. close"]][take], raw[["1. open"]][take[opening]])))
  split(price[order(price$minute), c("minute", "value")], price$day[order(price$minute)])
}

.emp_panel_year <- function(year, data_dir, stock, expected) {
  repo <- file.path(data_dir, "raw", "factor_returns_1min-2015-2020")
  expected_days <- (expected$bytes - 128) / 40
  if (expected_days != floor(expected_days) || expected_days <= 0) stop("Invalid reference session count")
  x <- array(NA_real_, c(expected_days, 390L, 272L))
  y <- array(NA_real_, c(expected_days, 390L, length(stock)), dimnames = list(NULL, NULL, names(stock)))
  days <- character(expected_days)
  n <- 0L
  for (month in (if (year == 2015L) 10L:12L else 1L:12L)) {
    file <- sprintf("%04d%02d.parquet", year, month)
    file_path <- file.path(repo, file)
    factor <- if (requireNamespace("arrow", quietly = TRUE)) {
      as.data.frame(arrow::read_parquet(file_path))
    } else {
      as.data.frame(nanoparquet::read_parquet(file_path))
    }
    time <- which(vapply(factor, inherits, logical(1L), "POSIXt"))
    if (length(time) != 1L || ncol(factor) != 273L) stop("Unexpected Parquet schema: ", file)
    stamp <- factor[[time]]
    if (anyDuplicated(stamp)) stop("Duplicate factor timestamps: ", file)
    zone <- attr(stamp, "tzone")
    if (is.null(zone) || !length(zone) || !nzchar(zone[1L])) zone <- "UTC"
    labels <- format(stamp, "%Y-%m-%d %H:%M", tz = zone[1L])
    date <- substr(labels, 1L, 10L)
    minutes <- as.integer(substr(labels, 12L, 13L)) * 60L + as.integer(substr(labels, 15L, 16L)) - 570L
    values <- as.matrix(factor[-time])
    if (is.null(dimnames(x)[[3L]])) dimnames(x) <- list(NULL, NULL, colnames(values))
    if (!identical(colnames(values), dimnames(x)[[3L]])) stop("Changed factor order: ", file)
    indices <- split(seq_along(date), date)
    for (d in names(indices)) {
      idx <- indices[[d]]
      raw_x <- values[idx[match(seq_len(390L), minutes[idx])], , drop = FALSE]
      if (any(!is.finite(raw_x)) || any(raw_x <= -1)) next
      returns <- matrix(NA_real_, 390L, length(stock))
      for (s in seq_along(stock)) {
        today <- stock[[s]][[d]]
        if (!nrow(as.data.frame(today)) || max(today$minute) < 389L) next
        back <- findInterval(0:390, today$minute)
        if (any(back == 0L) || any((0:390) - today$minute[back] > 1L)) next
        p <- today$value[back]
        if (all(is.finite(p) & p > 0)) returns[, s] <- diff(log(p))
      }
      if (all(is.na(returns))) next
      n <- n + 1L
      if (n > expected_days) stop("Too many retained sessions in ", year)
      days[n] <- d
      x[n, , ] <- log1p(raw_x)
      y[n, , ] <- returns
    }
  }
  if (n != expected_days) stop("Calendar disagrees with the paper for ", year, ": ", n, " sessions")
  # Verify the reference calendar by constructing its exact NumPy v1 Unicode header.
  magic <- as.raw(c(147L, utf8ToInt("NUMPY"), 1L, 0L, 118L, 0L))
  header <- sprintf("{'descr': '<U10', 'fortran_order': False, 'shape': (%d,), }", n)
  prefix <- c(magic, charToRaw(paste0(header, strrep(" ", 117L - nchar(header)), "\n")))
  bytes <- writeBin(as.integer(utf8ToInt(paste0(days, collapse = ""))), raw(), size = 4L, endian = "little")
  if (!identical(digest::digest(c(prefix, bytes), algo = "sha256", serialize = FALSE), expected$sha256))
    stop("Calendar checksum mismatch in ", year)
  list(days = as.Date(days), x = x, y = y)
}
.emp_cluster <- function(workers, n) {
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1L || workers != floor(workers)) stop("workers must be a positive integer")
  if (min(workers, n) <= 1L) return(1L)
  cl <- parallel::makePSOCKcluster(min(workers, n))
  tryCatch(parallel::clusterCall(cl, function(paths) {
    .libPaths(paths)
    NULL
  }, .libPaths()), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  cl
}

.emp_parallel <- function(items, fun, workers, ...) {
  if (!length(items)) return(list())
  if (!inherits(workers, "cluster")) {
    workers <- .emp_cluster(workers, length(items))
    if (!inherits(workers, "cluster")) return(lapply(items, fun, ...))
    on.exit(parallel::stopCluster(workers))
  }
  parallel::clusterApplyLB(workers, items, fun, ...)
}

prepare_empirical_data <- function(data_dir, action = c("prepare", "download", "check"), workers = 1L) {
  .emp_prepare(data_dir, match.arg(action), workers)
}

.emp_prepare <- function(data_dir, action, workers) {
  manifest <- jsonlite::fromJSON(.emp_root("download_sources.json"), simplifyVector = FALSE)
  root <- path.expand(data_dir)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  raw <- c(manifest$stock_archive$files, manifest$factor_files)
  verify <- function(i) .emp_hash_ok(file.path(root, i$path), i)
  panel <- file.path(root, "panel")
  receipt <- file.path(panel, "SHA256.csv")
  years <- 2015:2020
  files <- paste0(years, ".rds")
  read_checks <- function() {
    empty <- rep(NA_character_, length(files))
    if (!file.exists(receipt)) return(empty)
    saved <- tryCatch(utils::read.csv(receipt, colClasses = "character"),
                      error = function(e) NULL)
    if (!all(c("file", "sha256") %in% names(saved)) || anyDuplicated(saved$file)) return(empty)
    saved$sha256[match(files, saved$file)]
  }
  checks <- read_checks()
  checked <- function() vapply(seq_along(files), function(i) {
    path <- file.path(panel, files[i])
    !is.na(checks[i]) && file.exists(path) &&
      identical(checks[i], digest::digest(file = path, algo = "sha256"))
  }, logical(1L))
  if (action == "check") {
    if (!all(vapply(raw, verify, logical(1L)))) stop("A raw stock or factor file is missing or its checksum has changed")
    if (!all(checked())) stop("Run prepare_empirical_data() to build or repair the annual panels")
    return(invisible(root))
  }
  if (!all(vapply(manifest$stock_archive$files, verify, logical(1L)))) {
    bundle <- file.path(root, "downloads", "equiml_v5.zip")
    .emp_fetch(bundle, manifest$stock_archive)
    scratch <- tempfile(tmpdir = root)
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    for (i in manifest$stock_archive$files) {
      if (verify(i)) next
      utils::unzip(bundle, files = i$member, exdir = scratch)
      source <- file.path(scratch, i$member)
      if (!.emp_hash_ok(source, i)) stop("Stock checksum mismatch: ", i$member)
      dest <- file.path(root, i$path)
      dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(source, dest, overwrite = TRUE)) stop("Cannot write ", dest)
      unlink(source)
    }
  }
  missing <- Filter(function(item) !verify(item), manifest$factor_files)
  .emp_parallel(missing, function(item, root) {
    .emp_fetch(file.path(root, item$path), item)
  }, workers, root = root)
  if (action == "download") return(invisible(root))
  rebuild <- which(!checked())
  if (!length(rebuild)) return(invisible(root))
  if (!requireNamespace("arrow", quietly = TRUE) && !requireNamespace("nanoparquet", quietly = TRUE))
    stop("Install the R package 'nanoparquet' or 'arrow' to read the source Parquet files.")
  stock <- stats::setNames(lapply(manifest$stock_archive$files, function(i) .emp_quotes(file.path(root, i$path))), .emp_stocks)
  dir.create(panel, showWarnings = FALSE)
  stage <- tempfile(tmpdir = panel)
  on.exit(unlink(stage), add = TRUE)
  for (j in rebuild) {
    name <- sprintf("panel/%d_days.npy", years[j])
    expected <- Filter(function(item) identical(item$path, name), manifest$panel_files)[[1L]]
    p <- .emp_panel_year(years[j], root, stock, expected)
    saveRDS(p, stage, compress = FALSE, version = 3L)
    checks[j] <- digest::digest(file = stage, algo = "sha256")
    if (!file.rename(stage, file.path(panel, files[j]))) stop("Cannot publish ", files[j])
    utils::write.csv(data.frame(file = files, sha256 = checks), stage, row.names = FALSE)
    if (!file.rename(stage, receipt)) stop("Cannot publish the panel checksums")
  }
  invisible(root)
}

reproduce_empirical <- function(output_dir, data_dir, study = c("all", "monthly", "local"),
                                workers = 1L, monthly_calibration = c("bootstrap", "published")) {
  study <- match.arg(study)
  monthly_calibration <- match.arg(monthly_calibration)
  if (file.exists(output_dir)) stop("Choose a new output_dir")
  units <- Filter(function(i) isTRUE(i$usable) && i$year %in% 2018:2020,
                  .emp_read_setting("local/monthly_input_cohort.json")$units)
  studies <- if (study == "all") c("monthly", "local") else study
  jobs <- expand.grid(unit = seq_along(units), study = studies, stringsAsFactors = FALSE)
  pool <- .emp_cluster(workers, nrow(jobs))
  if (inherits(pool, "cluster")) on.exit(parallel::stopCluster(pool), add = TRUE)
  data_dir <- .emp_prepare(data_dir, "prepare", pool)
  parent <- dirname(output_dir)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  scratch <- tempfile(tmpdir = parent)
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  args <- list()
  if ("monthly" %in% studies) args$monthly <- .emp_month_settings(monthly_calibration)
  if ("local" %in% studies) args$local <- .local_settings()
  results <- .emp_parallel(seq_len(nrow(jobs)), .emp_fit_job, pool, jobs = jobs,
                           units = units, panel = data_dir, settings = args)
  if ("monthly" %in% studies) {
    .empirical_monthly(results[jobs$study == "monthly"], scratch, args$monthly$choice)
  }
  if ("local" %in% studies) {
    .empirical_local(results[jobs$study == "local"], scratch, args$local)
  }
  if (file.exists(output_dir) || !file.rename(scratch, output_dir)) stop("Cannot publish ", output_dir)
  invisible(normalizePath(output_dir, winslash = "/"))
}

.emp_fit_job <- function(i, jobs, units, panel, settings) {
  study <- jobs$study[i]
  fitter <- if (study == "monthly") .emp_month_unit else .local_case
  do.call(fitter, c(list(unit = units[[jobs$unit[i]]], panel = panel), settings[[study]]))
}
