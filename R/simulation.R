.simulation_metrics <- function(data, fit, study) {
    truth <- data$truth
    support <- as.logical(fit$support)
    if (length(support) != length(truth)) stop("Unexpected support dimensions.")
    fwer <- any(support & !truth)
    if (study == "null") return(c(target_false = unname(support[4L]), FWER = fwer))
    path <- fit$path
    n <- length(data$y)
    blocks <- nrow(path)
    if (n %% blocks != 0L || ncol(path) != length(truth)) stop("Unexpected coefficient path dimensions.")
    stride <- n %/% blocks
    duration <- data$dt * stride
    first <- if (stride == 1L) data$first else {
        rowsum(data$first, rep(seq_len(blocks), each = stride), reorder = FALSE)
    }
    active <- seq_len(ncol(first))
    path_energy <- colSums(path^2) * duration
    true_energy <- numeric(length(truth))
    true_energy[active] <- colSums(data$second)
    loss <- path_energy + true_energy
    loss[active] <- loss[active] - 2 * colSums(path[, active, drop = FALSE] * first)
    loss <- loss / (n * data$dt)
    result <- c(exact = all(support == truth), FWER = fwer)
    if (study == "pulse") {
        c(result, pulse_detection = unname(support[4L]), path_MSE = sum(loss),
          target_path_MSE = unname(loss[4L]))
    } else {
        c(result, path_MSE = sum(loss), path_energy_MSE = sum((path_energy - true_energy)^2))
    }
}

.simulation_selection <- function(study, p, index) {
    data <- .simulation_generate(p, study, index)
    critical <- if (p == 100L) 5.530905269320719 else 5.70172693433806
    fits <- list(RL = pathwise_rl(data$x, data$y, 585L, dt = data$dt, method = "RL"),
                 ARL = pathwise_rl(data$x, data$y, 585L, dt = data$dt, method = "ARL", critical = critical))
    support <- fits$ARL$support
    if (study != "null") {
        screen <- fits$ARL$pilot
        screen[, !support] <- 0
        fits[["Screen OLS"]] <- list(path = screen, support = support)
        refit <- matrix(0, nrow(screen), ncol(screen))
        if (any(support)) {
            refit[, support] <- .prl_blocks(data$x[, support, drop = FALSE], data$y,
                                            585L, seq_len(585L))$pilot
        }
        fits[["refit OLS"]] <- list(path = refit, support = support)
    }
    # The null-target study uses the corresponding transient-signal pilot settings.
    persistent <- study == "strong"
    basis <- if (persistent) 8L else if (p == 100L) 40L else 22L
    penalty <- if (persistent) .0025 else if (p == 100L) .005 else .00375
    ted_h <- if (p == 150L) .3 else if (persistent) 1 else .65
    methods <- c("RL", "ARL", "TED", "KY", if (study != "null") c("Screen OLS", "refit OLS"))
    metrics <- lapply(methods, function(method) {
        fit <- switch(method,
                      KY = .simulation_ky(data$x, data$y, data$dt, basis, penalty),
                      TED = .simulation_ted(data$x, data$y, data$dt, .3, ted_h),
                      fits[[method]])
        .simulation_metrics(data, fit, study)
    })
    data.frame(p = p, method = methods, do.call(rbind, metrics), check.names = FALSE)
}

.simulation_inference <- function(index) {
    data <- .simulation_generate(4L, "inference", index)
    arl <- pathwise_rl(data$x, data$y, 36L, dt = data$dt, method = "ARL",
                       critical = 6.333019970557504, grid_cap = .03)
    rl <- pathwise_rl(data$x, data$y, 36L, dt = data$dt, method = "RL", grid_cap = .03)
    truth <- colSums(data$first)
    se <- sqrt(diag(arl$covariance))
    fits <- list(RL = rl, ARL = arl)
    do.call(rbind, lapply(names(fits), function(method) {
        error <- unname(fits[[method]]$integrated - truth)
        z <- error / se
        data.frame(method = method, coordinate = 1:4, error = error, SE = unname(se),
                   z = unname(z), covered = unname(abs(z) <= 1.96))
    }))
}

.simulation_summary <- function(values, study) {
    inference <- study == "inference"
    keys <- if (inference) c("method", "coordinate") else c("p", "method")
    groups <- unique(values[keys])
    rows <- lapply(seq_len(nrow(groups)), function(i) {
        row <- groups[i, , drop = FALSE]
        take <- values[[keys[1L]]] == row[[1L]] & values[[keys[2L]]] == row[[2L]]
        part <- values[take, , drop = FALSE]
        n <- nrow(part)
        if (inference) {
            return(data.frame(row, n = n, bias = mean(part$error), error_SD = stats::sd(part$error),
                              mean_SE = mean(part$SE), coverage = mean(part$covered),
                              coverage_MCSE = stats::sd(part$covered) / sqrt(n),
                              mean_length = mean(3.92 * part$SE)))
        }
        if (study != "null") row <- data.frame(p = row$p, scenario = study, method = row$method)
        row$n <- n
        for (metric in setdiff(names(part), keys)) {
            row[[paste0(metric, "_mean")]] <- mean(part[[metric]])
            row[[paste0(metric, "_MCSE")]] <- stats::sd(part[[metric]]) / sqrt(n)
        }
        row
    })
    do.call(rbind, rows)
}

.simulation_plot <- function(values, path, qq) {
    grDevices::pdf(path, width = 13, height = 6, useDingbats = FALSE)
    on.exit(grDevices::dev.off())
    graphics::par(mfrow = c(2L, 4L), mar = c(3, 3, 2, 1))
    breaks <- seq(-7, 7, .25)
    panels <- unlist(lapply(c("RL", "ARL"), function(method) {
        lapply(1:4, function(j) values$z[values$method == method & values$coordinate == j])
    }), recursive = FALSE)
    densities <- lapply(panels, function(z) {
        inside <- z[z >= -7 & z <= 7]
        bins <- findInterval(inside, breaks, rightmost.closed = TRUE)
        tabulate(bins, nbins = length(breaks) - 1L) / (max(1, length(inside)) * .25)
    })
    for (i in seq_along(panels)) {
        z <- panels[[i]]
        title <- paste0(if (i <= 4L) "RL" else "ARL", ", coordinate ", (i - 1L) %% 4L + 1L)
        if (qq) {
            q <- stats::qnorm((seq_along(z) - .5) / length(z))
            graphics::plot(q, sort(z), pch = 16, cex = .45, xlim = c(-7, 7), ylim = c(-7, 7),
                           asp = 1, main = title, xlab = "", ylab = "")
            graphics::abline(0, 1, col = "firebrick")
        } else {
            graphics::plot(c(-7, 7), c(0, max(.4, unlist(densities))), type = "n", main = title,
                           xlab = "", ylab = "", xaxs = "i", yaxs = "i")
            graphics::rect(breaks[-length(breaks)], 0, breaks[-1L], densities[[i]],
                           col = "#B7C4CB", border = "white")
            x <- seq(-7, 7, length.out = 500L)
            graphics::lines(x, stats::dnorm(x), col = "firebrick")
            graphics::abline(v = c(-1.96, 1.96), lty = 2)
        }
    }
    invisible(path)
}

.simulation_task <- function(task) {
    if (task$study == "inference") return(.simulation_inference(task$index))
    .simulation_selection(task$study, task$p, task$index)
}

reproduce_simulation <- function(output_dir, study = c("all", "strong", "pulse", "null", "inference"),
                                 p = c(100L, 150L), start = 0L, count = NULL, workers = 1L) {
    study <- match.arg(study)
    limits <- c(strong = 1000L, pulse = 1000L, null = 200L, inference = 2000L)
    tables <- c(strong = "TABLE_1_STRONG", pulse = "TABLE_2_PULSE",
                null = "TABLE_A2_NULL", inference = "TABLE_A1_INFERENCE")
    selected <- if (study == "all") names(limits) else study
    whole <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
    if (!is.numeric(p) || !length(p) || any(!p %in% c(100L, 150L))) {
        stop("p must contain 100, 150, or both.")
    }
    if (!whole(start) || start < 0 || any(start >= limits[selected])) {
        stop("start must be a zero-based index within each selected study.")
    }
    if (!is.null(count) && (!whole(count) || count < 1 || any(start + count > limits[selected]))) {
        stop("count must specify a positive range within each selected study.")
    }
    if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
        stop("Supply one output directory.")
    }
    if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
        stop("Could not create output directory: ", output_dir)
    }
    output_dir <- normalizePath(output_dir, mustWork = TRUE)
    p <- sort(unique(as.integer(p)))
    tasks <- do.call(rbind, lapply(selected, function(experiment) {
        last <- if (is.null(count)) limits[[experiment]] - 1L else start + count - 1L
        expand.grid(index = seq.int(start, last), p = if (experiment == "inference") 4L else p,
                    study = experiment, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    }))
    results <- .emp_parallel(split(tasks, seq_len(nrow(tasks))), .simulation_task, workers)
    files <- character()
    for (experiment in selected) {
        stop_index <- if (is.null(count)) limits[[experiment]] - 1L else start + count - 1L
        indices <- seq.int(start, stop_index)
        suffix <- ""
        if (experiment != "inference" && length(p) == 1L) suffix <- paste0("_p", p)
        rows <- do.call(rbind, results[tasks$study == experiment])
        numeric_cols <- vapply(rows, is.numeric, logical(1))
        if (anyNA(rows) || any(!is.finite(as.matrix(rows[numeric_cols])))) {
            stop("Nonfinite simulation results for ", experiment)
        }
        summary <- .simulation_summary(rows, experiment)
        expected <- switch(experiment, inference = 8L, null = 4L * length(p), 6L * length(p))
        if (nrow(summary) != expected || any(summary$n != length(indices))) {
            stop("Incomplete simulation results for ", experiment)
        }
        if (length(indices) != limits[[experiment]]) suffix <- paste0(suffix, "_rep", start, "-", stop_index)
        table <- file.path(output_dir, paste0(tables[[experiment]], suffix, ".csv"))
        utils::write.csv(summary, table, row.names = FALSE)
        files <- c(files, table)
        if (experiment == "inference") {
            figures <- file.path(output_dir, paste0(c("FIGURE_H1_INFERENCE_DISTRIBUTIONS", "FIGURE_H2_INFERENCE_QQ"),
                                                    suffix, ".pdf"))
            .simulation_plot(rows, figures[1L], FALSE)
            .simulation_plot(rows, figures[2L], TRUE)
            files <- c(files, figures)
        }
    }
    invisible(files)
}
