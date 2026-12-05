.emp_month_data <- function(panel, unit, names) {
  year <- unit$year
  asset <- unit$asset
  previous <- readRDS(file.path(panel, "panel", paste0(year - 1L, ".rds")))
  current <- readRDS(file.path(panel, "panel", paste0(year, ".rds")))
  index <- function(obj) {
    if (!all(names %in% dimnames(obj$x)[[3L]]) || !asset %in% dimnames(obj$y)[[3L]])
      stop("Panel names disagree with the frozen factor library or stock list")
    which(is.finite(obj$y[, 1L, asset]))
  }
  old_valid <- index(previous)
  valid <- index(current)
  month <- which(as.integer(format(current$days, "%m")) == unit$month)
  test <- intersect(month, valid)
  n <- length(previous$days)
  history <- utils::tail(c(old_valid - n, valid[valid < month[1L]]), 30L)
  if (length(test) < 12L || length(history) != 30L || diff(range(history)) > 37L)
    stop("Unusable stock-month in the frozen cohort")
  left <- history[history <= 0L] + n
  right <- history[history > 0L]
  all_days <- c(previous$days, current$days)
  if (as.integer(current$days[month[1L]] - all_days[n + max(history)]) > 7L)
    stop("Month fails the seven-day freshness rule")
  # Flatten minutes within days, and sum each consecutive pair of rows.
  increments <- function(obj, days) {
    if (!length(days)) return(matrix(numeric(), 0L, length(names) + 1L))
    x <- obj$x[days, , names, drop = FALSE]
    m <- matrix(aperm(x, c(2L, 1L, 3L)), ncol = length(names))
    y <- c(t(matrix(obj$y[days, , asset, drop = FALSE], nrow = length(days))))
    m <- cbind(m, y)
    i <- seq.int(1L, nrow(m), by = 2L)
    m[i, , drop = FALSE] + m[i + 1L, , drop = FALSE]
  }
  train <- rbind(increments(previous, left), increments(current, right))
  future <- increments(current, test)
  colnames(train) <- colnames(future) <- c(names, "response")
  p <- length(names)
  list(x = train[, seq_len(p), drop = FALSE], y = train[, p+1L],
       xt = future[, seq_len(p), drop = FALSE], yt = future[, p+1L],
       time = rep((history - history[1L]) * 390, each = 195L) + rep(seq(2,390,2), 30L),
       blocks = rep(seq_len(7L), c(6L, rep(4L, 6L)) * 195L),
       chunks = rep(seq_len(390L), each = 15L), controls = which(startsWith(names, "ff__")))
}

.emp_month_pilot <- function(data, critical, seed) {
  b <- data$blocks
  train <- rep(TRUE, length(b))
  f <- .emp_partial(data$x, data$y, b, train, data$controls)
  p <- length(f$columns)
  rows <- split(seq_along(b), b)
  gram <- scores <- pilot <- variance <- shift <- vector("list", length(rows))
  use_boot <- is.null(critical)
  if (use_boot) multipliers <- .empirical_normals(seed, 999L, max(data$chunks))
  for (k in seq_along(rows)) {
    i <- rows[[k]]
    x <- f$x[i, , drop = FALSE]
    y <- f$y[i]
    G <- crossprod(x)
    ols <- .emp_block_ols(x, y)
    score <- c(crossprod(x, y))
    beta <- ols$beta
    lever <- ols$leverage
    if (max(lever) >= 1 - 1e-10) stop("Near-unit leverage in monthly pilot")
    hc2 <- (y - c(x %*% beta)) / sqrt(1 - lever)
    cluster <- rowsum(ols$influence * hc2, data$chunks[i], reorder = FALSE)
    variance[[k]] <- colSums(cluster^2)
    gram[[k]] <- G
    scores[[k]] <- score
    pilot[[k]] <- beta
    if (use_boot) shift[[k]] <- multipliers[, unique(data$chunks[i]), drop = FALSE] %*% cluster
  }
  beta <- do.call(rbind, pilot)
  v <- do.call(rbind, variance)
  tree <- list(seq_along(rows))
  tree_nodes <- tree
  while (length(tree)) {
    tree <- unlist(lapply(tree, function(idx) {
      if (length(idx) < 2L) return(NULL)
      half <- length(idx) %/% 2L
      list(idx[seq_len(half)], idx[-seq_len(half)])
    }), recursive = FALSE)
    tree_nodes <- c(tree_nodes, tree)
  }
  z <- matrix(0, length(tree_nodes), p)
  maxstat <- rep(0, 999L)
  for (j in seq_along(tree_nodes)) {
    idx <- tree_nodes[[j]]
    se <- sqrt(colSums(v[idx, , drop = FALSE]))
    good <- se > 0
    z[j, good] <- abs(colSums(beta[idx, good, drop = FALSE])) / se[good]
    if (use_boot && any(good)) {
      delta <- Reduce("+", shift[idx])
      zstar <- abs(sweep(delta[, good, drop=FALSE], 2L, se[good], "/"))
      maxstat <- pmax(maxstat, apply(zstar, 1L, max))
    }
  }
  if (use_boot) critical <- 1.15 * sort(maxstat, partial = 990L)[990L]
  list(gram = gram, score = do.call(rbind, scores), pilot = beta, partial = f,
       diag = do.call(rbind, lapply(gram, diag)), z = apply(z, 2L, max),
       noise = unname(stats::quantile(colSums(v), .9)), critical = critical)
}

.emp_month_group <- function(model, adaptive, floor, budgets, grid) {
  beta <- model$pilot
  p <- ncol(beta)
  weights <- if (adaptive) 1 / pmax(colSums(beta^2), max(1e-10, floor * model$noise)) else rep(1, p)
  anchored <- sqrt(colSums((model$diag * beta)^2)) / weights
  maximum <- max(anchored, sqrt(colSums(model$score^2)) / weights)
  anchors <- c(maximum = maximum, median = stats::median(anchored), q90 = unname(stats::quantile(anchored, .9)))
  at <- function(r) .empirical_paths(model$gram, model$score, beta, weights, r * maximum,
                                     max_sweeps = 60000L)
  out <- at(grid)
  crosses <- integer()
  for (version in c("first", "refined")) {
    support <- vapply(out[[version]], function(path) colSums(abs(path)) != 0, logical(p))
    for (radius in (if (adaptive) c(1.15,1.4,1.7,2.5,4) else Inf)) {
      counts <- colSums(support | (model$z > model$critical * radius / 1.15)) + 6L
      for (B in budgets) crosses <- union(crosses, which(diff(counts <= B) != 0))
    }
  }
  extra <- unlist(lapply(crosses, function(i) {
    a <- if (grid[i] == 0) grid[i+1L] * 1e-4 else grid[i]
    exp(seq(log(a), log(grid[i+1L]), length.out = 7L))[2L:6L]
  }))
  if (length(extra)) {
    added <- at(extra)
    order <- order(c(grid, extra))
    for (type in c("first", "refined", "accepted")) out[[type]] <- c(out[[type]], added[[type]])[order]
    grid <- c(grid, extra)[order]
  }
  list(grid = grid, fit = out, anchors = anchors)
}

.emp_fixed_slope <- function(path, x, blocks, policy) {
  # path contains physical (unstandardized) slopes at all observation times.
  switch(policy, month_mean = colMeans(path), last_block = colMeans(path[blocks == max(blocks), , drop = FALSE]),
         five_day_half_life = {
           weights <- 2^(-(rev(seq_len(nrow(x)) - 1L) %/% 195L) / 5)
           colSums(path * weights) / sum(weights)
         },
         covariance_projection = {
           keep <- colSums(abs(path)) != 0 | startsWith(colnames(x), "ff__")
           coef <- numeric(ncol(x))
           coef[keep] <- qr.solve(x[, keep, drop = FALSE], rowSums(x * path))
           coef
         }, stop("Unknown aggregation policy: ", policy))
}

.emp_month_unit <- function(unit, panel, choice, benchmark, factors, table, calibration) {
  case <- sprintf("%04d-%02d_%s", unit$year, unit$month, unit$asset)
  d <- .emp_month_data(panel, unit, factors)
  critical <- if (calibration == "published") table$critical[match(case, table$case)] else NULL
  if (length(critical) && !is.finite(critical)) stop("Missing archived calibration for ", case)
  seed <- unit$year * 10000L + unit$month * 100L + match(unit$asset, .emp_stocks) - 1L
  m <- .emp_month_pilot(d, critical, seed)
  caps <- unlist(choice$budgets)
  groups <- new.env(parent = emptyenv())
  comparators <- .empirical_benchmarks(d$x, d$y, d$blocks, d$time, rep(TRUE, length(d$y)), case, "monthly", caps)
  display <- c("ARL-C one-step"="one-step ARL", "ARL-C repeated"="refined ARL",
               "RL one-step"="one-step RL", "RL repeated"="refined RL",
               KY="KY", TED="TED", "Refit OLS"="Refit OLS", "Screen OLS"="Screen OLS")
  selected <- utils::read.csv(.emp_root("settings", "monthly_beta_selected_factors.csv"))
  named <- selected[selected$asset == unit$asset, , drop = FALSE]
  beta_display <- matrix(0, nrow(named), length(caps))
  scores <- list()
  to_physical <- function(path) {
    f <- m$partial
    raw <- matrix(0, nrow(path), length(factors))
    raw[, f$columns] <- sweep(path, 2L, f$scales[f$columns], "/")
    for (b in seq_len(nrow(path))) {
      proj <- f$projections[[b]]
      raw[b,d$controls] <- proj[, ncol(proj)] - proj[, -ncol(proj), drop = FALSE] %*% raw[b,f$columns]
    }
    raw[d$blocks, , drop = FALSE]
  }
  for (B in caps) {
    key <- as.character(B)
    rules <- choice$methods[[key]]
    paths <- policies <- nlocal <- nfac <- list()
    for (method in names(rules)) {
      r <- rules[[method]]
      is_arl <- startsWith(method, "ARL-C")
      version <- if (endsWith(method, "one-step")) "first" else "refined"
      grid <- unlist(r$ratio_grid)
      id <- paste(is_arl, r$floor)
      if (!exists(id, groups, inherits=FALSE)) {
        groups[[id]] <- .emp_month_group(m, is_arl, r$floor, caps, grid)
      }
      group <- groups[[id]]
      base <- if (r$multiplier == 0) 0 else {
        target <- group$anchors[[r$scale]] * r$multiplier / group$anchors[["maximum"]]
        tailgrid <- grid[-1L]
        tailgrid[which.min(abs(log(tailgrid) - log(target)))]
      }
      certified <- is_arl & (m$z > m$critical * r$radius / 1.15)
      legal <- which(group$grid >= base)
      if (version == "refined") legal <- legal[group$fit$accepted[legal]]
      selected_index <- NA_integer_
      for (k in legal) {
        path <- group$fit[[version]][[k]]
        global <- colSums(abs(path)) > 0
        support <- global | certified
        if (sum(support) + 6L <= B) {
          selected_index <- k
          break
        }
      }
      if (is.na(selected_index)) stop("No accepted ", method, " fit within cap ", B, " for ", case)
      path[, !global & certified] <- m$pilot[, !global & certified, drop = FALSE]
      paths[[method]] <- to_physical(path)
      policies[[method]] <- r$policy
      nlocal[[method]] <- sum(!global & certified)
      nfac[[method]] <- sum(support) + 6L
      if (method == "ARL-C repeated") {
        screen <- m$pilot
        screen[, !support] <- 0
        refit <- screen * 0
        if (any(support)) for (j in seq_len(nrow(screen))) {
          refit[j, support] <- solve(m$gram[[j]][support,support, drop=FALSE], m$score[j,support])
        }
        paths[["Screen OLS"]] <- to_physical(screen)
        paths[["Refit OLS"]] <- to_physical(refit)
        for (label in c("Screen OLS", "Refit OLS")) {
          policies[[label]] <- r$policy
          nlocal[[label]] <- nlocal[[method]]
          nfac[[label]] <- nfac[[method]]
        }
      }
    }
    for (method in c("KY", "TED")) {
      item <- comparators[[method]][[key]]
      paths[[method]] <- item$path
      nlocal[[method]] <- 0L
      nfac[[method]] <- sum(item$support)
      policies[[method]] <- benchmark$methods[[key]][[method]]$policy
    }
    for (method in names(display)) {
      slope <- .emp_fixed_slope(paths[[method]], d$x, d$blocks, policies[[method]])
      err <- d$yt - c(d$xt %*% slope)
      scores[[length(scores)+1L]] <- data.frame(method, budget = B,
        centered_r2 = 100*(1 - sum(err^2)/sum((d$yt - mean(d$yt))^2)),
        relative_mae = sum(abs(err))/sum(abs(d$yt)), loss = sum(err^2)/sum(d$yt^2),
        n_factors = nfac[[method]], n_local = nlocal[[method]], display_method = unname(display[method]))
      if (method == "ARL-C repeated") beta_display[, match(B,caps)] <- slope[match(named$factor, factors)]
    }
  }
  list(scores = do.call(rbind, scores), beta = data.frame(case, asset=unit$asset, year=unit$year,
      month=unit$month, factor=named$factor, rank=named$rank, minimum=apply(beta_display,1L,min),
      median=apply(beta_display,1L,stats::median), maximum=apply(beta_display,1L,max)))
}
.emp_month_figures <- function(by_cap, paths, output_dir) {
  folder <- file.path(output_dir, "figures")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  plot_frontier <- function(data, file) {
    data <- data[data$budget >= 40, ]
    methods <- unique(data$display_method)
    colors <- grDevices::hcl.colors(length(methods), "Dark 3")
    grDevices::pdf(file.path(folder, file), width = 9, height = 6)
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(5, 5, 2, 9), xpd = NA)
    graphics::plot(data$n_factors, data$centered_r2, type = "n", xlab = "Mean number of factors",
                   ylab = expression("Mean monthly " * R^2 * " (%)"))
    for (i in seq_along(methods)) {
      d <- data[data$display_method == methods[i], ]
      d <- d[order(d$budget), ]
      graphics::lines(d$n_factors, d$centered_r2, type = "b", pch = i, col = colors[i])
    }
    graphics::legend("topright", inset = c(-.30, 0), legend = methods, pch = seq_along(methods),
                     lty = 1L, col = colors, bty = "n", cex = .76)
  }
  plot_frontier(by_cap[!grepl("one-step", by_cap$method), ], "FIGURE_1_MONTHLY_PREDICTION.pdf")
  plot_frontier(by_cap, "FIGURE_I_MONTHLY_COMPLETE.pdf")
  grDevices::pdf(file.path(folder, "FIGURE_2_MONTHLY_BETA_PATHS.pdf"), width=12, height=9)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow=c(3,2), mar=c(4,4,3,1))
  for (asset in .emp_stocks) {
    data <- paths[paths$asset == asset, ]
    cases <- sort(unique(data$case))
    graphics::plot(range(seq_along(cases)), range(c(0,data$minimum,data$maximum)), type="n",
                   xlab = "Evaluation month", ylab = "Monthly beta", main = asset, xaxt = "n")
    ticks <- unique(round(seq(1,length(cases),length.out=min(4L,length(cases)))))
    graphics::axis(1, ticks, substr(cases[ticks], 1L, 7L), cex.axis=.8)
    for (r in 1:2) {
      d <- data[data$rank == r, ]
      d <- d[match(cases,d$case), ]
      xx <- seq_along(cases)
      color <- c("#0072B2", "#D55E00")[r]
      graphics::polygon(c(xx,rev(xx)), c(d$minimum, rev(d$maximum)),
                        col=grDevices::adjustcolor(color, alpha.f=.16), border=NA)
      graphics::lines(xx,d$median,col=color,lty=r)
    }
    graphics::abline(h=0, lty=3)
    labels <- unique(data[order(data$rank), c("rank","factor")])
    graphics::legend("topleft", legend = labels$factor, lty=1:2, col=c("#0072B2","#D55E00"), bty="n", cex=.7)
  }
}

.emp_month_settings <- function(calibration) {
  choice <- .emp_read_setting("monthly/monthly_choice.json")
  benchmark <- .emp_read_setting("monthly/monthly_benchmark_choice.json")
  factors <- unlist(.emp_read_setting("monthly/input_provenance.json")$names, use.names = FALSE)
  critical <- utils::read.csv(.emp_root("settings", "monthly", "calibration.csv"))
  list(choice = choice, benchmark = benchmark, factors = factors, table = critical,
       calibration = calibration)
}

.empirical_monthly <- function(fits, output_dir, choice) {
  scores <- do.call(rbind, lapply(fits, "[[", "scores"))
  beta <- do.call(rbind, lapply(fits, "[[", "beta"))
  if (nrow(scores) != 152L*8L*8L || any(table(scores$budget,scores$method) != 152L))
    stop("Incomplete monthly cohort")
  values <- c("centered_r2","relative_mae","loss","n_factors","n_local")
  if (any(!is.finite(as.matrix(scores[values]))) || any(scores$n_factors > scores$budget) ||
      any(scores$n_factors < 6L) || any(scores$n_local > scores$n_factors - 6L)) {
    stop("Non-finite monthly tracking result or invalid factor count")
  }
  overall <- stats::aggregate(scores[values], scores[c("method","display_method")], mean)
  by_cap <- stats::aggregate(scores[values], scores[c("budget","method","display_method")], mean)
  original_order <- c("ARL-C one-step","ARL-C repeated","RL one-step","RL repeated","KY","TED","Refit OLS","Screen OLS")
  overall <- overall[match(original_order,overall$method), c("method",values,"display_method")]
  overall$stock_months <- 152L
  overall$budgets <- 8L
  by_cap$stock_months <- 152L
  dest <- file.path(output_dir, "tables")
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  write <- function(obj, name) utils::write.csv(obj, file.path(dest, name), row.names=FALSE)
  write(overall, "tableI_monthly_complete.csv")
  write(overall[!grepl("one-step",overall$method), ], "table1_monthly.csv")
  write(by_cap, "monthly_by_cap.csv")
  write(beta, "monthly_beta_paths.csv")
  rules <- lapply(names(choice$methods), function(cap) {
    do.call(rbind, lapply(choice$methods[[cap]], function(r) {
      data.frame(budget=as.integer(cap), method=r$method, a=r$floor, ell=r$radius, policy=r$policy,
                 scale=r$scale, multiplier=r$multiplier, development_loss=r$loss)
    }))
  })
  write(do.call(rbind, rules), "monthly_frozen_rules.csv")
  .emp_month_figures(by_cap, beta, output_dir)
}
