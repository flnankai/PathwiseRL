.local_gap <- function(mask, clock) {
    n <- length(mask)
    before <- c(FALSE, mask[-n]) & clock != 0L
    after <- c(mask[-1L], FALSE) & clock != 389L
    !(mask | before | after)
}

.local_data <- function(year_panel, unit, factors) {
    days <- year_panel$days
    ym <- sprintf("%04d-%02d", unit$year, unit$month)
    idx <- which(format(days, "%Y-%m") == ym)
    xx <- year_panel$x[idx, , , drop = FALSE]
    yy <- year_panel$y[idx, , unit$asset, drop = FALSE]
    valid <- apply(is.finite(xx), 1L, all) & apply(is.finite(yy), 1L, all)
    idx <- idx[valid]
    if (length(idx) < 12L) stop("Too few complete sessions in ", ym, " ", unit$asset)
    xx <- xx[valid, , factors, drop = FALSE]
    x <- matrix(aperm(xx, c(2L,1L,3L)), ncol = length(factors), dimnames = list(NULL,factors))
    y <- as.numeric(aperm(yy[valid, , , drop=FALSE], c(2L,1L,3L)))
    date <- rep(days[idx], each=390L)
    clock <- rep(0:389, length(idx))
    chunk <- as.numeric(date)*13 + clock %/% 30L
    side_b <- chunk %% 2L == 1L
    a <- !side_b & .local_gap(side_b,clock)
    b <- side_b & .local_gap(!side_b,clock)
    rank <- match(chunk, unique(chunk[a])) - 1L
    folds <- lapply(0:2, function(f) {
        valid <- a & (rank %% 3L == f)
        list(train = a & .local_gap(valid,clock), valid = valid)
    })
    nb <- length(idx) %/% 3L
    sizes <- rep(3L,nb)
    sizes[1L] <- sizes[1L] + length(idx) %% 3L
    list(x=x,y=y,date=date,blocks=rep(seq_len(nb),390L*sizes),durations=sizes,
         chunks=as.integer(chunk-min(chunk)+1), controls=which(startsWith(factors,"ff__")),
         times=rep((idx-min(idx))*390,each=390L)+clock+1L, discovery=a,verification=b,
         folds=folds, seed=927030000 + unit$year*10000 + unit$month*100 +
             match(unit$asset,c("NVDA","AMZN","GOOGL","MSFT","META"))-1L)
}

.local_prepare <- function(data, mask, seed, draws, family = NULL) {
    fit <- .emp_partial(data$x,data$y,data$blocks,mask,data$controls)
    nb <- max(data$blocks)
    p <- length(fit$columns)
    new_matrix <- function() matrix(0,nb,p,dimnames=list(NULL,colnames(data$x)[fit$columns]))
    beta <- variance <- score <- precision <- precision_var <- new_matrix()
    grams <- beta_shift <- prec_shift <- vector("list",nb)
    partners <- .empirical_normals(seed,draws,max(data$chunks))
    for (i in seq_len(nb)) {
        idx <- which(mask & data$blocks==i)
        n <- length(idx)
        xb <- fit$x[idx,,drop=FALSE]
        ols <- .emp_block_ols(xb, fit$y[idx])
        influence <- ols$influence
        beta[i,] <- ols$beta
        grams[[i]] <- crossprod(xb)
        score[i,] <- crossprod(xb,fit$y[idx])
        lever <- ols$leverage + rowSums(qr.Q(qr(fit$control_design[idx,,drop=FALSE]))^2)
        if (any(lever >= 1)) stop("Unit leverage in local block ",i)
        resid <- (fit$y[idx]-c(xb%*%beta[i,])) / sqrt(1-lever)
        chunks <- data$chunks[idx]
        groups <- unique(chunks)
        clusters <- rowsum(influence*resid,chunks,reorder=FALSE)
        variance[i,] <- colSums(clusters^2)
        beta_shift[[i]] <- partners[,groups,drop=FALSE] %*% clusters
        if (!is.null(family)) {
            ci <- n*tcrossprod(ols$inverse_factor)
            a <- diag(ci)
            precision[i,] <- a/390
            scores <- rowsum((xb%*%ci)^2,chunks,reorder=FALSE)
            scores <- (scores-outer(tabulate(match(chunks,groups),length(groups)),a))/(-n*390)
            precision_var[i,] <- colSums(scores^2)
            prec_shift[[i]] <- partners[,groups,drop=FALSE] %*% scores
        }
    }
    tree <- .prl_tree(nb)
    theta <- se <- prec <- se_prec <- matrix(0,nrow(tree),p)
    duration <- numeric(nrow(tree))
    beta_max <- prec_max <- numeric(draws)
    for (j in seq_len(nrow(tree))) {
        k <- tree$first[j]:tree$last[j]
        duration[j] <- sum(data$durations[k])
        w <- data$durations[k]/duration[j]
        theta[j,] <- crossprod(w,beta[k,,drop=FALSE])
        se[j,] <- sqrt(crossprod(w^2,variance[k,,drop=FALSE]))
        cols <- if (is.null(family)) seq_len(p) else unique(family$v[family$node==j])
        if (!length(cols)) next
        shift <- Reduce("+",Map(function(i,w) w*beta_shift[[i]][,cols,drop=FALSE],k,w))
        scaled <- sweep(abs(shift),2L,pmax(se[j,cols],1e-30),"/")
        beta_max <- pmax(beta_max,apply(scaled,1L,max))
        if (!is.null(family)) {
            prec[j,] <- crossprod(w,precision[k,,drop=FALSE])
            se_prec[j,] <- sqrt(crossprod(w^2,precision_var[k,,drop=FALSE]))
            shift <- Reduce("+",Map(function(i,w) w*prec_shift[[i]][,cols,drop=FALSE],k,w))
            scaled <- sweep(shift,2L,pmax(se_prec[j,cols],1e-30),"/")
            prec_max <- pmax(prec_max,apply(scaled,1L,max))
        }
    }
    level <- if (is.null(family)) .99 else .975
    list(grams=grams, pilot=beta, score=score, variance=variance, scales=fit$scales[fit$columns],
         test_x=fit$test_x, baseline=fit$baseline, tree=tree, theta=theta, se=se,
         z=abs(theta)/pmax(se,1e-30), duration=duration,
         cutoff=calibrate_arl_critical(beta_max,level,if(is.null(family)) 1.4 else 1.15),
         precision_upper=prec+calibrate_arl_critical(prec_max,level)*se_prec)
}

.local_grid <- function(prepared, adaptive, ratios) {
    b <- prepared$pilot
    diagonal <- t(vapply(prepared$grams,diag,numeric(ncol(b))))
    w <- if (adaptive) {
        noise <- stats::quantile(colSums(prepared$variance),.9,names=FALSE)
        1/pmax(colSums(b^2),max(1e-10,4*noise))
    } else rep(1,ncol(b))
    bound <- max(sqrt(colSums((diagonal*b)^2))/w, sqrt(colSums(prepared$score^2))/w)
    fit <- .empirical_paths(prepared$grams,prepared$score,b,w,bound*ratios)
    cert <- adaptive & (colSums(prepared$z>prepared$cutoff)>0L)
    supplement <- function(path) {
        restore <- cert & colSums(path!=0)==0L
        path[,restore] <- b[,restore,drop=FALSE]
        path
    }
    list(first=lapply(fit$first,supplement), repeated=lapply(fit$refined,supplement),
         global_first=fit$first, global_repeated=fit$refined, accepted=fit$accepted)
}

.local_models <- function(data, discovery, folds, budgets, adaptive) {
    ratios <- c(0,10^seq(-6,0,length.out=25))
    full <- .local_grid(discovery,adaptive,ratios)
    valid <- lapply(data$folds,"[[","valid")
    grids <- lapply(folds,.local_grid,adaptive=adaptive,ratios=ratios)
    methods <- list()
    for (version in c("first","repeated")) {
        label <- paste(if(adaptive) "ARL-C" else "RL",if(version=="first") "one-step" else "repeated")
        counts <- function(paths) vapply(paths,function(b) sum(colSums(b!=0)>0)+length(data$controls),integer(1))
        size <- counts(full[[version]])
        fold_size <- vapply(grids,function(g) counts(g[[version]]),numeric(length(size)))
        cv <- vapply(seq_along(folds),function(f) {
            idx <- which(valid[[f]])
            pre <- folds[[f]]
            x <- pre$test_x[idx,,drop=FALSE]
            y <- data$y[idx]-pre$baseline[idx]
            vapply(grids[[f]][[version]],function(b) {
                mean((y-rowSums(x*b[data$blocks[idx],,drop=FALSE]))^2)
            },numeric(1))
        },numeric(length(size)))
        loss <- rowMeans(cv)
        ok <- if(version=="first") rep(TRUE,length(size)) else
            Reduce("&",c(list(full$accepted),lapply(grids,"[[","accepted")))
        models <- lapply(budgets,function(cap) {
            choices <- which(ok & size<=cap & apply(fold_size,1L,max)<=cap & is.finite(loss))
            if (!length(choices)) return(NULL)
            j <- choices[order(loss[choices],size[choices],-ratios[choices])][1L]
            b <- full[[version]][[j]]
            active <- colSums(b!=0)>0
            global <- colSums(full[[paste0("global_",version)]][[j]]!=0)>0
            list(path=sweep(b,2L,discovery$scales,"/"),
                 support=c(colnames(data$x)[data$controls],colnames(b)[active]),
                 additions=which(active & !global), ratio=ratios[j], cv=loss[j])
        })
        methods[[label]] <- stats::setNames(models,budgets)
    }
    methods
}

.local_lock <- function(models, discovery, data, name) {
    rows <- list()
    for (cap in names(models)) for (v in models[[cap]]$additions) {
        eligible <- which(discovery$duration<=6 & discovery$z[,v]>discovery$cutoff)
        if (!length(eligible)) next
        j <- eligible[order(-discovery$z[eligible,v],discovery$duration[eligible],eligible)][1L]
        span <- discovery$tree$first[j]:discovery$tree$last[j]
        dates <- data$date[data$blocks %in% span]
        factor <- colnames(discovery$pilot)[v]
        rows[[length(rows)+1L]] <- data.frame(case=name,cap=as.integer(cap),factor=factor,
            v=v,node=j,event_id=paste(name,factor,j-1L,sep="|"),start=min(dates),end=max(dates),
            A_beta=discovery$theta[j,v]/discovery$scales[v],
            root_fails=discovery$z[1L,v]<=discovery$cutoff)
    }
    if (length(rows)) do.call(rbind,rows) else NULL
}
.local_case <- function(unit, panel, factors, budgets, fixed_cases, targets) {
    year_panel <- readRDS(file.path(panel,"panel",paste0(unit$year,".rds")))
    data <- .local_data(year_panel,unit,factors)
    rm(year_panel)
    name <- sprintf("%04d-%02d_%s",unit$year,unit$month,unit$asset)
    A <- .local_prepare(data,data$discovery,data$seed,999L)
    folds <- lapply(seq_along(data$folds),function(i)
        .local_prepare(data,data$folds[[i]]$train,data$seed+99+i,499L))
    models <- .local_models(data,A,folds,budgets,TRUE)
    locked <- .local_lock(models[["ARL-C repeated"]],A,data,name)
    if (name %in% fixed_cases) models <- c(models,.local_models(data,A,folds,budgets,FALSE))
    rm(folds)
    bank <- paths <- sizes <- details <- NULL
    if (!is.null(locked)) {
        family <- locked[!duplicated(locked$event_id), ,drop=FALSE]
        B <- .local_prepare(data,data$verification,data$seed+90000L,1999L,family)
        pos <- cbind(family$node,family$v)
        theta <- B$theta[pos]
        margin <- pmax(0,abs(theta)-B$cutoff*B$se[pos])
        upper <- B$precision_upper[pos]
        scale <- B$scales[family$v]
        family$B_beta <- theta/scale
        family$B_lower <- (theta-B$cutoff*B$se[pos])/scale
        family$B_upper <- (theta+B$cutoff*B$se[pos])/scale
        family$risk_bp <- ifelse(upper>0,1e4*margin/sqrt(pmax(upper,1e-300)),0)
        family$confirmed <- family$risk_bp>0 & sign(theta)==sign(family$A_beta)
        locked <- merge(locked,family[,c("event_id","B_beta","B_lower","B_upper","risk_bp","confirmed")],
                        by="event_id",sort=FALSE)
    }
    if (name %in% fixed_cases) {
        benchmarks <- .empirical_benchmarks(data$x,data$y,data$blocks,data$times,
                                            data$discovery,name,"local",budgets)
        for (method in names(benchmarks)) {
            models[[method]] <- lapply(benchmarks[[method]],function(m) {
                list(support=colnames(data$x)[m$support],path=m$path)
            })
        }
        records <- targets[targets$case==name,,drop=FALSE]
        size_rows <- detail_rows <- list()
        for (method in names(models)) for (cap in budgets) {
            m <- models[[method]][[as.character(cap)]]
            if (is.null(m)) stop("No admissible ",method," fit for ",name," at cap ",cap)
            size_rows[[length(size_rows)+1L]] <- data.frame(case=name,method=method,cap=cap,
                                                           n_factors=length(m$support))
            if (nrow(records)) detail_rows[[length(detail_rows)+1L]] <- data.frame(
                case=name,method=method,cap=cap,event_id=records$event_id,kept=records$factor %in% m$support)
        }
        sizes <- do.call(rbind,size_rows)
        details <- do.call(rbind,detail_rows)
        if (name=="2018-11_NVDA") {
            target <- records[records$factor=="ind48__44_banks",,drop=FALSE]
            if (nrow(target) != 1L || is.null(locked) || !target$event_id %in% family$event_id) {
                stop("Missing locked NVDA banking interval in ", name)
            }
            j <- target$node+1L
            v <- match(target$factor,colnames(A$pilot))
            b <- A$tree$first[j]:A$tree$last[j]
            dates <- split(data$date,data$blocks)
            paths <- data.frame(start=as.Date(vapply(dates,function(x) as.numeric(min(x)),numeric(1)),origin="1970-01-01"),
                end=as.Date(vapply(dates,function(x) as.numeric(max(x)),numeric(1)),origin="1970-01-01"),
                discovery_beta=A$pilot[,v]/A$scales[v],confirmation_beta=B$pilot[,v]/B$scales[v],
                selected=seq_along(dates) %in% b)
            ref <- family[family$event_id==target$event_id,,drop=FALSE]
            if (nrow(ref)!=1L) stop("The locked NVDA banking interval was not recovered.")
            bank <- do.call(rbind,lapply(names(models),function(method) {
                m <- models[[method]][["40"]]
                value <- if (method %in% c("KY","TED")) mean(m$path[data$blocks %in% b,
                                      match(target$factor,factors)]) else {
                    stats::weighted.mean(m$path[b,v],data$durations[b])
                }
                data.frame(method=method,theta=value,B_lower=ref$B_lower,B_upper=ref$B_upper,
                           n_factors=length(m$support),support_kept=target$factor %in% m$support)
            }))
        }
    }
    list(locked=locked,sizes=sizes,details=details,bank=bank,paths=paths)
}

.local_figure <- function(paths, bank, output_dir) {
    dest <- file.path(output_dir,"figures")
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    grDevices::pdf(file.path(dest,"FIGURE_3_NVDA_LOCAL_EVIDENCE.pdf"),width=11,height=4.8)
    on.exit(grDevices::dev.off(),add=TRUE)
    graphics::par(mfrow=c(1,2),mar=c(5,4,3,1))
    ranges <- range(0,paths$confirmation_beta)
    graphics::plot(range(paths$start,paths$end),ranges*1.12,type="n",xlab="November 2018",
                   ylab="Verification OLS loading",main="NVDA banking exposure")
    graphics::abline(h=0,col="grey70")
    mid <- paths$start + as.numeric(paths$end-paths$start)/2
    color <- ifelse(paths$selected,"#0072B2","#8299a8")
    graphics::segments(paths$start,paths$confirmation_beta,paths$end,paths$confirmation_beta,col=color,lwd=3)
    graphics::points(mid,paths$confirmation_beta,col=color,pch=16)
    labels <- c("ARL-C one-step","ARL-C repeated","RL one-step","RL repeated","KY","TED")
    bank <- bank[match(labels,bank$method),]
    graphics::plot(seq_along(labels),bank$theta,type="n",ylim=range(0,bank$theta,bank$B_lower,bank$B_upper)*1.1,
                   xlab="",ylab="Mean loading",xaxt="n",main="Locked interval, November 8-12")
    graphics::axis(1,at=seq_along(labels),labels=c("ARL\none-step","ARL\nrefined","RL\none-step","RL\nrefined","KY","TED"),
                   cex.axis=.8)
    graphics::abline(h=0,col="grey70")
    graphics::rect(.6,bank$B_lower[1],2.4,bank$B_upper[1],col="#dcebf3",border=NA)
    graphics::segments(seq_along(labels),0,seq_along(labels),bank$theta,col="#0072B2",lwd=2)
    graphics::points(seq_along(labels),bank$theta,pch=ifelse(bank$support_kept,16,1),col="#28485b")
    graphics::legend("topright",legend="Verification interval",fill="#dcebf3",bty="n",cex=.8)
}

.local_settings <- function() {
    fixed <- vapply(.emp_read_setting("fixed_target_cases.json"),"[[",character(1),"case")
    factors <- unlist(.emp_read_setting("local/input_provenance.json")$names,use.names=FALSE)
    targets <- utils::read.csv(.emp_root("settings","local_fixed_reference_targets.csv"),stringsAsFactors=FALSE)
    rules <- .emp_read_setting("local/FROZEN_RULE.json")
    budgets <- unlist(rules$budgets,use.names=FALSE)
    list(factors=factors,budgets=budgets,fixed_cases=fixed,targets=targets)
}

.empirical_local <- function(results, output_dir, settings) {
    fixed <- settings$fixed_cases
    targets <- settings$targets
    budgets <- settings$budgets
    collect <- function(name) do.call(rbind,lapply(results,"[[",name))
    events <- collect("locked")
    evidence <- events[!duplicated(events$event_id) & events$confirmed,,drop=FALSE]
    required <- match(targets$event_id, evidence$event_id)
    missing <- is.na(required) | !is.finite(as.numeric(evidence$risk_bp)[required])
    if (any(missing)) {
        stop("Missing confirmed verification evidence for: ",
             paste(targets$event_id[missing], collapse=", "))
    }
    extra <- setdiff(evidence$event_id,targets$event_id)
    if (length(extra)) {
        warning(length(extra), " additional confirmed events outside the fixed exposure list")
    }
    details <- collect("details")
    sizes <- collect("sizes")
    methods <- c("ARL-C repeated","RL repeated","KY","TED","ARL-C one-step","RL one-step")
    coverage <- do.call(rbind,lapply(methods,function(method) do.call(rbind,lapply(budgets,function(cap) {
        m <- sizes[sizes$method==method & sizes$cap==cap,]
        retained <- details[details$method==method & details$cap==cap,]
        if (nrow(retained)!=nrow(targets) || !setequal(retained$event_id, targets$event_id) ||
            nrow(m)!=length(fixed) || !setequal(m$case, fixed) || anyNA(retained$kept) ||
            any(!is.finite(m$n_factors)) || any(m$n_factors < 6L | m$n_factors > cap)) {
            stop("Incomplete fixed-cohort models or invalid support for ", method, " at cap ", cap)
        }
        data.frame(method=method,cap=cap,confirmed_reference=nrow(targets),retained=sum(retained$kept),
                   mean_factors=mean(m$n_factors),model_size_stock_months=nrow(m))
    }))))
    risk <- do.call(rbind,lapply(c("one-step","refined"),function(version) do.call(rbind,lapply(budgets,function(cap) {
        retained <- function(method) {
            d <- details[details$method==method & details$cap==cap,]
            d$event_id[d$kept]
        }
        rl <- if(version=="one-step") "RL one-step" else "RL repeated"
        miss <- targets[!targets$event_id %in% unique(c(retained(rl),retained("KY"),retained("TED"))),]
        data.frame(comparison=version,cap=cap,confirmed_reference=nrow(targets),joint_omissions=nrow(miss),
                   joint_stock_months=length(unique(miss$case)),assets=length(unique(sub(".*_","",miss$case))),
                   risk_bp_median=if(nrow(miss)) stats::median(evidence$risk_bp[match(miss$event_id,evidence$event_id)]) else NA_real_,
                   one_step_ARL_retained=sum(miss$event_id %in% retained("ARL-C one-step")),
                   refined_ARL_retained=sum(miss$event_id %in% retained("ARL-C repeated")))
    }))))
    dest <- file.path(output_dir,"tables")
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    utils::write.csv(coverage,file.path(dest,"table2_local_coverage.csv"),row.names=FALSE)
    utils::write.csv(risk,file.path(dest,"table3_local_risk.csv"),row.names=FALSE,na="")
    utils::write.csv(events,file.path(dest,"local_verification.csv"),row.names=FALSE)
    paths <- collect("paths")
    bank <- collect("bank")
    utils::write.csv(paths,file.path(dest,"bank_path.csv"),row.names=FALSE)
    utils::write.csv(bank,file.path(dest,"bank_methods.csv"),row.names=FALSE)
    .local_figure(paths,bank,output_dir)
}

