function (object, optNni = FALSE, optBf = FALSE, optQ = FALSE, 
    optInv = FALSE, optGamma = FALSE, optEdge = TRUE, optRate = FALSE, 
    optRooted = FALSE, control = pml.control(), model = NULL, 
    rearrangement = ifelse(optNni, "NNI", "none"), subs = NULL, 
    ratchet.par = ratchet.control(), ...) 
{
    aLRT <- FALSE
    rearrangement <- match.arg(rearrangement, c("none", "NNI", 
        "ratchet", "stochastic", "multi2di"))
    optNni <- ifelse(rearrangement == "none", FALSE, TRUE)
    perturbation <- ifelse(rearrangement %in% c("ratchet", "stochastic", 
        "multi2di"), TRUE, FALSE)
    if (rearrangement == "ratchet") 
        fbs <- vector("list", ratchet.par$minit)
    extras <- match.call(expand.dots = FALSE)$...
    pmla <- c("wMix", "llMix")
    wMix <- object$wMix
    llMix <- object$llMix
    ASC <- object$ASC
    site.rate <- object$site.rate
    optFreeRate <- FALSE
    if (site.rate == "free_rate") {
        if (optGamma) {
            optFreeRate <- TRUE
            optGamma <- FALSE
        }
    }
    optModel <- FALSE
    if (is.null(model)) 
        model <- object$model
    else optModel <- TRUE
    if (is.null(llMix)) 
        llMix <- 0
    if (!is.null(extras)) {
        names(extras) <- pmla[pmatch(names(extras), pmla)]
        existing <- match(pmla, names(extras))
        if (!is.na(existing[1])) 
            wMix <- eval(extras[[existing[1]]], parent.frame())
        if (!is.na(existing[2])) 
            llMix <- eval(extras[[existing[2]]], parent.frame())
    }
    tree <- object$tree
    call <- object$call
    data <- object$data
    addTaxa <- FALSE
    trace <- control$trace
    tau <- control$tau
    method <- "unrooted"
    is_ultrametric <- FALSE
    timetree <- FALSE
    if (is.rooted(tree)) {
        if (optRooted == FALSE && optEdge == TRUE) {
            tree <- unroot(tree)
            attr(tree, "order") <- NULL
            tree <- reorder(tree, "postorder")
            warning("I unrooted the tree", call. = FALSE)
        }
        else {
            is_ultrametric <- is.ultrametric(tree, option = 2)
            if (!is_ultrametric) {
                timetree <- TRUE
                method <- "tipdated"
                tip.dates <- node.depth.edgelength(tree)[seq_len(Ntip(tree))]
                tip.dates <- tip.dates - min(tip.dates)
            }
            else {
                method <- "ultrametric"
            }
        }
    }
    if (optRooted == FALSE && optEdge == TRUE) {
        pscore <- fitch(tree, data)/sum(attr(data, "weight"))
        if (sum(tree$edge.length) > 3 * pscore) 
            tree$edge.length <- tree$edge.length * 3 * pscore/sum(tree$edge.length)
    }
    if (optNni) {
        if (!timetree) {
            mapping <- map_duplicates(data)
            if (!is.null(mapping)) {
                orig.data <- data
                addTaxa <- TRUE
                tree <- drop.tip(tree, mapping[, 1])
                if (method == "unrooted") 
                  tree <- unroot(tree)
                attr(tree, "order") <- NULL
                tree <- reorder(tree, "postorder")
            }
        }
        if (!is.binary(tree)) 
            tree <- multi2di(tree)
        optEdge <- TRUE
    }
    if (length(tree$tip.label) < (3 + !optRooted)) {
        optNni <- FALSE
        perturbation <- FALSE
    }
    if (length(tree$tip.label) < (2 + !optRooted)) {
        stop("rooted / unrooted tree needs at least 2 / 3 tips")
    }
    tree <- reorder(tree, "postorder")
    if (any(tree$edge.length < tau)) {
        tree <- minEdge(tree, tau, is_ultrametric)
        object <- update.pml(object, tree = tree)
    }
    if (optEdge & optRate & !timetree) {
        warning("You can't optimize edges and rates at the same time, only edges are optimized!", 
            call. = FALSE)
        optRate <- FALSE
    }
    if (optRooted) {
        optEdge <- TRUE
        if (!is.rooted(tree)) 
            stop("tree must be rooted")
    }
    data <- subset(data, tree$tip.label)
    type <- attr(data, "type")
    if (type == "AA") {
        if (!is.null(model)) 
            object <- update(object, model = model)
        model <- object$model
    }
    if (type == "CODON") {
        .syn <- synonymous_subs(code = attr(data, "code"))
        .sub <- tstv_subs(code = attr(data, "code"))
        if (is.null(model)) 
            model <- "codon1"
        model <- match.arg(model, c("codon0", "codon1", "codon2", 
            "codon3", "YN98"))
        dnds <- object$dnds
        tstv <- object$tstv
        if (!is.null(model)) {
            if (model == "codon0") 
                optQ <- FALSE
            else optQ <- TRUE
            if (model == "YN98") 
                optBf <- TRUE
        }
        bf_choice <- object$frequencies
        freq_df <- df_freq_codon(bf_choice)
        if (bf_choice == "F3x4") {
            bf <- F3x4(data)
            bf_codon <- bf_by_codon(data)
            object <- update.pml(object, bf = bf)
        }
    }
    nr <- as.integer(attr(data, "nr"))
    nc <- as.integer(attr(data, "nc"))
    if (type == "DNA" & optModel) {
        tmp <- subsChoice(model, has_gap_state(data))
        optQ <- tmp$optQ
        if (!optQ) {
            Q <- rep(1, (nc * (nc - 1L))/2)
            object <- update.pml(object, Q = Q)
        }
        optBf <- tmp$optBf
        if (!optBf) {
            if (has_gap_state(data)) {
                bf <- baseFreq(data)
                bf[-nc] <- (1 - bf[nc])/(nc - 1)
            }
            else bf <- rep(1/nc, nc)
        }
        else bf <- baseFreq(data)
        object <- update.pml(object, bf = bf)
        subs <- tmp$subs
    }
    if (type == "USER" & optModel) {
        tmp <- subsChoice_USER(model, nc)
        optQ <- tmp$optQ
        if (!optQ) {
            Q <- rep(1, (nc * (nc - 1L))/2)
            object <- update.pml(object, Q = Q)
        }
        optBf <- tmp$optBf
        if (!optBf) {
            bf <- rep(1/nc, nc)
            object <- update.pml(object, bf = bf)
        }
        subs <- tmp$subs
        if (model == "ORDERED") {
            Q <- tmp$Q
            object <- update.pml(object, Q = Q)
        }
    }
    if (optBf && control$statefreq == "empirical" && type != 
        "CODON") {
        bf <- baseFreq(data)
        object <- update.pml(object, bf = bf)
    }
    Q <- object$Q
    if (is.null(subs) & optQ) 
        subs <- c(seq_len(length(Q) - 1), 0)
    bf <- object$bf
    eig <- object$eig
    inv <- object$inv
    k <- object$k
    if (k == 1 & optGamma) {
        optGamma <- FALSE
        message("only one rate class, ignored optGamma")
    }
    if (ASC == TRUE & optInv == TRUE) {
        optInv <- FALSE
        message("cannot estimate invariant sites and Mkv model, ignored optInv")
    }
    shape <- object$shape
    w <- object$w
    g <- object$g
    ll0 <- object$logLik
    INV <- object$INV
    ll.0 <- object$ll.0
    rate <- object$rate
    ll <- ll0
    ll1 <- ll0
    opti <- TRUE
    RELL <- NULL
    if (ratchet.par$rell && perturbation) {
        RELL <- init_rell(data, B = ratchet.par$bs)
    }
    nTips <- as.integer(length(tree$tip.label))
    on.exit({
        tmp <- pml.fit(tree, data, bf, shape = shape, k = k, 
            Q = Q, levels = attr(data, "levels"), inv = inv, 
            rate = rate, g = g, w = w, eig = eig, INV = INV, 
            ll.0 = ll.0, llMix = llMix, wMix = wMix, site = TRUE, 
            ASC = ASC)
        if (addTaxa) {
            tree <- add.tips(tree, tips = mapping[, 1], where = mapping[, 
                2], edge.length = rep(0, nrow(mapping)))
            data <- orig.data
            if (!is.null(RELL)) {
                bs <- RELL$bs
                for (i in seq_along(bs)) {
                  bs[[i]] <- add.tips(bs[[i]], tips = mapping[, 
                    1], where = mapping[, 2], edge.length = rep(0, 
                    nrow(mapping)))
                }
                RELL$bs <- bs
            }
        }
        df <- ifelse(optRooted, tree$Nnode, length(tree$edge.length))
        dfQ <- ifelse(is.null(subs), length(unique(Q)) - 1, max(subs))
        df <- switch(type, DNA = df + (k > 1) + (optInv | (inv > 
            0)) + length(unique(bf)) - 1 + dfQ, AA = df + (k > 
            1) + (optInv | (inv > 0)) + optBf * (length(unique(bf)) - 
            1), CODON = df + (k > 1) + (optInv | (inv > 0)) + 
            freq_df + (dnds != 1) + (tstv != 1), USER = df + 
            (k > 1) + (optInv | (inv > 0)) + length(unique(bf)) - 
            1 + dfQ)
        names(bf) <- NULL
        object <- list(logLik = tmp$loglik, inv = inv, k = k, 
            shape = shape, Q = Q, bf = bf, rate = rate, siteLik = tmp$siteLik, 
            weight = attr(data, "weight"), g = g, w = w, eig = eig, 
            data = data, model = model, method = method, INV = INV, 
            ll.0 = ll.0, tree = tree, lv = tmp$resll, call = call, 
            df = df, wMix = wMix, llMix = llMix, ASC = ASC, site.rate = site.rate)
        if (type == "CODON") {
            object$dnds <- dnds
            object$tstv <- tstv
            object$frequencies <- bf_choice
        }
        class(object) <- "pml"
        extras <- pairlist(bf = bf, Q = Q, inv = inv, shape = shape, 
            rate = rate, model = model)[c(optBf, optQ, optInv, 
            optGamma, optRate, optModel)]
        if (length(extras)) {
            existing <- !is.na(match(names(extras), names(call)))
            for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
            if (any(!existing)) {
                call <- c(as.list(call), extras[!existing])
                call <- as.call(call)
            }
        }
        object$call <- call
        if (!is.null(RELL)) {
            bs <- RELL$bs
            class(bs) <- "multiPhylo"
            bs <- .compressTipLabel(bs)
            object$bs <- bs
            spl <- as.splits(bs)
            object$tree <- addConfidences(object$tree, spl)
        }
        if (rearrangement == "ratchet") {
            class(fbs) <- "multiPhylo"
            object$abs <- object$bs
            object$bs <- fbs
        }
        pml.free()
        return(object)
    })
    pml.init(data, k)
    if (optEdge) {
        res <- opt_Edge(tree, data, rooted = optRooted, eig = eig, 
            w = w, g = g, bf = bf, inv = inv, rate = rate, ll.0 = ll.0, 
            INV = INV, llMix = llMix, wMix = wMix, ASC = ASC, 
            control = pml.control(epsilon = 1e-07, maxit = 10, 
                trace = trace, tau = tau))
        if (res[[2]] > ll) {
            ll <- res[[2]]
            tree <- res[[1]]
        }
    }
    rounds <- 1
    while (opti) {
        if (optRate) {
            res <- optimRate(tree, data, rate = rate, inv = inv, 
                INV = INV, Q = Q, bf = bf, eig = eig, k = k, 
                shape = shape, w = w, ll.0 = ll.0)
            if (trace > 0) 
                cat("optimize rate: ", ll, "-->", max(res[[2]], 
                  ll), "\n")
            updateRates(res, ll, rate, shape, k, inv, wMix, update = "rate", 
                site.rate = site.rate)
        }
        if (optBf && control$statefreq == "estimated") {
            if (type == "CODON" && bf_choice == "F3x4") 
                res <- optimF3x4(tree, data, bf_codon = bf_codon, 
                  inv = inv, Q = Q, w = w, g = g, INV = INV, 
                  rate = rate, k = k, llMix = llMix, ASC = ASC)
            else res <- optimBf(tree, data, bf = bf, inv = inv, 
                Q = Q, w = w, g = g, INV = INV, rate = rate, 
                k = k, llMix = llMix, wMix = wMix, ASC = ASC)
            if (trace > 0) 
                cat("optimize base frequencies: ", ll, "-->", 
                  max(res[[2]], ll), "\n")
            if (res[[2]] > ll) {
                bf <- res[[1]]
                eig <- edQt(Q = Q, bf = bf)
                if (inv > 0) 
                  ll.0 <- as.matrix(INV %*% (bf * inv))
                if (wMix > 0) 
                  ll.0 <- ll.0 + llMix
                ll <- res[[2]]
            }
        }
        if (optQ) {
            if (type == "CODON") {
                ab <- c(tstv, dnds)
                res <- switch(model, YN98 = optimCodon(tree, 
                  data, Q = length(.sub), subs = .sub, syn = .syn, 
                  bf = bf, w = w, g = g, inv = inv, INV = INV, 
                  ll.0 = ll.0, rate = rate, k = k, ab = log(ab), 
                  optK = TRUE, optW = TRUE), codon1 = optimCodon(tree, 
                  data, Q = length(.sub), subs = .sub, syn = .syn, 
                  bf = bf, w = w, g = g, inv = inv, INV = INV, 
                  ll.0 = ll.0, rate = rate, k = k, ab = log(ab), 
                  optK = TRUE, optW = TRUE), codon2 = optimCodon(tree, 
                  data, Q = length(.sub), subs = .sub, syn = .syn, 
                  bf = bf, w = w, g = g, inv = inv, INV = INV, 
                  ll.0 = ll.0, rate = rate, k = k, ab = log(ab), 
                  optK = FALSE, optW = TRUE), codon3 = optimCodon(tree, 
                  data, Q = length(.sub), subs = .sub, syn = .syn, 
                  bf = bf, w = w, g = g, inv = inv, INV = INV, 
                  ll.0 = ll.0, rate = rate, k = k, ab = log(ab), 
                  optK = TRUE, optW = FALSE))
                tmp <- res[[5]]
                m <- length(tmp)
                dnds <- tmp[m]
                if (m > 1) 
                  tstv <- tmp[1]
            }
            else {
                res <- optimQ(tree, data, Q = Q, subs = subs, 
                  bf = bf, w = w, g = g, inv = inv, INV = INV, 
                  ll.0 = ll.0, rate = rate, k = k, llMix = llMix, 
                  wMix = wMix, ASC = ASC)
            }
            Q <- res[[1]]
            eig <- edQt(Q = Q, bf = bf)
            if (trace > 0) 
                cat("optimize rate matrix: ", ll, "-->", res[[2]], 
                  "\n")
            ll <- res[[2]]
        }
        if (optInv) {
            res <- optimInv(tree, data, inv = inv, INV = INV, 
                Q = Q, bf = bf, eig = eig, k = k, shape = shape, 
                rate = rate, llMix = llMix, wMix = wMix)
            if (trace > 0) 
                cat("optimize invariant sites: ", ll, "-->", 
                  max(res[[2]], ll), "\n")
            updateRates(res, ll, rate, shape, k, inv, wMix, update = "inv", 
                site.rate = site.rate)
            ll.0 <- as.matrix(INV %*% (bf * inv))
            if (wMix > 0) 
                ll.0 <- ll.0 + llMix
        }
        if (optGamma) {
            res <- optimGamma(tree, data, shape = shape, k = k, 
                inv = inv, INV = INV, Q = Q, bf = bf, eig = eig, 
                ll.0 = ll.0, rate = rate, llMix = llMix, wMix = wMix, 
                ASC = ASC)
            if (trace > 0) 
                cat("optimize shape parameter: ", ll, "-->", 
                  max(res[[2]], ll), "\n")
            updateRates(res, ll, rate, shape, k, inv, wMix, update = "shape", 
                site.rate = site.rate)
        }
        if (optFreeRate) {
            tmp_ll <- ll_fr <- ll
            eps_fr <- 1e+08
            iter_fr <- 0
            while (eps_fr > control$epsilon & iter_fr < 3) {
                res <- optimFreeRate(tree, data, g = g, k = k, 
                  w = w, inv = inv, INV = INV, bf = bf, eig = eig, 
                  ll.0 = ll.0, rate = rate)
                if (res[[2]] > ll) {
                  g0 <- res[[1]]
                  blub <- sum(g0 * w)
                  g <- g0/blub
                  tree$edge.length <- tree$edge.length * blub
                  ll <- res[[2]]
                }
                res2 <- optimWs(tree, data, w = w, g = g, inv = inv, 
                  INV = INV, bf = bf, eig = eig, ll.0 = ll.0, 
                  rate = rate)
                if (res2[[2]] > ll) {
                  w <- res2[[1]]
                  blub <- sum(g * w)
                  g <- g/blub
                  tree$edge.length <- tree$edge.length * blub
                  ll <- res2[[2]]
                }
                eps_fr <- ll - ll_fr
                ll_fr <- ll
                iter_fr <- iter_fr + 1
            }
            if (trace > 0) 
                cat("optimize free rate parameters: ", tmp_ll, 
                  "-->", ll, "\n")
        }
        if (optEdge) {
            res <- opt_Edge(tree, data, rooted = optRooted, eig = eig, 
                w = w, g = g, bf = bf, inv = inv, rate = rate, 
                ll.0 = ll.0, llMix = llMix, wMix = wMix, ASC = ASC, 
                control = pml.control(epsilon = 1e-08, maxit = 10, 
                  trace = trace, tau = tau))
            if (res[[2]] > ll) {
                ll <- res[[2]]
                tree <- res[[1]]
            }
        }
        epsR <- 1e-08
        if (optNni) {
            res <- opt_nni(tree, data, rooted = optRooted, iter_max = 5, 
                trace = trace, ll = ll, w = w, g = g, eig = eig, 
                bf = bf, inv = inv, ll.0 = ll.0, INV = INV, llMix = llMix, 
                wMix = wMix, ASC = ASC, RELL = NULL, control = list(eps = 1e-08, 
                  maxit = 3, trace = trace - 1, tau = tau))
            ll <- res$logLik
            tree <- res$tree
            swap <- res$swap
            rounds <- 1
            if (swap == 0) 
                optNni <- FALSE
        }
        if ((perturbation == TRUE) && (optNni == FALSE)) {
            maxR <- ratchet.par$iter
            maxit <- ratchet.par$maxit
            minit <- ratchet.par$minit
            kmax <- 1
            i <- 1
            if ((rearrangement == "stochastic" || rearrangement == 
                "ratchet") && optRooted) {
                dm <- dist.ml(data, bf = bf, Q = Q, exclude = "pairwise")
            }
            for (i in seq_len(maxit)) {
                if (rearrangement == "stochastic") {
                  tree2 <- .stochastic_fun(tree, dm, tau, method, 
                    tip.dates, ratchet.par)
                }
                else if (rearrangement == "ratchet") {
                  tree2 <- .ratchet_fun(tree, data, rooted = optRooted, 
                    w = w, g = g, eig = eig, bf = bf, inv = inv, 
                    rate = rate, ll.0 = ll.0, INV = INV, llMix = llMix, 
                    wMix = wMix, ASC = ASC, control = list(eps = 1e-08, 
                      maxit = 3, trace = trace - 1, tau = tau))
                  fbs[[i]] <- tree2
                }
                else if (rearrangement == "multi2di") {
                  tree2 <- di2multi(tree, tol = 10 * tau, tip2root = TRUE)
                  if (any(tabulate(tree2$edge) > 3)) {
                    tree2 <- multi2di(tree2)
                    if (!optRooted) 
                      tree2 <- unroot(tree2)
                    tree2 <- minEdge(tree2, tau)
                    tree2 <- reorder(tree2, "postorder")
                  }
                  else {
                    i <- maxit
                    (break)()
                  }
                }
                res <- opt_Edge(tree2, data, rooted = optRooted, 
                  eig = eig, w = w, g = g, bf = bf, inv = inv, 
                  rate = rate, ll.0 = ll.0, llMix = llMix, wMix = wMix, 
                  ASC = ASC, control = pml.control(epsilon = 1e-08, 
                    maxit = 10, trace = trace - 1L, tau = tau))
                ll2 <- res[[2]]
                tree2 <- res[[1]]
                swap <- 1
                res <- opt_nni(tree2, data, rooted = optRooted, 
                  iter_max = 25, trace = trace, ll = ll2, w = w, 
                  g = g, eig = eig, bf = bf, inv = inv, rate = rate, 
                  ll.0 = ll.0, INV = INV, llMix = llMix, wMix = wMix, 
                  ASC = ASC, RELL = RELL, control = list(eps = 1e-08, 
                    maxit = 3, trace = trace - 1, tau = tau))
                if (res$logLik > (ll + epsR)) {
                  tree <- res$tree
                  ll <- res$logLik
                  kmax <- 1
                }
                else kmax <- kmax + 1
                if (!is.null(RELL)) 
                  RELL <- res$RELL
                if (trace > 0) 
                  cat("Ratchet iteration ", i, ", best pscore so far:", 
                    ll, "\n")
                if ((kmax >= maxR) && (i >= minit)) 
                  (break)()
            }
            optNni <- TRUE
            perturbation <- FALSE
            rounds <- 1
        }
        if (perturbation == FALSE && ((abs((ll1 - ll)/ll) < control$eps) || 
            rounds > control$maxit)) {
            opti <- FALSE
        }
        rounds <- rounds + 1
        ll1 <- ll
    }
}
