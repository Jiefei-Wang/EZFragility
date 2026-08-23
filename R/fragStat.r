# Utility functions

calcStat <- function(mat){
    if (nrow(mat) == 0 || ncol(mat) == 0) {
        return(list(mean = numeric(0), sd = numeric(0), sem = numeric(0)))
    }

    list(
        mean = colMeans(mat, na.rm = TRUE),
        sd = apply(mat, 2L, sd, na.rm = TRUE),
        sem = apply(mat, 2L, function(x) sd(x, na.rm = TRUE)/sqrt(length(x)))
    )
}








##############################

#' Compute the normalized fragility row for adjacency matrix A
#' 
#' The matrix A is used for the regression: A * x(t) = x(t+1)
#'
#' @param A Numeric. Adjacency Matrix
#' @param nSearch Integer. Number of eigenvalues tried to find the minimum norm vector
#' @param normalize Logical. If TRUE, the fragility row is normalized
fragilityRow <- function(A, nSearch = 100, normalize = TRUE) {
    elecNum <- nrow(A)
    ek <- diag(elecNum)
    fragNorm <- rep(100000, elecNum)
    omvec <- seq(0L, 1L, length.out = nSearch + 1L)[-1L]
    lambdas <- sqrt(1 - omvec^2) + omvec * 1i
    ## Closed form for every electrode at once, instead of a per-electrode loop.
    ## Row i of (A - L*I)^-1 gives u = Im(row), v = Re(row); the minimum-norm real
    ## solution of [u; v] . delta = (0, -1) has
    ##     ||delta|| = sqrt(b^T (B B^T)^-1 b) = sqrt(u.u / ((u.u)(v.v) - (u.v)^2)).
    ## The old loop reached the same value via t(B) %*% solve(B %*% t(B)) %*% b, but
    ## recomputed `ek[i, ] %*% iMats[[k]]` -- an O(elecNum^2) product that only
    ## extracts a row already present in iMats[[k]] -- for all elecNum * nSearch
    ## combinations. That is what made the runtime O(nSearch * elecNum^3) and put
    ## every operation in the interpreter.
    ## One eigendecomposition reused across every frequency:
    ##     (A - z I)^-1 = V diag(1/(lambda_i - z)) V^-1
    ## turns each frequency into a row scaling plus one matrix product, instead of a
    ## fresh complex inverse. V is not unitary, so its conditioning multiplies the
    ## rounding error -- a near-defective A falls back to the direct solve below.
    resolvents <- NULL
    ev <- tryCatch(eigen(A), error = function(e) NULL)
    if (!is.null(ev)) {
        Vi <- tryCatch(solve(ev$vectors), error = function(e) NULL)
        rc <- if (is.null(Vi)) 0 else rcond(ev$vectors)
        if (!is.null(Vi) && is.finite(rc) && rc > 1e-8) {
            resolvents <- function(L) ev$vectors %*% ((1 / (ev$values - L)) * Vi)
        }
    }
    if (is.null(resolvents)) {
        resolvents <- function(L) solve(A - L * ek)
    }

    for (L in lambdas) {
        M <- resolvents(L)
        u <- Im(M)
        v <- Re(M)
        uu <- rowSums(u * u)
        vv <- rowSums(v * v)
        uv <- rowSums(u * v)
        det <- uu * vv - uv^2
        ## Parallel constraint rows leave no finite real perturbation; the published
        ## code raised from solve(B %*% t(B)) here, so this does too rather than
        ## inventing a value. A relative floor, not det > 0: parallel rows land on the
        ## rounding floor and can come out positive (~1e-16 relative), which would then
        ## be clamped to the 1e5 starting value and normalise to 0 -- ranking the
        ## electrode *least* fragile. Measured det/(uu*vv): <= 2.2e-16 when parallel,
        ## >= 9.4e-02 on real ridge fits.
        degenerate <- det <= 1e-12 * uu * vv
        if (any(degenerate)) {
            stop(sum(degenerate), " electrode(s) admit no finite real perturbation at ",
                 "this frequency; the system is degenerate")
        }
        fragNorm <- pmin(fragNorm, sqrt(uu / det))
    }

    if (!normalize) {
        return(fragNorm)
    }
    maxf <- max(fragNorm)
    ## TODO: find another way to normalize the fragility row
    ## The current implementation reverse the meaning of the fragility
    ## TODO: add both frag and fragNormalized to Fragility
    (maxf - fragNorm) / maxf
}


#' Compute quantiles, mean and standard deviation for two electrodes groups
#'
#' @param frag A Fragility object from \code{calcAdjFrag}
#' @param groupIndex Integer or string. A group of electrodes to mark 
#' @param groupName Character. Name of the group of electrodes, default is "SOZ"
#' @param ranked Logical. If TRUE, use the ranked fragility matrix from Fragility object
#'
#' @return list of 5 items with quantile matrix, mean and sdv from both electrodes groups
#'
#' @examples
#' data("pt01Frag")
#' data("pt01EcoG")    
#' ## sozNames is the name of the electrodes we assume are in the SOZ
#' sozNames <- metaData(pt01EcoG)$sozNames
#' pt01fragstat <- fragStat(frag = pt01Frag, groupIndex = sozNames)
#' @export 
fragStat <- function(frag, groupIndex = NULL, groupName="SOZ", ranked=FALSE) {
    stopifnot(is(frag, "Fragility"))
    groupIndex <- checkIndex(groupIndex, frag$electrodes)
    
    fragMat <- .ifelse(ranked, frag$frag_ranked, frag$frag)
    stopifnot(is.matrix(fragMat))

    steps <- ncol(fragMat)
    refIndex <- setdiff(seq_len(nrow(fragMat)), groupIndex)

    groupMat <- fragMat[groupIndex, , drop = FALSE]
    refMat <- fragMat[refIndex, , drop = FALSE]
    groupStat <- calcStat(groupMat)
    refStat <- calcStat(refMat)

    Q <- seq(.1, 1, by = .1)
    qmatrix <- rbind(
        apply(groupMat, 2, quantile, Q),
        apply(refMat, 2, quantile, Q)
    )
    
    rowPrefix <- rep(c(groupName, "REF"), each = 10)
    dimN <- dimnames(qmatrix)
    dimnames(qmatrix) <- list(
        Quantiles = paste0(rowPrefix, dimN[[1L]]),
        Step      = dimN[[2L]]
    )
    FragStat(
        qmatrix   = qmatrix,
        groupMean  = groupStat$mean,
        refMean = refStat$mean,
        groupSD    = groupStat$sd,
        refSD   = refStat$sd,
        groupSEM   = groupStat$sem,
        refSEM = refStat$sem
    )
}

