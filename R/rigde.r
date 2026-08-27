#' fit a generalized linear model to compute adjacency matrix A
#'
#' A x(t) = x(t+1)
#'
#' @param xt matrix. iEEG time series for a given window,
#' with electrodes names as rows and time points as columns 
#' @param xtp1 matrix. the iEEG time serie at the next time point,
#' with electrodes names as rows and time points as columns 
#' @param lambda Numeric Vector. A user supplied lambda sequence.
#' @return adjacency matrix A
ridge <- function(xt, xtp1, lambda) {
    ridgeFit(ridgePrep(xt, xtp1), lambda)
}


#' Everything in the ridge fit that does not depend on lambda
#'
#' The SVD of xt, the per-electrode penalty scale, and the projection of xtp1 onto
#' the right singular vectors are all fixed across a lambda search. Computing them
#' once turns each bisection step in \code{ridgeSearch} into two matrix products.
#'
#' @inheritParams ridge
#' @return list consumed by \code{ridgeFit}
ridgePrep <- function(xt, xtp1) {
    # xt and xtp1 are already transposed, so n and p swap roles
    Xsv <- svd(xt)
    n <- ncol(xt)
    list(
        u = Xsv$u,
        d = Xsv$d,
        ## t(v) %*% t(xtp1): column j is electrode j's target in singular coordinates
        W = crossprod(Xsv$v, t(xtp1)),
        n = n,
        rms = sqrt(rowSums(xtp1^2) / n)
    )
}


#' Solve the ridge at one lambda from a \code{ridgePrep} factorisation
#'
#' @param prep list. Output of \code{ridgePrep}
#' @param lambda Numeric. Penalty, scaled per electrode by the inverse RMS of that
#'   electrode's target, exactly as the per-row loop did.
#' @return adjacency matrix A with lambda and stable attributes
ridgeFit <- function(prep, lambda) {
    d <- prep$d
    ## Lscaled = n * lambda / rms, one per electrode; dw is then singular values by
    ## electrodes. A zero-variance target gives an infinite penalty and a zero row,
    ## which is what the scalar form produced too.
    pen <- (prep$n * lambda) / prep$rms
    dw <- d / outer(d^2, pen, "+")
    A <- t(prep$u %*% (dw * prep$W))

    isStable <- (eigen(A, FALSE, TRUE)$values |> Mod() |> max()) < 1.0
    structure(A, lambda = lambda, stable = isStable)
}


#' computes R2
#'
#' @inheritParams ridge
#' @param A adjacency matrix
#'
ridgeR2 <- function(xt, xtp1, A) {
    nel <- nrow(xt)
    ypredMat <- predictRidge(xt, A)

    R2 <- rep(0, nel)
    for (i in seq_len(nel)) {
        y <- xtp1[i, ]
        ypred <- ypredMat[i, ]
        sst <- sum((y - mean(y))^2)
        sse <- sum((ypred - y)^2)
        rsq <- 1 - sse / sst
        R2[i] <- rsq
    }
    R2
}



#' Ridge Regression for Electrode Readings
#'
#' Ridge regression to compute matrix adjancency matrix A such as A xt = xtpt1
#' the lambda parmeter is found by dichotomy such that A is stable
#' (all eigenvalues have a norm less than one)
#'
#' @inheritParams ridge
#'
#' @return adjacency matrix Afin with lambda as attribute
ridgeSearch <- function(xt, xtp1, lambda = NULL) {
    if (!identical(dim(xt), dim(xtp1))) stop("Unmatched dimension")
    if (!is.null(lambda)) {
        A <- ridge(xt, xtp1, lambda)
        return(structure(A, lambda = lambda))
    }
    low <- lambda <- 1e-4
    high <- 10
    prep <- ridgePrep(xt, xtp1)
    A <- ridgeFit(prep, lambda)
    if (!attr(A, "stable")) {
        for (i in seq_len(20L)) {
            l <- (low + high) * .5
            A_tmp <- ridgeFit(prep, l)
            if (attr(A_tmp, "stable")) {
                high <- lambda <- l
                A <- A_tmp
            } else {
                low <- l
            }
        }
    }
    structure(A, lambda = lambda)
}



predictRidge <- function(xt, A) {
    if (!is.matrix(xt)) {
        xt <- matrix(xt, nrow = 1)
    }
    A %*% xt
}
