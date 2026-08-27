# setup ------------------------------------------------------------------------
set.seed(123L)
mat <- matrix(rnorm(1e3L), ncol = 10L)
ARGS <- ERR <- list(xt = mat[1L:4L, ], xtp1 = mat[1L:4L + 1L, ], 0.1)
ERR$xtp1 <- ERR$xtp1[, -1L]

# fragilityRow -------------------------------------------------------
test_that("fragilityRow", {
    input <- do.call(ridge, ARGS)
    fragilityRow(input) |> expect_no_error()
})

## Reference implementation: the per-electrode loop fragilityRow used before it was
## vectorised. Kept here so the rewrite stays pinned to the published behaviour.
fragilityRowLoop <- function(A, nSearch = 100, normalize = TRUE) {
    elecNum <- nrow(A)
    ek <- diag(elecNum)
    b <- matrix(c(0, -1), 2L)
    fragNorm <- rep(0L, elecNum)
    omvec <- seq(0L, 1L, length.out = nSearch + 1L)[-1L]
    lambdas <- sqrt(1 - omvec^2) + omvec * 1i
    iMats <- lapply(lambdas, \(L) solve(A - L * ek))
    for (i in seq_len(elecNum)) {
        minNorm <- 100000
        item <- ek[i, , drop = FALSE]
        for (k in seq_len(nSearch)) {
            argument <- item %*% iMats[[k]]
            B <- rbind(Im(argument), Re(argument))
            prov <- t(B) %*% solve(B %*% t(B)) %*% b
            provNorm <- norm(prov, type = "2")
            if (provNorm < minNorm) minNorm <- provNorm
        }
        fragNorm[i] <- minNorm
    }
    if (!normalize) return(fragNorm)
    maxf <- max(fragNorm)
    (maxf - fragNorm) / maxf
}

## Reference implementation: the per-electrode ridge, refitting the SVD at every
## lambda, as published before ridgePrep/ridgeFit split the two apart.
ridgeLoop <- function(xt, xtp1, lambda) {
    Xsv <- svd(xt); d <- Xsv$d; u <- Xsv$u; v <- Xsv$v
    p <- nrow(xt); n <- ncol(xt); lmbd <- n * lambda
    .cback <- function(i) {
        y <- xtp1[i, ]
        Lscaled <- lmbd * sum(y^2 / n)^-.5
        dw <- d / (d^2 + Lscaled)
        drop(u %*% (dw * t(v) %*% y))
    }
    A <- do.call(rbind, lapply(seq_len(p), .cback))
    structure(A, lambda = lambda,
              stable = (max(Mod(eigen(A, FALSE, TRUE)$values)) < 1))
}

test_that("ridge/ridgeSearch match the pre-factorisation loop", {
    set.seed(7L)
    for (n in c(8L, 25L, 60L)) {
        ## integrated data, so the stability bisection actually runs
        X <- t(apply(matrix(rnorm(n * 101L), n), 1L, cumsum))
        xt <- X[, 1L:100L]; xtp1 <- X[, 2L:101L]
        for (lam in c(1e-4, 0.1, 3)) {
            expect_equal(unclass(ridge(xt, xtp1, lam)),
                         unclass(ridgeLoop(xt, xtp1, lam)), tolerance = 1e-12)
            expect_identical(attr(ridge(xt, xtp1, lam), "stable"),
                             attr(ridgeLoop(xt, xtp1, lam), "stable"))
        }
        ## the search must pick the same lambda, not merely a stable one
        got <- ridgeSearch(xt, xtp1)
        low <- lam <- 1e-4; high <- 10; ref <- ridgeLoop(xt, xtp1, lam)
        if (!attr(ref, "stable")) for (i in seq_len(20L)) {
            l <- (low + high) * .5; At <- ridgeLoop(xt, xtp1, l)
            if (attr(At, "stable")) { high <- lam <- l; ref <- At } else low <- l
        }
        expect_equal(attr(got, "lambda"), lam)
        expect_equal(unclass(got), unclass(ref), tolerance = 1e-12)
    }
})

test_that("fragilityRow matches the pre-vectorisation loop", {
    set.seed(42L)
    for (n in c(5L, 12L, 30L)) {
        A <- matrix(rnorm(n * n, sd = 0.9 / sqrt(n)), n)
        A <- A * (0.97 / max(Mod(eigen(A)$values)))   # stable, as ridgeSearch guarantees
        expect_equal(fragilityRow(A), fragilityRowLoop(A), tolerance = 1e-10)
        expect_equal(
            fragilityRow(A, normalize = FALSE),
            fragilityRowLoop(A, normalize = FALSE),
            tolerance = 1e-10
        )
        expect_equal(fragilityRow(A, nSearch = 25L),
                     fragilityRowLoop(A, nSearch = 25L), tolerance = 1e-10)
    }
})

test_that("fragilityRow falls back when the eigenbasis is ill-conditioned", {
    ## Direct per-frequency solve: the exact path, no eigendecomposition involved.
    fragSolve <- function(A, nSearch = 100L) {
        n <- nrow(A); ek <- diag(n)
        om <- seq(0, 1, length.out = nSearch + 1L)[-1L]
        f <- rep(100000, n)
        for (z in sqrt(1 - om^2) + om * 1i) {
            M <- solve(A - z * ek)
            u <- Im(M); v <- Re(M)
            uu <- rowSums(u * u); vv <- rowSums(v * v); uv <- rowSums(u * v)
            f <- pmin(f, sqrt(uu / (uu * vv - uv^2)))
        }
        maxf <- max(f); (maxf - f) / maxf
    }
    ## Near-defective, so rcond(V) forces the fallback, but conjugated by a random S so
    ## the matrix stays dense -- a decoupled electrode would be degenerate instead, which
    ## is a different case (covered below).
    set.seed(11L)
    n <- 6L
    J <- diag(0.5, n); for (i in seq_len(n - 1L)) J[i, i + 1L] <- 1
    S <- matrix(rnorm(n * n), n)
    A <- S %*% J %*% solve(S)
    A <- A * (0.97 / max(Mod(eigen(A)$values)))

    expect_lt(rcond(eigen(A)$vectors), 1e-8)          # guard must reject the fast path
    expect_equal(fragilityRow(A, 50L), fragSolve(A, 50L), tolerance = 1e-10)
})

test_that("a degenerate system errors, as the published implementation did", {
    ## A diagonal A decouples every electrode, so each resolvent row has support on a
    ## single coordinate: Re and Im are parallel and no finite real perturbation
    ## satisfies both constraints. solve(B %*% t(B)) raised here before; returning the
    ## 1e5 starting value instead would normalise to 0 and report these electrodes as
    ## the *least* fragile in the montage.
    expect_error(fragilityRow(diag(0.5, 3L)), "degenerate")
    expect_error(fragilityRow(diag(0.5, 3L), normalize = FALSE), "degenerate")

    J <- diag(0.5, 6L); J[1L, 2L] <- J[2L, 3L] <- 1   # electrodes 4-6 decoupled
    expect_error(fragilityRow(J, 50L), "degenerate")

    ## The floor is relative, not det > 0: parallel rows can land on a tiny *positive*
    ## determinant, which det > 0 would accept and the 1e5 cap would then hide.
    expect_true(any(vapply(seq(0, 1, length.out = 51L)[-1L], function(om) {
        M <- solve(diag(0.5, 3L) - (sqrt(1 - om^2) + om * 1i) * diag(3L))
        u <- Im(M); v <- Re(M)
        uu <- rowSums(u * u); vv <- rowSums(v * v); uv <- rowSums(u * v)
        any(uu * vv - uv^2 > 0)
    }, logical(1L))))
})

test_that("fragilityRow is silent on well-conditioned input", {
    set.seed(3L)
    A <- matrix(rnorm(36L, sd = 0.9 / 6), 6L)
    A <- A * (0.97 / max(Mod(eigen(A)$values)))
    expect_no_warning(fragilityRow(A, 50L))
    expect_no_error(fragilityRow(A, 50L))
})

# ridge ------------------------------------------------------------------------
test_that("ridge/ridgeR2", {
    do.call(ridge, ERR) |> expect_error()
    A <- do.call(ridge, ARGS) |> expect_no_error()
    do.call(ridgeR2, c(ARGS[-3L], list(A))) |> expect_no_error()
})

# ridgeSearch -------------------------------------------------
test_that("ridgeSearch", {
    do.call(ridgeSearch, c(ERR[-3L])) |> expect_error()
    do.call(ridgeSearch, c(ARGS[-3L])) |> expect_no_error()
})


# internal data -------------------------------------------------
test_that("Data consistency across versions", {
    set.seed(1)
    data <- matrix(rnorm(800), ncol = 40)
    window <- 10
    step <- 5
    lambda <- 0.1
    frag <- calcAdjFrag(epoch = data, window = window, step = step, lambda = lambda)
    expect_equal(frag, testFrag)
})


test_that("Data consistency across versions for parallel computing", {
    cl <- parallel::makeCluster(2, type = "SOCK")
    doSNOW::registerDoSNOW(cl)
    on.exit(parallel::stopCluster(cl))

    set.seed(1)
    data <- matrix(rnorm(800), ncol = 40)
    window <- 10
    step <- 5
    lambda <- 0.1
    frag <- calcAdjFrag(epoch = data, window = window, step = step, lambda = lambda, parallel = TRUE)
    expect_equal(frag, testFrag)
})
