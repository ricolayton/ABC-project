MyNegexp.SSival <-
function (mCall, data, LHS) 
{
    x <- eval(mCall[["x"]], data)
    x <- x - max(x)
    if (length(x) < 3L) 
        stop("at least 3 distinct 'x' values are needed")
    y <- eval(LHS, data)
    mx <- mean(x)
    b <- as.vector(lsfit(cbind(x - mx, -(x - mx)^2/2), y)$coef)
    rx <- range(x)
    xh <- mx + b[2L]/b[3L]
    if (prod(xh - rx) < 0) 
        if (xh - rx[1L] > rx[2L] - xh) 
            rx[2L] <- xh
        else rx[1L] <- xh
    x0 <- c(rx[1L], sum(rx)/2, rx[2L])
    dy <- diff(b[1L] + b[2L] * (x0 - mx) - (b[3L] * (x0 - mx)^2)/2)
    th <- -(x0[2L] - x0[1L])/log2(dy[1L]/dy[2L])
    b <- as.vector(lsfit(2^(x/th), y)$coef)
    pars <- list(b[1L], b[2L], th)
    names(pars) <- mCall[c("b0", "b1", "th")]
    print(unlist(pars))
    pars
}
