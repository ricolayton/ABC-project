##  2017-10-12, 2017-10-16:

##  Approximate Confidence and Prediction Intervals based on
##  asymptotic normality

#h <- function (year, coef, a) {
#    b0 <- coef[1]; b1 <- coef[2]; theta <- coef[3]
#    b0 + b1*2^((year-a)/theta)
#}
#h(dpaRf.df$year, coef(dpaRf.nls), max(dpaRf.df$year))
#
#require(numDeriv)
#
#Anum <- function (year, coef, a) {
#    jacobian(h, coef, year=year, a=a)
#}
#
#A1 <- Anum(dpaRf.df$year, coef(dpaRf.nls), max(dpaRf.df$year))

Afun <- function (year, coef, a) {
    n <- length(year)
    b0 <- coef[1]; b1 <- coef[2]; theta <- coef[3]
    deriv2 <- 2^((year-a)/theta)
    deriv3 <- (((-1)*b1*log(2)*(year-a))/theta^2)*2^((year-a)/theta)
    return(cbind(rep(1, n), deriv2, deriv3))
}

ConfInt <- function (modCal, year, yearNew, a)
{
    #modCal=Calibr(...), year=dpaRf.df$year, yearNew=-1000:2020, 
    #a=max(dpaRf.df$year)
    
    coef <- coef(modCal$nls)
    df <- length(year)-length(coef)
    sigma2 <- sum((modCal$predict - fitted(modCal$nls))^2)/df

    A <- Afun(year=year, coef=coef, a=a)
    A.inv <- solve(t(A)%*%A)
    
    yearNewPred <- predict(modCal$nls, newdata=data.frame(year=yearNew))
    A0 <- Afun(year=yearNew, coef=coef, a=a)
    se2 <- diag(A0%*%A.inv%*%t(A0))

    ci <- cbind(yearNewPred,
                yearNewPred - qt(0.975, df)*sqrt(sigma2*se2),
                yearNewPred + qt(0.975, df)*sqrt(sigma2*se2),
                yearNewPred - qt(0.975, df)*sqrt(sigma2 + sigma2*se2),
                yearNewPred + qt(0.975, df)*sqrt(sigma2 + sigma2*se2))
    dimnames(ci)[[2]] <- c("fit", "ci.lwr", "ci.upr", "pi.lwr", "pi.upr")

    inv.fun2.cilo <- splinefun(ci[, 2], yearNew)
    inv.fun2.ciup <- splinefun(ci[, 3], yearNew)
    inv.fun2.pilo <- splinefun(ci[, 4], yearNew)
    inv.fun2.piup <- splinefun(ci[, 5], yearNew)

    ci.cal <- cbind(inv.fun(y=yearNewPred, coef=coef, a=a),
                    inv.fun2.cilo(yearNewPred),
                    inv.fun2.ciup(yearNewPred),
                    inv.fun2.pilo(yearNewPred),
                    inv.fun2.piup(yearNewPred))
    dimnames(ci.cal)[[2]] <- c("fit", "ci.lwr", "ci.upr", "pi.lwr", "pi.upr")

    return(list(A=A,
                A0=A0,
                ci=ci,
                ci.cal=ci.cal))
}

##  Confidence Intervals and Prediction Intervals based on bootstrapping
##  TBD!

if (FALSE) {

    load("dataPA.RData")

    library(randomForest)
    
    set.seed(111)
    dpa.rf <- randomForest(year ~ ., data=dpa, importance=TRUE)
    dpa.rf
    
    plot(dpa.rf)
    
    varImpPlot(dpa.rf)
    
    ## Calibration
    
    dpaRf.year <- dpa$year
    dpaRf.year.pred <- predict(dpa.rf, newdata=dpa)
    
    dpaRf.df <- data.frame(year = dpaRf.year, #max(dpaRf.year)-dpaRf.year, 
                           year.pred = dpaRf.year.pred)
    
    require(MASS)
    dpaRf.start <- c(b0=-4000, b1=6200, theta=3000)    # b0 ... Endgeweicht
                                                       # b1 ... Gewichtsdifferenz
                                                       # theta ... Halbwertszeit
    dpaRf.nls <- nls(year.pred ~ b0 + b1*2^((year-max(dpaRf.year))/theta), 
                       data=dpaRf.df, start=dpaRf.start, trace=TRUE)
    dpaRf.nls
    
    plot(year.pred ~ year, data=dpaRf.df)
    #lines(0:3000, predict(dpaRf.nls, newdata=data.frame(year=0:3000)), col=4)
    lines(-1000:2020, predict(dpaRf.nls, newdata=data.frame(year=-1000:2020)),
          col=4)
    abline(h=coef(dpaRf.nls)[1], col=4, lty=2)

    h <- function (year, coef, a) {
        b0 <- coef[1]; b1 <- coef[2]; theta <- coef[3]
        b0 + b1*2^((year-a)/theta)
    }
    h(dpaRf.df$year, coef(dpaRf.nls), max(dpaRf.df$year))

    require(numDeriv)

    Anum <- function (year, coef, a) {
        jacobian(h, coef, year=year, a=a)
    }

    A1 <- Anum(dpaRf.df$year, coef(dpaRf.nls), max(dpaRf.df$year))

    Afun <- function (year, coef, a) {
        n <- length(year)
        b0 <- coef[1]; b1 <- coef[2]; theta <- coef[3]
        deriv2 <- 2^((year-a)/theta)
        deriv3 <- (((-1)*b1*log(2)*(year-a))/theta^2)*2^((year-a)/theta)
        return(cbind(rep(1, n), deriv2, deriv3))
    }

    A2 <- Afun(dpaRf.df$year, coef(dpaRf.nls), max(dpaRf.df$year))

    # A1 == A2, o.k.!

    # Confidence and Prediction Interval:

    # deviance(dpaRf.nls) == sum((dpaRf.df$year.pred - fitted(dpaRf.nls))^2)

    se.mod <- sqrt(sum((dpaRf.df$year.pred -
                        fitted(dpaRf.nls))^2)/(length(dpaRf.df$year)-3))
    A0 <- Afun(-1000:2020, coef(dpaRf.nls), max(dpaRf.df$year))
    A.inv <- solve(t(A2)%*%A2)
    se <- sqrt(diag(A0%*%A.inv%*%t(A0)))
    ci <- cbind(predict(dpaRf.nls, newdata=data.frame(year=-1000:2020))+
                qt(0.975, length(dpaRf.df$year)-3)*se.mod*se,
                predict(dpaRf.nls, newdata=data.frame(year=-1000:2020))-
                qt(0.975, length(dpaRf.df$year)-3)*se.mod*se)

    matlines(-1000:2020, ci, col=4, lty=2)

    pi <- cbind(predict(dpaRf.nls, newdata=data.frame(year=-1000:2020))+
                qt(0.975, length(dpaRf.df$year)-3)*
                sqrt(se.mod^2 + (se.mod*se)^2),
                predict(dpaRf.nls, newdata=data.frame(year=-1000:2020))-
                qt(0.975, length(dpaRf.df$year)-3)*
                sqrt(se.mod^2 + (se.mod*se)^2))

    matlines(-1000:2020, pi, col=4, lty=3)

    # o.k.!

    inv.fun2 <- splinefun(predict(dpaRf.nls,
                                  newdata=data.frame(year=-1000:2020)),
                          -1000:2020)
    inv.fun2.cilo <- splinefun(ci[, 2], -1000:2020)
    inv.fun2.ciup <- splinefun(ci[, 1], -1000:2020)
    inv.fun2.pilo <- splinefun(pi[, 2], -1000:2020)
    inv.fun2.piup <- splinefun(pi[, 1], -1000:2020)

    plot(dpaRf.year, 
         inv.fun(dpaRf.df$year.pred, coef(dpaRf.nls), a = max(dpaRf.year)))
    abline(0, 1, col=2)

    dpaRf.nls.yearNew.pred <- predict(dpaRf.nls,
                                      newdata=data.frame(year=-1000:2020))
    
    ci.cal <- cbind(inv.fun2.pilo(dpaRf.nls.yearNew.pred),
                    inv.fun2.cilo(dpaRf.nls.yearNew.pred),
                    inv.fun2.ciup(dpaRf.nls.yearNew.pred),
                    inv.fun2.piup(dpaRf.nls.yearNew.pred))

    matlines(-1000:2020, ci.cal, col=c(4, 3, 3, 4), lty=c(3, 2, 2, 3))

    
    # This script gives an example of the procedure to construct a 
    # prediction interval
    # for a linear regression model using a bootstrap method.
    # The method is the one
    # described in Section 6.3.3 of Davidson and Hinckley (1997),
    # _Bootstrap Methods and Their Application_.
    
    
    #rm(list=ls())
    set.seed(12344321)
    library(MASS)
    library(Hmisc)
    
    # Generate bivariate regression data
    x <- runif(n=100,min=0,max=100)
    y <- 1 + x + (rexp(n=100,rate=0.25)-4)
    
    my.reg <- lm(y~x, x=TRUE)
    summary(my.reg)
    
    # Predict y for x=78:
    y.p <- coef(my.reg)["(Intercept)"] + coef(my.reg)["x"]*78
    y.p
    
    # Create adjusted residuals
    leverage <- influence(my.reg)$hat    # <=> diag(X%*%X.inv%*%t(X))
    my.s.resid <- residuals(my.reg)/sqrt(1-leverage)
    my.s.resid <- my.s.resid - mean(my.s.resid)
    
    
    reg <- my.reg
    s <- my.s.resid
    
    the.replication <- function(reg,s,x_Np1=0){
      # Make bootstrap residuals
      ep.star <- sample(s,size=length(reg$residuals),replace=TRUE)
    
      # Make bootstrap Y
      y.star <- fitted(reg)+ep.star
    
      # Do bootstrap regression
      x <- model.frame(reg)[,2]
      bs.reg <- lm(y.star~x)
    
      # Create bootstrapped adjusted residuals
      bs.lev <- influence(bs.reg)$hat
      bs.s   <- residuals(bs.reg)/sqrt(1-bs.lev)
      bs.s   <- bs.s - mean(bs.s)
    
      # Calculate draw on prediction error
      xb.xb <- coef(my.reg)["(Intercept)"] - coef(bs.reg)["(Intercept)"] 
      xb.xb <- xb.xb + (coef(my.reg)["x"] - coef(bs.reg)["x"])*x_Np1
      return(unname(xb.xb + sample(bs.s,size=1)))
    }
    
    # Do bootstrap with 10,000 replications
    ep.draws <- replicate(n=10000,the.replication(reg=my.reg,s=my.s.resid,
                                                  x_Np1=78))
    
    # Create prediction interval
    y.p+quantile(ep.draws,probs=c(0.05,0.95))
    
    # prediction interval using normal assumption
    predict(my.reg,newdata=data.frame(x=78),interval="prediction",level=0.90)
    
    
    # Quick and dirty Monte Carlo to see which prediction interval is better
    # That is, what are the 5th and 95th percentiles of Y_{N+1}
    # 
    # To do it properly, I guess we would want to do the whole procedure above
    # 10,000 times and then see what percentage of the time each prediction 
    # interval covered Y_{N+1}
    
    y.np1 <- 1 + 78 + (rexp(n=10000,rate=0.25)-4)
    quantile(y.np1,probs=c(0.05,0.95))

}
