##  2017-10-12:

#require(MASS)
require(nls2)

inv.fun <- function (y, coef, a) 
{
    b0 <- coef[1]; b1 <- coef[2]; theta <- coef[3]
    x <- theta * log2((y - b0)/b1) + a
}

CalibrPred <- function (dmodRf, dmodNls, dnew, a, ncomp=1)
{
    Pred <- predict(dmodRf, newdata=dnew)
    if (length(dim(Pred)) > 0) {
        dmod.year.pred <- Pred[, , ncomp]
    } else {
        dmod.year.pred <- Pred
    }
    dmod.year.cali <- inv.fun(dmod.year.pred, coef(dmodNls), a)
    return(list(predict = dmod.year.pred,
                calibrate = dmod.year.cali))
}

Calibr <- function (dmod, d, dnew=NULL, a=max(d$year), ncomp=1)#, nls.start)
{
    Pred <- predict(dmod, newdata=d)
    if (length(dim(Pred)) > 0) {
        dmod.year.pred <- Pred[, , ncomp]
    } else {
        dmod.year.pred <- Pred
    }
    dmod.df <- data.frame(year = d$year, 
                          year.pred = dmod.year.pred)
    #dmod.nls <- nls(year.pred ~ b0 + b1*2^((year - max(d$year))/theta),
    #                data=dmod.df, start=nls.start)
    dmod.start <- getInitial(year.pred ~ MyNegexp(year, b0, b1, theta,
                                                  a), #max(d$year)),
                             data=dmod.df)
    dmod.grid <- expand.grid(list(b0 = seq(0.4*dmod.start$b0,
                                           1.6*dmod.start$b0, length=15),
                                  b1 = seq(0.9*dmod.start$b1,
                                           1.1*dmod.start$b1, length=15),
                                  theta = seq(0.8*dmod.start$theta,
                                              1.2*dmod.start$theta,
                                              length=20)))
    #dmod.nls <- nls(year.pred ~ MyNegexp(year, b0, b1, theta, max(d$year)),
    #                data=dmod.df)
    dmod.nls <- nls2(year.pred ~ b0 + b1 * 2^((year - a) / theta),
                     data = dmod.df,
                     start = dmod.grid,
                     algorithm = "brute-force")
    dmod.year.cali <- inv.fun(dmod.year.pred, coef(dmod.nls), a)
    if (is.null(dnew)) {
        dmod.year.pred.new <- NULL
        dmod.year.cali.new <- NULL
    } else {
        CalibrPredNew <- CalibrPred(dmod, dmod.nls, dnew, a, ncomp=ncomp)
        #dmod.year.pred.new <- predict(dmod, newdata=dnew)
        dmod.year.pred.new <- CalibrPredNew$predict
        #dmod.year.cali.new <- inv.fun(dmod.year.pred.new,
        #                              coef(dmod.nls), max(d$year))
        dmod.year.cali.new <- CalibrPredNew$calibrate
    }
    return(list(predict = dmod.year.pred,
                calibrate = dmod.year.cali,
                predictNew = dmod.year.pred.new,
                calibrateNew = dmod.year.cali.new,
                nls = dmod.nls,
                nls.start = dmod.start,
                nls.grid = dmod.grid))
}

Calibr2 <- function (true, pred, a=max(d$year))
{
    dmod.df <- data.frame(year = true, 
                          year.pred = pred)
    dmod.start <- getInitial(year.pred ~ MyNegexp(year, b0, b1, theta,
                                                  a), #max(d$year)),
                             data=dmod.df)
    dmod.grid <- expand.grid(list(b0 = seq(0.4*dmod.start$b0,
                                           1.6*dmod.start$b0, length=14),
                                  b1 = seq(0.9*dmod.start$b1,
                                           1.1*dmod.start$b1, length=14),
                                  theta = seq(0.8*dmod.start$theta,
                                              1.2*dmod.start$theta,
                                              length=25)))
    dmod.nls <- nls2(year.pred ~ b0 + b1 * 2^((year - a) / theta),
                     data = dmod.df,
                     start = dmod.grid,
                     algorithm = "brute-force")
    dmod.year.cali <- inv.fun(pred, coef(dmod.nls), a)
    return(list(predict = pred,
                calibrate = dmod.year.cali,
                nls = dmod.nls,
                nls.start = dmod.start,
                nls.grid = dmod.grid))
}

if (FALSE) {
##  2017-10-10:

load("dataPA.RData")

library(randomForest)

set.seed(111)
system.time(dpa.rf <- randomForest(year ~ ., data=dpa, importance=TRUE))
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

plot(dpaRf.year, 
     inv.fun(dpaRf.df$year.pred, coef(dpaRf.nls), a = max(dpaRf.year)))
abline(0, 1, col=2)

plot(dpa$year, predict(dpa.rf), 
     xlim=c(-2000, 2000), ylim=c(-2000, 2000))    # out-of-bag prediction
points(dpaNew$year, predict(dpa.rf, newdata=dpaNew), 
       col=2, pch=2)
points(dpaNew$year, 
       inv.fun(predict(dpa.rf, newdata=dpaNew), 
               coef(dpaRf.nls), a = max(dpaRf.year)),
       col=4, pch=2)
abline(0, 1, col=3)
legend("topleft", legend=c("Hallstatt predicted by RF", 
                           "Hallstatt add. calibrated"), pch=2, col=c(2, 4), 
       inset=0.05)

##  2017-10-12: o.k.!

    dpaRF.gesamt <- Calibr(dpa.rf, dpa, dpaNew,
                           c(b0=-4000, b1=6200, theta=3000))
    
#save(dpa.rf, file="rfPA.RData")
}

