##  2017-10-16:

##  10-fold cross-validation

CvFun <- function (data, j=10, method="pls1", ...)
#                   nls.start=c(b0=-100, b1=2200, theta=700), ...)
{
    N <- nrow(data)
    CVsample <- sample(N)
    k <- N %/% j    # 1333 %/% 10 == 133
    l <- N %% j    # 1333 %% 10 == 3
    m <- j - l    # 7

    cv.err.oob <- rep(NA, j)
    cv.err.pred <- rep(NA, j)
    cv.err.cali <- rep(NA, j)
    ## d.train <- list()
    ## d.test <- list()
    cv.pred <- list()
    cv.cali <- list()

    for (i in 1:j) {
        if (i <= m) {
            sample.cv <- CVsample[(k*(i-1)+1):(k*i)]
        } else {
            sample.cv <- CVsample[(k*m+(k+1)*(i-1-m)+1):(k*m+(k+1)*(i-m))]
        }
        d <- data[-sample.cv, ]
        ## d.train[[i]] <- d
        dNew <- data[sample.cv, ]
        ## d.test[[i]] <- dNew
        if (method=="pls1") {
            d.mod <- plsr(year ~ NIR, data=d, ..., validation="none")
        } else if (method=="rf") {
            d.mod <- randomForest(year ~ ., data=d, ...)
            cv.err.oob[i] <- mean((predict(d.mod) - d$year)^2)
        } else {
            stop("Method '", method, "' not available!\n")
        }
        d.mod.cal <- try(Calibr(d.mod, d, dNew, ...), silent=TRUE)
        if (!inherits(d.mod.cal, "try-error")) {
        cv.err.pred[i] <- mean((d.mod.cal$predictNew - dNew$year)^2,
                               na.rm=TRUE)
        cv.pred[[i]] <- d.mod.cal$predictNew
        cv.err.cali[i] <- mean((d.mod.cal$calibrateNew - dNew$year)^2,
                               na.rm=TRUE)
        cv.cali[[i]] <- d.mod.cal$calibrateNew
        } else {
          # If calibration failed, we still want the RF prediction (uncallibrated)
          message(paste("Fold", i, "Calibration failed. Using raw predictions."))
          
          Pred <- predict(d.mod, newdata=dNew)
          # Ensure Pred is a vector even if model is PLS
          if (length(dim(Pred)) > 0) { Pred <- Pred[, , 1] } 
          
          cv.err.pred[i] <- mean((Pred - dNew$year)^2, na.rm=TRUE)
          cv.pred[[i]] <- Pred
          cv.err.cali[i] <- NA # We can't calculate calibrated error if it failed
          cv.cali[[i]] <- rep(NA, nrow(dNew))
        }
    }

    return(list(CVsample = CVsample, 
                cv.err.oob = cv.err.oob,
                cv.err.pred = cv.err.pred,
                cv.err.cali = cv.err.cali,
                cv.pred = cv.pred,
                cv.cali = cv.cali))
    
}
    
##  treewise cross-validation (2020-02-19):

CvFunTree <- function (data, tree, method="pls1", calibrate=FALSE, ...)
{
    treeUnique <- unique(tree)
    N <- length(treeUnique)

    cv.err.oob <- rep(NA, N)
    cv.err.pred <- rep(NA, N)
    cv.err.cali <- rep(NA, N)
    predictOob <- predictNew <- calibrateNew <- list()

    for (i in 1:N) {
        train.cv <- which(tree!=treeUnique[i])
        test.cv <- which(tree==treeUnique[i])
        d <- data[train.cv, ]
        dNew <- data[test.cv, ]
        if (method=="pls1") {
            d.mod <- plsr(year ~ NIR, data=d, ..., validation="none")
        } else if (method=="rf") {
            d.mod <- randomForest(year ~ ., data=d)
            PredOob <- predict(d.mod)
            cv.err.oob[i] <- mean((PredOob - d$year)^2)
            predictOob[[i]] <- PredOob
            names(predictOob)[i] <- treeUnique[i]
        } else {
            stop("Method '", method, "' not available!\n")
        }
        if (calibrate) {
            d.mod.cal <- Calibr(d.mod, d, dNew, ...)
        } else {
            d.mod.cal <- list()
            Pred <- predict(d.mod, newdata=dNew)
            if (length(dim(Pred)) > 0) {
                d.mod.cal$predictNew <- Pred[, , ncomp]
            } else {
                d.mod.cal$predictNew <- Pred
            }
        }
        cv.err.pred[i] <- mean((d.mod.cal$predictNew - dNew$year)^2,
                               na.rm=TRUE)
        predictNew[[i]] <- d.mod.cal$predictNew
        names(predictNew)[i] <- treeUnique[i]
        if (calibrate) {
            cv.err.cali[i] <- mean((d.mod.cal$calibrateNew - dNew$year)^2,
                                   na.rm=TRUE)
            calibrateNew[[i]] <- d.mod.cal$calibrateNew
            names(calibrateNew)[i] <- treeUnique[i]
        }
    }

    return(list(predictOob = predictOob,
                predictNew = predictNew,
                calibrateNew = calibrateNew,
                cv.err.oob = cv.err.oob,
                cv.err.pred = cv.err.pred,
                cv.err.cali = cv.err.cali))
    
}
    

##  n-fold treewise cross-validation (2020-06-02):

IndexGen <- function (tree, treeUnique, whichTrees)
{
    indexTest <- c()
    N <- length(whichTrees)
    for (i in 1:N) {
        indexTest <- c(indexTest, which(tree==treeUnique[whichTrees[i]]))
    }
    trainSet <- (1:length(tree))[-indexTest]
    return(list(trainSet=trainSet,
                testSet=indexTest))
}

TrainTestGen <- function (tree, nfold)
{
    treeUnique <- unique(tree)
    N <- length(treeUnique)
    base <- rep(N%/%nfold, nfold)
    plus <- rep(c(1, 0), c(N%%nfold, nfold-(N%%nfold)))
    numTree <- c(0, cumsum(base+plus))
    randomize <- sample(N)
    train <- test <- list()
    for (i in 1:nfold) {
        res <- IndexGen(tree, treeUnique,
                        randomize[(numTree[i]+1):numTree[i+1]])
        train[[i]] <- res$trainSet
        test[[i]] <- res$testSet
    }
    return(list(train=train,
                test=test))
}

CvFunTreeNfold <- function (data, tree, nfold, 
                            method="pls1", calibrate=FALSE, ...)
{
    if (nfold <= 1) stop("This doesn't make sense!")
    
    ttg <- TrainTestGen(tree, nfold)
     
    cv.err.oob <- rep(NA, nfold)
    cv.err.pred <- rep(NA, nfold)
    cv.err.cali <- rep(NA, nfold)
    predictOob <- predictNew <- calibrateNew <- list()

    for (i in 1:nfold) {
        d <- data[ttg$train[[i]], ]
        dNew <- data[ttg$test[[i]], ]
        if (method=="pls1") {
            d.mod <- plsr(year ~ NIR, data=d, ..., validation="none")
        } else if (method=="rf") {
            d.mod <- randomForest(year ~ ., data=d)
            PredOob <- predict(d.mod)
            cv.err.oob[i] <- mean((PredOob - d$year)^2)
            predictOob[[i]] <- PredOob
            #names(predictOob)[i] <- treeUnique[i]
        } else {
            stop("Method '", method, "' not available!\n")
        }
        if (calibrate) {
            d.mod.cal <- Calibr(d.mod, d, dNew, ...)
        } else {
            d.mod.cal <- list()
            Pred <- predict(d.mod, newdata=dNew)
            if (length(dim(Pred)) > 0) {
                d.mod.cal$predictNew <- Pred[, , ncomp]
            } else {
                d.mod.cal$predictNew <- Pred
            }
        }
        cv.err.pred[i] <- mean((d.mod.cal$predictNew - dNew$year)^2,
                               na.rm=TRUE)
        predictNew[[i]] <- d.mod.cal$predictNew
        #names(predictNew)[i] <- treeUnique[i]
        if (calibrate) {
            cv.err.cali[i] <- mean((d.mod.cal$calibrateNew - dNew$year)^2,
                                   na.rm=TRUE)
            calibrateNew[[i]] <- d.mod.cal$calibrateNew
            #names(calibrateNew)[i] <- treeUnique[i]
        }
    }

    return(list(trainTestSet = ttg,
                predictOob = predictOob,
                predictNew = predictNew,
                calibrateNew = calibrateNew,
                cv.err.oob = cv.err.oob,
                cv.err.pred = cv.err.pred,
                cv.err.cali = cv.err.cali))
    
}
    

if (FALSE) {

    source("rfCalibrPA.R")
    #source("rfCIsPA.R")
    
    load("dataPA.RData")

    library(randomForest)
    
    set.seed(1975)
    j <- 10
    N <- nrow(dpa)
    CVsample <- sample(N)
    k <- N %/% j    # 1333 %/% 10 == 133
    l <- N %% j    # 1333 %% 10 == 3
    m <- j - l    # 7

    cv.err.oob <- rep(NA, 10)
    cv.err.pred <- rep(NA, 10)
    cv.err.cali <- rep(NA, 10)

    for (i in 1:j) {
        if (i <= m) {
            sample.cv <- CVsample[(k*(i-1)+1):(k*i)]
            #cat((k*(i-1)+1), (k*i), length(sample.cv), "\n")
        } else {
            sample.cv <- CVsample[(k*m+(k+1)*(i-1-m)+1):(k*m+(k+1)*(i-m))]
            #cat((k*m+(k+1)*(i-1-m)+1), (k*m+(k+1)*(i-m)),
            #    length(sample.cv), "\n")
        }
        d <- dpa[-sample.cv, ]
        dNew <- dpa[sample.cv, ]
        d.rf <- randomForest(year ~ ., data=d)
        cv.err.oob[i] <- mean((predict(d.rf) - d$year)^2)
        d.rf.cal <- Calibr(d.rf, d, dNew,
                           c(b0=-4000, b1=6200, theta=3000))
        cv.err.pred[i] <- mean((d.rf.cal$predictNew - dNew$year)^2)
        cv.err.cali[i] <- mean((d.rf.cal$calibrateNew - dNew$year)^2)
    }
    sqrt(mean(cv.err.oob))
    sqrt(mean(cv.err.pred))
    sqrt(mean(cv.err.cali))

    ##  2017-10-18:

    source("rfCalibrPA.R")
    source("rfCIsPA.R")
    
    load("dataPA.RData")

    library(pls)

    dpa.pls1 <- plsr(year ~ NIR, data=dpaPls1, ncomp=16,
                     validation="none")
    #dpa.pls1.pred <- predict(dpa.pls1, dpaPls1)
    dpa.pls1.cali <- Calibr(dpa.pls1, dpaPls1,
                            nls.start=c(b0=-100, b1=2200, theta=700))

    dpa.pls1.ci <- ConfInt(modCal=dpa.pls1.cali,
                           year=dpaPls1$year,
                           yearNew=-1000:2020,
                           a=max(dpaPls1$year))
    
    plot(dpaPls1$year, dpa.pls1.cali$predict)
    matlines(-1000:2020, dpa.pls1.ci$ci, col=4, lty=c(1, 2, 2, 3, 3))
    
    plot(dpaPls1$year, dpa.pls1.cali$calibrate)
    #abline(0, 1, col=3)
    matlines(-1000:2020, dpa.pls1.ci$ci.cal,
             col=c(2, 3, 3, 4, 4), lty=c(1, 2, 2, 3, 3))

    dpaPls1Cv <- CvFun(data=dpaPls1, j=10, method="xyz")    # o.k.!

    set.seed(1975)
    dpaPls1Cv <- CvFun(data=dpaPls1, j=10, method="pls1",
                       nls.start=c(b0=-100, b1=2200, theta=700),
                       ncomp=16)

    sqrt(mean(dpaPls1Cv$cv.err.pred))
    sqrt(mean(dpaPls1Cv$cv.err.cali))

    library(randomForest)
    
    set.seed(1975)
    dpaRfCv <- CvFun(data=dpa, j=10, method="rf",
                     nls.start=c(b0=-4000, b1=6200, theta=3000))    # o.k.!

    sqrt(mean(dpaRfCv$cv.err.oob))
    sqrt(mean(dpaRfCv$cv.err.pred))
    sqrt(mean(dpaRfCv$cv.err.cali))
}


