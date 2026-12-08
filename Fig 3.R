# ============================================================================
# Fig 2
# ============================================================================

setwd('./')
library(xgboost) 
library(caret)  
library(pROC) 
library(vip)
library(caret)
library(future)
library(ggplot2)
library(dplyr)
plan("multisession", workers = 12)

tmp <- Reduce(intersect, list(pbmcDEG_d1, pbmcDEG_d2, BRAIN_d1, BRAIN_d2))


# PBMC --------------------------------------------------------------------

exprSet <- read.csv('.GSE249477_raw_count_normalize_1.csv_2.gz')
table(exprSet$Name) %>% sort() %>% tail()
rownames(exprSet) <- exprSet$Name
exprSet_pbmc <- exprSet[,str_detect(colnames(exprSet), 'TPM')]
x <- t(na.omit(exprSet_pbmc[tmp,]))
y <- c(rep(1, 21), rep(0, 21))


# KNN
rctrl1 <- rfeControl(method = "cv", number = 10, returnResamp = "all",functions = caretFuncs,saveDetails = TRUE)
knnProfile <- rfe(x, factor(ifelse(y == 0, 'Con', 'AD'), levels = c('AD', 'Con')), sizes = c(1:ncol(x)), method = "knn", 
                  trControl = trainControl(method = "cv",  
                                           classProbs = TRUE,number = 5,
                                           summaryFunction = twoClassSummary,
                                           preProc = c("center", "scale")), 
                  tuneGrid = data.frame(k = 1:10), rfeControl = rctrl1, metric = "ROC")
predictors(knnProfile)

results_df <- knnProfile$results
results_df$Accuracy <- results_df$Accuracy 
optimal_point <- results_df[which.max(results_df$Accuracy), ]






# XGBOOST
traindata <- list(data = as.matrix(x), label = y)
dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
res.xgb2 <- xgboost(data = dtrain, max_depth = 2, eta = 0.3, objective = 'binary:logistic', nround = 25)
xgb_importance2 <- xgb.importance(colnames(x), model = res.xgb2);xgb_importance2

plotdata <- xgb_importance2 %>% as.data.frame()
plotdata <- plotdata %>% arrange(desc(Importance))
plotdata$Feature <- factor(plotdata$Feature, levels = (plotdata$Feature))

# SVM-REF
selfcontrol <- rfeControl(functions = caretFuncs, method = "cv", number = 5) 
results <- rfe(x, factor(ifelse(y == 0, 'Con', 'AD'), levels = c('AD', 'Con')), 
               sizes = c(5:50), rfeControl = selfcontrol, method = "svmRadial", allowParallel = T)
print(results)
predictors(results)
plot(results, type=c("g", "o"))


var_imp <- varImp(results$fit, scale = TRUE) 
plotdata <- var_imp$importance %>% as.data.frame() %>% tibble::rownames_to_column('gene')
plotdata <- plotdata %>% arrange(desc(AD))
plotdata$gene <- factor(plotdata$gene, levels = (plotdata$gene))



PBMC_SVM <- predictors(results)
PBMC_XGB <- xgb_importance2$Feature
PBMC_KNN <- predictors(knnProfile)
Reduce(intersect, list(PBMC_SVM, PBMC_XGB, PBMC_KNN))



# brain -------------------------------------------------------------------

load('./GSE261050_Counts_metadata.Rdata')
x <- t(exprSet[tmp,])
y <- ifelse(meta$group == 'AD', 1, 0);y


# KNN
rctrl1 <- rfeControl(method = "cv", number = 5,returnResamp = "all",functions = caretFuncs,saveDetails = TRUE)
knnProfile <- rfe(x, factor(ifelse(y == 0, 'Con', 'AD'), levels = c('AD', 'Con')), sizes = c(1:ncol(x)), method = "knn", 
                  trControl = trainControl(method = "cv",  classProbs = TRUE), tuneGrid = data.frame(k = 1:10), rfeControl = rctrl1)
predictors(knnProfile)

results_df <- knnProfile$results
results_df$Accuracy <- results_df$Accuracy 
optimal_point <- results_df[which.max(results_df$Accuracy), ]

# XGBOOST
traindata <- list(data = as.matrix(x), label = y)
dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
res.xgb1 <- xgboost(data = dtrain, max_depth = 2, eta = 0.3, objective = 'binary:logistic', nround = 25)
xgb_importance1 <- xgb.importance(colnames(x), model = res.xgb1);xgb_importance1

plotdata <- xgb_importance1 %>% as.data.frame()
plotdata <- plotdata %>% arrange(desc(Gain))
plotdata$Feature <- factor(plotdata$Feature, levels = (plotdata$Feature))


# SVM-REF
selfcontrol <- rfeControl(functions = caretFuncs, method = "cv", number = 5)  
results <- rfe(x, factor(ifelse(y == 0, 'Con', 'AD'), levels = c('AD', 'Con')), sizes = c(5:50), 
               rfeControl = selfcontrol, method = "svmRadial", allowParallel = T)
predictors(results)
print(results)
var_imp <- varImp(results$fit, scale = TRUE)  


Brain_SVM <- predictors(results)
Brain_XGB <- xgb_importance1$Feature
Brain_KNN <- predictors(knnProfile)
Reduce(intersect, list(Brain_SVM, Brain_XGB, Brain_KNN))