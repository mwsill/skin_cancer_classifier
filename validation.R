#-----------------------------------------------------------------------------------
# prediction of the validation set
#
# Applies the final Random Forest and the final calibration model to the validation set.
# The predictions are stored in ./results
#------------------------------------------------------------------------------------
rm(list = ls())

library(randomForest)
library(glmnet)

load(file.path("results", "betas.RData"))
load(file.path("results", "rf.RData"))
load(file.path("results", "calfit.RData"))

validation <- anno$set == "validation"
anno <- anno[validation, ]
betas <- betas[rownames(rf$importance), validation]

scores <- predict(rf, t(betas), type = "prob")
probs <- predict(calfit$glmnet.fit, newx = scores, type = "response", s = calfit$lambda.min)[, , 1]

predictions <- data.frame(uuid = anno$uuid, diagnosis = anno$diagnosis,
                          predicted = colnames(probs)[max.col(probs, ties.method = "first")],
                          score = round(apply(probs, 1, max), 3))
print(table(score.0.9 = predictions$score >= 0.9))
write.csv(predictions, file.path("results", "validation_predictions.csv"), row.names = FALSE)
