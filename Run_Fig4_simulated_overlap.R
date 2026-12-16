# Random Forest importances on the SparseDOSSA2 simulations, used by
# Fig3_correlation.R, Fig4_simulated_overlap.R and the FigS1/FigS4 scripts.
#
# Run from the repository root:
#   Rscript Run_Fig4_simulated_overlap.R            # all effect sizes
#   Rscript Run_Fig4_simulated_overlap.R 0.2        # only effect size 0.2
# Reads  data/Stool<es>_f_2_<ff>.csv and data/Spike_Stool<es>__f_2_<ff>.csv
# Writes results/Simulated<es>_AUC.csv and results/Simulated<es>_features.csv

library(ggplot2)
library(randomForest)
library(pROC)
source("R/parslet.R")

effect_sizes <- c(0.01, 0.05, 0.2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) effect_sizes <- as.numeric(args)
dir.create("results", showWarnings = FALSE)

for (es in effect_sizes){
AUC = NULL
features = NULL

for (rea in 1:10){
  for (frac in seq(0.1, 1, length.out = 10)){
    for (ff in c(0.05,0.1,0.2)){
      set.seed(rea)
      dat1_sub <- read.csv(file = paste("data/Stool",es,"_f_",2,'_',ff,'.csv',sep = ""),row.names = 1, header = T)
      meta_data <- read.csv(file = paste('data/Spike_Stool',es,'__f_',2,'_',ff,'.csv',sep = ""),row.names = 1, header = T)

      dat1_sub$status <- factor(dat1_sub$status)

      dat1_sub <- dat1_sub[sample(1:nrow(dat1_sub), size = frac * ncol(dat1_sub)),]
      train_indices <- sample(1:nrow(dat1_sub), size = 0.8 * nrow(dat1_sub))
      train_data <- dat1_sub[train_indices, ]
      test_data <- dat1_sub[-train_indices, ]

      set.seed(rea)
      rf_model <- randomForest(
        status ~ .,
        data = train_data,
        importance = TRUE,
        probability = TRUE
      )
      predictions <- predict(rf_model, test_data, type = "prob")
      roc_curve <- roc(test_data$status, predictions[, 1])

      AUC = rbind(AUC,data.frame(AUC=as.numeric(auc(roc_curve)),ff=ff,frac=frac, rea=rea))

      importance_data <- as.data.frame(importance(rf_model))
      importance_data$Feature <- rownames(importance_data)
      importance_data$ff=ff
      importance_data$frac=frac
      importance_data$rank = rank(importance_data$MeanDecreaseGini)
      importance_data$rea = rea
      features = rbind(features,importance_data[,3:9])
    }
  }
}

write.csv(AUC,file = paste("results/Simulated",es,"_AUC.csv",sep = ""),row.names = F)
write.csv(features,file = paste("results/Simulated",es,"_features.csv",sep = ""),row.names = F)
}

parslet_record_session("Run_Fig4_simulated_overlap")
