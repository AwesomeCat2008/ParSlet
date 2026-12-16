# Train/test denoising check on the SparseDOSSA2 simulations: Wilcoxon
# p-values of the top 10% taxa ranked by Gini importance alone versus by
# Gini * prevalence^2.5 (ParSlet default). Plotted by Fig6_simulated_denoise.R.
#
# Run from the repository root:
#   Rscript Run_Fig6_simulated_denoise_power.R            # all effect sizes
#   Rscript Run_Fig6_simulated_denoise_power.R 0.2        # only effect size 0.2
# Reads  data/Stool<es>_f_2_0.2.csv and data/Spike_Stool<es>__f_2_0.2.csv
# Writes results/Simulated<es>_AUC_cross_power.csv

library(ggplot2)
library(randomForest)
library(pROC)
source("R/parslet.R")

alpha <- 2.5
effect_sizes <- c(0.01, 0.05, 0.2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) effect_sizes <- as.numeric(args)
dir.create("results", showWarnings = FALSE)

for (es in effect_sizes){
AUC = NULL
for (ff in c(0.2)){
  for (frac in c(0.1,0.3,0.5)){
    for (rea in 1:50){
      set.seed(rea)
      dat1_sub <- read.csv(file = paste("data/Stool",es,"_f_",2,'_',ff,'.csv',sep = ""),row.names = 1, header = T)
      meta_data <- read.csv(file = paste('data/Spike_Stool',es,'__f_',2,'_',ff,'.csv',sep = ""),row.names = 1, header = T)
      
      dat1_sub$status <- factor(dat1_sub$status)
      train_indices1 <- sample(1:nrow(dat1_sub), size = frac * nrow(dat1_sub))
      test_indices <-  sample(setdiff(1:nrow(dat1_sub),c(train_indices1)), size = 200)
        
      train_data1 <- dat1_sub[train_indices1, ]
      test_data <- dat1_sub[test_indices, ]
      
      set.seed(rea)
      rf_model <- randomForest(
        status ~ .,
        data = train_data1,
        importance = TRUE,
        probability = TRUE
      )
      importance_data <- as.data.frame(importance(rf_model))
      importance_data$Feature <- rownames(importance_data)
      
      top_n = floor(0.1*nrow(importance_data))
      top_features1 <- importance_data$Feature[order(importance_data$MeanDecreaseGini,decreasing = T)[1:top_n]]
      
      # ParSlet: rank by importance * prevalence^alpha, prevalence from training data
      prevalence <- parslet_prevalence(train_data1)
      top_features2 <- parslet_select(importance_data$MeanDecreaseGini,
                                      prevalence[importance_data$Feature],
                                      alpha = alpha, top_n = top_n,
                                      features = importance_data$Feature)
      
      train_data1[[ncol(train_data1)]] <- as.factor(train_data1[[ncol(train_data1)]])
      p_values1 <- sapply(top_features1, function(var) {
        test_result <- wilcox.test(train_data1[[var]] ~ train_data1$status)
        test_result$p.value
      })
      
      p_values11 <- sapply(top_features1, function(var) {
        test_result <- wilcox.test(test_data[[var]] ~ test_data$status)
        test_result$p.value
      })
      
      p_values2 <- sapply(top_features2, function(var) {
        test_result <- wilcox.test(train_data1[[var]] ~ train_data1$status)
        test_result$p.value
      })
      
      p_values21 <- sapply(top_features2, function(var) {
        test_result <- wilcox.test(test_data[[var]] ~ test_data$status)
        test_result$p.value
      })
      
      AUC = rbind(AUC,data.frame(AUC_a=p_values11-p_values1,AUC_g=p_values21-p_values2,ff=ff,frac=frac,rea=rea))
    }
  }
}
write.csv(AUC,file = paste("results/Simulated",es,"_AUC_cross_power.csv",sep = ""),row.names = F)
}

parslet_record_session("Run_Fig6_simulated_denoise_power")
