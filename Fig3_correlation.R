library(ggplot2)
library(randomForest)
library(pROC)
library(dplyr)
library(tidyr)
library(reshape2)
library(ggpubr)
library(paletteer)

setwd("/Users/yrx/Downloads/feature_selection/code")

features <- read.csv(file = "../results/Simulated0.01_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <-  length(unique(features$frac))
pdf1 <- list()
index <- 1

for (ffs in c(0.05,0.1,0.2)){
  dat1 <- NULL
  dat1_sub <- read.csv(file = paste("../data/Stool0.01_f_",2,'_',ffs,'.csv',sep = ""),row.names = 1, header = T)
  for (rea in 1:10){
    for (i in 1:ngroup){
        features_sub <- features[features$rea==rea & features$ff==ffs,]
        i1 <- features_sub$frac == unique(features_sub$frac)[i]
        g1 <-  features_sub$MeanDecreaseGini[i1]
        a1 <-  features_sub$MeanDecreaseAccuracy[i1]
        sorted_indicesg1 <- order(g1,decreasing = T)
        sorted_indicesa1 <- order(a1,decreasing = T)

        # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
        data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

        r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1],data_rich$species)])

        top_n = floor(0.1*length(g1))
        
        dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n],richness=r1[sorted_indicesg1[1:top_n]]))

    }
  }
  
  new_df <- dat1 %>%
    group_by(features) %>%
    summarise(
      frequency = n(),           # Count the frequency of each feature
      mean_richness = mean(richness, na.rm = TRUE)  # Compute the mean richness
    )
  
  new_df$frequency <- new_df$frequency/10/ngroup
  new_df <- new_df %>%
    mutate(transformed_richness = mean_richness^(2.5))
  
  fit <- lm(frequency ~ transformed_richness, data = new_df)
  new_df <- new_df %>%
    mutate(fitted_values = predict(fit, newdata = .))
  
  pdf1[[index]] <- ggplot(new_df, aes(mean_richness, frequency)) +
    geom_point(color="#0F7BA2FF",size=2,alpha=0.6) +
    geom_line(aes(y = fitted_values), color = "#DD5129FF", size = 1) +
    theme_bw()+xlab("")+ylab("")+labs(title = paste("Fraction of spiking-in:", ffs))+
    theme(
      plot.title = element_text(hjust = 0.5, size = 8),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold.italic", size = 10),
      strip.background = element_blank(),
      axis.text.x = element_text(size = 8,color = 'black'),
      axis.text.y = element_text(size = 8,color = 'black'),
      #strip.text.x = element_blank(),
      axis.ticks = element_line(size = 0.2),
      legend.position = "none")
  
  index <- index + 1
}

pdf1[[1]] <- pdf1[[1]] + ylab("Frequency")

p1 = do.call(ggarrange, c(pdf1, list(labels = c("a", "b", "c"),ncol = 3, nrow = 1),align="hv"))

##############################
features <- read.csv(file = "../results/Simulated0.05_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <-  length(unique(features$frac))
pdf1 <- list()
index <- 1

for (ffs in c(0.05,0.1,0.2)){
  dat1 <- NULL
  dat1_sub <- read.csv(file = paste("../data/Stool0.05_f_",2,'_',ffs,'.csv',sep = ""),row.names = 1, header = T)
  for (rea in 1:10){
    for (i in 1:ngroup){
      features_sub <- features[features$rea==rea & features$ff==ffs,]
      i1 <- features_sub$frac == unique(features_sub$frac)[i]
      g1 <-  features_sub$MeanDecreaseGini[i1]
      a1 <-  features_sub$MeanDecreaseAccuracy[i1]
      sorted_indicesg1 <- order(g1,decreasing = T)
      sorted_indicesa1 <- order(a1,decreasing = T)
      
      # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
      data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

      r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1],data_rich$species)])
      
      top_n = floor(0.1*length(g1))
      
      dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n],richness=r1[sorted_indicesg1[1:top_n]]))
      
    }
  }
  
  new_df <- dat1 %>%
    group_by(features) %>%
    summarise(
      frequency = n(),           # Count the frequency of each feature
      mean_richness = mean(richness, na.rm = TRUE)  # Compute the mean richness
    )
  
  new_df$frequency <- new_df$frequency/10/ngroup
  new_df <- new_df %>%
    mutate(transformed_richness = mean_richness^(2.5))
  
  fit <- lm(frequency ~ transformed_richness, data = new_df)
  new_df <- new_df %>%
    mutate(fitted_values = predict(fit, newdata = .))
  
  pdf1[[index]] <- ggplot(new_df, aes(mean_richness, frequency)) +
    geom_point(color="#0F7BA2FF",size=2,alpha=0.6) +
    geom_line(aes(y = fitted_values), color = "#DD5129FF", size = 1) +
    theme_bw()+xlab("")+ylab("")+
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold.italic", size = 10),
      strip.background = element_blank(),
      axis.text.x = element_text(size = 8,color = 'black'),
      axis.text.y = element_text(size = 8,color = 'black'),
      #strip.text.x = element_blank(),
      axis.ticks = element_line(size = 0.2),
      legend.position = "none")
  
  index <- index + 1
}

pdf1[[1]] <- pdf1[[1]] + ylab("Frequency")

p2 = do.call(ggarrange, c(pdf1, list(labels = c("d", "e", "f"),ncol = 3, nrow = 1),align="hv"))


#############################################
features <- read.csv(file = "../results/Simulated0.2_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <-  length(unique(features$frac))
pdf1 <- list()
index <- 1

for (ffs in c(0.05,0.1,0.2)){
  dat1 <- NULL
  dat1_sub <- read.csv(file = paste("../data/Stool0.2_f_",2,'_',ffs,'.csv',sep = ""),row.names = 1, header = T)
  for (rea in 1:10){
    for (i in 1:ngroup){
      features_sub <- features[features$rea==rea & features$ff==ffs,]
      i1 <- features_sub$frac == unique(features_sub$frac)[i]
      g1 <-  features_sub$MeanDecreaseGini[i1]
      a1 <-  features_sub$MeanDecreaseAccuracy[i1]
      sorted_indicesg1 <- order(g1,decreasing = T)
      sorted_indicesa1 <- order(a1,decreasing = T)
      
      # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
      data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

      r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1],data_rich$species)])
      
      top_n = floor(0.1*length(g1))
      
      dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n],richness=r1[sorted_indicesg1[1:top_n]]))
      
    }
  }
  
  new_df <- dat1 %>%
    group_by(features) %>%
    summarise(
      frequency = n(),           # Count the frequency of each feature
      mean_richness = mean(richness, na.rm = TRUE)  # Compute the mean richness
    )
  
  new_df$frequency <- new_df$frequency/10/ngroup
  new_df <- new_df %>%
    mutate(transformed_richness = mean_richness^(2.5))
  
  fit <- lm(frequency ~ transformed_richness, data = new_df)
  new_df <- new_df %>%
    mutate(fitted_values = predict(fit, newdata = .))
  
  pdf1[[index]] <- ggplot(new_df, aes(mean_richness, frequency)) +
    geom_point(color="#0F7BA2FF",size=2,alpha=0.6) +
    geom_line(aes(y = fitted_values), color = "#DD5129FF", size = 1) +
    theme_bw()+xlab("Prevalence")+ylab("")+
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold.italic", size = 10),
      strip.background = element_blank(),
      axis.text.x = element_text(size = 8,color = 'black'),
      axis.text.y = element_text(size = 8,color = 'black'),
      #strip.text.x = element_blank(),
      axis.ticks = element_line(size = 0.2),
      legend.position = "none")
  
  index <- index + 1
}

pdf1[[1]] <- pdf1[[1]] + ylab("Frequency")

p3 = do.call(ggarrange, c(pdf1, list(labels = c("g", "h", "i"),ncol = 3, nrow = 1),align="hv"))

p4 = ggarrange(p1,p2,p3,ncol = 1,nrow=3,align = "hv")
print(p4)

ggsave(p4,file=paste("../figs/Simulated_correlation2.png",sep = ""))

features <- read.csv("../results/Simulated0.05_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <- length(unique(features$frac))
dat1 <- NULL
dat1_sub <- read.csv("../data/Stool0.05_f_2_0.05.csv", row.names = 1)

for (rea in 1:10) {
  for (i in 1:ngroup) {
    features_sub <- features[features$rea == rea & features$ff == 0.05, ]
    i1 <- features_sub$frac == unique(features_sub$frac)[i]
    g1 <- features_sub$MeanDecreaseGini[i1]
    sorted_indicesg1 <- order(g1, decreasing = TRUE)
    
    # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
    data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

    r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1], data_rich$species)])
    
    top_n <- floor(0.1 * length(g1))
    dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n], richness = r1[sorted_indicesg1[1:top_n]]))
  }
}

new_df <- dat1 %>%
  group_by(features) %>%
  summarise(
    frequency = n(),
    mean_richness = mean(richness, na.rm = TRUE)
  )

new_df$frequency <- new_df$frequency / 10 / ngroup

features <- read.csv("../results/Simulated0.01_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <- length(unique(features$frac))
dat1 <- NULL
dat1_sub <- read.csv("../data/Stool0.01_f_2_0.1.csv", row.names = 1)

for (rea in 1:10) {
  for (i in 1:ngroup) {
    features_sub <- features[features$rea == rea & features$ff == 0.1, ]
    i1 <- features_sub$frac == unique(features_sub$frac)[i]
    g1 <- features_sub$MeanDecreaseGini[i1]
    sorted_indicesg1 <- order(g1, decreasing = TRUE)
    
    # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
    data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

    r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1], data_rich$species)])
    
    top_n <- floor(0.1 * length(g1))
    dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n], richness = r1[sorted_indicesg1[1:top_n]]))
  }
}

new_df <- dat1 %>%
  group_by(features) %>%
  summarise(
    frequency = n(),
    mean_richness = mean(richness, na.rm = TRUE)
  )

new_df$frequency <- new_df$frequency / 10 / ngroup

features <- read.csv("../results/Simulated0.2_features.csv")
if (!"prevalence" %in% names(features)) stop("features table has no prevalence column: re-run the Run_* script that writes it (it now saves training-set prevalence per run)")
ngroup <- length(unique(features$frac))
dat1 <- NULL
dat1_sub <- read.csv("../data/Stool0.2_f_2_0.2.csv", row.names = 1)

for (rea in 1:10) {
  for (i in 1:ngroup) {
    features_sub <- features[features$rea == rea & features$ff == 0.2, ]
    i1 <- features_sub$frac == unique(features_sub$frac)[i]
    g1 <- features_sub$MeanDecreaseGini[i1]
    sorted_indicesg1 <- order(g1, decreasing = TRUE)
    
    # Prevalence on this run's own training rows, saved by Run_Fig4_simulated_overlap.R
    data_rich <- data.frame(species = features_sub$Feature[i1], richness1 = features_sub$prevalence[i1])

    r1 <- as.numeric(data_rich$richness1[match(features_sub$Feature[i1], data_rich$species)])
    
    top_n <- floor(0.1 * length(g1))
    dat1 <- rbind(dat1, data.frame(features = sorted_indicesg1[1:top_n], richness = r1[sorted_indicesg1[1:top_n]]))
  }
}

new_df <- dat1 %>%
  group_by(features) %>%
  summarise(
    frequency = n(),
    mean_richness = mean(richness, na.rm = TRUE)
  )

new_df$frequency <- new_df$frequency / 10 / ngroup

cor_test_005 <- cor.test(new_df$mean_richness, new_df$frequency, method = "pearson")
cat("Fraction 0.05:\n")
cat("  Correlation =", round(cor_test_005$estimate, 3), "\n")
cat("  p-value     =", signif(cor_test_005$p.value, 3), "\n\n")
cor_test_01 <- cor.test(new_df$mean_richness, new_df$frequency, method = "pearson")
cat("Fraction 0.1:\n")
cat("  Correlation =", round(cor_test_01$estimate, 3), "\n")
cat("  p-value     =", signif(cor_test_01$p.value, 3), "\n\n")
cor_test_02 <- cor.test(new_df$mean_richness, new_df$frequency, method = "pearson")
cat("Fraction 0.2:\n")
cat("  Correlation =", round(cor_test_02$estimate, 3), "\n")
cat("  p-value     =", signif(cor_test_02$p.value, 3), "\n\n")
