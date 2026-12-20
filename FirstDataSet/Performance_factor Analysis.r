cat("\014")  #clear consol from code 
while (dev.cur() > 1) dev.off()  # clear all plot device 
rm(list = ls()) # clear all environment variables

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "Performance_factor_Analysis")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result_dir, "console_log.txt"), open = "wt")
sink(log_con, type = "output", split = TRUE)
pdf(file.path(result_dir, "plots.pdf"), width = 11, height = 8.5)

save_csv <- function(x, name) {
  df <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (!is.null(df)) {
    utils::write.csv(df, file.path(result_dir, paste0(name, ".csv")), row.names = TRUE)
  }
}

tryCatch({

#Performance under adverse Indoor Environmental quality
library(plyr)
library(ggplot2) #load ggplot 2 package for plotting
library(ggtext) # Load the ggtext package
library(psych)
library(patchwork)
# NOTE: kept as it is (file is not in this folder)
source("SecondDataSet/plotpdf.R")

#Read data and import it: The whall set of data. 
# data.df1  <- read.csv("BothdataSets/BothDataSetsfull-Cleaned-Cleaned.csv", header = TRUE)   #Load the raw data
data.df1  <- read.csv("FirstDataSet/First Data Set.csv", header = TRUE)   #Load the raw data
# data.df1 <- read.csv("SecondDataSet/SecondDataSetFull.csv", header = TRUE)   #Load the raw data
# data <- read_excel("BothDataSets.xlsx", sheet = "Sheet1")   #Load the raw data

#Factor analysis revield the factors are connected to the following" 
#MR1      [9,10,11,12]    ###Sensitivity to IEQ fuctuation #### مهم مهم جدا
#MR2      [13,14,15,16]    I can work effectivly (High performance)       #### مهم مهم جدا
#MR3      [17,18,19,20,21]   Effect on work performance due to change

data.df1<-na.omit(data.df1)

subset.MR1<-data.df1[,c(9,10,11,12)]; print(summary(subset.MR1))
subset.MR2<-data.df1[,c(13,14,15,16)]; print(summary(subset.MR2))
subset.MR3<-data.df1[,c(17,18,19,20,21)]; print(summary(subset.MR3))
save_csv(as.data.frame(summary(subset.MR1)), "summary_MR1_sensitivity")
save_csv(as.data.frame(summary(subset.MR2)), "summary_MR2_performance")
save_csv(as.data.frame(summary(subset.MR3)), "summary_MR3_effect")


qual_col = c(3, 4, 5, 6, 7, 8)

# "weighted.sd" takes the vector of values (x) and the weights (w), which are
# the loadings here, and returns the weighted standard deviation of the
# vector of values.
weighted.sd = function(x, w){
  sum.w <- sum(w)
  sum.w2 <- sum(w^2)
  mean.w <- sum(x * w) / sum(w)
  x.sd.w <- sqrt((sum.w / (sum.w^2 - sum.w2)) * sum(w * (x - mean.w)^2))
  return(x.sd.w)
}
# "re.scale" puts the scores back into the metric of the original questions.
re.scale <- function(f.scores, raw.data, loadings){
  fz.scores <- (f.scores + mean(f.scores))/(sd(f.scores))
  means <- apply(raw.data, 1, weighted.mean, w = loadings)
  sds <- apply(raw.data, 1, weighted.sd, w = loadings)
  grand.mean <- mean(means)
  grand.sd <- mean(sds)
  final.scores <- ((fz.scores * grand.sd) + grand.mean)
  return(final.scores)
}
get.scores.fun <- function(data){
  fact <- factanal(data, factors = 1, scores = "regression")
  f.scores <- fact$scores[,1]
  f.loads <- abs(fact$loadings[,1])
  rescaled.scores <- re.scale(f.scores, data, f.loads)
  output.list <- list(rescaled.scores, f.loads)
  names(output.list) <- c("rescaled.scores", "factor.loadings")
  return(output.list)
}
# get.scores.fun(subset.MR1)


sensitivity.IEQ.change<-get.scores.fun(subset.MR1)$rescaled.scores
print(summary(sensitivity.IEQ.change))

high.performance<-get.scores.fun(subset.MR2)$rescaled.scores
print(summary(high.performance))
# performance

effect.of.IEQ.on.performance<-get.scores.fun(subset.MR3)$rescaled.scores
print(summary(effect.of.IEQ.on.performance))

save_csv(data.frame(score = c("sensitivity.IEQ.change", "high.performance",
                              "effect.of.IEQ.on.performance"),
                    mean = c(mean(sensitivity.IEQ.change), mean(high.performance),
                             mean(effect.of.IEQ.on.performance)),
                    sd = c(sd(sensitivity.IEQ.change), sd(high.performance),
                           sd(effect.of.IEQ.on.performance)),
                    min = c(min(sensitivity.IEQ.change), min(high.performance),
                            min(effect.of.IEQ.on.performance)),
                    max = c(max(sensitivity.IEQ.change), max(high.performance),
                            max(effect.of.IEQ.on.performance))),
         "factor_score_summary")

####### plot factors 
nuemaric.data<- cbind(sensitivity.IEQ.change,high.performance,effect.of.IEQ.on.performance)
new.Factored.Data<- cbind(data.df1[,qual_col],nuemaric.data)
save_csv(new.Factored.Data, "factored_data")


for (j in c(1:6)){
  plot_list <- list()  # store plots temporarily for sensitivity plot

  for (i in c(7:9)){
    plots <- plot_density_by_group(new.Factored.Data, 
                                       numeric_var = colnames(new.Factored.Data[i]),   #"Sensitive_to_air_quality_changes"
                                       group_var = colnames(new.Factored.Data[j]),
                                       caption_text = paste("Density plot of ", colnames(new.Factored.Data[i])),
                                       plot_title = paste("Density by different ", colnames(new.Factored.Data[j])),
                                       custom_colors = NULL)
    plot_list[[length(plot_list) + 1]] <- plots
  }
  # Combine the plots into a 2x2 grid
  grid_plots <- wrap_plots(plot_list, ncol=2)
  # Display the grid
  print(grid_plots)
}

cat("\nAnalysis completed. Results saved to:", result_dir, "\n")
"completed"
}, error = function(e) {
  cat("\n*** SCRIPT STOPPED WITH AN ERROR:", conditionMessage(e), "***\n")
  paste("failed -", conditionMessage(e))
}, finally = {
  while (dev.cur() > 1) dev.off()
  while (sink.number() > 0) sink()
  close(log_con)
})
