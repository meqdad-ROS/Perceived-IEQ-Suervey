# split half analysis 
# cronbach Alpha analysis
# factor analysis

cat("\014")
while (dev.cur() > 1) dev.off()
rm(list = ls())

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "Reliapility_compinedDataset")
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

# setwd("/path/to/your/directory")
library(readxl)  #Load excel library
library(ggplot2) #load ggplot 2 package for plotting
library(ltm)
library(psych) 
library(splithalf)
# NOTE: kept as it is (file is not in this folder)
source("plottingFunctions.R")



#data <- read.csv("BothDataSets.csv", header = TRUE)   #Load the raw data
data <- read_excel("FirstDataSet/First Data Set.xlsx", sheet = "Real question")   #Load the raw data
#data <- read_excel("Second Data Set 001.xlsx", sheet = "Form Responses 1")   #Load the raw data
#data <- read_excel("BothDataSets.xlsx", sheet = "Sheet1")   #Load the raw data


View(data)  #view data
# write_xlsx(data, "data_modified.xlsx")
clean_data = na.omit(data)
no_entry = ncol(clean_data)
totla_col = no_entry - 8

# performing split half test step by step on all the data (numarical data)
# split data 
# grouped by half of the length
# first_half = sapply(data[,c(9:(9+(totla_col/2)))], as.numeric)
# second_half = sapply(data[,c((9+(totla_col/2)):no_entry)], as.numeric)

# grouped by odd and even entries
odd_cols = seq(from=9, to = no_entry-1, by = 2)
even_cols = seq(from=10, to = no_entry, by = 2)

first_half = sapply(clean_data[,odd_cols], as.numeric)
second_half = sapply(clean_data[,even_cols], as.numeric)

#calculate correlation
split_cor = diag(cor(first_half, second_half, use = "complete.obs", method=("pearson"))) # method=("pearson", "kendall", "spearman")) 
                                                                                    #use =  "complete.obs", "everything"


print("correlaton of the two halvs"); print(split_cor)
#Spearman-Brown adjustment
split_cor_adj = ((2 * split_cor) / (1 + split_cor))
print("adjestment correlation"); print(split_cor_adj)
save_csv(data.frame(pair = seq_along(split_cor), split_half_cor = split_cor,
                    spearman_brown_adj = split_cor_adj),
         "split_half_correlation")

# Using the splitHalf function from psych package
numeric_data = as.data.frame(sapply(clean_data[,9:21], as.numeric))
numeric_data = na.omit(numeric_data)
split_results <- splitHalf(numeric_data, raw=FALSE, brute=FALSE, n.sample=350, covar=FALSE,check.keys=TRUE,
                           key=NULL,ci=.05,use="pairwise")
print(guttman(numeric_data,key=NULL))
print(tenberge(numeric_data))
#glb(numeric_data,key=NULL)
print(glb.fa(numeric_data,key=NULL))
# View results
print(split_results)
save_csv(data.frame(statistic = names(unlist(split_results)),
                    value = as.numeric(unlist(split_results))),
         "split_half_psych")


##/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
## ......................... Cronbach alpha-test 
# Calculate Cronbach's alpha
cronbach_alpha <- alpha(numeric_data, check.keys=TRUE)

# Print the results
print(cronbach_alpha)
save_csv(cronbach_alpha$total, "cronbach_alpha_total")
if (!is.null(cronbach_alpha$alpha.drop)) save_csv(cronbach_alpha$alpha.drop, "cronbach_alpha_drop")
if (!is.null(cronbach_alpha$item.stats)) save_csv(cronbach_alpha$item.stats, "cronbach_alpha_item_stats")


##/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
## ......................... Factor Analysis 
# KMO Test
kmo_result <- KMO(numeric_data)
print(kmo_result)
save_csv(data.frame(statistic = names(unlist(kmo_result)),
                    value = as.numeric(unlist(kmo_result))),
         "kmo_result")

# Bartlett's Test
cor_matrix <- cor(numeric_data, use = "pairwise.complete.obs")
# Check the correlation matrix
print(cor_matrix)
save_csv(cor_matrix, "correlation_matrix")

bartlett_result <- cortest.bartlett(cor_matrix, n = nrow(numeric_data), diag=TRUE)
print(bartlett_result)
save_csv(data.frame(statistic = names(unlist(bartlett_result)),
                    value = as.numeric(unlist(bartlett_result))),
         "bartlett_test")


# Factor Analysis
fa_result <- fa(numeric_data, nfactors = 3, rotate = "varimax", use="pairwise", cor="cor")
print(fa_result)
save_csv(fa_result$loadings, "factor_analysis_loadings")
save_csv(fa_result$Vaccounted, "factor_analysis_variance")

fa.diagram(fa_result)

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
