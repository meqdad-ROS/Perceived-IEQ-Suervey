cat("\014")  #clear consol from code 
while (dev.cur() > 1) dev.off()  # clear all plot device 
rm(list = ls()) # clear all environment variables

#descriptive analysis Using R 
# this code explore median, mean, standard daviation, histogram, quarters of the data 
# and plot the data according to the qualitative data. 

# ==============================================================================
# OUTPUT SETUP: all printed text, plots and tables are saved to ./result/
# ==============================================================================
result_dir <- file.path(getwd(), "result", "discrivptiveAnalysis")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result_dir, "console_log.txt"), open = "wt")
sink(log_con, type = "output", split = TRUE)
pdf(file.path(result_dir, "plots.pdf"), width = 11, height = 8.5)

# save a data frame / table as CSV in the result folder
save_csv <- function(x, name) {
  df <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (!is.null(df)) {
    utils::write.csv(df, file.path(result_dir, paste0(name, ".csv")), row.names = TRUE)
  }
}

tryCatch({

#import Libraries 
# setwd("/path/to/your/directory")
library(readxl)  #Load excel library
#library(ggplot2) #load ggplot 2 package for plotting
#library(ltm)
library(psych)
#library(splithalf)
#source("plottingFunctions.R")


#Read data and import it: The whall set of data. 
# data <- read.csv("BothDataSets0.csv", header = TRUE)   #Load the raw data
# data <- read_excel("FirstDataSet/First Data Set_Cleaned.xlsx", sheet = "Real question")   #Load the raw data
data <- read.csv("FirstDataSet/First Data Set.csv", header = TRUE)   #Load the raw data
#data <- read_excel("Second Data Set 001.xlsx", sheet = "Form Responses 1")   #Load the raw data
#data <- read_excel("BothDataSets.xlsx", sheet = "Sheet1")   #Load the raw data


View(data)  #view data
# write_xlsx(data, "data_modified.xlsx")
clean_data = na.omit(data)
no_entry = ncol(clean_data)
a = c(9:21)
b = c(2:8)
numeric_data = as.data.frame(sapply(clean_data[, a, drop = FALSE], as.numeric))
qualit_data = clean_data[, b, drop = FALSE]
numeric_data = na.omit(numeric_data)

## Understanding the data...... 
#[1]  Timestamp
#[2]  Language  {Arabic, English}
#[3]  Location of Leaving	 
#[4]  Occupation	 
#[5]  age	  
#[6]  Length    
#[7]  Weight    	
#[8]  Gender    
#[9]  AQ sensitivity	
#[10] TC sensitivity	
#[11] SQ sensitivity	
#[12] LQ sensitivity
#[13] Performance under AQ	
#[14] Performance under TC	
#[15] Performance under LQ
#[16] Performance under SQ
#[17] Effect - LQ	
#[18] Effect - SQ	
#[19] Effect - AQ	
#[20] Effect - TC	
#[21] Other AQ - conditions

cat("\014")  #clear consol from code 

## Mean
mean_value <- colMeans(numeric_data, na.rm = TRUE)

# describe(clean_data)
print(summary(clean_data))

# Save the overall summary, mean, SD, variance, and quartiles to CSV
save_csv(data.frame(variable = names(mean_value), mean = as.numeric(mean_value)),
         "numeric_mean")
save_csv(data.frame(variable = names(numeric_data),
                    sd = apply(numeric_data, 2, sd),
                    variance = apply(numeric_data, 2, var)),
         "numeric_sd_variance")
save_csv(data.frame(variable = names(numeric_data),
                    t(apply(numeric_data, 2, quantile, na.rm = TRUE))),
         "numeric_quartiles")
save_csv(as.data.frame(summary(numeric_data)), "numeric_summary")

for (i in c(1:ncol(numeric_data))){
  # Calculate the density estimate
  density_estimate <- density(numeric_data[,i], na.rm = TRUE)
  
  # Plot the density estimate
  plot(density_estimate,
       main = paste("Density Plot of", colnames(numeric_data)[i]),
       xlab = colnames(numeric_data)[i],
       ylab = "Density",  
       col = "blue",
       lwd = 2)
  
  hist(numeric_data[,i], main = paste("Histogram of", colnames(numeric_data)[i]),
       xlab = colnames(numeric_data)[i])
}
# apply(clean_data)

print(apply(numeric_data, 2, mean, na.rm = TRUE))
print(apply(numeric_data, 2, sd, na.rm = TRUE))

for (i in c(1:ncol(qualit_data))){
    freq_table = table(qualit_data[,i])
    prob_table = prop.table(freq_table)
    print(colnames(qualit_data)[i])
    print(freq_table)
    print(prob_table)
    # Save the frequency and proportion table to CSV
    save_csv(data.frame(category = names(freq_table),
                        count = as.numeric(freq_table),
                        proportion = as.numeric(prob_table)),
             paste0("frequency_", make.names(colnames(qualit_data)[i])))
    # Create labels with counts
    labels_with_counts <- paste0(names(freq_table), " (n=", freq_table, ")")
    
    pie(freq_table, labels = labels_with_counts,
        main = paste("Distribution of", colnames(qualit_data)[i], "(count)"))
  }


# Variance
variance_value <- apply(numeric_data, 2, var, na.rm = TRUE)

# Standard Deviation
std_dev <- apply(numeric_data, 2, sd, na.rm = TRUE) 

print("Mean value of all numaric data ============================")
print(mean_value)
print(" ============================ ============================")
print("Standard Daviation value of all numaric data ============================")
print(std_dev)
print(" ============================ ============================")
print("Variationa of all numaric data ============================")
print(variance_value)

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
