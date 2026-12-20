#Linear regression and other alternative algorithm for data analysis 
# Written by Meqdad Hasan 
#clear all environment variable and ploting device and consul. 
#-------------------------------------------------------------------------------
cat("\014")  #clear consol from code 
while (dev.cur() > 1) dev.off()  # clear all plot device 
rm(list = ls()) # clear all environment variables
options(error = function() { traceback(3); q(status = 1) })
#-------------------------------------------------------------------------------
# step 0: Load necessary libraries
library(readxl)  #Load excel library
library(ggplot2)
library(reshape2)
library(plyr)
library(car)
library(multcomp)
library(lavaan)
library(semPlot)
library(psych)
library(splithalf)
library(ltm)
library(dplyr)
library(R6)
library(kSamples)
library(rsm)
library(DescTools)

#-------------------------------------------------------------------------------
# Output setup: store all plots (PDF), console output (TXT), and tables (CSV) in result/
output_root <- file.path("/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/BothdataSets/Results", paste0("BCFA_Analysis_Output_", format(Sys.time(), "%Y%m%d_%H%M%S")))

dir_logs   <- file.path(output_root, "logs")
dir_plots  <- file.path(output_root, "plots")
dir_tables <- file.path(output_root, "tables")
dir_csv_results <- file.path(output_root, "result_objects_csv")  # every result object exported as CSV
for (.d in c(output_root, dir_logs, dir_plots, dir_tables, dir_csv_results)) {
  dir.create(.d, recursive = TRUE, showWarnings = FALSE)
}

pdf(file.path(dir_plots, "main_BCFA_plots.pdf"), width = 11, height = 8.5, onefile = TRUE)
bcfa_pdf_dev <- dev.cur()

bcfa_log_con <- file(file.path(dir_logs, "main_BCFA_results.txt"), open = "wt")
sink(bcfa_log_con, type = "output", split = TRUE)
sink(bcfa_log_con, type = "message")

cat("main_BCFA run started:", as.character(Sys.time()), "\n")
cat("Output directory:", output_root, "\n\n")

#-------------------------------------------------------------------------------
# step 00: source all required classes and files
source("regrissorClass.r")
source("ComparativeAnalyzer.r")
source("perform_kw_then_pairwise_mw.r")
source("cfTestClass.r")
#-------------------------------------------------------------------------------
# The whole analysis below is wrapped in quote({ ... }) and executed ONE TOP-LEVEL STATEMENT AT A TIME by
# the runner that follows the closing '})': a statement that fails is logged and the script continues.
bcfa_body <- quote({
  
  # Step 1: load Data 
  
  # # Data from first  and second datasets both merged together _Confermatory Factor analysis score data
  data_BCFA <- read.csv("BothdataSets/Exploratory Factor Analysis/group_cfa_factors_input_data.csv", header = TRUE)
  if (interactive()) View(data_BCFA)
  write.csv(data_BCFA, file.path(dir_tables, "data_BCFA_loaded.csv"), row.names = FALSE)
  ## Upload the original responce after cleaning (the ranked) dataset of both survey after merging them out. 
  data_BOrRank <- read.csv("BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv", header = TRUE)
  if (interactive()) View(data_BOrRank)
  write.csv(data_BOrRank, file.path(dir_tables, "data_BOrRank_loaded.csv"), row.names = FALSE)
  #-------------------------------------------------------------------------------
  
  outputolder <- output_root
  timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
  
  #-------------------------------------------------------------------------------
  # Data from Second datasets _Confermatory Factor analysis score data
  #########  data_SCFs <- read.csv("SecondDataSet/Result of analysis/Grouped_cfa_SECOND_factors_outout_data.csv", header = TRUE)
  #########   View(data_SCFs)
  
  # ==============================================================================
  # EXECUTION (HOW TO USE THE OOP STRUCTURE)
  # EXECUTION (1st _ both datasets ... Oregenal responses)
  # ==============================================================================+++++++++++================================
  # First letus create 4 different objects from the same classes each with a differnt dataset from the above. 
  # ==============================================================================+++++++++++================================
  # ==============================================================================+++++++++++================================
  
  
  
  # ==============================================================================
  # EXECUTION (2nd _ both datasets ... CFA Data)
  # ==============================================================================
  # # For logistic, first ensure a binary outcome (e.g., create one or use existing)
  ### analy_BOr$add_column("binary_outcome", ifelse(analy_BOr$data$productivity > median(analy_BOr$data$productivity, na.rm = TRUE), 1, 0))
  ### log_model <- analy_BOr$fit_logistic_regression("binary_outcome", c("Gender", "Age"))
  
  # Second Object for the (both data EDFA)
  analy_BCFA <- regrissorClass$new(data_BCFA)
  analy_BCFA$calculate_summary()$print_summary()
  analy_BCFA$get_numeric_info()$column_names
  analy_BCFA$get_categorical_info()$column_names
  
  #---------------------------------------------Plot Histogram-----------------------------
  analy_BCFA$plot_histogram("Sensitivity")
  analy_BCFA$plot_histogram("Performance")
  analy_BCFA$plot_histogram("Th_AQ_Effect")
  analy_BCFA$plot_histogram("Li_So_Effect")
  #------------------------  Instead of histogram print plot frequency table for categorical varaibles-------------
  print(analy_BCFA$get_categorical_info()$frequency_tables$Gender)
  lapply(analy_BCFA$get_categorical_info()$frequency_tables, print)
  # ---------------------------------------Linear Regression Model-------------------------
  # List models
  analy_BCFA$list_regression_models()
  
  # It found from scatter plot that the best correlation is found between  "Th_AQ_Effect", "Li_So_Effect
  #1-------------------------------------------------------
  lin_model <- analy_BCFA$fit_linear_regression("Th_AQ_Effect", "Li_So_Effect")
  print(lin_model$r_squared)  # R-squared value
  print(lin_model$p_values)   # P-values for coefficients
  # Plot it
  analy_BCFA$plot_regression_model(lin_model, type = "linear")
  # Fit multiple linear regression (e.g., productivity ~ multiple predictors)
  multi_lin_model <- analy_BCFA$fit_multiple_linear_regression("Sensitivity", c("Th_AQ_Effect", "Li_So_Effect"))
  print(multi_lin_model$sse)  # Sum of Squared Errors
  analy_BCFA$plot_regression_model(multi_lin_model , type = "multiple_linear")
  #2-------------------------------------------------------
  # Fit a linear model 2
  lin_model_2 <- analy_BCFA$fit_linear_regression("Th_AQ_Effect", "Sensitivity")
  analy_BCFA$plot_regression_model(lin_model_2, type = "linear")
  print(lin_model_2$r_squared)  # R-squared value
  print(lin_model_2$p_values)   # P-values for coefficients
  
  #3-------------------------------------------------------
  # Fit a linear model 3
  lin_model_3 <- analy_BCFA$fit_linear_regression("Th_AQ_Effect", "Performance")
  analy_BCFA$plot_regression_model(lin_model_3, type = "linear")
  print(lin_model_3$r_squared)  # R-squared value
  print(lin_model_3$p_values)   # P-values for coefficients
  
  #4-------------------------------------------------------
  # Fit a linear model 4
  lin_model_4 <- analy_BCFA$fit_linear_regression("Li_So_Effect", "Sensitivity")
  analy_BCFA$plot_regression_model(lin_model_4, type = "linear")
  print(lin_model_4$r_squared)  # R-squared value
  print(lin_model_4$p_values)   # P-values for coefficients
  
  multi_lin_model_2 <- analy_BCFA$fit_multiple_linear_regression("Performance", c("Th_AQ_Effect", "Li_So_Effect"))
  print(multi_lin_model_2$sse)  # Sum of Squared Errors
  analy_BCFA$plot_regression_model(multi_lin_model_2 , type = "multiple_linear")
  #5-------------------------------------------------------
  # Fit a linear model 5
  lin_model_5 <- analy_BCFA$fit_linear_regression("Li_So_Effect", "Performance")
  analy_BCFA$plot_regression_model(lin_model_5, type = "linear")
  print(lin_model_5$r_squared)  # R-squared value
  print(lin_model_5$p_values)   # P-values for coefficients
  
  multi_lin_model_3 <- analy_BCFA$fit_multiple_linear_regression("Li_So_Effect", c("Sensitivity", "Performance"))
  print(multi_lin_model_3$sse)  # Sum of Squared Errors
  analy_BCFA$plot_regression_model(multi_lin_model_3 , type = "multiple_linear")
  #6-------------------------------------------------------
  # Fit a linear model 6
  lin_model_6 <- analy_BCFA$fit_linear_regression("Performance", "Sensitivity")
  analy_BCFA$plot_regression_model(lin_model_6, type = "linear")
  print(lin_model_6$r_squared)  # R-squared value
  print(lin_model_6$p_values)   # P-values for coefficients
  
  multi_lin_model_4 <- analy_BCFA$fit_multiple_linear_regression("Th_AQ_Effect", c("Sensitivity", "Performance"))
  print(multi_lin_model_4$sse)  # Sum of Squared Errors
  analy_BCFA$plot_regression_model(multi_lin_model_4 , type = "multiple_linear")
  #-------------------------------------------------------
  #--------------------------------------------Perform T-test---------------------------------
  # Independent t-test: Compare productivity by Gender
  t_result_BCFA <- analy_BCFA$perform_t_test("Sensitivity", "Gender", type = "independent", plot = TRUE)
  print(t_result_BCFA$p_value)  # Check significance
  cat("If p < 0.05, reject null: means differ significantly.\n")
  #Only a 0.023% chance this difference occurred by random chance,
  #We can reject the null hypothesis that both genders have equal mean Sensitivity
  
  # One-sample t-test: Is mean Sensitivity different from 5.0?
  t_one_BCFA <- analy_BCFA$perform_t_test("Sensitivity", type = "one_sample", mu = 5.0, plot = TRUE)
  #Since the data distribution is far left from the hypothesized mean (mu), the null hypothesis that the true mean Sensitivity equals 5 is very unlikely.
  #This is a visual cue supporting rejection of the null hypothesis.
  #Because the observed Sensitivity values are far less than 5 (confirmed by histogram and likely by computed mean), the:
  #  p-value will be very small (< 0.05), meaning you reject the null hypothesis.
  #The confidence interval will NOT include 5.
  #The sample mean will be much less than 5.
  
  
  # Paired t-test: If you have paired data (e.g., add a 'before' and 'after' column first)
  # Number of rows in your data
  n <- nrow(analy_BCFA$data)
  set.seed(42)
  
  analy_BCFA_after <- analy_BCFA$clone()
  analy_BCFA_after$add_column("after_Sensitivity", analy_BCFA_after$data$Sensitivity + rnorm(n, mean = 0.2, sd = 0.1))
  
  
  library(tidyr)
  df <- analy_BCFA_after$data
  
  # Assuming 'after_Sensitivity' correctly added to df already
  # Convert to long format
  df_long <- tidyr::pivot_longer(df,
                                 cols = c("Sensitivity", "after_Sensitivity"),
                                 names_to = "time",
                                 values_to = "Sensitivity_value")
  ###after_sensitivity_values <- analy_BCFA_after$data$Sensitivity + rnorm(n, mean = 0.2, sd = 0.1)
  # Map 'time' values to more readable factor levels
  df_long$time <- factor(df_long$time, levels = c("Sensitivity", "after_Sensitivity"),
                         labels = c("before", "after"))
  
  # Create a new regrissorClass object with the long data
  analy_BCFA_long <- regrissorClass$new(df_long)
  
  t_paired_result <- analy_BCFA_long$perform_t_test(outcome = "Sensitivity_value",
                                                    group_column = "time",
                                                    type = "paired",
                                                    plot = TRUE)
  print(t_paired_result$p_value)
  
  
  #Since the data column have been collected from tow different interval befor 2019 and after 2024, #Where 2019 (span from raw 1:to:360) and 2024 (span from 361:to 572), it significant to compare both data together and to perform paired t-test to them. Thus the following paired t-test try to figure out if the sensitivity differes among genders. Here, the null hypothesis (H0 = there is no difference between groups)
  
  # Step 1: Extract before 2019 Sensitivity and after 2024 Sensitivity
  df_before <- analy_BCFA$data [1:360, ]
  df_after  <- analy_BCFA$data [361:572, ]
  # Step 2: Extract corresponding genders for both intervals
  # Check gender counts before aligning
  table(df_before$Gender)
  table(df_after$Gender)
  
  # Split both datasets by gender
  before_male   <- df_before[df_before$Gender == "Male", ]
  before_female <- df_before[df_before$Gender == "Female", ]
  
  after_male    <- df_after[df_after$Gender == "Male", ]
  after_female  <- df_after[df_after$Gender == "Female", ]
  
  # Step 3: Check lengths are equal to proceed with pairing
  if (dim(df_before)[1]<=dim(df_after)[1]){
    i = dim(df_before)[1]
    j = dim(before_male)[1]
    k = dim(before_female)[1]
  } else {
    i = dim(df_after)[1]
    j = dim(after_male)[1]
    k = dim(after_female)[1]
  }
  print("length of our sampeld data is ")
  cat(i, j, k)
  
  # Set seed for reproducible random sampling
  set.seed(123)
  # Sample j and k random row indices without replacement (ensure both periods have enough rows)
  if (nrow(after_male) < j || nrow(after_female) < k || nrow(before_male) < j || nrow(before_female) < k) {
    stop("Not enough rows in before_*/after_* male or female groups for sampling. Check data sizes.")
  }
  
  # Now order both dataset in mean of males and females and compine them sample of the bigger oneor both: 
  # Sample j and K random row indices without replacement
  random_indices_male_after <- sample(nrow(after_male), size = j, replace = FALSE)
  random_indices_female_after <- sample(nrow(after_female), size = k, replace = FALSE)
  random_indices_male_before <- sample(nrow(before_male), size = j, replace = FALSE)
  random_indices_female_before <- sample(nrow(before_female), size = k, replace = FALSE)
  # Create the new data frame using those indices
  before_ordered <- rbind(before_male[random_indices_male_before, ], before_female[random_indices_female_before, ])
  after_ordered <- rbind(after_male[random_indices_male_after, ], after_female[random_indices_female_after, ])
  
  # Verify same number of rows after ordering
  if(nrow(before_ordered) != nrow(after_ordered)) {
    stop("Number of samples for before and after do not match after ordering by gender")
  }
  
  # Step 4: Create data frame combining before and after with genders for paired analysis
  paired_df <- data.frame(
    id = 1:nrow(before_ordered),
    Gender = before_ordered$Gender,  # aligned gender
    Sensitivity_before = before_ordered$Sensitivity,
    Sensitivity_after = after_ordered$Sensitivity
  )
  # Check for any mismatches or NA values
  summary(paired_df)
  
  
  # Proceed with reshaping for paired analysis
  paired_long <- tidyr::pivot_longer(paired_df,
                                     cols = c("Sensitivity_before", "Sensitivity_after"),
                                     names_to = "time",
                                     values_to = "Sensitivity_value")
  
  paired_long$time <- factor(paired_long$time, levels = c("Sensitivity_before", "Sensitivity_after"),
                             labels = c("before", "after"))
  
  paired_long$Gender <- factor(paired_long$Gender)  # Ensure Gender is factor
  
  # Create regrissorClass object for paired data analysis
  before_after_paired <- regrissorClass$new(paired_long)
  
  t_paired_result <- before_after_paired$perform_t_test(outcome = "Sensitivity_value",
                                                        group_column = "time",
                                                        type = "paired",
                                                        plot = TRUE)
  print(t_paired_result$p_value)
  #The is no significant difference between before and after sensitivity which mean nothing change during times. We accept the null hypothesis, H0 := there is no difference between groups of two different period
  
  
  #now just provide a comparision between sensitivity before and after based on gender: to check the significant of both cases
  # Independent t-test: Compare Sensitivity by Gender after only
  before_after_gender_sens <- regrissorClass$new(paired_df)
  t_result_Before_G_sen <- before_after_gender_sens$perform_t_test("Sensitivity_before", "Gender", type = "independent", plot = TRUE) #Sensitivity_after
  print(t_result_Before_G_sen$p_value)  # Check significance
  cat("If p < 0.05, reject null: means differ significantly.\n")
  #Only a 0.0203% chance this difference occurred by random chance,
  #We can reject the null hypothesis that both genders have equal mean Sensitivity
  
  # One-sample t-test: Is mean Sensitivity different from 5.0?
  t_one_Before_G_sen <- before_after_gender_sens$perform_t_test("Sensitivity_before", type = "one_sample", mu = 1.0, plot = TRUE)
  #-----------------------------------------------------------------------------------------------
  t_result_after_G_sen <- before_after_gender_sens$perform_t_test("Sensitivity_after", "Gender", type = "independent", plot = TRUE) #Sensitivity_after
  print(t_result_after_G_sen$p_value)  # Check significance
  cat("If p < 0.05, reject null: means differ significantly.\n")
  #Only a 0.6076% chance this difference occurred by random chance,
  #We can accept the null hypothesis that both genders have equal mean Sensitivity
  # One-sample t-test: Is mean Sensitivity different from 5.0?
  t_one_after_G_sen <- before_after_gender_sens$perform_t_test("Sensitivity_after", type = "one_sample", mu = 1.0, plot = TRUE)
  
  ### === Now modify the above code or repeat it to test productivity, TC, and its a difficult, isnot, simply copy the code to an External function or class.   
  
  ## --- sensitivity 
  sens_comp_analyzer_para <- ComparativeAnalyzer$new(analy_BCFA, "Sensitivity", "Gender")
  results_sens_gend_BCFA <- sens_comp_analyzer_para$run_all_analyses()
  ## --- performance 
  perf_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Performance", "Gender")
  results_Perf_gend_BCFA <- perf_comp_analyzer$run_all_analyses()
  ## --- Thermal - Air 
  Th_AQ_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Th_AQ_Effect", "Gender")
  results_Th_AQ_gend_BCFA <- Th_AQ_comp_analyzer$run_all_analyses()
  ## --- Acoustic -Light
  Li_So_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Li_So_Effect", "Gender")
  results_Li_So_gend_BCFA <- Li_So_comp_analyzer$run_all_analyses()
  
  ############| Proper Statistical Test Needed
  ############|   To formally test this, conduct a repeated-measures ANOVA or mixed-effects model with:
  ############|       Time (within-subject)
  ############|       Gender (between-subject)
  ############|       Time × Gender interaction ← This tests if gender differences changed over time
  ###--------------------------------------------------------------------------###
  ###--------------------------------------------------------------------------###
  #-======-=========-=======-================
  # Calculate correlations for multiple numeric variables 
  cor_BCFA_result <- analy_BCFA$calculate_pearson_correlation(
    c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"), 
    plot = TRUE
  )
  print(cor_BCFA_result$correlation_matrix)  # View r-values
  print(cor_BCFA_result$p_value_matrix)      # View p-values
  write.csv(as.data.frame(cor_BCFA_result$correlation_matrix), file.path(dir_tables, "BCFA_pearson_correlation_matrix.csv"))
  write.csv(as.data.frame(cor_BCFA_result$p_value_matrix), file.path(dir_tables, "BCFA_pearson_pvalue_matrix.csv"))
  
  ###--------------------------------------------------------------------------###
  #-======-=========-=======-================
  
  
  
  # 1. Kruskal-Wallis H test (e.g., productivity across professions, assuming >2 professions) ((Mainly for ranking data)) *****
  kw_BCFA_result_perfor_prof <- analy_BCFA$perform_kruskal_wallis("Performance", "Occupation", plot = TRUE)
  print(kw_BCFA_result_perfor_prof$p_value)  # p < 0.05 indicates significant differences
  print(kw_BCFA_result_perfor_prof$h_statistic)  # h_statistic is large indicates significant differences
  print(kw_BCFA_result_perfor_prof$degrees_of_freedom) #print number of groups in the categorical factor above
  # 2. Mann-Whitney U test (e.g., productivity between Male and Female)
  
  results_kw_BCFA_perfor_prof <- perform_kw_then_pairwise_mw(analy_BCFA, "Performance", "Occupation", plot = TRUE)
  results_kw_BCFA_perfor_coun <- perform_kw_then_pairwise_mw(analy_BCFA, "Performance", "Location.of.Leaving", plot = TRUE)
  results_kw_BCFA_perfor_leng <- perform_kw_then_pairwise_mw(analy_BCFA, "Performance", "Length", plot = TRUE)
  results_kw_BCFA_perfor_age <- perform_kw_then_pairwise_mw(analy_BCFA, "Performance", "age", plot = TRUE)
  results_kw_BCFA_perfor_wight <- perform_kw_then_pairwise_mw(analy_BCFA, "Performance", "Weight", plot = TRUE)
  # 2. Mann-Whitney U test (e.g., performance between Male and Female)
  results_MW_BCFA_perfor_gener <- analy_BCFA$perform_mann_whitney_ks("Performance", "Gender", type = "mann_whitney", plot=TRUE)
  print(results_MW_BCFA_perfor_gener$p_value)
  print(results_MW_BCFA_perfor_gener$statistic)
  
  results_kw_BCFA_sensi_prof <- perform_kw_then_pairwise_mw(analy_BCFA, "Sensitivity", "Occupation", plot = TRUE)
  results_kw_BCFA_sensi_coun <- perform_kw_then_pairwise_mw(analy_BCFA, "Sensitivity", "Location.of.Leaving", plot = TRUE)
  results_kw_BCFA_sensi_leng <- perform_kw_then_pairwise_mw(analy_BCFA, "Sensitivity", "Length", plot = TRUE)
  results_kw_BCFA_sensi_age <- perform_kw_then_pairwise_mw(analy_BCFA, "Sensitivity", "age", plot = TRUE)
  results_kw_BCFA_sensi_wight <- perform_kw_then_pairwise_mw(analy_BCFA, "Sensitivity", "Weight", plot = TRUE)
  # 2. Mann-Whitney U test (e.g., Sensitivity between Male and Female)
  results_MW_BCFA_sensi_gener <- analy_BCFA$perform_mann_whitney_ks("Sensitivity", "Gender", type = "mann_whitney", plot=TRUE)
  print(results_MW_BCFA_sensi_gener$p_value)
  print(results_MW_BCFA_sensi_gener$statistic)
  
  
  results_kw_BCFA_ThAQ_prof <- perform_kw_then_pairwise_mw(analy_BCFA, "Th_AQ_Effect", "Occupation", plot = TRUE)
  results_kw_BCFA_ThAQ_coun <- perform_kw_then_pairwise_mw(analy_BCFA, "Th_AQ_Effect", "Location.of.Leaving", plot = TRUE)
  results_kw_BCFA_ThAQ_leng <- perform_kw_then_pairwise_mw(analy_BCFA, "Th_AQ_Effect", "Length", plot = TRUE)
  results_kw_BCFA_ThAQ_age <- perform_kw_then_pairwise_mw(analy_BCFA, "Th_AQ_Effect", "age", plot = TRUE)
  results_kw_BCFA_ThAQ_wight <- perform_kw_then_pairwise_mw(analy_BCFA, "Th_AQ_Effect", "Weight", plot = TRUE)
  # 2. Mann-Whitney U test (e.g., Th_AQ_Effect between Male and Female)
  results_MW_BCFA_ThAQ_gener <- analy_BCFA$perform_mann_whitney_ks("Th_AQ_Effect", "Gender", type = "mann_whitney", plot=TRUE)
  print(results_MW_BCFA_ThAQ_gener$p_value)
  print(results_MW_BCFA_ThAQ_gener$statistic)
  
  
  results_kw_BCFA_LiSo_prof <- perform_kw_then_pairwise_mw(analy_BCFA, "Li_So_Effect", "Occupation", plot = TRUE)
  results_kw_BCFA_LiSo_coun <- perform_kw_then_pairwise_mw(analy_BCFA, "Li_So_Effect", "Location.of.Leaving", plot = TRUE)
  results_kw_BCFA_LiSo_leng <- perform_kw_then_pairwise_mw(analy_BCFA, "Li_So_Effect", "Length", plot = TRUE)
  results_kw_BCFA_LiSo_age <- perform_kw_then_pairwise_mw(analy_BCFA, "Li_So_Effect", "age", plot = TRUE)
  results_kw_BCFA_LiSo_wight <- perform_kw_then_pairwise_mw(analy_BCFA, "Li_So_Effect", "Weight", plot = TRUE)
  # 2. Mann-Whitney U test (e.g., Th_AQ_Effect between Male and Female)
  results_MW_BCFA_LiSo_gener <- analy_BCFA$perform_mann_whitney_ks("Li_So_Effect", "Gender", type = "mann_whitney", plot=TRUE)
  print(results_MW_BCFA_LiSo_gener$p_value)
  print(results_MW_BCFA_LiSo_gener$statistic)
  
  
  
  
  
  # Anderson-Darling test (e.g., normality of Sensitivity by Gender)
  sens_ad_result <- analy_BCFA$perform_levene_anderson("Sensitivity", "Gender", type = "anderson_darling_k", plot = TRUE)
  print(sens_ad_result$p_value)
  # Anderson-Darling test (e.g., normality of Performance by Gender)
  perform_ad_result <- analy_BCFA$perform_levene_anderson("Performance", "Gender", type = "anderson_darling_k", plot = TRUE)
  print(perform_ad_result$p_value)
  # Anderson-Darling test (e.g., normality of Performance by Gender)
  thaq_ad_result <- analy_BCFA$perform_levene_anderson("Th_AQ_Effect", "Gender", type = "anderson_darling_k", plot = TRUE)
  print(thaq_ad_result$p_value)
  # Anderson-Darling test (e.g., normality of Performance by Gender)
  liso_ad_result <- analy_BCFA$perform_levene_anderson("Li_So_Effect", "Gender", type = "anderson_darling_k", plot = TRUE)
  print(liso_ad_result$p_value)
  
  ##now again to sensitivity and gender and run Mann-whitny 
  sens_comp_analyzer_nonPara <- ComparativeAnalyzer$new(analy_BCFA, "Sensitivity", "Gender")
  results_comp_BCFA_sensi_gener <- sens_comp_analyzer_nonPara$run_all_analyses(use_nonparametric = TRUE)  # Uses Mann-Whitney instead of t-test
  
  ##now again to light and sound effect on productivity and gender and run Mann-whitny 
  liso_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Li_So_Effect", "Gender")
  results_comp_BCFA_LiSo_gener <- liso_comp_analyzer$run_all_analyses(use_nonparametric = TRUE)  # Uses Mann-Whitney instead of t-test
  
  ##now again to performance under bad indoor environmental quality and gender and run Mann-whitny 
  perfo_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Performance", "Gender")
  results_comp_BCFA_perfor_gener <- perfo_comp_analyzer$run_all_analyses(use_nonparametric = TRUE)  # Uses Mann-Whitney instead of t-test
  
  ##now again to thermal comfort and airquality effect on productivity and gender and run Mann-whitny 
  thaq_comp_analyzer <- ComparativeAnalyzer$new(analy_BCFA, "Th_AQ_Effect", "Gender")
  results_comp_BCFA_ThAQ_gener <- thaq_comp_analyzer$run_all_analyses(use_nonparametric = TRUE)  # Uses Mann-Whitney instead of t-test
  #------------------------------------------------------------
  #now implement a comprehensive dataAnalysis using different regression classes at once
  # Simple + multiple only Performance as outcome and others as predictor
  res_regrission_BCFA_numaric_perf <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var = "Performance",
    predictors  = c("Th_AQ_Effect", "Li_So_Effect", "Sensitivity")
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_Perf_ageGen <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Performance",
    predictors             = c("Th_AQ_Effect", "Li_So_Effect"),
    demographic_predictors = c("Gender", "age"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_Perf_LoOccLW <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Performance",
    predictors             = c("Th_AQ_Effect", "Li_So_Effect"),
    demographic_predictors = c("Location.of.Leaving", "Occupation","Length", "Weight"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  #---------------------------------------------------------------------
  # Simple + multiple only Sensitivity as outcome and others as predictor
  res_regrission_BCFA_numaric_sens <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var = "Sensitivity",
    predictors  = c("Th_AQ_Effect", "Li_So_Effect", "Performance")
  ) 
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_Sens_LenWheigh <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Sensitivity",
    predictors             = c("Th_AQ_Effect", "Li_So_Effect"),
    demographic_predictors = c("Length", "Weight"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_Sens_ageGen <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Sensitivity",
    predictors             = c("Th_AQ_Effect", "Li_So_Effect"),
    demographic_predictors = c("Gender", "age"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_Sens_LocOcc <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Sensitivity",
    predictors             = c("Th_AQ_Effect", "Li_So_Effect"),
    demographic_predictors = c("Location.of.Leaving", "Occupation"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  #------------------------------------------------------------------------------
  # Simple + multiple only Th_AQ_Effect as outcome and others as predictor
  res_regrission_BCFA_numaric_ThAq <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var = "Th_AQ_Effect",
    predictors  = c("Sensitivity", "Li_So_Effect", "Performance")
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_ThAq_LenWheigh <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Th_AQ_Effect",
    predictors             = c("Sensitivity", "Li_So_Effect", "Performance"),
    demographic_predictors = c("Length", "Weight"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_ThAq_ageGen <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Th_AQ_Effect",
    predictors             = c("Sensitivity", "Li_So_Effect", "Performance"),
    demographic_predictors = c("Gender", "age"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  # Full pipeline with demographics and interactions
  res_regre_BCFA_full_ThAq_LocOcc <- analy_BCFA$perform_comprehensive_regression_analysis(
    outcome_var            = "Th_AQ_Effect",
    predictors             = c("Sensitivity", "Li_So_Effect", "Performance"),
    demographic_predictors = c("Location.of.Leaving", "Occupation"),
    interaction_terms      = TRUE,
    include_logistic       = TRUE
  )
  
  ##========================================================================
  ## perform cluster analysis or k-mean clustering on continuous factor data.
  # k = NULL lets the elbow method choose k automatically (minimum of 3 enforced).
  # k_max = 10 sets the upper bound of the elbow search range.
  
  # Cluster all 4 IEQ factors; compare clusters by Gender
  ca_result_BCFA_gender <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "Gender",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_gender$clusters$centers)   # Cluster centroids (scaled)
  print(ca_result_BCFA_gender$differences)         # Two-way ANOVA: variable ~ Gender * cluster
  cat("Detected elbow k:", ca_result_BCFA_gender$optimal_k,
      "| Final k used:", ca_result_BCFA_gender$final_k, "\n")
  
  # Same clustering; compare clusters by Occupation
  ca_result_BCFA_occ <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "Occupation",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_occ$clusters$centers)
  print(ca_result_BCFA_occ$differences)
  cat("Detected elbow k:", ca_result_BCFA_occ$optimal_k,
      "| Final k used:", ca_result_BCFA_occ$final_k, "\n")
  
  # Same clustering; compare clusters by Location.of.Leaving
  ca_result_BCFA_LoL <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "Location.of.Leaving",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_LoL$clusters$centers)
  print(ca_result_BCFA_LoL$differences)
  cat("Detected elbow k:", ca_result_BCFA_LoL$optimal_k,
      "| Final k used:", ca_result_BCFA_LoL$final_k, "\n")
  
  # Same clustering; compare clusters by Age
  ca_result_BCFA_age <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "age",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_age$clusters$centers)
  print(ca_result_BCFA_age$differences)
  cat("Detected elbow k:", ca_result_BCFA_age$optimal_k,
      "| Final k used:", ca_result_BCFA_age$final_k, "\n")
  
  
  # Same clustering; compare clusters by Length
  ca_result_BCFA_len <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "Length",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_len$clusters$centers)
  print(ca_result_BCFA_len$differences)
  cat("Detected elbow k:", ca_result_BCFA_len$optimal_k,
      "| Final k used:", ca_result_BCFA_len$final_k, "\n")
  
  # Same clustering; compare clusters by Weight
  ca_result_BCFA_wigh <- analy_BCFA$perform_cluster_analysis(
    variables          = c("Sensitivity", "Performance", "Th_AQ_Effect", "Li_So_Effect"),
    demographic_column = "Weight",
    k     = NULL,
    k_max = 10,
    plot  = TRUE
  )
  print(ca_result_BCFA_wigh$clusters$centers)
  print(ca_result_BCFA_wigh$differences)
  cat("Detected elbow k:", ca_result_BCFA_wigh$optimal_k,
      "| Final k used:", ca_result_BCFA_wigh$final_k, "\n")
  
  
  ###-----###===============================================================
  ## perform surface response analysis on continuous factor data
  analy_BCFA$list_all_methods()
  
  # Example 1: First-order model with Sensitivity and Th_AQ_Effect
  cat("\n=== First-Order Response Surface Analysis ===\n")
  rs_first_order_1 <- analy_BCFA$perform_response_surface_analysis(response= "Performance",
                                                                   predictors=c("Sensitivity", "Th_AQ_Effect"),
                                                                   plot = TRUE)
  # Step 2: Generate plots manually
  par(mfrow = c(1, 2))
  
  # Contour plot — use contour() directly without rsm:: prefix
  # The model is fitted on the real predictor names; fall back to the coded names x1/x2 if needed.
  tryCatch(
    contour(rs_first_order_1$model, ~ Sensitivity + Th_AQ_Effect,
            image = TRUE,
            main  = "Response Surface — Contour Plot"),
    error = function(e) {
      contour(rs_first_order_1$model, ~ x1 + x2,
              image = TRUE,
              main  = "Response Surface — Contour Plot")
    }
  )
  
  # Residuals vs Fitted
  plot(fitted(rs_first_order_1$model), resid(rs_first_order_1$model),
       main = "Residuals vs Fitted",
       xlab = "Fitted Values",
       ylab = "Residuals",
       col  = "steelblue", pch = 16)
  abline(h = 0, col = "red", lwd = 2)
  
  par(mfrow = c(1, 1))
  
  # Step 3: Inspect results normally
  print(rs_first_order_1$summary)
  print(rs_first_order_1$stationary_point)
  cat("R-squared:", summary(rs_first_order_1$model)$r.squared, "\n")
  
  
  ####-----------------------------------
  ####-----------------------------------
  ####-----------------------------------
  # Example 1: First-order model with Sensitivity and Th_AQ_Effect
  rs_first_order <- analy_BCFA$perform_response_surface_analysis_two(
    formula = Performance ~ FO(Sensitivity, Th_AQ_Effect),
    model_type = "first_order",
    data       = analy_BCFA$data,
    plot = TRUE,
    coded = TRUE,
    steepest_ascent = TRUE,
    canonical = TRUE,
    contour = TRUE) 
  
  
  # Print the results
  print(rs_first_order)
  
  # Example 2: Second-order model with same variables
  cat("\n=== Second-Order Response Surface Analysis ===\n")
  rs_second_order <- analy_BCFA$perform_response_surface_analysis_two(
    formula = Performance ~ SO(Sensitivity, Th_AQ_Effect),
    model_type = "second_order", 
    data       = analy_BCFA$data,
    plot = TRUE,
    coded = TRUE,
    steepest_ascent = TRUE,
    canonical = TRUE,
    contour = TRUE) 
  
  # Print the results
  print(rs_second_order)
  
  # Example 3: Second-order model with all four variables
  cat("\n=== Second-Order Analysis with All Variables ===\n")
  rs_full <- analy_BCFA$perform_response_surface_analysis_two(
    formula = Performance ~ SO(Sensitivity, Th_AQ_Effect, Li_So_Effect),
    model_type = "second_order", 
    data       = analy_BCFA$data,
    plot = TRUE,
    coded = TRUE,
    steepest_ascent = TRUE,
    canonical = TRUE,
    contour = TRUE) 
  
  
  # Print the results
  print(rs_full)
  
  # Step 4: Extract and analyze specific results
  
  # Extract coefficients
  coefficients <- rs_second_order$coefficients
  cat("\nModel Coefficients:\n")
  print(coefficients)
  
  # Extract canonical analysis for second-order model
  if (!is.null(rs_second_order$canonical_analysis)) {
    cat("\nCanonical Analysis:\n")
    cat("Eigenvalues:", rs_second_order$canonical_analysis$eigenvalues, "\n")
    cat("Stationary point:", rs_second_order$canonical_analysis$xs, "\n")
  }
  
  # Extract steepest ascent for first-order model
  if (!is.null(rs_first_order$steepest_ascent)) {
    cat("\nSteepest Ascent Direction:\n")
    print(rs_first_order$steepest_ascent)
  }
  
  # Step 5: Generate predictions for optimization
  if (!is.null(rs_second_order$predictions)) {
    pred_data <- rs_second_order$predictions
    cat("\nOptimization Analysis:\n")
    cat("Variable names:", pred_data$variable_names, "\n")
    
    # Find maximum predicted value
    max_idx <- which.max(pred_data$predicted_values)
    optimum <- pred_data$grid[max_idx, ]
    cat("Predicted optimum at:\n")
    print(optimum)
    cat("Maximum predicted performance:", pred_data$predicted_values[max_idx], "\n")
  }
  
  # Step 6: Compare models
  cat("\n=== Model Comparison ===\n")
  cat("First-order model R-squared:", summary(rs_first_order$model)$r.squared, "\n")
  cat("Second-order model R-squared:", summary(rs_second_order$model)$r.squared, "\n")
  
  # Step 7: Advanced analysis - Response surface for different demographic groups
  demographics <- c("Gender", "Location.of.Leaving", "Occupation")
  
  for (demo in demographics) {
    if (demo %in% names(data_BCFA)) {
      cat("\n=== Response Surface Analysis by", demo, "===\n")
      # Split data by demographic
      demo_groups <- split(data_BCFA, data_BCFA[[demo]])
      
      for (group_name in names(demo_groups)[1:min(3, length(demo_groups))]) {  # Limit to first 3 groups
        group_data <- demo_groups[[group_name]]
        cat("\nAnalyzing group:", group_name, "\n")
        
        # Create temporary analyzer for this group
        temp_analy <- regrissorClass$new(group_data)
        
        # Perform response surface analysis
        rs_group <- temp_analy$perform_response_surface_analysis_two(
          formula = Performance ~ SO(Sensitivity, Th_AQ_Effect),
          model_type = "second_order",
          data = group_data,
          plot = FALSE,  # Don't plot for each group
          coded = TRUE,
          canonical = TRUE
        )
        
        # Extract key results
        r_squared <- summary(rs_group$model)$r.squared
        cat("R-squared for", group_name, ":", r_squared, "\n")
        
        # Extract stationary point if available
        if (!is.null(rs_group$stationary_point)) {
          cat("Stationary point for", group_name, ":\n")
          print(rs_group$stationary_point)
        }
      }
    }
  }
  ###-----------------------------------------------------------------------------
  # Example 4: Second-order model with three variables
  cat("\n=== Second-Order Analysis with All Variables ===\n")
  rs_second_sen_ThAQLiSo <- analy_BCFA$perform_response_surface_analysis_two(
    formula = Sensitivity ~ SO(Th_AQ_Effect, Li_So_Effect),
    model_type = "second_order", 
    data       = analy_BCFA$data,
    plot = TRUE,
    coded = TRUE,
    steepest_ascent = TRUE,
    canonical = TRUE,
    contour = TRUE) 
  
  
  # Print the results
  print(rs_second_sen_ThAQLiSo)
  
  # Step 8: Extract and analyze specific results
  
  # Extract coefficients
  coefficient_SenThAQLiSo <- rs_second_sen_ThAQLiSo$coefficients
  cat("\nModel Coefficients:\n")
  print(coefficient_SenThAQLiSo)
  
  # Extract canonical analysis for second-order model
  if (!is.null(rs_second_sen_ThAQLiSo$canonical_analysis)) {
    cat("\nCanonical Analysis:\n")
    cat("Eigenvalues:", rs_second_sen_ThAQLiSo$canonical_analysis$eigenvalues, "\n")
    cat("Stationary point:", rs_second_sen_ThAQLiSo$canonical_analysis$xs, "\n")
  }
  
  # Step 9: Generate predictions for optimization
  if (!is.null(rs_second_sen_ThAQLiSo$predictions)) {
    pred_data_SeThAQLiSo <- rs_second_sen_ThAQLiSo$predictions
    cat("\nOptimization Analysis:\n")
    cat("Variable names:", pred_data_SeThAQLiSo$variable_names, "\n")
    
    # Find maximum predicted value
    max_idx_SeThAQLiSo <- which.max(pred_data_SeThAQLiSo$predicted_values)
    optimum_SeThAQLiSo <- pred_data_SeThAQLiSo$grid[max_idx, ]
    cat("Predicted optimum at:\n")
    print(optimum_SeThAQLiSo)
    cat("Maximum predicted performance:", pred_data_SeThAQLiSo$predicted_values[max_idx], "\n")
  }
  
  # Step 10: Models R-square result
  cat("Second-order model R-squared:", summary(rs_second_sen_ThAQLiSo$model)$r.squared, "\n")
  
  # Step 11: Advanced analysis - Response surface for different demographic groups
  demographics <- c("Gender", "Location.of.Leaving", "Occupation")
  
  for (demo in demographics) {
    if (demo %in% names(data_BCFA)) {
      cat("\n=== Response Surface Analysis by", demo, "===\n")
      # Split data by demographic
      demo_groups <- split(data_BCFA, data_BCFA[[demo]])
      
      for (group_name in names(demo_groups)[1:min(3, length(demo_groups))]) {  # Limit to first 3 groups
        group_data <- demo_groups[[group_name]]
        cat("\nAnalyzing group:", group_name, "\n")
        
        # Create temporary analyzer for this group
        temp_analy <- regrissorClass$new(group_data)
        
        # Perform response surface analysis
        rs_group <- temp_analy$perform_response_surface_analysis_two(
          formula = Sensitivity ~ SO(Th_AQ_Effect, Li_So_Effect),
          model_type = "second_order",
          data = group_data,
          plot = FALSE,  # Don't plot for each group
          coded = TRUE,
          canonical = TRUE
        )
        
        # Extract key results
        r_squared <- summary(rs_group$model)$r.squared
        cat("R-squared for", group_name, ":", r_squared, "\n")
        
        # Extract stationary point if available
        if (!is.null(rs_group$stationary_point)) {
          cat("Stationary point for", group_name, ":\n")
          print(rs_group$stationary_point)
        }
      }
    }
  }
  
  # ============================================================
  # Response Surface Analysis — Method One (Simple String-Based)
  # perform_response_surface_analysis(response, predictors, plot)
  # CONSTRAINT: exactly 2 predictors required
  # ============================================================
  
  # --- Call 1: Performance as response, Sensitivity and Th_AQ_Effect as predictors
  rsa_result_1 <- analy_BCFA$perform_response_surface_analysis(
    response   = "Sensitivity",
    predictors = c("Th_AQ_Effect", "Li_So_Effect"),
    plot       = TRUE
  )
  
  # --- Extract and inspect results
  print(rsa_result_1$summary)               # Full RSM model summary (coefficients, F-stats, p-values)
  print(rsa_result_1$stationary_point)      # Optimal (x1, x2) values where response is maximized/minimized
  cat("Method used:", rsa_result_1$method, "\n")
  
  # --- Manually pull R-squared from the embedded model
  cat("R-squared:", summary(rsa_result_1$model)$r.squared, "\n")
  
  # --- Extract coefficients table
  coef_table <- coef(rsa_result_1$model)
  print(coef_table)
  ###=============================================================================
  ###=============================================================================
  # The following tests include 
  #     - chi-square tests, 
  
  
  # declare the new Opject before any method implementation
  conf_Analyzer = cfTestClass$new(input=data_BCFA,
                                  file_sep = ",", 
                                  header = TRUE)
  
  
  # Create a list to store all results for later access
  all_chi_results <- list()
  # Create an empty data frame to store a summary table of p-values and effect sizes
  summary_df <- data.frame(
    Variable_1 = character(),
    Variable_2 = character(),
    ChiSq_P_Value = numeric(),
    Fishers_P_Value = numeric(),
    Cramers_V = numeric(),
    Association = character(),
    stringsAsFactors = FALSE
  )
  
  
  
  
  # extract the name of categorical variables from the class:
  categorical_vars <- conf_Analyzer$categorical_cols
  categorical_vars <- intersect(
    categorical_vars,
    c("Gender", "Occupation", "Location.of.Leaving", "age", "Length", "Weight")
  )
  print(categorical_vars)
  #iterate over all variables and made chi-square test and Fisher test between them (15) iteration
  for (i in c(1:(length(categorical_vars)-1))){
    for (j in c((i+1):length(categorical_vars))){
      
      #prepare data
      var_1 <- categorical_vars[i]
      var_2 <- categorical_vars[j]
      # Test independence between var1 and var2
      chi_results <- conf_Analyzer$perform_chi_square_test(var1 = var_1, 
                                                           var2 = var_2
      )
      
      # Initialize Fisher's p-value as NA
      fisher_p <- NA
      
      # Check if Chi-Square assumptions were violated (expected frequencies < 5)
      # If so, run Fisher's Exact Test as a robust fallback
      if (any(chi_results$expected_frequencies < 5, na.rm = TRUE)) {
        cat("\n⚠ Expected frequencies < 5 detected. Supplementing with Fisher's Exact Test...\n")
        
        # Create the contingency table directly from the data
        cont_table <- table(data_BCFA[[var_1]], data_BCFA[[var_2]])
        
        # Run Fisher's Exact Test with Monte Carlo simulation 
        # (simulate.p.value=TRUE is required for tables larger than 2x2 to avoid computation timeouts)
        fisher_res <- fisher.test(cont_table, simulate.p.value = TRUE, B = 2000)
        fisher_p <- fisher_res$p.value
        
        cat(sprintf("Fisher's Exact Test p-value: %.6f\n", fisher_p))
      }
      # Append the Fisher's result to the chi_results object for complete storage
      chi_results$fisher_p_value <- fisher_p
      
      # Store the full results in the list
      pair_name <- paste(var_1, "vs", var_2, sep = "_")
      all_chi_results[[pair_name]] <- chi_results
      
      # Append to the summary data frame
      summary_df <- rbind(summary_df, data.frame(
        Variable_1 = var_1,
        Variable_2 = var_2,
        ChiSq_P_Value = chi_results$p_value,
        Fishers_P_Value = fisher_p,
        Cramers_V = ifelse(is.null(chi_results$effect_sizes$cramers_v), NA_real_, chi_results$effect_sizes$cramers_v),
        Association = ifelse(is.null(chi_results$effect_sizes$cramers_v_interpretation), NA_character_, chi_results$effect_sizes$cramers_v_interpretation),
        stringsAsFactors = FALSE
      ))
      
    }
  }
  # ============================================================
  # PRINT SUMMARY TABLE
  # ============================================================
  cat("\n\n", rep("=", 80), "\n", sep = "")
  cat("SUMMARY OF ALL CATEGORICAL ASSOCIATIONS\n")
  cat(rep("=", 80), "\n\n", sep = "")
  
  # Format p-values while preserving NAs for Fisher's fallback label
  fisher_na_mask <- is.na(summary_df$Fishers_P_Value)
  summary_df$ChiSq_P_Value <- format.pval(summary_df$ChiSq_P_Value, digits = 4)
  summary_df$Fishers_P_Value <- format.pval(summary_df$Fishers_P_Value, digits = 4)
  summary_df$Fishers_P_Value[fisher_na_mask] <- "N/A (ChiSq OK)"
  
  print(summary_df, row.names = FALSE)
  write.csv(summary_df, file.path(dir_tables, "chi_square_association_summary.csv"), row.names = FALSE)
  
  cat("\nNote: If Fishers_P_Value is 'N/A (ChiSq OK)', the Chi-Square assumptions were met.\n")
  cat("If Fishers_P_Value is present, the Chi-Square approximation was unreliable (expected counts < 5).\n")
  
  ###=========================================================================================
  ###=============================================================================
  # The following tests include 
  #     - stratified test result
  # ---- small helpers: a stratum whose model could not be fitted must NOT break the table ----
  .num1 <- function(x) {                      # first value of x as a number, or NA if missing/non-numeric
    if (is.null(x) || length(x) == 0) return(NA_real_)
    suppressWarnings(as.numeric(x[[1]]))
  }
  .pick <- function(s, ...) {                 # first non-NULL element of s among the given names (exact match)
    if (!is.list(s)) return(NULL)
    for (nm in c(...)) if (!is.null(s[[nm]])) return(s[[nm]])
    NULL
  }
  .get_strata <- function(res) {              # strata may be top-level, or nested under $level_models
    if (is.list(res) && is.list(res[["level_models"]])) res[["level_models"]] else res
  }
  
  stratified_rows             <- list()       # one small data.frame per stratum (bound once, after the loops)
  all_stratified_results      <- list()       # raw result objects, keyed by the stratifying variable
  all_stratified_effect_sizes <- list()       # effect sizes, keyed by variable then stratum
  
  for (strat_var in categorical_vars) {
    # One failing variable (e.g. a stratum with too few rows) must not stop the whole script
    strat_res <- tryCatch(
      conf_Analyzer$perform_stratified_analysis(
        data            = conf_Analyzer$data,
        outcome         = "Performance",
        predictors      = c("Sensitivity", "Th_AQ_Effect", "Li_So_Effect"),
        stratify_by_var = strat_var
      ),
      error = function(e) {
        cat("Stratified analysis FAILED for '", strat_var, "': ", conditionMessage(e), "\n", sep = "")
        NULL
      }
    )
    if (is.null(strat_res)) next
    
    # Save the entire result object into the master list (keyed by the variable name)
    all_stratified_results[[strat_var]] <- strat_res
    
    strata <- .get_strata(strat_res)
    if (length(strata) == 0 || is.null(names(strata))) {
      cat("No named strata returned for '", strat_var, "' - skipped.\n", sep = "")
      next
    }
    
    # Extract metrics for the summary table (NA when a stratum has no R-squared)
    for (stratum_name in names(strata)) {
      stratum <- strata[[stratum_name]]
      r2 <- .num1(.pick(stratum, "r_squared", "r.squared"))
      n  <- .num1(.pick(stratum, "n_obs", "n"))
      
      stratified_rows[[length(stratified_rows) + 1]] <- data.frame(
        Stratify_By = strat_var,
        Stratum     = stratum_name,
        N_Obs       = n,
        R_Squared   = r2,
        stringsAsFactors = FALSE
      )
      
      # Effect size for THIS stratum (previously this ran once per variable, outside the
      # stratum loop, so only the last stratum was used and the result was thrown away)
      if (!is.na(r2)) {
        all_stratified_effect_sizes[[strat_var]][[stratum_name]] <- tryCatch(
          conf_Analyzer$extract_effect_sizes(list(r.squared = r2), "regression"),
          error = function(e) {
            cat("Effect size failed for ", strat_var, " / ", stratum_name, ": ", conditionMessage(e), "\n", sep = "")
            NULL
          }
        )
      }
    }
  }
  
  stratified_summary_df <- if (length(stratified_rows) > 0) {
    do.call(rbind, stratified_rows)
  } else {
    data.frame(Stratify_By = character(), Stratum = character(),
               N_Obs = numeric(), R_Squared = numeric(), stringsAsFactors = FALSE)
  }
  
  # ============================================================
  # PRINT OUT THE CONSOLIDATED RESULTS
  # ============================================================
  
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("CONSOLIDATED STRATIFIED ANALYSIS RESULTS\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # Grouped by stratifying variable
  print(stratified_summary_df, row.names = FALSE)
  
  # Sorted so you can see which stratum had the highest R-squared
  # (previously the sorted table was built but never printed or saved)
  stratified_summary_sorted <- stratified_summary_df[order(-stratified_summary_df$R_Squared), ]
  cat("\nSorted by R-squared (highest first). Treat strata with very few observations",
      "(small N_Obs) with caution - their R-squared is unstable:\n\n")
  print(stratified_summary_sorted, row.names = FALSE)
  
  write.csv(stratified_summary_df,     file.path(dir_tables, "stratified_analysis_summary.csv"),        row.names = FALSE)
  write.csv(stratified_summary_sorted, file.path(dir_tables, "stratified_analysis_summary_sorted.csv"), row.names = FALSE)
  
  ###=========================================================================================
  ###=============================================================================
  # The following tests include 
  #     - Mediation/Moderation Analysis (Conditional on Theory)
  
  # Mediation Analysis Example
  # Run the Lavaan mediation analysis
  lavaan_med_results <- conf_Analyzer$perform_lavaan_mediation(
    data = conf_Analyzer$data,
    demographic_var = "age",             # Categorical variable!
    outcome_var = "Performance",
    mediator_var = "Th_AQ_Effect",
    # reference_group omitted -> the function default is used (add e.g. reference_group = "18-25" to set a baseline age group)
    n_boot = 1000
  )
  
  # To access specific results later:
  # lavaan_med_results$estimates
  # View mediation results
  print(lavaan_med_results)
  
  # If you want to include Moderation Analysis
  moderation_results <- conf_Analyzer$perform_mediation_moderation_analysis(
    data = conf_Analyzer$data,
    demographic_var = "Sensitivity",
    outcome_var = "Performance", 
    mediator_var = "Th_AQ_Effect",
    moderator_var = "Gender",              # Add a moderator variable
    n_boot = 1000,
    alpha = 0.05
  )
  print(moderation_results )
  
  ###=========================================================================================
  ###=============================================================================
  # The following tests include 
  #     - Effect Size Calculation and Standardized Reporting
  #     - Sensitivity Analysis and Robustness Testing
  sensitivity_results_perf = conf_Analyzer$perform_sensitivity_analysis(data =  conf_Analyzer$data, 
                                                                        model_type = "linear",
                                                                        dependent_var = "Performance",
                                                                        independent_vars = c("Sensitivity", "Th_AQ_Effect", "Li_So_Effect"),
                                                                        outlier_method = "iqr",
                                                                        missing_data_methods = c("listwise", "mean_imputation"),
                                                                        alpha = 0.05) 
  
  # 1. View how many outliers were found in each predictor
  print(sensitivity_results_perf$outlier_analysis$outlier_info)
  
  # 2. Compare R-squared before and after removing outliers
  print(sensitivity_results_perf$outlier_analysis$impact_on_models)
  
  # 3. Check if the model assumptions (Normality, Homogeneity) held
  print(sensitivity_results_perf$assumption_validation)
  
  # 4. View how the model performed across different subgroups (Gender, Occupation, etc.)
  print(sensitivity_results_perf$subgroup_analysis)
  
  ###=============================================================================
  ###=============================================================================
  analy_BCFA$list_all_methods()
  conf_Analyzer$list_all_methods()
  ###=============================================================================
  ###=============================================================================
  ###=============================================================================
  ###=============================================================================
  ###=============================================================================
  ##Create new two objects  analy_BOr  which is the regressor class instant, and  
  ## analy_BOr_conf which is the cfTestClass instant
  analy_BOr = regrissorClass$new(data_BOrRank)
  analy_BOr_conf = cfTestClass$new(input=data_BOrRank,
                                   file_sep = ",", 
                                   header = TRUE)
  
  #perform the rest on the ranked discrete data
  # Mann-Whitney U test (e.g., distribution of performance_decrease between two groups)
  # 'age' has more than 2 groups, and Mann-Whitney / KS accept exactly 2 groups ("Test requires exactly
  # 2 groups"). For a multi-level variable use Kruskal-Wallis + pairwise Mann-Whitney instead.
  results_kw_BOr_perfAQ_age <- perform_kw_then_pairwise_mw(analy_BOr, "Performance.under.AQ", "age", plot = TRUE)
  
  # The 2-group KS test is valid when the grouping variable is Gender.
  ks_result_Ranked <- tryCatch({
    analy_BOr$perform_mann_whitney_ks("Performance.under.AQ", "Gender", type = "ks", plot = TRUE)
  }, error = function(e) {
    cat("Note: KS test for Performance.under.AQ by Gender skipped:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(ks_result_Ranked)) print(ks_result_Ranked$p_value)
  
  
  # ==============================================================================
  # EXECUTION: Non-Parametric Tests on Ranked Discrete Data
  # ==============================================================================
  
  # 1. Get Names of all colmons, then hardcoding the name of ranked data columns. 
  names(data_BOrRank)
  # 3. Define the ranked outcome variables from your CSV
  ranked_vars <- analy_BOr$numeric_cols
  
  # Mann-Whitney and KS tests require exactly 2 groups. Gender is perfect for this.
  group_var <- "Gender"
  
  # Create empty data frames to store the summary of all tests
  mw_summary <- data.frame(Variable = character(), U_statistic = numeric(), P_value = numeric(), Significance = character(), stringsAsFactors = FALSE)
  ks_summary <- data.frame(Variable = character(), D_statistic = numeric(), P_value = numeric(), Significance = character(), stringsAsFactors = FALSE)
  
  # 4. Loop through each ranked variable and run the tests
  for (var in ranked_vars) {
    cat("\n", rep("=", 60), "\n", sep = "")
    cat("Testing:", var, "by", group_var, "\n")
    cat(rep("=", 60), "\n", sep = "")
    
    # --- Mann-Whitney U Test ---
    mw_res <- tryCatch({
      analy_BOr$perform_mann_whitney_ks(outcome = var, group_column = group_var, type = "mann_whitney", plot = TRUE)
    }, error = function(e) {
      cat("Mann-Whitney Error:", e$message, "\n")
      return(NULL)
    })
    
    if (!is.null(mw_res)) {
      mw_summary <- rbind(mw_summary, data.frame(
        Variable = var,
        U_statistic = unname(mw_res$statistic),
        P_value = mw_res$p_value,
        Significance = ifelse(mw_res$p_value < 0.05, "Significant", "Not Significant")
      ))
    }
    
    # --- Kolmogorov-Smirnov Test ---
    ks_res <- tryCatch({
      analy_BOr$perform_mann_whitney_ks(outcome = var, group_column = group_var, type = "ks", plot = FALSE)
    }, error = function(e) {
      cat("KS Error:", e$message, "\n")
      return(NULL)
    })
    
    if (!is.null(ks_res)) {
      ks_summary <- rbind(ks_summary, data.frame(
        Variable = var,
        D_statistic = unname(ks_res$statistic),
        P_value = ks_res$p_value,
        Significance = ifelse(ks_res$p_value < 0.05, "Significant", "Not Significant")
      ))
    }
  }
  
  # 5. Print and export the consolidated summary tables
  cat("\n\n=== MANN-WHITNEY U TEST SUMMARY (Male vs Female) ===\n")
  print(mw_summary)
  write.csv(mw_summary, file.path(dir_tables, "ranked_mann_whitney_summary.csv"), row.names = FALSE)
  
  cat("\n\n=== KOLMOGOROV-SMIRNOV TEST SUMMARY (Male vs Female) ===\n")
  print(ks_summary)
  write.csv(ks_summary, file.path(dir_tables, "ranked_kolmogorov_smirnov_summary.csv"), row.names = FALSE)
  
  
  #####===========================================================================
  ##----------------------------------------------------------------------------##
  #####===========================================================================
  # Goodman and Kruskal's gamma (for ordinal-ordinal associations)
  # Kendall's tau-b (for ties in ordinal data)
  # Extract the two ordinal columns from your ranked data object
  var1 <- analy_BOr$data$AQ.sensitivity
  var2 <- analy_BOr$data$Performance.under.AQ
  
  # 1. Goodman and Kruskal's gamma
  gamma_result <- GoodmanKruskalGamma(var1, var2, conf.level = 0.95)
  cat("\nGoodman and Kruskal's Gamma (AQ sensitivity vs Performance under AQ):\n")
  print(gamma_result)
  
  # 2. Kendall's tau-b
  tau_b_result <- KendallTauB(var1, var2, conf.level = 0.95)
  cat("\nKendall's Tau-b (AQ sensitivity vs Performance under AQ):\n")
  print(tau_b_result)
  ##-------------------------------------------------------------------------------
  # Create empty data frame to store results
  # -------------------------------------------------------------------------------
  # Corrected code block
  # -------------------------------------------------------------------------------
  
  # library(DescTools)   # for GoodmanKruskalGamma
  
  # Goodman-Kruskal gamma with an asymptotic (Wald) p-value.
  # DescTools::GoodmanKruskalGamma(conf.level = 0.95) returns a NAMED NUMERIC VECTOR
  # c(gamma, lwr.ci, upr.ci) - not a matrix - and clips the CI to [-1, 1]. The standard error is
  # therefore recovered from the side of the CI that was NOT clipped.
  gk_gamma_with_p <- function(f1, f2, conf.level = 0.95) {
    g   <- DescTools::GoodmanKruskalGamma(f1, f2, conf.level = conf.level)
    est <- as.numeric(g[1]); lwr <- as.numeric(g[2]); upr <- as.numeric(g[3])
    z   <- qnorm(1 - (1 - conf.level) / 2)
    se  <- NA_real_
    if (!is.na(est) && !is.na(lwr) && lwr > -1) {
      se <- (est - lwr) / z
    } else if (!is.na(est) && !is.na(upr) && upr < 1) {
      se <- (upr - est) / z
    }
    p <- if (!is.na(se) && se > 0) 2 * (1 - pnorm(abs(est / se))) else NA_real_
    list(gamma = est, p.value = p)
  }
  
  # Initialize empty data frame to store results (with desired columns)
  ordinal_assoc_results <- data.frame(
    Var1 = character(),
    Var2 = character(),
    Kendall_Tau_b = numeric(),
    Tau_b_P_Value = numeric(),
    Goodman_Gamma = numeric(),
    Gamma_P_Value = numeric(),
    N_Pairs = integer(),
    Tau_b_Significant = logical(),
    Gamma_Significant = logical(),
    stringsAsFactors = FALSE
  )
  
  # Generate all unique pairs of variables (assumes 'ranked_vars' exists)
  var_pairs <- combn(ranked_vars, 2, simplify = FALSE)
  
  cat("\n=== Calculating Ordinal Associations (Gamma & Tau-b) ===\n")
  
  for (pair_idx in seq_along(var_pairs)) {
    var1_name <- var_pairs[[pair_idx]][1]
    var2_name <- var_pairs[[pair_idx]][2]
    
    # Extract raw data
    var1_raw <- analy_BOr$data[[var1_name]]
    var2_raw <- analy_BOr$data[[var2_name]]
    
    # Convert to numeric (for Kendall) and factor (for Gamma)
    var1_num <- as.numeric(var1_raw)   # factor → integer codes, numeric → unchanged
    var2_num <- as.numeric(var2_raw)
    var1_fac <- as.factor(var1_raw)
    var2_fac <- as.factor(var2_raw)
    
    # Complete cases (exclude any missing values)
    complete_idx <- complete.cases(var1_num, var2_num)
    n_pairs <- sum(complete_idx)
    
    # Skip if too few complete pairs
    if (n_pairs < 2) {
      new_row <- data.frame(
        Var1 = var1_name,
        Var2 = var2_name,
        Kendall_Tau_b = NA_real_,
        Tau_b_P_Value = NA_real_,
        Goodman_Gamma = NA_real_,
        Gamma_P_Value = NA_real_,
        N_Pairs = n_pairs,
        Tau_b_Significant = NA,
        Gamma_Significant = NA,
        stringsAsFactors = FALSE
      )
      ordinal_assoc_results <- rbind(ordinal_assoc_results, new_row)
      next
    }
    
    # ---- 1. Kendall's Tau-b ----
    tau_b_result <- tryCatch({
      ct <- cor.test(var1_num[complete_idx], var2_num[complete_idx],
                     method = "kendall", use = "complete.obs")
      list(estimate = as.numeric(ct$estimate), p_value = ct$p.value)
    }, error = function(e) {
      cat("\n    Warning: Kendall Tau-b failed for", var1_name, "&", var2_name, "-", e$message, "\n")
      list(estimate = NA_real_, p_value = NA_real_)
    })
    
    # ---- 2. Goodman-Kruskal Gamma ----
    gamma_result <- tryCatch({
      g <- gk_gamma_with_p(var1_fac, var2_fac)
      list(estimate = g$gamma, p_value = g$p.value)
    }, error = function(e) {
      cat("\n    Warning: Goodman-Kruskal Gamma failed for", var1_name, "&", var2_name, "-", e$message, "\n")
      list(estimate = NA_real_, p_value = NA_real_)
    })
    
    # ---- Assemble row ----
    new_row <- data.frame(
      Var1 = var1_name,
      Var2 = var2_name,
      Kendall_Tau_b = tau_b_result$estimate,
      Tau_b_P_Value = tau_b_result$p_value,
      Goodman_Gamma = gamma_result$estimate,
      Gamma_P_Value = gamma_result$p_value,
      N_Pairs = n_pairs,
      Tau_b_Significant = ifelse(!is.na(tau_b_result$p_value) && tau_b_result$p_value < 0.05, TRUE, FALSE),
      Gamma_Significant = ifelse(!is.na(gamma_result$p_value) && gamma_result$p_value < 0.05, TRUE, FALSE),
      stringsAsFactors = FALSE
    )
    
    ordinal_assoc_results <- rbind(ordinal_assoc_results, new_row)
  }
  
  # View and export the full summary table
  print(ordinal_assoc_results)
  write.csv(ordinal_assoc_results, file.path(dir_tables, "ordinal_associations_method1.csv"), row.names = FALSE)
  
  
  # ==============================================================================
  # CALCULATE KENDALL'S TAU-B AND GOODMAN-KRUSKAL GAMMA (BULLETPROOF METHOD)
  # ==============================================================================
  
  library(DescTools) # Keep this loaded for the manual Gamma calculation trick
  
  # Create empty data frame to store results
  ordinal_assoc_results <- data.frame(
    Var1 = character(),
    Var2 = character(),
    Gamma = numeric(),
    Gamma_P_Value = numeric(),
    Tau_b = numeric(),
    Tau_b_P_Value = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Generate all unique pairs of variables
  var_pairs <- combn(ranked_vars, 2, simplify = FALSE)
  
  cat("\n=== Calculating Ordinal Associations (Gamma & Tau-b) ===\n")
  
  for (pair in var_pairs) {
    v1_name <- pair[1]
    v2_name <- pair[2]
    
    # 1. Extract data as NUMERIC (Required for cor.test)
    v1_num <- as.numeric(analy_BOr$data[[v1_name]])
    v2_num <- as.numeric(analy_BOr$data[[v2_name]])
    
    # 2. Extract data as FACTOR (Required for DescTools)
    v1_fac <- as.factor(analy_BOr$data[[v1_name]])
    v2_fac <- as.factor(analy_BOr$data[[v2_name]])
    
    # --- Calculate Kendall's Tau-b using cor.test ---
    tau_b_res <- tryCatch({
      res <- cor.test(v1_num, v2_num, method = "kendall")
      list(tau_b = as.numeric(res$estimate), p.value = res$p.value)
    }, error = function(e) {
      list(tau_b = NA_real_, p.value = NA_real_)
    })
    
    # --- Calculate Goodman and Kruskal's Gamma (asymptotic Wald p-value from CI) ---
    gamma_res <- tryCatch({
      gk_gamma_with_p(v1_fac, v2_fac)
    }, error = function(e) {
      list(gamma = NA_real_, p.value = NA_real_)
    })
    
    # Append to results
    ordinal_assoc_results <- rbind(ordinal_assoc_results, data.frame(
      Var1 = v1_name,
      Var2 = v2_name,
      Gamma = gamma_res$gamma,
      Gamma_P_Value = gamma_res$p.value,
      Tau_b = tau_b_res$tau_b,
      Tau_b_P_Value = tau_b_res$p.value,
      stringsAsFactors = FALSE
    ))
  }
  
  # View and export the fully populated table
  cat("\n=== Full Ordinal Associations Summary ===\n")
  print(ordinal_assoc_results)
  write.csv(ordinal_assoc_results, file.path(dir_tables, "ordinal_associations_final.csv"), row.names = FALSE)
  
  # ==============================================================================
  # FILTER TO SIGNIFICANT ASSOCIATIONS (p < 0.05)
  # ==============================================================================
  significant_assoc <- ordinal_assoc_results[
    (!is.na(ordinal_assoc_results$Tau_b_P_Value) & ordinal_assoc_results$Tau_b_P_Value < 0.05) |
      (!is.na(ordinal_assoc_results$Gamma_P_Value) & ordinal_assoc_results$Gamma_P_Value < 0.05), 
  ]
  
  cat("\n=== Significant Ordinal Associations (p < 0.05) ===\n")
  print(significant_assoc)
  write.csv(significant_assoc, file.path(dir_tables, "ordinal_associations_significant.csv"), row.names = FALSE)
  
  
  
  ## data_BOrRank
  ## Sensitivity, Performance, Th_AQ_Effect, Li_So_Effect
  ## Location.of.Leaving, Occupation, age, Length, Weight, Gender 
  #####===========================================================================
  #####===========================================================================
  #####===========================================================================
  #####===========================================================================
  #####===========================================================================
  #perform this on the ranked discrete data and continuous data
  # 3. Levene's test (e.g., variance homogeneity of productivity by profession)
  # Call Levene's test on the ranked data object
  #perform this on the ranked discrete data and continuous data
  # 3. Levene's test (e.g., variance homogeneity of productivity by profession)
  # Call Levene's test on the ranked data object
  # ==============================================================================
  # PRE-EXECUTION VALIDATION: Verify required packages and data integrity
  # ==============================================================================
  
  # Dependency verification function
  verify_dependencies <- function(packages_required = c("car", "nortest", "kSamples")) {
    missing_packages <- c()
    for (pkg in packages_required) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        missing_packages <- c(missing_packages, pkg)
      }
    }
    if (length(missing_packages) > 0) {
      cat("WARNING: Missing packages:\n")
      cat("  install.packages(c(", paste(shQuote(missing_packages), collapse = ", "), "))\n")
      return(FALSE)
    }
    return(TRUE)
  }
  
  # Execute dependency check
  if (!verify_dependencies()) {
    cat("WARNING: continuing anyway - any test that needs a missing package will be logged as an error below.\n")
  }
  
  # Verify object initialization
  if (is.null(analy_BOr$data) || nrow(analy_BOr$data) == 0) {
    stop("analy_BOr object not properly initialized or contains no data")
  }
  
  if (is.null(analy_BCFA$data) || nrow(analy_BCFA$data) == 0) {
    stop("analy_BCFA object not properly initialized or contains no data")
  }
  
  # Keep master PDF graphics device open and reset par()
  while (dev.cur() > 1 && dev.cur() != bcfa_pdf_dev) {
    dev.off()
  }
  
  # Reset par() to default specifications
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, mgp = c(3, 1, 0))
  # ==============================================================================
  # SECTION 1: LEVENE'S TEST FOR HOMOGENEITY OF VARIANCE (Ranked/Raw Data)
  # ==============================================================================
  # Purpose: Test if outcome variable variance is homogeneous across demographic groups
  # Null hypothesis (H₀): Variances are equal across groups
  # Alternative (H₁): At least one group has unequal variance
  
  cat("\n=== LEVENE'S TEST FOR VARIANCE HOMOGENEITY ===\n\n")
  while (dev.cur() > 1 && dev.cur() != bcfa_pdf_dev) {
    dev.off()
  }
  
  # Reset par() to default specifications
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, mgp = c(3, 1, 0))
  
  # Test 1.1: Variance homogeneity of "Performance under TC" across Gender
  # Keep master PDF graphics device open and reset par()
  while (dev.cur() > 1 && dev.cur() != bcfa_pdf_dev) {
    dev.off()
  }
  
  # Reset par() to default specifications
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, mgp = c(3, 1, 0))
  
  # Now execute your Levene's test with plotting enabled
  lev_result_ranked <- analy_BOr$perform_levene_anderson(
    outcome = "Performance.under.TC",      # Outcome variable (must be numeric)
    group_column = "Gender",               # Grouping factor
    type = "levene",                       # Levene's homogeneity test (Levene, 1960)
    plot = TRUE                            # Generate boxplot visualization
  )
  
  
  cat("  F-statistic:", round(lev_result_ranked$statistic, 4), "\n")
  cat("  p-value:", round(lev_result_ranked$p_value, 4), "\n")
  if (lev_result_ranked$p_value < 0.05) {
    cat("  Interpretation: Variances are SIGNIFICANTLY DIFFERENT across Gender (p < 0.05)\n")
    cat("  Recommendation: Use Welch's t-test or non-parametric Mann-Whitney U test\n")
  } else {
    cat("  Interpretation: Variances are NOT significantly different (p ≥ 0.05)\n")
    cat("  Recommendation: Standard t-test with equal variance assumption is appropriate\n")
  }
  
  # Test 1.2: Variance homogeneity of "TC sensitivity" across Gender
  cat("\n\nTest 1.2: TC Sensitivity by Gender\n")
  lev_tc_gender <- analy_BOr$perform_levene_anderson(
    outcome = "TC.sensitivity",            # Thermal Comfort sensitivity
    group_column = "Gender",
    type = "levene",
    plot = TRUE
  )
  
  cat("  F-statistic:", round(lev_tc_gender$statistic, 4), "\n")
  cat("  p-value:", round(lev_tc_gender$p_value, 4), "\n")
  cat("  Interpretation:", 
      ifelse(lev_tc_gender$p_value < 0.05, 
             "Unequal variances (heteroscedastic)\n", 
             "Equal variances (homoscedastic)\n"))
  
  # Test 1.3: Variance homogeneity of "Performance under AQ" across Occupation
  cat("\n\nTest 1.3: Performance under AQ by Occupation\n")
  lev_perf_occ <- analy_BOr$perform_levene_anderson(
    outcome = "Performance.under.AQ",      # Air Quality performance impact
    group_column = "Occupation",           # Occupational category
    type = "levene",
    plot = TRUE
  )
  
  cat("  F-statistic:", round(lev_perf_occ$statistic, 4), "\n")
  cat("  p-value:", round(lev_perf_occ$p_value, 4), "\n")
  cat("  Interpretation:", 
      ifelse(lev_perf_occ$p_value < 0.05, 
             "Variances differ significantly across occupations\n", 
             "Variances are homogeneous across occupations\n"))
  # ==============================================================================
  # SUMMARY AND RECOMMENDATIONS
  # ==============================================================================
  
  cat("\n\n=== STATISTICAL TESTING SUMMARY AND RECOMMENDATIONS ===\n")
  cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
  cat("\n1. VARIANCE HOMOGENEITY (Levene's Test):\n")
  cat("   • Assesses assumption of equal variances across groups\n")
  cat("   • Failure (p < 0.05) → Use Welch's or non-parametric alternatives\n")
  
  cat("\n2. UNIVARIATE NORMALITY (Anderson-Darling, Per-Group):\n")
  cat("   • Tests whether scores within each group follow N(μ,σ²)\n")
  cat("   • Failure (p < 0.05) → Consider transformation or non-parametric tests\n")
  
  cat("\n3. DISTRIBUTIONAL EQUIVALENCE (K-Sample Anderson-Darling):\n")
  cat("   • Tests whether demographic strata have identical distributions\n")
  cat("   • Significant (p < 0.05) → Differential IEQ effects across groups\n")
  cat("   • Non-significant (p ≥ 0.05) → Uniform environmental sensitivity profile\n")
  
  cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
  ## perform surface response analysis on continuous factor data
  # ==============================================================================
  # ==============================================================================
  # ==============================================================================
  # ==============================================================================
  # ==============================================================================
  
  
  # ==============================================================================
  # ORDINAL LOGISTIC REGRESSION
  # ==============================================================================
  
  # Let's model "Performance under TC" (as an ordinal outcome: 1-5) 
  # predicted by "TC sensitivity", "AQ sensitivity", and "Gender"
  
  ord_log_model <- analy_BOr$fit_ordinal_logistic_regression(
    outcome = "Performance.under.TC", 
    predictors = c("TC.sensitivity", "AQ.sensitivity", "Gender"), 
    conf_level = 0.95, 
    plot = TRUE
  )
  
  # Interpret the results:
  # - Odds_Ratio > 1: As the predictor increases, the odds of being in a higher performance category increase.
  # - Odds_Ratio < 1: As the predictor increases, the odds of being in a higher performance category decrease.
  # - P_Value < 0.05: The predictor is statistically significant.
  
  # If you want to use the CFA data (analy_BCFA) but treat the outcome as ordinal,
  # you can still use this method if you convert the continuous outcome to an ordered factor.
  # Example: Convert 'Sensitivity' to Low/Med/High
  # analy_BCFA$data$Sensitivity_Ord <- cut(analy_BCFA$data$Sensitivity, 
  #                                        breaks = quantile(analy_BCFA$data$Sensitivity, probs = c(0, 0.33, 0.66, 1)), 
  #                                        include.lowest = TRUE, 
  #                                        labels = c("Low", "Medium", "High"))
  # analy_BCFA$data$Sensitivity_Ord <- as.ordered(analy_BCFA$data$Sensitivity_Ord)
  
  # ord_log_model_cfa <- analy_BCFA$fit_ordinal_logistic_regression(
  #   outcome = "Sensitivity_Ord", 
  #   predictors = c("Th_AQ_Effect", "Li_So_Effect"), 
  #   conf_level = 0.95, 
  #   plot = TRUE
  # )
  #-------------------------------------------------------------------------------
  # After initialization, let us find out and print out the object summary 
  analy_BCFA$list_all_methods()
  analy_BOr$list_all_methods()
  
  "completed"
})

# ==============================================================================
# RUNNER: execute the analysis one top-level statement at a time.
# If a statement fails, the error is printed, written to tables/script_error_log.csv, and the
# script CONTINUES with the next statement - so every later analysis still runs and the script
# always reaches the last line. Warnings are also collected (tables/script_warning_log.csv).
# ==============================================================================
bcfa_statements   <- as.list(bcfa_body)[-1]
bcfa_error_rows   <- list()
bcfa_warning_rows <- list()
.bcfa_label <- function(stmt) {
  lab <- gsub("\\s+", " ", paste(deparse(stmt, width.cutoff = 200L), collapse = " "))
  substr(lab, 1, 110)
}

for (bcfa_idx in seq_along(bcfa_statements)) {
  bcfa_stmt <- bcfa_statements[[bcfa_idx]]
  tryCatch(
    withCallingHandlers(
      eval(bcfa_stmt, envir = globalenv()),
      warning = function(w) {
        bcfa_warning_rows[[length(bcfa_warning_rows) + 1]] <<- data.frame(
          statement_no = bcfa_idx, statement_start = .bcfa_label(bcfa_stmt),
          warning_message = conditionMessage(w), stringsAsFactors = FALSE)
      }
    ),
    error = function(e) {
      cat("\n*** ERROR in statement ", bcfa_idx, " [", .bcfa_label(bcfa_stmt), "]:\n    ",
          conditionMessage(e), "\n    -> logged; continuing with the next statement\n", sep = "")
      bcfa_error_rows[[length(bcfa_error_rows) + 1]] <<- data.frame(
        statement_no = bcfa_idx, statement_start = .bcfa_label(bcfa_stmt),
        error_message = conditionMessage(e), stringsAsFactors = FALSE)
      try(par(mfrow = c(1, 1)), silent = TRUE)   # a failed multi-panel plot must not leave par() changed
    }
  )
}

bcfa_error_log <- if (length(bcfa_error_rows) > 0) do.call(rbind, bcfa_error_rows) else
  data.frame(statement_no = integer(), statement_start = character(), error_message = character(), stringsAsFactors = FALSE)
bcfa_warning_log <- if (length(bcfa_warning_rows) > 0) do.call(rbind, bcfa_warning_rows) else
  data.frame(statement_no = integer(), statement_start = character(), warning_message = character(), stringsAsFactors = FALSE)
if (nrow(bcfa_warning_log) > 0) {     # one row per distinct (statement, warning) with a count
  .k <- paste(bcfa_warning_log$statement_no, bcfa_warning_log$warning_message)
  bcfa_warning_log$count <- ave(seq_along(.k), .k, FUN = length)
  bcfa_warning_log <- bcfa_warning_log[!duplicated(.k), ]
}
tryCatch({
  write.csv(bcfa_error_log,   file.path(dir_tables, "script_error_log.csv"),   row.names = FALSE)
  write.csv(bcfa_warning_log, file.path(dir_tables, "script_warning_log.csv"), row.names = FALSE)
}, error = function(e) cat("WARNING: could not write the error/warning logs:", conditionMessage(e), "\n"))

bcfa_analysis_status <- if (nrow(bcfa_error_log) == 0) "completed" else
  paste0("completed, but ", nrow(bcfa_error_log), " statement(s) failed - see tables/script_error_log.csv")

cat("\nAnalysis run status:", bcfa_analysis_status, "\n")
if (nrow(bcfa_error_log) > 0) {
  cat("Failed statements:\n")
  print(bcfa_error_log[, c("statement_no", "statement_start")], row.names = FALSE)
}

# ==============================================================================
# CSV EXPORT OF EVERY RESULT OBJECT  (replaces the former .RData / .rds saving)
# Each result object (data frame, matrix, fitted model, nested result list ...) is written as one
# or more .csv files in result_objects_csv/. export_manifest.csv lists which file came from which object.
# ==============================================================================
.csv_state <- new.env()
.csv_state$rows <- list()
.csv_state$used <- character()

.csv_name <- function(x) {                       # safe file name; keeps the meaning of ">=131 kg", "<170" ...
  x <- gsub(">=", "ge", x, fixed = TRUE); x <- gsub("<=", "le", x, fixed = TRUE)
  x <- gsub(">",  "gt", x, fixed = TRUE); x <- gsub("<",  "lt", x, fixed = TRUE)
  substr(gsub("[^A-Za-z0-9._-]+", "_", x), 1, 120)
}

.csv_num_if_possible <- function(v) {            # character -> numeric when every non-NA value parses
  num <- suppressWarnings(as.numeric(v))
  if (all(is.na(v) == is.na(num))) num else v
}

.csv_write <- function(df, label, note = "") {
  base <- .csv_name(label); fn <- base; k <- 1
  while (tolower(fn) %in% tolower(.csv_state$used)) { k <- k + 1; fn <- paste0(base, "_", k) }
  .csv_state$used <- c(.csv_state$used, fn)
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (cn in seq_along(df)) {                    # write.csv cannot write list columns
    if (is.list(df[[cn]])) df[[cn]] <- vapply(df[[cn]], function(v) paste(format(v), collapse = "; "), character(1))
  }
  utils::write.csv(df, file.path(dir_csv_results, paste0(fn, ".csv")), row.names = FALSE)
  .csv_state$rows[[length(.csv_state$rows) + 1]] <- data.frame(
    object = label, csv_file = paste0(fn, ".csv"), rows = nrow(df), columns = ncol(df),
    note = note, stringsAsFactors = FALSE)
  invisible(NULL)
}

.csv_text <- function(x, label, note = "printed output (no table form available)") {
  txt <- tryCatch(utils::capture.output(print(x)), error = function(e) paste("<could not print object of class", class(x)[1], ">"))
  txt <- utils::head(txt, 2000)
  .csv_write(data.frame(line = seq_along(txt), output = txt, stringsAsFactors = FALSE), label, note)
}

.csv_vector <- function(v, label) {
  if (is.factor(v)) v <- as.character(v)
  .csv_write(data.frame(index = seq_along(v),
                        name  = if (is.null(names(v))) NA_character_ else names(v),
                        value = unname(v), stringsAsFactors = FALSE), label)
}

.csv_model <- function(x, label) {              # lm / glm / aov / polr / nls ... -> coefficient table + fit statistics
  wrote <- FALSE
  if (inherits(x, "aov")) {
    tab <- tryCatch(summary(x)[[1]], error = function(e) NULL)
    if (!is.null(tab)) { .csv_write(data.frame(term = trimws(rownames(tab)), as.data.frame(tab), check.names = FALSE), paste0(label, "__anova")); wrote <- TRUE }
  } else {
    cf <- tryCatch(coef(summary(x)), error = function(e) NULL)
    if (is.matrix(cf) && nrow(cf) > 0) { .csv_write(data.frame(term = rownames(cf), cf, check.names = FALSE), paste0(label, "__coefficients")); wrote <- TRUE }
  }
  fit <- tryCatch({
    items <- list(AIC = AIC(x), BIC = BIC(x), nobs = nobs(x))
    sm <- tryCatch(summary(x), error = function(e) NULL)
    if (!is.null(sm$r.squared))     items$r.squared     <- sm$r.squared
    if (!is.null(sm$adj.r.squared)) items$adj.r.squared <- sm$adj.r.squared
    if (!is.null(sm$sigma))         items$sigma         <- sm$sigma
    data.frame(item = names(items), value = vapply(items, function(v) as.numeric(v)[1], numeric(1)), stringsAsFactors = FALSE)
  }, error = function(e) NULL)
  if (!is.null(fit)) { .csv_write(fit, paste0(label, "__fit")); wrote <- TRUE }
  if (!wrote) .csv_text(x, label)
}

.csv_node <- function(x, label, depth = 0) {
  if (is.null(x)) return(invisible(NULL))
  if (is.function(x) || is.environment(x) || is.language(x) ||
      inherits(x, c("connection", "gg", "ggplot", "recordedplot", "R6", "terms", "formula"))) return(invisible(NULL))
  if (depth > 10) return(.csv_text(x, label, "nesting too deep - printed form"))
  
  if (inherits(x, "lavaan") && requireNamespace("lavaan", quietly = TRUE)) {
    pe <- tryCatch(lavaan::parameterEstimates(x), error = function(e) NULL)
    fm <- tryCatch(lavaan::fitMeasures(x),        error = function(e) NULL)
    if (!is.null(pe)) .csv_write(pe, paste0(label, "__parameters"))
    if (!is.null(fm)) .csv_write(data.frame(measure = names(fm), value = as.numeric(fm), stringsAsFactors = FALSE), paste0(label, "__fit"))
    if (is.null(pe) && is.null(fm)) .csv_text(x, label)
    return(invisible(NULL))
  }
  if (inherits(x, c("lm", "glm", "aov", "polr", "nls", "multinom"))) return(.csv_model(x, label))
  if (is.data.frame(x)) return(.csv_write(x, label))
  
  if (is.table(x) || is.matrix(x) || is.array(x)) {
    d <- tryCatch({
      if (is.table(x)) as.data.frame(x, stringsAsFactors = FALSE)           # long format: Var1, Var2, Freq
      else if (length(dim(x)) == 2) {
        m <- as.data.frame(x, stringsAsFactors = FALSE)
        if (!is.null(rownames(x))) m <- cbind(row = rownames(x), m)
        m
      } else as.data.frame(as.table(x), stringsAsFactors = FALSE)
    }, error = function(e) NULL)
    if (is.null(d)) .csv_text(x, label) else .csv_write(d, label)
    return(invisible(NULL))
  }
  if (is.atomic(x)) { if (length(x) >= 1) .csv_vector(x, label); return(invisible(NULL)) }
  if (isS4(x)) return(.csv_text(x, label))
  
  if (is.list(x)) {
    nm <- names(x); if (is.null(nm)) nm <- rep("", length(x))
    nm[nm == ""] <- paste0("item", seq_along(x))[nm == ""]
    nm <- make.unique(nm)
    scal_names <- character(); scal_vals <- character(); vec_rows <- list()
    for (i in seq_along(x)) {
      ch <- x[[i]]
      if (is.null(ch)) next
      if (is.atomic(ch) && !is.matrix(ch) && !is.array(ch) && !is.table(ch)) {
        if (is.factor(ch)) ch <- as.character(ch)
        if (length(ch) == 1) {                       # single values of one list are collected in ONE file
          scal_names <- c(scal_names, nm[i]); scal_vals <- c(scal_vals, as.character(ch))
        } else if (length(ch) > 1) {                 # vectors of one list are collected in ONE long file
          vec_rows[[length(vec_rows) + 1]] <- data.frame(
            item = nm[i], index = seq_along(ch),
            name = if (is.null(names(ch))) NA_character_ else names(ch),
            value = as.character(ch), stringsAsFactors = FALSE)
        }
      } else {
        .csv_node(ch, paste0(label, "__", nm[i]), depth + 1)
      }
    }
    if (length(scal_names) > 0)
      .csv_write(data.frame(item = scal_names, value = .csv_num_if_possible(scal_vals), stringsAsFactors = FALSE), paste0(label, "__scalars"))
    if (length(vec_rows) > 0) {
      vr <- do.call(rbind, vec_rows); vr$value <- .csv_num_if_possible(vr$value)
      .csv_write(vr, paste0(label, "__vectors"))
    }
    return(invisible(NULL))
  }
  .csv_text(x, label)
}

tryCatch({
  .csv_skip <- c("data_BCFA", "data_BOrRank", "var_pairs")          # raw data are already saved as CSV at the start
  for (.nm in setdiff(ls(globalenv()), .csv_skip)) {
    if (grepl("^(bcfa_|dir_|csv_|output)", .nm)) next               # internal bookkeeping objects
    .obj <- get(.nm, envir = globalenv())
    if (is.function(.obj) || is.environment(.obj)) next             # analyzer objects / functions are not results
    if (is.atomic(.obj) && !is.matrix(.obj) && !is.table(.obj) && !is.array(.obj)) next   # loose scalars/vectors
    tryCatch(.csv_node(.obj, .nm),
             error = function(e) cat("WARNING: could not export '", .nm, "' to CSV: ", conditionMessage(e), "\n", sep = ""))
  }
  csv_manifest <- if (length(.csv_state$rows) > 0) do.call(rbind, .csv_state$rows) else
    data.frame(object = character(), csv_file = character(), rows = integer(), columns = integer(), note = character())
  write.csv(csv_manifest, file.path(dir_csv_results, "export_manifest.csv"), row.names = FALSE)
  cat("Result objects exported as", nrow(csv_manifest), "CSV file(s) to:", dir_csv_results, "\n")
}, error = function(e) cat("WARNING: CSV export of result objects failed:", conditionMessage(e), "\n"))

if (bcfa_pdf_dev %in% dev.list()) {
  dev.set(bcfa_pdf_dev)
  dev.off()
}
cat("main_BCFA run finished:", as.character(Sys.time()), "\n")
if (sink.number(type = "message") > 2) sink(type = "message")
if (sink.number(type = "output") > 0) sink(type = "output")
if (isOpen(bcfa_log_con)) close(bcfa_log_con)
message("Done. All main_BCFA outputs saved to: ", output_root)