# ==============================================================================
# R-Analysis | ASR supplementary analyses and data validation | 16 Dec 2026
# Standalone script: R >= 4.3; input CSVs are read-only.
# Run in RStudio after setting DATA_DIR below, or:
# Rscript ASR_2025_Additional_Analysis.R "/path/to/csvs" "/path/to/results"
# Optional: ASR_HISTORICAL_EXCLUDED = three comma-separated ACTUAL original
# 1-based data-row numbers (not CSV line numbers), from historical records.
# Do NOT guess the historical IDs. The default strict set excludes all exact
# straight-liners. Complete-case and all possible historical 208 sets are audited.
# All models are exploratory associations; no causal/social/cultural inference.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else Sys.getenv("ASR_DATA_DIR", unset = getwd())
OUT_DIR <- if (length(args) >= 2) args[2] else file.path(DATA_DIR, "ASR_2025_Additional_Results")
INSTALL_PACKAGES <- TRUE
RUN_PARALLEL <- TRUE
N_BOOT <- 2000L
SEED <- 20260921L
# Evidence-based selection only: set these from the historical R exclusions.
HISTORICAL_EXCLUDED_ROWS <- integer(0)
env_ids <- Sys.getenv("ASR_HISTORICAL_EXCLUDED", "")
if (nzchar(env_ids)) HISTORICAL_EXCLUDED_ROWS <- as.integer(strsplit(env_ids, ",")[[1]])
set.seed(SEED)
options(stringsAsFactors = FALSE, width = 120, contrasts = c("contr.treatment", "contr.poly"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, mustWork = TRUE)
pkgs <- c("psych", "GPArotation", "ordinal")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) && INSTALL_PACKAGES) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
if (any(!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)))
  stop("Install required packages: ", paste(pkgs, collapse = ", "), ".")
log_file <- file.path(OUT_DIR, "run_log.txt")
cat("ASR run started: ", format(Sys.time()), "\n", file = log_file)
log_line <- function(...) {
  s <- paste(..., collapse = " ")
  message(s); cat(s, "\n", file = log_file, append = TRUE)
}
save_csv <- function(x, name) {
  write.csv(x, file.path(OUT_DIR, paste0(name, ".csv")), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(x)
}
safe <- function(label, expr) {
  tryCatch(withCallingHandlers(expr, warning = function(w) {
    log_line("WARNING", label, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) { log_line("ERROR", label, conditionMessage(e)); NULL })
}
read_input <- function(name) {
  p <- file.path(DATA_DIR, name)
  if (!file.exists(p)) stop("Missing input: ", p, "\nSet DATA_DIR or supply the command-line directory.")
  x <- read.csv(p, check.names = FALSE, fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"), strip.white = TRUE)
  names(x) <- trimws(names(x))
  for (nm in names(x)) if (is.character(x[[nm]])) {
    x[[nm]] <- trimws(x[[nm]]); x[[nm]][!is.na(x[[nm]]) & !nzchar(x[[nm]])] <- NA
  }
  x
}
f19 <- "SRC_Data/First Data Set_Cleaned.csv"
f25 <- "SRC_Data/SecondDataSet-Cleaned-Final-Analyzed.csv"
raw19 <- read_input(f19); raw25 <- read_input(f25)
raw19$row_id <- seq_len(nrow(raw19)); raw25$row_id <- seq_len(nrow(raw25))
hash <- tools::md5sum(file.path(DATA_DIR, c(f19, f25)))
save_csv(data.frame(file = c(f19, f25), md5 = unname(hash), rows = c(nrow(raw19), nrow(raw25))), "00_input_manifest")

# 1. Explicit instrument mapping and coding ------------------------------------
map25 <- c(
  SEN_AQ = "Sensitive_to_air_quality_changes",
  SEN_TC = "Sensitive_to_thermal_condition_changes",
  SEN_SQ = "Sensitive_to_noise_sound_changes",
  SEN_LQ = "Sensitive_to_light_level_changes",
  RES_AQ = "Work_effectively_if_only_air_quality_is_not_optimal",
  RES_TC = "Work_effectively_if_only_thermal_comfort_is_not_optimal",
  RES_SQ = "Work_Effective_even_if_noise_sound_isnt_ideal",
  RES_LQ = "Work_Effictive_if_high_low_lighting_levels_not_optimal_despite_other_differences",
  IMP_AQ = "Performance_decrease_if_air_quality_is_poor",
  IMP_TC = "Performance_decrease_if_thermal_conditions_not_in_comfort_range",
  IMP_SQ = "Performance_decrease_if_excessive_noise_or_complete_silence",
  IMP_LQ = "Performance_decrease_if_lighting_not_in_comfort_range",
  SYM_SEV = "If_yes_how_much_does_it_affect_work",
  ATT_AQ = "Do_air_quality_changes_directly_impact_productivity",
  ATT_TC = "Do_thermal_changes_directly_impact_productivity",
  ATT_SQ = "Do_noise_changes_directly_impact_productivity",
  ATT_LQ = "Do_lighting_changes_directly_impact_productivity",
  CMB_AQ_SQ = "How_does_poor_air_quality_noise_impact_work_compared_to_a_single_factor",
  CMB_TC_LQ = "When_thermal_lighting_discomfort_combined_how_does_this_impact_work",
  KNOW = "Informed_about_IEQ_parameters",
  BOOST = "IEQ_improvement_boosts_performance",
  CULT = "Do_cultur_personal_preferences_affect_your_comfort"
)
map19 <- setNames(c("AQ sensitivity","TC sensitivity","SQ sensitivity","LQ sensitivity",
                    "Performance under AQ","Performance under TC","Performance under SQ","Performance under LQ",
                    "Effect - AQ","Effect - TC","Effect - SQ","Effect - LQ","Other AQ - conditions"),
                  names(map25)[1:13])
context25 <- c(language="Language", gender="Gender", age="Age", height="height", weight="Weight",
               tenure="How_long_in_this_role_environment", hours="Typical_daily_work_schedule",
               cognitive="Does_your_work_involve_high_cognitive_load", adjust="Actively_adjust_environment_during_IEQ_fluctuations",
               health="More_sensitive_to_IEQ_changes_due_to_health_conditions",
               notice="How_quickly_notice_IEQ_parameter_change", response="Typical_response_to_IEQ_discomfort",
               request="Ever_requested_workplace_modifications", symptom="Headache_sleepy_at_work_enough_sleep_due_to_light_air",
               training="IEQ_training_receivedWilling_to_join_IEQ_programs",
               text="Top_IEQ_improvement_for_productivity_environment_Past_impact_Response", region="Country", occupation="profession")
context19 <- c(language="Language", gender="Gender", age="age", height="Length", weight="Weight",
               region="Location of Leaving", occupation="Occupation")
extract_map <- function(raw, map, context) {
  absent <- setdiff(c(unname(map), unname(context)), names(raw))
  if (length(absent)) stop("Missing expected columns: ", paste(absent, collapse = ", "))
  d <- data.frame(row_id = raw$row_id)
  for (nm in names(map)) {
    original <- raw[[map[[nm]]]]
    v <- suppressWarnings(as.numeric(as.character(original)))
    bad <- !is.na(original) & (is.na(v) | !(v %in% 1:5))
    if (any(bad)) stop("Invalid Likert coding in ", map[[nm]], "; rows ", paste(raw$row_id[bad], collapse=","))
    d[[nm]] <- v
  }
  for (nm in names(context)) d[[nm]] <- raw[[context[[nm]]]]
  d
}
d19 <- extract_map(raw19, map19, context19)
d25 <- extract_map(raw25, map25, context25)
items25 <- names(map25); items13 <- names(map19); items12 <- items13[1:12]
groups <- list(SEN = paste0("SEN_", c("AQ","TC","SQ","LQ")),
               RES = paste0("RES_", c("AQ","TC","SQ","LQ")),
               IMP = paste0("IMP_", c("AQ","TC","SQ","LQ")),
               TAI = c("IMP_AQ","IMP_TC"), LSI = c("IMP_SQ","IMP_LQ"),
               ATT = paste0("ATT_", c("AQ","TC","SQ","LQ")),
               CMB = c("CMB_AQ_SQ","CMB_TC_LQ"))
save_csv(data.frame(item=items25, column_2025=unname(map25),
                    column_2019=unname(map19[items25]), scale="1-5; higher = more of named response",
                    family=c(rep("sensitivity",4),rep("self-rated resilience",4),rep("perceived impact",4),
                             "conditional symptom severity",rep("attribution belief",4),rep("combined impact",2),
                             "self-rated knowledge","general improvement belief","culture/personal preference belief")),
         "01_instrument_map")
save_csv(data.frame(variable=names(context25),column_2025=unname(context25)), "01_context_map")
# Make explicitly non-overlapping, theory-defined scores; neither KNOW nor CULT
# nor SYM_SEV is part of impact/attribution/resilience. No outcome rounding.
score_data <- function(x) {
  for (nm in names(groups)) if (all(groups[[nm]] %in% names(x))) {
    z <- x[, groups[[nm]], drop=FALSE]
    x[[nm]] <- rowMeans(z, na.rm=FALSE)
    x[[paste0(nm,"_sum")]] <- rowSums(z, na.rm=FALSE)
  }
  x
}
d19 <- score_data(d19); d25 <- score_data(d25)
# Detailed original categories are retained in the input/exports. Reduced
# covariates prevent sparse cells: no inference about the pooled 'other' group.
strict_factor <- function(x, levels) {
  unexpected <- setdiff(unique(na.omit(x)), levels)
  if (length(unexpected)) stop("Unexpected category: ", paste(unexpected, collapse="; "))
  factor(x, levels=levels)
}
d25$request <- strict_factor(d25$request, c("No, I have never needed to","No, but I have considered it","Yes, occasionally","Yes, frequently"))
d25$health <- strict_factor(d25$health, c("No","Yes","Prefer not to say"))
# Non-disclosure is neither illness nor absence: treat as missing in main models.
d25$health_model <- factor(ifelse(d25$health %in% c("No","Yes"),as.character(d25$health),NA),levels=c("No","Yes"))
d25$adjust <- strict_factor(d25$adjust, c("Never","Rarely","Sometimes","Always"))
d25$adjust_model <- factor(ifelse(is.na(d25$adjust),NA,ifelse(d25$adjust=="Always","Always",ifelse(d25$adjust=="Sometimes","Sometimes","Rarely/Never"))),
                           levels=c("Rarely/Never","Sometimes","Always"))
for (nm in c("d19","d25")) {
  x <- get(nm)
  x$gender <- strict_factor(x$gender,c("Male","Female"))
  x$age_band <- strict_factor(x$age,c("18 - 30","30 - 45","45 - 60","Above 60"))
  x$age_model <- factor(ifelse(x$age %in% c("45 - 60","Above 60"),"45+",as.character(x$age)),
                        levels=c("18 - 30","30 - 45","45+"))
  x$language <- strict_factor(x$language,c("English","Arabic"))
  x$occupation_clean <- tolower(x$occupation)
  x$occupation_model <- factor(ifelse(is.na(x$occupation_clean),NA,
    ifelse(x$occupation_clean=="office-work","Office",
      ifelse(x$occupation_clean %in% c("more-movement","active-work"),"Mobile/active","Other"))),
    levels=c("Office","Mobile/active","Other"))
  x$region_model <- factor(ifelse(is.na(x$region),NA,ifelse(x$region=="GCC","GCC",
                     ifelse(x$region=="Mediterranean","Mediterranean","Other"))),
                     levels=c("GCC","Mediterranean","Other"))
  assign(nm,x)
}
d25$tenure <- strict_factor(d25$tenure,c("Less than 1 year","1-3 years","3-5 years","More than 5 years"))
d25$tenure_model <- factor(ifelse(is.na(d25$tenure),NA,ifelse(d25$tenure=="More than 5 years","5+ years","Up to 5 years")),
                          levels=c("Up to 5 years","5+ years"))
d25$symptom <- strict_factor(d25$symptom,c("No, I do not","Yes, I do experienced such case","I do not remember if it happened."))
d25$symptom_binary <- ifelse(d25$symptom=="Yes, I do experienced such case",1L,
                             ifelse(d25$symptom=="No, I do not",0L,NA_integer_))
# Skip logic audit: severity is conditional, never recode non-symptomatic as 0.
d25$sev_conditional <- ifelse(d25$symptom_binary==1,d25$SYM_SEV,NA_real_)
d25$text_present <- !is.na(d25$text) & nzchar(d25$text)
d25$training_category <- strict_factor(d25$training,c(
  "No, I have not received training, and I am not interested in participating in workplace programs.",
  "No, I have not received training, but I am willing to participate in workplace programs to improve IEQ.",
  "Yes, I have received training on this topic; however, it has had no impact on my work performance.",
  "Yes, I have received training on this topic, and it has greatly benefited my work."))
levels(d25$training_category) <- c("Untrained_not_interested","Untrained_willing","Trained_no_benefit","Trained_benefit")
d25$trained <- ifelse(is.na(d25$training_category),NA,as.integer(d25$training_category %in% c("Trained_no_benefit","Trained_benefit")))

# 2. Sample audit and historical reconciliation --------------------------------
flat <- function(x, cols) {
  z <- x[, cols,drop=FALSE]
  complete.cases(z) & apply(z,1,function(v) length(unique(v))==1L)
}
audit <- function(x,cols) {
  z <- x[,cols,drop=FALSE]; cc <- complete.cases(z)
  data.frame(row_id=x$row_id, missing_items=rowSums(is.na(z)),
             missing_names=apply(is.na(z),1,function(v) paste(cols[v],collapse=";")),
             complete_battery=cc, straight_line=flat(x,cols),
             repeated_value=ifelse(flat(x,cols),z[[1]],NA))
}
a19 <- audit(d19,items13); a25 <- audit(d25,items25)
flagged <- a25$row_id[a25$straight_line]
cc25 <- d25[a25$complete_battery,,drop=FALSE]
strict25 <- d25[a25$complete_battery & !a25$straight_line,,drop=FALSE]
strict19 <- d19[a19$complete_battery & !a19$straight_line,,drop=FALSE]
a25$shared13_complete <- complete.cases(d25[,items13])
a25$strict_retained <- a25$complete_battery & !a25$straight_line
a25$historical_retained <- NA
# Write preliminary audit even if supplied historical IDs are invalid.
save_csv(a25,"02_record_audit_2025")
historical <- NULL
if (length(HISTORICAL_EXCLUDED_ROWS)) {
  if (anyNA(HISTORICAL_EXCLUDED_ROWS) || length(unique(HISTORICAL_EXCLUDED_ROWS))!=3 ||
      !all(HISTORICAL_EXCLUDED_ROWS %in% flagged))
    stop("Historical exclusions must be three distinct complete-battery straight-liners. Inspect 02_record_audit_2025.csv.")
  historical <- cc25[!cc25$row_id %in% HISTORICAL_EXCLUDED_ROWS,,drop=FALSE]
  a25$historical_retained <- a25$complete_battery & !a25$row_id %in% HISTORICAL_EXCLUDED_ROWS
}
save_csv(a19,"02_record_audit_2019"); save_csv(a25,"02_record_audit_2025")
save_csv(a25[a25$straight_line,],"02_straightline_candidates")
save_csv(data.frame(variable=names(d25),valid=vapply(d25,function(x)sum(!is.na(x)),integer(1)),
                    missing=vapply(d25,function(x)sum(is.na(x)),integer(1))),"02_missingness_2025")
sample_flow <- function(x,a,rule,remove) {
  data.frame(wave=if(identical(x,d19))2019 else 2025,scenario=rule,
             delivered_csv_records=nrow(x),excluded_missing_battery=sum(!a$complete_battery),
             excluded_straightline=remove,final_n=sum(a$complete_battery)-remove,
             note=if(identical(x,d19))"Already-cleaned 2019 file; pre-cleaning recruitment count unknown" else "")
}
flow <- rbind(sample_flow(d19,a19,"verified_2019",sum(a19$straight_line)),
              sample_flow(d25,a25,"strict_2025",length(flagged)),
              sample_flow(d25,a25,"complete_2025",0))
if (!is.null(historical)) flow <- rbind(flow,sample_flow(d25,a25,"historical_confirmed_2025",3))
else if (length(flagged)>=3) flow <- rbind(flow,sample_flow(d25,a25,"historical_target_2025_UNVERIFIED_IDS",3))
flow$pooled_n <- ifelse(flow$wave==2025,nrow(strict19)+flow$final_n,NA)
save_csv(flow,"02_sample_accounting")
log_line("2025 delivered:",nrow(d25),"complete 22:",nrow(cc25),"strict:",nrow(strict25),
         "straight-line row IDs:",paste(flagged,collapse=","),
         "complete 13:",sum(a25$shared13_complete))
# Enumerate every possible 3-of-5 exclusion set; never silently assign a 208 set.
candidate_sets <- list()
if (length(flagged)>=3 && length(flagged)<=10) {
  comb <- combn(flagged,3,simplify=FALSE)
  candidate_sets <- setNames(lapply(comb,function(v)cc25[!cc25$row_id %in% v,,drop=FALSE]),
                              vapply(comb,function(v)paste0("exclude_",paste(v,collapse="_")),character(1)))
}
# Always retain a strict and a no-straight-line-exclusion robustness sample.
sets <- list(strict_2025=strict25, complete_2025=cc25)
if (!is.null(historical)) sets$historical_confirmed_2025 <- historical
primary_name <- if (!is.null(historical)) "historical_confirmed_2025" else "strict_2025"
primary <- sets[[primary_name]]
save_csv(data.frame(primary=primary_name,n=nrow(primary),seed=SEED,
                    rule="Historical case IDs only if documented; otherwise exclude every exact 22-item straight-liner"),
         "02_primary_sample")

# 3. Re-establish measurement and principal results ----------------------------
# EFA replicates 22-item manuscript then excludes conditional severity (21)
# and uses pure 18 items as robustness. Pearson/minres, ML where appropriate,
# and polychoric/minres are reported separately. No automatic factor deletion.
efa_models <- list()
efa_run <- function(x,cols,k,label,method="pearson",fm="minres",rotation="oblimin",parallel=FALSE) {
  z <- x[complete.cases(x[,cols,drop=FALSE]),cols,drop=FALSE]; n <- nrow(z)
  if (n < 50 || any(vapply(z,function(v)length(unique(v))<2,logical(1)))) stop("Insufficient variation/N")
  R0 <- if(method=="polychoric") psych::polychoric(z,correct=.5,global=TRUE,smooth=FALSE)$rho else cor(z)
  min_eig <- min(eigen(R0,symmetric=TRUE,only.values=TRUE)$values)
  R <- if(min_eig<1e-6) psych::cor.smooth(R0) else R0
  if(min_eig<1e-6) log_line(label,"correlation matrix smoothed; min eigenvalue",min_eig)
  kmo <- psych::KMO(R); bart <- psych::cortest.bartlett(R,n=n)
  # Bartlett and KMO on polychoric matrix are descriptive approximations.
  fit <- psych::fa(R,nfactors=k,n.obs=n,fm=fm,rotate=rotation)
  load <- as.matrix(unclass(fit$loadings)); colnames(load) <- paste0("F",seq_len(ncol(load)))
  save_csv(data.frame(item=rownames(load),load,communality=fit$communality,check.names=FALSE),paste0("03_loadings_",label))
  save_csv(data.frame(item=rownames(R),R,check.names=FALSE),paste0("03_cor_matrix_",label))
  if (!is.null(fit$Phi)) save_csv(data.frame(factor=rownames(fit$Phi),fit$Phi),paste0("03_factor_cor_",label))
  if (!is.null(fit$Vaccounted)) save_csv(data.frame(metric=rownames(fit$Vaccounted),fit$Vaccounted),paste0("03_variance_",label))
  if (parallel && RUN_PARALLEL) safe(paste0(label," parallel"),{
    pp <- file.path(OUT_DIR,paste0("03_parallel_",label,".pdf"))
    grDevices::pdf(pp)
    pa <- tryCatch(psych::fa.parallel(z,fa="fa",fm="minres",cor=if(method=="polychoric")"poly" else "cor",
                                     n.iter=100,plot=TRUE,quant=.95),finally=grDevices::dev.off())
    save_csv(data.frame(recommended_factors=pa$nfact),paste0("03_parallel_",label))
  })
  rmsea <- if(length(fit$RMSEA)) fit$RMSEA[1] else NA_real_
  meta <- data.frame(label=label,n=n,items=length(cols),factors=k,correlation=method,extraction=fm,rotation=rotation,
                     KMO=kmo$MSA,Bartlett_chisq=bart$chisq,Bartlett_df=bart$df,Bartlett_p=bart$p.value,
                     min_eigen_before_smoothing=min_eig,smoothed=min_eig<1e-6,RMSEA=rmsea,RMSR=fit$rms,
                     TLI=if(length(fit$TLI))fit$TLI else NA_real_)
  save_csv(meta,paste0("03_fit_",label))
  # Pearson/regression scores from standardized items; polychoric scores not
  # interpreted as exact latent ordinal scores. Align only signs for reproducibility.
  if(method=="pearson") {
    # psych::factor.scores uses the factor correlation matrix in oblique solutions.
    sc <- psych::factor.scores(z,fit,method="Thurstone")$scores
    if(!is.null(sc)) {
      # Match each factor to strongest *unique* predeclared pure score by
      # greedy descending absolute correlation. Export full match and warn
      # if ambiguous; use pure scores as the primary analyses regardless.
      refnames <- intersect(c("SEN","RES","TAI","LSI","ATT","CMB"),names(x))
      ref <- x[complete.cases(x[,cols,drop=FALSE]),refnames,drop=FALSE]
      rr <- cor(sc,ref,use="pairwise.complete.obs")
      matches <- data.frame()
      work <- abs(rr)
      while(any(is.finite(work))) {
        ij <- arrayInd(which.max(work),dim(work))[1,]
        rawr <- rr[ij[1],ij[2]]
        matches <- rbind(matches,data.frame(factor=colnames(sc)[ij[1]],construct=colnames(rr)[ij[2]],r=rawr))
        work[ij[1],] <- -Inf; work[,ij[2]] <- -Inf
      }
      save_csv(matches,paste0("03_score_alignment_",label))
      aligned <- sc[,matches$factor,drop=FALSE]
      aligned <- sweep(aligned,2,ifelse(matches$r<0,-1,1),"*")
      colnames(aligned) <- matches$construct
      save_csv(data.frame(construct=colnames(aligned),cor(aligned),check.names=FALSE),paste0("03_factor_score_cor_",label))
    }
  }
  meta
}
reliability <- function(x, label) {
  defs <- c(groups,list(ALL_22=items25,ALL_13=items13))
  rows <- lapply(names(defs),function(g) {
    cols <- defs[[g]]
    if (!all(cols %in% names(x))) return(NULL)
    z <- na.omit(x[,cols,drop=FALSE]); k <- ncol(z)
    if(nrow(z)<10) return(NULL)
    R <- cor(z); rbar <- mean(R[lower.tri(R)])
    alpha <- k/(k-1)*(1-sum(diag(cov(z)))/sum(cov(z)))
    sb <- if(k==2) 2*rbar/(1+rbar) else NA_real_
    poly_a <- safe(paste(label,g,"ordinal alpha"),{
      P <- psych::polychoric(z,correct=.5)$rho
      rp <- mean(P[lower.tri(P)]); k*rp/(1+(k-1)*rp)
    })
    data.frame(sample=label,construct=g,n=nrow(z),items=k,raw_alpha=alpha,
               standardized_alpha=k*rbar/(1+(k-1)*rbar),ordinal_alpha=if(is.null(poly_a))NA else poly_a,
               inter_item_r=rbar,spearman_brown_2item=sb,
               note=if(grepl("^ALL",g))"Omnibus only; not evidence of unidimensionality" else "Theory-defined non-overlapping items")
  })
  do.call(rbind,rows)
}
pool <- function(x) {
  keep <- c("row_id",items13,"gender","age_model","occupation_model","region_model","language")
  z <- rbind(transform(strict19[,keep],wave="2019"),transform(x[,keep],wave="2025"))
  z$wave <- factor(z$wave,levels=c("2019","2025")); score_data(z)
}
fits <- list()
for (label in names(sets)) {
  x <- sets[[label]]
  fits[[paste0(label,"_22")]] <- safe(label,efa_run(x,items25,6,paste0(label,"_22_pearson_minres"),parallel=label==primary_name))
  fits[[paste0(label,"_22_poly")]] <- safe(label,efa_run(x,items25,6,paste0(label,"_22_polychoric_minres"),method="polychoric"))
  save_csv(reliability(x,label),paste0("03_reliability_",label))
  pooled <- pool(x)
  for (r in c("oblimin","varimax")) for (m in c("minres","ml")) {
    nm <- paste(label,"pooled13",m,r,sep="_")
    fits[[nm]] <- safe(nm,efa_run(pooled,items13,4,nm,fm=m,rotation=r))
  }
  nm <- paste0(label,"_pooled12_poly")
  fits[[nm]] <- safe(nm,efa_run(pooled,items12,4,nm,method="polychoric"))
}
fits$primary_21_no_conditional_symptom <- safe("21 items",efa_run(primary,setdiff(items25,"SYM_SEV"),6,"primary_21_no_conditional_symptom",method="polychoric"))
pure18 <- setdiff(items25,c("SYM_SEV","KNOW","BOOST","CULT"))
fits$primary_18_pure <- safe("18 items",efa_run(primary,pure18,6,"primary_18_pure",method="polychoric",parallel=TRUE))
fits$primary_22_five <- safe("five factors",efa_run(primary,items25,5,"primary_22_five_factor",method="polychoric"))
fits$wave2019 <- safe("2019 EFA",efa_run(strict19,items13,4,"wave2019_13"))
save_csv(do.call(rbind,Filter(Negate(is.null),fits)),"03_efa_fit_summary")
save_csv(reliability(strict19,"verified_2019"),"03_reliability_2019")
save_csv(reliability(pool(primary),"primary_pooled"),"03_reliability_pooled")

# General utilities for all inference; Holm is applied within named families.
adjust_p <- function(d, col="p", family="family") {
  if (is.null(d) || !nrow(d)) return(d)
  d$p_holm <- ave(d[[col]],d[[family]],FUN=function(v)p.adjust(v,method="holm",n=length(v)))
  d
}
spearman_one <- function(x,a,b,family,boots=0L) {
  z <- x[complete.cases(x[,c(a,b),drop=FALSE]),c(a,b),drop=FALSE]
  n <- nrow(z)
  if(n<10 || length(unique(z[[a]]))<2 || length(unique(z[[b]]))<2)
    return(data.frame(family=family,x=a,y=b,n=n,rho=NA,lo=NA,hi=NA,p=NA))
  tt <- suppressWarnings(cor.test(z[[a]],z[[b]],method="spearman",exact=FALSE))
  ci <- c(NA,NA)
  if(boots>0) {
    v <- replicate(boots,{i<-sample.int(n,n,TRUE); suppressWarnings(cor(z[[a]][i],z[[b]][i],method="spearman"))})
    ci <- quantile(v,c(.025,.975),na.rm=TRUE,names=FALSE)
  }
  data.frame(family=family,x=a,y=b,n=n,rho=unname(tt$estimate),lo=ci[1],hi=ci[2],p=tt$p.value)
}
cor_family <- function(x,variables,label) {
  m <- combn(variables,2,simplify=FALSE)
  adjust_p(do.call(rbind,lapply(m,function(v)spearman_one(x,v[1],v[2],label,N_BOOT))))
}
hedges <- function(a,b) {
  a<-na.omit(a);b<-na.omit(b);n1<-length(a);n2<-length(b)
  sp<-sqrt(((n1-1)*var(a)+(n2-1)*var(b))/(n1+n2-2))
  g<-(1-3/(4*(n1+n2)-9))*(mean(a)-mean(b))/sp
  se<-sqrt((n1+n2)/(n1*n2)+g^2/(2*(n1+n2-2)))
  c(g=g,lo=g-1.96*se,hi=g+1.96*se)
}
present <- function(x,v) {
  z <- x[[v]]; data.frame(variable=v,n=sum(!is.na(z)),mean=mean(z,na.rm=TRUE),sd=sd(z,na.rm=TRUE),
                          median=median(z,na.rm=TRUE),IQR=IQR(z,na.rm=TRUE))
}
for (label in names(sets)) {
  x <- sets[[label]]; p <- pool(x)
  save_csv(do.call(rbind,lapply(c(items25,"SEN","RES","ATT","TAI","LSI","IMP","CMB"),function(v)present(x,v))),paste0("04_descriptive_",label))
  save_csv(cor_family(x,c("SEN","RES","TAI","LSI","CMB","ATT"),label),paste0("04_core_spearman_",label))
  save_csv(data.frame(construct=c("SEN","RES","TAI","LSI","CMB","ATT"),
                      cor(x[,c("SEN","RES","TAI","LSI","CMB","ATT")]),check.names=FALSE),paste0("04_core_pearson_",label))
  save_csv(cor_family(p,c("SEN","RES","TAI","LSI"),paste0(label,"_pooled")),paste0("04_pooled_spearman_",label))
  save_csv(data.frame(construct=c("SEN","RES","TAI","LSI"),cor(p[,c("SEN","RES","TAI","LSI")]),check.names=FALSE),paste0("04_pooled_pearson_",label))
  w <- do.call(rbind,lapply(c("SEN","RES","TAI","LSI","IMP"),function(v) {
    a<-strict19[[v]];b<-x[[v]];tt<-t.test(a,b);g<-hedges(a,b)
    data.frame(family="wave",construct=v,n2019=length(a),n2025=length(b),mean2019=mean(a),mean2025=mean(b),
               g_2019_minus_2025=g[1],g_lo=g[2],g_hi=g[3],p=tt$p.value)
  }))
  save_csv(adjust_p(w),paste0("04_wave_contrasts_",label))
  for (nm in c("2019","2025","pooled","pooled_wave_adjusted")) {
    dat <- switch(nm,"2019"=strict19,"2025"=x,"pooled"=p,"pooled_wave_adjusted"=p)
    form <- if(nm=="pooled_wave_adjusted")RES~SEN+TAI+LSI+wave else RES~SEN+TAI+LSI
    lmfit <- lm(form,data=dat)
    sm <- summary(lmfit); co <- as.data.frame(sm$coefficients); ci <- confint(lmfit)
    save_csv(data.frame(term=rownames(co),co,lo=ci[,1],hi=ci[,2],n=nobs(lmfit),adj_R2=sm$adj.r.squared),paste0("04_OLS_",label,"_",nm))
  }
}
# Correlations across all historical possible exclusion choices; descriptive range.
if(length(candidate_sets)) {
  candidate_results <- do.call(rbind,lapply(names(candidate_sets),function(nm){
    x <- candidate_sets[[nm]]
    data.frame(candidate=nm,n=nrow(x),mean_RES=mean(x$RES),mean_TAI=mean(x$TAI),
               rho_TAI_LSI=cor(x$TAI,x$LSI,method="spearman"),
               rho_RES_TAI=cor(x$RES,x$TAI,method="spearman"),
               rho_KNOW_ATT=cor(x$KNOW,x$ATT,method="spearman"),
               rho_KNOW_RES=cor(x$KNOW,x$RES,method="spearman"))
  }))
  save_csv(candidate_results,"04_all_possible_historical_208_core_results")
}

# 4. Ordinal models: exact observed sums of five-point items --------------------
# Sums preserve order without arbitrary cut points: TAI/LSI 2-10, IMP/ATT/RES
# 4-20. CLM assumes proportional odds and common slope across cumulative
# cutpoints; diagnostic failure is a limitation, not a reason to fish for a model.
# Positive OR means greater odds of being above a cutpoint (higher score).
# Wald 95% CIs; nested likelihood-ratio tests for prespecified focal effects.
# Focal variables may be numeric (per one original scale point) or nominal.
# Every nested model is fitted on the *identical* complete-case data.
models <- list(); term_rows <- list(); test_rows <- list(); diag_rows <- list()
covars <- c("health_model","adjust_model","occupation_model","gender","age_model","region_model","language")
demo <- c("gender","age_model","occupation_model","region_model","language")
add_model <- function(dat,outcome,focal,adjusters,label,sample,family,type="ordinal",check_po=TRUE) {
  allvars <- unique(c(outcome,focal,adjusters))
  z <- droplevels(dat[complete.cases(dat[,allvars,drop=FALSE]),allvars,drop=FALSE])
  n <- nrow(z)
  if(n<35 || length(unique(z[[outcome]]))<2) {log_line("SKIP",label,"insufficient sample/variation",n);return(NULL)}
  # No silent omission of a focal predictor; drop invariant adjustment terms only.
  active <- unique(c(focal,adjusters))
  invariant <- active[vapply(active,function(v)length(unique(z[[v]]))<2,logical(1))]
  if(any(focal %in% invariant)) {log_line("SKIP",label,"invariant focal predictor");return(NULL)}
  if(length(invariant))log_line(label,"invariant adjustment terms removed:",paste(invariant,collapse=","))
  active <- setdiff(active,invariant)
  if(type=="ordinal") z$outcome <- ordered(z[[outcome]],levels=sort(unique(z[[outcome]])))
  else z$outcome <- z[[outcome]]
  # Rare levels/cells explicitly exported; no post hoc rebinning of the outcome.
  counts <- data.frame(category=names(table(z$outcome)),n=as.integer(table(z$outcome)))
  save_csv(counts,paste0("05_outcome_counts_",label))
  for(v in active) if(is.factor(z[[v]])) {
    tb <- as.data.frame(table(z[[v]],z$outcome)); names(tb)<-c("predictor_level","outcome_level","n")
    save_csv(tb,paste0("05_cells_",label,"_",v))
  }
  f <- reformulate(active,response="outcome")
  mm <- model.matrix(f,z)
  if(qr(mm)$rank<ncol(mm)) {log_line("SKIP",label,"rank-deficient predictor design");return(NULL)}
  # Gentle warning rather than enforcing a universal events-per-variable cutoff.
  if(n/(ncol(mm)-1)<10)log_line("CAUTION",label,"small N relative to number of slope parameters")
  fit_fun <- function(form) if(type=="ordinal") ordinal::clm(form,data=z,link="logit",Hess=TRUE)
                           else glm(form,data=z,family=binomial())
  fit <- safe(label,fit_fun(f)); if(is.null(fit)) return(NULL)
  # Wrapper-local name "form" would otherwise be unresolved by update() in
  # nominal_test/scale_test. Store the concrete formula and model-frame data.
  fit$call$formula <- f
  fit$call$data <- z
  sm <- summary(fit); C <- as.matrix(sm$coefficients)
  slope_names <- if(type=="ordinal")names(fit$beta) else setdiff(rownames(C),"(Intercept)")
  C <- C[intersect(slope_names,rownames(C)),,drop=FALSE]
  is_focal <- vapply(rownames(C),function(v)any(v==focal | startsWith(v,focal)),logical(1))
  terms <- data.frame(sample=sample,model=label,family=family,outcome=outcome,n=n,
                      term=rownames(C),focal=is_focal,estimate=C[,1],SE=C[,2],
                      OR=exp(C[,1]),OR_lo=exp(C[,1]-1.96*C[,2]),OR_hi=exp(C[,1]+1.96*C[,2]),p=C[,4],
                      formula=paste(deparse(f),collapse=" "))
  n_cov <- ncol(mm)-1
  conv <- if(type=="ordinal") {
    if(is.list(fit$convergence)) paste(unlist(fit$convergence),collapse=";") else paste(fit$convergence,collapse=";")
  } else as.character(fit$converged)
  grad <- if(type=="ordinal" && length(fit$gradient))max(abs(fit$gradient),na.rm=TRUE) else NA_real_
  cond <- if(type=="ordinal" && !is.null(fit$Hessian))safe(paste(label,"Hessian"),kappa(fit$Hessian)) else NA_real_
  if(is.null(cond))cond<-NA_real_
  unstable <- any(!is.finite(C[,1:2])) || any(abs(C[,1])>10,na.rm=TRUE) || any(C[,2]>5,na.rm=TRUE) ||
              (is.finite(grad) && grad>1e-3) || (is.finite(cond) && cond>1e8) ||
              (type=="binary" && !isTRUE(fit$converged))
  if(unstable)log_line("CAUTION",label,"unstable estimates or numerical diagnostics; do not interpret without review")
  # Global focal and individual focal-term nested LRT.
  tests <- list()
  for (v in c("GLOBAL_FOCAL",if(length(focal)>1)focal else character(0))) {
    drop <- if(v=="GLOBAL_FOCAL")focal else v
    remaining <- setdiff(active,drop)
    reduced_formula <- if(length(remaining))reformulate(remaining,response="outcome") else outcome~1
    reduced <- safe(paste(label,v,"reduced"),fit_fun(reduced_formula))
    if(!is.null(reduced)) {
      llf<-logLik(fit);llr<-logLik(reduced);chi<-max(0,2*as.numeric(llf-llr));df<-attr(llf,"df")-attr(llr,"df")
      tests[[v]]<-data.frame(sample=sample,model=label,family=family,outcome=outcome,n=n,
                             term=v,LR_chisq=chi,df=df,p=if(df>0)pchisq(chi,df,lower.tail=FALSE)else NA,
                             AIC_full=AIC(fit),AIC_reduced=AIC(reduced))
    }
  }
  null <- safe(paste(label,"intercept-only"),fit_fun(outcome~1))
  diag <- data.frame(sample=sample,model=label,family=family,outcome=outcome,type=type,n=n,
                     input_n=nrow(dat),excluded_model_missing=nrow(dat)-n,
                     outcome_levels=length(unique(z$outcome)),min_category_n=min(table(z$outcome)),
                     slope_parameters=n_cov,convergence=conv,max_abs_gradient=grad,Hessian_condition=cond,
                     unstable=unstable,AIC=AIC(fit),
                     McFadden_R2=if(is.null(null))NA else 1-as.numeric(logLik(fit))/as.numeric(logLik(null)))
  diag$PO_nominal_min_p <- NA_real_
  if(type=="ordinal" && check_po) {
    nt <- safe(paste(label,"nominal proportional odds test"),ordinal::nominal_test(fit))
    if(!is.null(nt)) {
      save_csv(data.frame(term=rownames(nt),as.data.frame(nt),check.names=FALSE),paste0("05_PO_nominal_",label))
      pcol <- grep("Pr\\(",names(nt),value=TRUE)
      if(length(pcol)) { pv<-nt[[pcol[1]]]; diag$PO_nominal_min_p<-if(any(is.finite(pv)))min(pv,na.rm=TRUE)else NA_real_ }
    }
    # Scale effect is another potential violation; diagnostic only.
    st <- safe(paste(label,"scale test"),ordinal::scale_test(fit))
    if(!is.null(st)) save_csv(data.frame(term=rownames(st),as.data.frame(st),check.names=FALSE),paste0("05_PO_scale_",label))
  }
  if(type=="binary") {
    probs <- fitted(fit)
    diag$near_boundary_prob_n <- sum(probs<.001|probs>.999)
  } else diag$near_boundary_prob_n <- NA_integer_
  term_rows[[label]] <<- terms; test_rows[[label]] <<- do.call(rbind,tests); diag_rows[[label]] <<- diag
  models[[label]] <<- fit
  # Predicted response probabilities at observed covariates (standardisation)
  # across request levels; no treatment-effect interpretation.
  if(type=="ordinal" && identical(focal,"request")) safe(paste(label,"predicted probabilities"),{
    probs <- lapply(levels(z$request),function(lev){
      new <- z[,active,drop=FALSE];new$request<-factor(lev,levels=levels(z$request))
      pr <- predict(fit,newdata=new,type="prob")$fit
      if(is.null(dim(pr)))stop("Expected full-category probability matrix")
      levs <- if(is.null(colnames(pr)))levels(z$outcome) else colnames(pr)
      data.frame(request=lev,outcome_level=levs,average_predicted_probability=colMeans(pr))
    })
    save_csv(do.call(rbind,probs),paste0("05_request_predicted_",label))
  })
  invisible(fit)
}
run_clm <- function(dat,out,focal,adjusters,short,sample,family,type="ordinal",check_po=TRUE)
  add_model(dat,out,focal,adjusters,paste(sample,short,sep="__"),sample,paste(sample,family,sep="__"),type,check_po)

# 5. Modification history, symptom occurrence and conditional severity ---------
# Export skip-logic evidence both before exclusions and for each sample.
symptom_table <- function(x,label) {
  tb<-as.data.frame(table(x$symptom,factor(x$SYM_SEV,levels=1:5),useNA="ifany"))
  names(tb)<-c("symptom_status","severity_rating","n")
  tb$sample<-label;tb
}
save_csv(do.call(rbind,c(list(symptom_table(d25,"all_219")),lapply(names(sets),function(nm)symptom_table(sets[[nm]],nm)))),"06_symptom_skip_logic")
for(label in names(sets)) {
  x <- sets[[label]]; main <- label==primary_name
  desc <- aggregate(cbind(TAI,LSI,IMP,RES,SEN)~request,data=x,FUN=mean)
  desc$n <- as.integer(table(x$request)[as.character(desc$request)])
  save_csv(desc,paste0("06_request_descriptive_",label))
  for(out in c("IMP_sum","TAI_sum","LSI_sum")) {
    run_clm(x,out,"request",character(0),paste0("request_",out,"_unadjusted"),label,"request_unadjusted",check_po=main)
    run_clm(x,out,"request",covars,paste0("request_",out,"_adjusted"),label,"request_adjusted",check_po=main)
  }
  # Occurrence: exclude 'do not remember' rather than force a yes/no response.
  # Symptom severity: restrict to affirmative cases only; ordinal original 1-5.
  yes <- x[!is.na(x$symptom_binary)&x$symptom_binary==1,,drop=FALSE]
  known <- x[!is.na(x$symptom_binary),,drop=FALSE]
  save_csv(data.frame(sample=label,n_total=nrow(x),n_yes=nrow(yes),n_no=sum(x$symptom_binary==0,na.rm=TRUE),
                      n_uncertain_or_missing=sum(is.na(x$symptom_binary)),n_yes_valid_severity=sum(!is.na(yes$sev_conditional))),
           paste0("06_symptom_sample_",label))
  # Global perceived impact + sensitivity avoids TAI/LSI collinearity.
  sym_cov <- c("health_model","adjust_model","gender","age_model","occupation_model")
  run_clm(known,"symptom_binary",c("IMP","SEN"),sym_cov,"symptom_occurrence",label,"symptom_occurrence",type="binary",check_po=FALSE)
  run_clm(yes,"sev_conditional",c("IMP","SEN"),character(0),"severity_unadjusted",label,"symptom_severity_unadjusted",check_po=main)
  run_clm(yes,"sev_conditional",c("IMP","SEN"),sym_cov,"severity_adjusted",label,"symptom_severity_adjusted",check_po=main)
  # Secondary domain contrasts: separate models, no simultaneous highly
  # correlated impact scores. These are explicitly exploratory.
  for(v in c("TAI","LSI")) run_clm(yes,"sev_conditional",c(v,"SEN"),sym_cov,paste0("severity_",v),label,"severity_domain_secondary",check_po=main)
  # Occurrence sensitivity: uncertain answers coded as non-affirmative,
  # not "no symptom"; report under this explicit alternative estimand.
  alt <- x; alt$nonaffirmative_binary<-ifelse(is.na(alt$symptom),NA,as.integer(alt$symptom=="Yes, I do experienced such case"))
  run_clm(alt,"nonaffirmative_binary",c("IMP","SEN"),sym_cov,"occurrence_affirmative_vs_other",label,"occurrence_sensitivity",type="binary",check_po=FALSE)
}

# 6. Knowledge, general improvement belief, and culture/personal preferences ---
# Research question: KNOW -> ATT vs. KNOW -> RES. Pure ATT/RES items do not
# overlap with KNOW. Two matched-sample Spearman correlations and respondent
# bootstrap of their difference explicitly test whether they differ.
# Prespecified practical equivalence margin |rho| < .20 is a working
# sensitivity threshold, NOT a journal-mandated or universally valid cutoff.
# If the 90% interval lies entirely within +/- .20, evidence supports a small
# rank association; non-significance alone does not establish equivalence.
knowledge_contrast <- function(x,label) {
  z <- x[complete.cases(x[,c("KNOW","ATT","RES")]),c("KNOW","ATT","RES")]
  n<-nrow(z)
  f<-function(i){
    a<-suppressWarnings(cor(z$KNOW[i],z$ATT[i],method="spearman"))
    b<-suppressWarnings(cor(z$KNOW[i],z$RES[i],method="spearman"))
    c(ATT=a,RES=b,difference=a-b)
  }
  est<-f(seq_len(n));boot<-replicate(N_BOOT,f(sample.int(n,n,TRUE)))
  ci<-t(apply(boot,1,quantile,probs=c(.025,.975,.05,.95),na.rm=TRUE))
  save_csv(data.frame(sample=label,contrast=names(est),n=n,estimate=est,lo95=ci[,1],hi95=ci[,2],
                      lo90=ci[,3],hi90=ci[,4],within_equivalence_margin_0_20=ci[,3] > -0.20 & ci[,4] < 0.20),
           paste0("07_knowledge_matched_contrast_",label))
}
for(label in names(sets)) {
  x <- sets[[label]]; main <- label==primary_name
  knowledge_contrast(x,label)
  # Explicit domains, no item reused as both predictor and outcome.
  families <- list(knowledge=c("KNOW","ATT","RES","SEN","TAI","LSI","CMB"),
                   improvement=c("BOOST","ATT","RES","SEN","TAI","LSI","CMB"),
                   preference=c("CULT","IMP_AQ","IMP_TC","IMP_SQ","IMP_LQ","TAI","LSI","CMB","RES","SEN","ATT"))
  scr <- do.call(rbind,lapply(names(families),function(nm) {
    vv<-families[[nm]]
    do.call(rbind,lapply(vv[-1],function(v)spearman_one(x,vv[1],v,nm,N_BOOT)))
  }))
  save_csv(adjust_p(scr),paste0("07_supplementary_spearman_",label))
  # Knowledge and improvement responses: paired levels, not objective knowledge.
  paired <- x[complete.cases(x[,c("KNOW","BOOST")]),]
  dif <- paired$BOOST-paired$KNOW
  wt <- suppressWarnings(wilcox.test(dif,mu=0,exact=FALSE))
  save_csv(data.frame(n=nrow(paired),mean_knowledge=mean(paired$KNOW),mean_improvement=mean(paired$BOOST),
                      median_difference=median(dif),mean_difference=mean(dif),
                      improvement_higher=sum(dif>0),equal=sum(dif==0),knowledge_higher=sum(dif<0),
                      p=wt$p.value,note="Paired response comparison; different constructs and wording"),
           paste0("07_paired_knowledge_improvement_",label))
  # Same complete-case covariate sample for the central ATT vs RES comparison.
  kk <- x[complete.cases(x[,unique(c("KNOW","ATT_sum","RES_sum",demo))]),]
  for(out in c("ATT_sum","RES_sum")) {
    run_clm(kk,out,"KNOW",character(0),paste0("knowledge_",out,"_unadjusted"),label,"knowledge_unadjusted",check_po=main)
    run_clm(kk,out,"KNOW",demo,paste0("knowledge_",out,"_adjusted"),label,"knowledge_adjusted",check_po=main)
    # Extra contextual adjustment is sensitivity analysis, not an assumed causal pathway.
    run_clm(x,out,"KNOW",unique(c(demo,"tenure_model","adjust_model","health_model","trained")),
            paste0("knowledge_",out,"_context"),label,"knowledge_context_secondary",check_po=main)
    # Test linear-score specification vs categorical KNOW on same rows.
    if(main) safe(paste(label,out,"knowledge trend"),{
      zz <- kk;zz$Y<-ordered(zz[[out]],levels=sort(unique(zz[[out]])))
      zz$KNOW_cat<-factor(zz$KNOW)
      m1<-ordinal::clm(reformulate(c("KNOW",demo),"Y"),data=droplevels(zz),link="logit")
      m2<-ordinal::clm(reformulate(c("KNOW_cat",demo),"Y"),data=droplevels(zz),link="logit")
      a<-anova(m1,m2); save_csv(data.frame(model=rownames(a),as.data.frame(a)),paste0("07_KNOW_linearity_",out))
    })
  }
  # BOOST is a single supplementary observed item, never a latent factor.
  for(out in c("ATT_sum","RES_sum")) run_clm(x,out,"BOOST",demo,paste0("boost_",out),label,"boost_distinction",check_po=main)
  # Only 4 individual impact domains, no demographic/cultural interpretation.
  for(out in c("IMP_AQ","IMP_TC","IMP_SQ","IMP_LQ"))
    run_clm(x,out,"CULT",demo,paste0("preference_",out),label,"preference_domain_adjusted",check_po=main)
  # Limited additional ordinal sensitivity of the manuscript's core finding.
  # Compare original OLS with CLM of raw RES sum; predictors are pure scores.
  run_clm(x,"RES_sum",c("SEN","IMP"),demo,"ordinal_resilience",label,"ordinal_core_sensitivity",check_po=main)
  run_clm(x,"TAI_sum",c("SEN","RES"),demo,"ordinal_thermal_air",label,"ordinal_core_sensitivity",check_po=main)
  # Direct domain-level ordinal sensitivity when summed outcome PO fails:
  # one model per original item (no arbitrary collapsing).
  if(main)for(out in groups$RES)
    run_clm(x,out,c("SEN","IMP"),demo,paste0("ordinal_item_",out),label,"ordinal_resilience_item_secondary",check_po=TRUE)
}
# Repeat central adjusted models for every plausible historic 208 sample. These
# ranges are identification sensitivity, not ten independent hypothesis tests.
# Diagnostics omitted for speed, but all coefficient output is saved.
if(length(candidate_sets))for(nm in names(candidate_sets)) {
  x <- candidate_sets[[nm]]
  run_clm(x,"IMP_sum","request",covars,"request_candidate",nm,"candidate_only",check_po=FALSE)
  yes<-x[!is.na(x$symptom_binary)&x$symptom_binary==1,,drop=FALSE]
  run_clm(yes,"sev_conditional",c("IMP","SEN"),c("health_model","adjust_model","gender","age_model","occupation_model"),
          "severity_candidate",nm,"candidate_only",check_po=FALSE)
  for(out in c("ATT_sum","RES_sum"))run_clm(x,out,"KNOW",demo,paste0("knowledge_candidate_",out),nm,"candidate_only",check_po=FALSE)
}
all_terms<-do.call(rbind,term_rows); all_tests<-do.call(rbind,Filter(Negate(is.null),test_rows)); all_diag<-do.call(rbind,diag_rows)
if(!is.null(all_terms)&&nrow(all_terms)){
  # Holm coefficient-level family includes focal contrasts only; adjustment
  # terms are disclosed but not promoted as independent discoveries.
  all_terms$p_holm_focal<-NA_real_
  idx<-which(all_terms$focal & !grepl("candidate_only",all_terms$family))
  all_terms$p_holm_focal[idx]<-ave(all_terms$p[idx],all_terms$family[idx],FUN=function(v)p.adjust(v,"holm"))
  save_csv(all_terms,"05_all_model_coefficients")
  save_csv(all_terms[all_terms$sample==primary_name & all_terms$focal,],"05_primary_focal_odds_ratios")
  # Sensitivity range across all ten possible historic 208 exclusions.
  cc<-all_terms[grepl("^exclude_",all_terms$sample)&all_terms$focal,]
  if(nrow(cc)) {
    cc$short_model<-sub("^.*__","",cc$model)
    range_rows<-lapply(split(cc,list(cc$short_model,cc$term),drop=TRUE),function(z)
      data.frame(model=z$short_model[1],term=z$term[1],successful_sets=nrow(z),OR_min=min(z$OR,na.rm=TRUE),
                 OR_max=max(z$OR,na.rm=TRUE),p_min=min(z$p,na.rm=TRUE),p_max=max(z$p,na.rm=TRUE)))
    save_csv(do.call(rbind,range_rows),"05_candidate_208_OR_ranges")
  }
}
if(!is.null(all_tests)&&nrow(all_tests)){
  all_tests$p_holm<-NA_real_
  # Global effect tests treated separately from individual focal-term tests.
  idx<-which(!grepl("candidate_only",all_tests$family))
  fam<-paste(all_tests$family[idx],ifelse(all_tests$term[idx]=="GLOBAL_FOCAL","global","individual"),sep=":")
  all_tests$p_holm[idx]<-ave(all_tests$p[idx],fam,FUN=function(v)p.adjust(v,"holm"))
  save_csv(all_tests,"05_all_model_global_and_term_tests")
  save_csv(all_tests[all_tests$sample==primary_name,],"05_primary_global_tests")
}
if(!is.null(all_diag))save_csv(all_diag,"05_model_diagnostics")
saveRDS(models,file.path(OUT_DIR,"05_fitted_models.rds"))

# 7. Training / willingness implementation indicators ---------------------------
for(label in c("all_219",names(sets))) {
  x <- if(label=="all_219")d25 else sets[[label]]
  t <- table(x$training_category,useNA="ifany")
  n_valid <- sum(!is.na(x$training_category))
  summary<-data.frame(category=names(t),n=as.integer(t),percentage_of_all=100*as.integer(t)/nrow(x),
                      percentage_of_valid=ifelse(is.na(names(t)),NA,100*as.integer(t)/n_valid))
  save_csv(summary,paste0("08_training_distribution_",label))
  binom_row<-function(name,k,n) {
    ci<-if(n>0)binom.test(k,n)$conf.int else c(NA,NA)
    data.frame(indicator=name,numerator=k,denominator=n,proportion=if(n>0)k/n else NA,lo=ci[1],hi=ci[2])
  }
  tr<-sum(x$trained==1,na.rm=TRUE); untr<-sum(x$trained==0,na.rm=TRUE)
  indicators<-rbind(binom_row("trained_among_valid",tr,n_valid),
                    binom_row("willing_among_untrained",sum(x$training_category=="Untrained_willing",na.rm=TRUE),untr),
                    binom_row("self_reported_benefit_among_trained",sum(x$training_category=="Trained_benefit",na.rm=TRUE),tr))
  save_csv(indicators,paste0("08_training_indicators_",label))
  desc<-do.call(rbind,lapply(levels(x$training_category),function(v){
    z<-x[!is.na(x$training_category)&x$training_category==v,]
    data.frame(category=v,n=nrow(z),mean_KNOW=mean(z$KNOW,na.rm=TRUE),mean_ATT=mean(z$ATT,na.rm=TRUE),
               mean_RES=mean(z$RES,na.rm=TRUE),mean_BOOST=mean(z$BOOST,na.rm=TRUE))
  }))
  save_csv(desc,paste0("08_training_descriptive_context_",label))
}

# 8. Supplementary qualitative analysis (inductive, provisional first coding) ---
# Unit: one nonblank answer, not one word. Multi-label: all explicit themes
# may be assigned; sum of percentages may exceed 100. The provided CSV text
# is English; questionnaire language is not necessarily actual response language.
# Verify translation provenance, consent and anonymisation before quoting.
# Pilot codebook is inductively derived from reading the 115 original answers.
# It is not an independent second coding or an adjudicated analysis. The
# original free text is exported only to LOCAL files for the user's review.
# Don't share the raw text or identifiable excerpts in a public supplement.
qcodes <- c("thermal","air","acoustic","lighting","multiple_explicit","all_general",
            "personal_adjustment","relocation_or_break","request_or_escalation",
            "control_barrier","work_impairment","no_or_little_impact","other_context")
codebook <- data.frame(code=c("substantive",qcodes),
 definition=c(
   "Interpretable answer about IEQ, workplace coping, or reported IEQ effect; excludes ambiguous/empty/nonanswers",
   "Explicit temperature, heat, cold, thermal comfort or AC temperature",
   "Explicit air quality, ventilation, fresh air, odor/smoke, humidity or airflow",
   "Explicit noise, sound, acoustics or quiet",
   "Explicit lighting, daylight, brightness, luminaires or glare",
   "At least two individually identifiable domain themes in the same response",
   "All factors mentioned collectively without naming each; do not automatically code all four domains",
   "Personal action or explicitly described intended coping strategy: adjust controls, switch light off, headphones or clothing",
   "Move workspace, alter work schedule, take a break or leave",
   "Ask coworker, supervisor, maintenance, control room or administrator for action",
   "Expressed inability to adjust, denial, shared-control conflict or inaccessible control",
   "Expressed distraction, reduced concentration/productivity, stoppage or adverse effect on work",
   "Explicit no/little impact or effective coping; ambiguous bare 'no' excluded",
   "Additional context beyond domains (e.g., task, home, lab, furniture) or general IEQ improvement not otherwise classified"),
 include_example=c(
   "A named IEQ priority or a description of adapting","Too hot/cold","Stifled air","Noisy AC","Bright light",
   "Temperature and sound","All of them","Adjust thermostat","Move to another room","Request maintenance",
   "Cannot adjust office AC","Stop working when hot","Affected me only slightly","Laboratory work context"),
 exclude_rule=c(
   "N/a, bare no, unclear answer, cannot determine","AC only if sound/air issue and no heat/temperature",
   "AC alone without explicit air/ventilation content","Generic workplace complaint without acoustics",
   "Generic comfort without light","All factors listed only generically","Does not impute domain membership",
   "Do not infer adjustment from a request alone; intended coping is not demonstrated success","Do not infer relocation from discomfort",
   "No request inferred from dissatisfaction","No autonomy inferred from adjustment alone",
   "Naming a priority alone is not explicit impairment","Bare no or nothing without explicit meaning",
   "Use specific domain codes where applicable; can co-occur"))
save_csv(codebook,"09_qualitative_codebook")
q <- d25[d25$text_present,c("row_id","language","text"),drop=FALSE]
# Pilot first-coder assignments explicitly anchored to the exact CSV bytes.
# Every nonblank response reviewed. Independent human coder should first
# receive the BLIND template, not the pilot labels. No LLM inference at runtime.
pilot_sets <- list(
  thermal=c(2,10,11,13,17,18,21,24,28,29:42,43:56,63,64,66,69,74,78,79,95,193,194,196,197,201,206,207,209,210,216),
  air=c(2,8,9,18,24,44,45,51,54,64,66,69,70:74,79,83,95,97,196,197,199,204,209,210,218),
  acoustic=c(1,6,16,20,22,24,42,43,45,47,48,49,52,55,58:63,65:67,74,79,86,193,196,212,213,215,218),
  lighting=c(9,13,17,19:23,24:27,40,41,45,46,50,62,65,66,68,74,75,79,85,86,88,95,97,192,197,199,205,212,213,216),
  all_general=c(2,76,80,81,82,83,84,90,91),
  personal_adjustment=c(6,24,46,52,53,75,76,79,86,89,90,192,201,212),
  relocation_or_break=c(13,24,28,43,48,55,56,79,89,195,215),
  request_or_escalation=c(3,12,15,18,43,45,67,68,86,94,205,207,216),
  control_barrier=c(18,28,46,78,79,86,210),
  work_impairment=c(11,14,18,24,28,43,45,48,53,56,65,79,80,83,84,85,86,90,95,97,193,210,213,215),
  no_or_little_impact=c(55,79,91,201),
  other_context=c(17,45,57,77,78,87,89,94,95,96,195,196,213))
# Rows 4/5/57/77/92/93/94/96 are non-substantive or too ambiguous
# for the IEQ question (94 discusses future cooperation, no concrete IEQ issue).
# Row 57/77 may be useful as survey-context notes but not IEQ theme denominators.
non_substantive<-c(4,5,57,77,92,93,94,96)
pilot <- q[,c("row_id"),drop=FALSE]
pilot$substantive<-NA_integer_
for(v in qcodes)pilot[[v]]<-NA_integer_
reference_hash<-"cd7e436e3f40e233697d1a73fc0c1d24"
if(identical(unname(hash[2]),reference_hash)) {
  pilot$substantive<-as.integer(!pilot$row_id%in%non_substantive)
  for(v in names(pilot_sets))pilot[[v]]<-as.integer(pilot$row_id%in%pilot_sets[[v]])
  pilot$multiple_explicit<-as.integer(rowSums(pilot[,c("thermal","air","acoustic","lighting")])>=2)
  # Non-substantive responses cannot contribute to content themes.
  pilot[pilot$substantive==0,qcodes]<-0L
} else log_line("Qualitative pilot unavailable: input bytes differ from reviewed CSV. Complete coder_A manually.")
blind <- q
for(v in c("substantive",qcodes))blind[[v]]<-NA_integer_
# Keep human work on rerun. Templates and pilot are separate from editable files.
pilot_file<-file.path(OUT_DIR,"09_coder_A.csv")
coder_b_file<-file.path(OUT_DIR,"09_coder_B.csv")
adjud_file<-file.path(OUT_DIR,"09_adjudicated.csv")
save_csv(merge(q,pilot,by="row_id",sort=FALSE),"09_provisional_coder_A_reference")
save_csv(blind,"09_blind_coder_template")
if(!file.exists(pilot_file))write.csv(merge(q,pilot,by="row_id",sort=FALSE),pilot_file,row.names=FALSE,na="",fileEncoding="UTF-8")
if(!file.exists(coder_b_file)) write.csv(blind,coder_b_file,row.names=FALSE,na="",fileEncoding="UTF-8")
validate_coder <- function(path,mandatory=FALSE) {
  if(!file.exists(path))return(NULL)
  z<-read.csv(path,check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings=c("","NA"))
  vars<-c("substantive",qcodes)
  if(!all(c("row_id",vars)%in%names(z)) || anyDuplicated(z$row_id) || !setequal(z$row_id,q$row_id))
    stop("Coder file must contain one row per nonblank response and correct columns: ",path)
  z<-z[match(q$row_id,z$row_id),c("row_id",vars)]
  for(v in vars) {
    val<-as.character(z[[v]])
    if(any(!is.na(val)&!val%in%c("0","1")))stop("Codes must be 0/1 or blank: ",path," ",v)
    z[[v]]<-as.integer(val)
  }
  if(anyNA(z[,vars])) {
    log_line("Coding not completed:",basename(path),"missing cells:",sum(is.na(z[,vars])))
    if(mandatory)stop("Complete the first coder's file before qualitative inference")
    return(NULL)
  }
  if(any(rowSums(z[z$substantive==0,qcodes,drop=FALSE])>0))stop("Non-substantive rows must have zero theme codes: ",path)
  if(any(z$multiple_explicit!=as.integer(rowSums(z[,c("thermal","air","acoustic","lighting")])>=2)))
    stop("multiple_explicit must match the two or more explicit domain rule: ",path)
  z
}
ca<-safe("coder A validation",validate_coder(pilot_file))
cb<-safe("coder B validation",validate_coder(coder_b_file))
qa<-NULL; qual_status<-"no_complete_coding"
if(!is.null(ca)){qa<-ca;qual_status<-"provisional_single_coder"}
if(!is.null(ca)&&!is.null(cb)){
  vars<-c("substantive",qcodes)
  # Agreement calculated on the same full corpus; a separate estimate among
  # mutually substantive responses avoids inflated agreement due to nonanswers.
  agreement<-function(a,b,scope) {
    n<-length(a); po<-mean(a==b); pa<-mean(a);pb<-mean(b)
    pe<-pa*pb+(1-pa)*(1-pb)
    data.frame(scope=scope,n=n,observed_agreement=po,kappa=if(pe<1)(po-pe)/(1-pe)else NA,
               prevalence_A=pa,prevalence_B=pb,disagreements=sum(a!=b))
  }
  agr<-do.call(rbind,lapply(vars,function(v){
    r<-agreement(ca[[v]],cb[[v]],"all_text")
    both<-ca$substantive==1&cb$substantive==1
    if(v!="substantive"&&sum(both)>1)r<-rbind(r,agreement(ca[[v]][both],cb[[v]][both],"both_substantive"))
    cbind(code=v,r)
  }))
  save_csv(agr,"09_independent_coder_agreement")
  adj<-q
  for(v in vars)adj[[v]]<-ifelse(ca[[v]]==cb[[v]],ca[[v]],NA_integer_)
  save_csv(adj,"09_adjudication_template")
  if(!file.exists(adjud_file))write.csv(adj,adjud_file,row.names=FALSE,na="",fileEncoding="UTF-8")
  ad<-safe("adjudication validation",validate_coder(adjud_file))
  if(!is.null(ad)){qa<-ad;qual_status<-"two_coders_adjudicated"} else qual_status<-"two_coders_pending_adjudication_using_A"
}
save_csv(data.frame(status=qual_status,total_records=nrow(d25),nonblank_text=nrow(q),
                    distinct_text=length(unique(q$text)),primary_sample=primary_name,
                    source_language_note="CSV text as provided; verify originals and any translations"),"09_qualitative_status")
# Compare text respondents to nonrespondents; selection bias matters.
for(label in c("all_219",names(sets))){
  x<-if(label=="all_219")d25 else sets[[label]]
  ss<-lapply(c("SEN","RES","IMP","TAI","LSI","ATT","KNOW","BOOST","CULT"),function(v){
    z<-x[complete.cases(x[,c(v,"text_present")]),]
    a<-z[[v]][z$text_present];b<-z[[v]][!z$text_present]
    if(length(a)<2||length(b)<2)return(NULL)
    w<-wilcox.test(a,b,exact=FALSE)
    data.frame(family="text_nonresponse",variable=v,n_text=length(a),n_no_text=length(b),
               mean_text=mean(a),mean_no_text=mean(b),rank_biserial=2*unname(w$statistic)/(length(a)*length(b))-1,p=w$p.value)
  })
  save_csv(adjust_p(do.call(rbind,ss)),paste0("09_text_nonresponse_",label))
  tab<-as.data.frame(table(x$text_present,x$language,useNA="ifany"));names(tab)<-c("text_present","questionnaire_language","n")
  save_csv(tab,paste0("09_text_language_",label))
}
if(!is.null(qa)){
  # All textual respondents for descriptive thematic counts; primary verified
  # analytical sample for quantitative connections, with respondent-level joins.
  for(label in c("all_219",names(sets))){
    x<-if(label=="all_219")d25 else sets[[label]]
    z<-merge(x,qa,by="row_id")
    s<-z[z$substantive==1,,drop=FALSE]
    fr<-data.frame(theme=qcodes,n=vapply(s[,qcodes,drop=FALSE],sum,numeric(1)),
                   n_substantive=nrow(s),n_nonblank=nrow(z),n_dataset=nrow(x),status=qual_status)
    fr$pct_substantive<-if(nrow(s))100*fr$n/nrow(s)else NA_real_
    fr$pct_all_nonblank<-if(nrow(z))100*fr$n/nrow(z)else NA_real_
    save_csv(fr,paste0("09_theme_frequency_",label))
    save_csv(data.frame(theme=qcodes,crossprod(as.matrix(s[,qcodes,drop=FALSE])),check.names=FALSE),paste0("09_theme_cooccurrence_",label))
    # Theme-by-variable links are explicitly planned and limited. Denominator:
    # substantive text respondents with valid score, not all 219.
    links<-c(thermal="IMP_TC",air="IMP_AQ",acoustic="IMP_SQ",lighting="IMP_LQ",
             multiple_explicit="CMB",control_barrier="IMP",work_impairment="IMP",
             personal_adjustment="RES",relocation_or_break="RES")
    qtests<-lapply(names(links),function(v){
      a<-s[[links[[v]]]][s[[v]]==1];b<-s[[links[[v]]]][s[[v]]==0];a<-na.omit(a);b<-na.omit(b)
      w<-if(length(a)>=5&&length(b)>=5)wilcox.test(a,b,exact=FALSE)else NULL
      data.frame(family="theme_score_link",theme=v,score=links[[v]],n_theme=length(a),n_no_theme=length(b),
                 mean_theme=if(length(a))mean(a)else NA,mean_no_theme=if(length(b))mean(b)else NA,
                 rank_biserial=if(is.null(w))NA else 2*unname(w$statistic)/(length(a)*length(b))-1,
                 p=if(is.null(w))NA else w$p.value,status=qual_status)
    })
    save_csv(adjust_p(do.call(rbind,qtests)),paste0("09_theme_score_links_",label))
    # Compare reported request and control themes to actual questionnaire
    # request/adjustment categories; Fisher with Cramer's V for sparse cells.
    pairs<-list(c("request_or_escalation","request"),c("personal_adjustment","adjust_model"),
                c("work_impairment","symptom"),c("control_barrier","request"))
    ats<-lapply(pairs,function(v){
      tb<-table(s[[v[1]]],s[[v[2]]]);n<-sum(tb)
      save_csv(data.frame(theme_present=rownames(tb),as.data.frame.matrix(tb),check.names=FALSE),
               paste0("09_theme_crosstab_",label,"_",v[1],"_",v[2]))
      if(nrow(tb)<2||ncol(tb)<2||any(rowSums(tb)<5))return(data.frame(family="theme_category_link",theme=v[1],variable=v[2],n=n,V=NA,p=NA))
      ft<-fisher.test(tb,simulate.p.value=TRUE,B=10000)
      chi<-suppressWarnings(chisq.test(tb,correct=FALSE)$statistic)
      data.frame(family="theme_category_link",theme=v[1],variable=v[2],n=n,V=sqrt(as.numeric(chi)/(n*min(nrow(tb)-1,ncol(tb)-1))),p=ft$p.value)
    })
    save_csv(adjust_p(do.call(rbind,ats)),paste0("09_theme_category_links_",label))
  }
  # Review excerpts locally only. No automatic quotation in public output.
  save_csv(merge(q,qa,by="row_id"),"09_coded_text_LOCAL_REVIEW_ONLY")
}

# 9. Decision matrix and reading guide -----------------------------------------
matrix <- data.frame(
 Item=c("Sample reconciliation","Factor validity","Principal results","Modification requests","Symptom occurrence and severity",
        "IEQ knowledge","General IEQ belief","Culture/personal preference","Open-ended responses",
        "Training and willingness","Ordinal sensitivity"),
 Required_investigation=c("Verify exclusions and Ns; enumerate unverified historical sets",
    "22/21/18-item EFA, Pearson/polychoric, 13/12 pooled, construct reliability",
    "Non-overlapping scores, correlations, OLS, wave contrasts",
    "Adjusted cumulative-link ordinal models of perceived impact",
    "Skip-logic audit, binary occurrence, conditional ordinal severity",
    "Matched Spearman contrast, adjusted ordinal models, context sensitivity",
    "Observed item convergent/distinction analysis; not a latent construct",
    "Four domain-specific ordinal associations; no cultural causal claim",
    "Multi-label coding, nonresponse, score/category links, independent coding and adjudication",
    "Training uptake, conditional willingness and self-reported benefit",
    "Ordinal RES and TAI models plus domain-specific RES items"),
 Expected_output=c("02_sample_accounting; 02_record_audit; 04 historical alternatives",
    "03_efa_fit_summary; 03_loadings; 03_reliability", "04_core; 04_OLS; 04_wave_contrasts",
    "05_primary_focal_odds_ratios; 05_primary_global_tests; 06_request",
    "06_symptom_skip_logic; 06_symptom_sample; 05 model tables",
    "07_knowledge_matched_contrast; 07_supplementary_spearman; 05 models",
    "07_supplementary_spearman; 07_paired; 05 models",
    "07_supplementary_spearman; 05 models",
    "09_codebook; 09_theme_frequency; 09_agreement after independent coding",
    "08_training_indicators; 08_training_distribution", "05 model coefficients, PO tests, diagnostics"),
 Decision=c("Essential","Essential","Essential","Evaluate","Evaluate","Evaluate","Evaluate","Evaluate","Optional","Descriptive","Essential robustness"))
save_csv(matrix,"00_Additional_Analysis_and_Data_Validation_Matrix")
guide <- c(
 "ASR ADDITIONAL ANALYSIS: RETURN THESE RESULTS FOR MANUSCRIPT REVISION",
 paste("Primary sample:",primary_name,"N =",nrow(primary)),
 "Original inputs unchanged. Historical 208 is not considered reproduced unless three documented original row IDs are supplied.",
 "1. Review 02_sample_accounting, 02_record_audit_2025 and 02_straightline_candidates.",
 "2. Review 03_efa_fit_summary, loadings and reliability. Pearson and ordinal estimates are separate. Do not choose factors because fit is favourable.",
 "3. Review 04_core_spearman, Pearson, OLS, wave contrasts and all-possible-208 core results.",
 "4. Review 05_primary_focal_odds_ratios, 05_primary_global_tests, all_model_diagnostics, and the PO nominal/scale files. Positive OR means higher response.",
 "   A PO violation, sparse outcome threshold, convergence warning or very wide CI requires qualified interpretation. Inspect the domain-item sensitivity results.",
 "   Holm-adjusted global tests are separate from adjusted focal coefficient contrasts. Model adjustment covariates are not a discovery family.",
 "5. Review 06_symptom_skip_logic. Severity is restricted to affirmative symptom responders; unsure excluded from primary occurrence.",
 "6. Review 07_knowledge_matched_contrast: a paired bootstrap CI for rho(KNOW,ATT) minus rho(KNOW,RES). A null association alone does not establish equivalence.",
 "7. Review 07_supplementary_spearman for BOOST and CULT. These are observed beliefs, not objective knowledge, productivity, or actual culture.",
 "8. Review 08 training indicators: denominators are valid, untrained and trained respectively; perceived benefit does not imply training efficacy.",
 "9. Review 09_qualitative_status. Coder A is provisional and requires human review. Give the BLIND template to an independent coder.",
 "   Fill 09_coder_B.csv with 0/1 for every code and row; rerun. Review 09_independent_coder_agreement; complete 09_adjudicated.csv for disagreements, then rerun.",
 "   If the template was created before a coding change, update the adjudication file deliberately; the script never overwrites editable coding files.",
 "   Keep qualitative raw text, local excerpts and RDS files private; share only aggregate tables unless appropriate consent and de-identification are established.",
 "10. Send aggregate CSVs, run_log.txt and sessionInfo.txt. The full fitted-model objects are available locally in 05_fitted_models.rds.",
 "Limitations: all self-report, cross-sectional, exploratory. Association does not establish actual productivity, measured exposure, adaptive opportunity or effects of certification.",
 "Multiple-testing families are specified by section, model specification and sample. Sensitivity analyses are not independent replications.",
 "The original 2019 file is already cleaned; raw pre-cleaning counts and original historic exclusion IDs are unavailable.",
 "We intentionally do not reconstruct all previous mediation, moderation or clustering analyses; these supplementary models and principal measurement/association results are the scope."
)
writeLines(guide,file.path(OUT_DIR,"00_READ_ME_FIRST.txt"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"sessionInfo.txt"))
log_line("COMPLETE",format(Sys.time()),"Results:",OUT_DIR)

