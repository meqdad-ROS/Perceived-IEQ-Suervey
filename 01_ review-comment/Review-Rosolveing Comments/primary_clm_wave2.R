# Primary analysis: cumulative-link ordinal models, Wave 2 only
# One model per IEQ domain (4 hypotheses); Holm correction across the 4 model-level tests.
# Usage: set DATA_FILE below, then source() this script.

library(ordinal)
library(readxl)

DATA_FILE <- "Review-Rosolveing Comments/Wave02.xlsx"   # <- change (csv; for xlsx use readxl::read_excel)
OUT_DIR   <- "Review-Rosolveing Comments/Revision_Output_20261124_205541/"
dir.create(OUT_DIR, showWarnings = FALSE)

d <- read_excel(DATA_FILE)
names(d) <- gsub("[^A-Za-z0-9]+", ".", names(d))   # normalise headers

# ---- Column patterns (CHECK against your headers) --------------------------
spec <- list(
  air = c(ability = "Work.effectively.if.only.air",
          belief = "Do.air.quality.changes",
          impair = "Performance.decrease.if.air.quality",
          sens   = "Sensitive.to.air.quality"),
  thermal = c(ability = "Work.effectively.if.only.thermal",
              belief = "Do.thermal.changes",
              impair = "Performance.decrease.if.thermal",
              sens   = "Sensitive.to.thermal"),
  lighting = c(ability = "Work.Eff[a-z]*tive.if.high.low.light",
               belief = "Do.lighting.changes",
               impair = "Performance.decrease.if.lighting",
               sens   = "Sensitive.to.light.level"),
  noise = c(ability = "Work.Effective.even.if.noise",
            belief = "Do.noise.changes",
            impair = "Performance.decrease.if.excessive.noise",
            sens   = "Sensitive.to.noise")
)

pick <- function(pat) {
  hit <- grep(pat, names(d), ignore.case = TRUE, value = TRUE)
  if (length(hit) != 1) stop("Pattern '", pat, "' matched ", length(hit), " columns: ",
                             paste(hit, collapse = " | "))
  hit
}

fit_domain <- function(dom) {
  cols <- vapply(spec[[dom]], pick, character(1))
  m <- d[, cols]; names(m) <- names(cols)
  m <- m[complete.cases(m), ]                       # per-model complete cases
  m[] <- lapply(m, as.numeric)                      # 1-5 Likert
  m$ability <- factor(m$ability, ordered = TRUE)    # outcome ordinal

  full <- clm(ability ~ belief + impair + sens, data = m, link = "logit")
  null <- clm(ability ~ 1, data = m, link = "logit")
  lr   <- anova(null, full)                         # model-level LR test (1 p per hypothesis)

  ci <- confint(full)                               # profile-likelihood CIs
  co <- coef(summary(full))
  slopes <- c("belief", "impair", "sens")
  or <- data.frame(domain = dom, term = slopes,
                   OR = exp(co[slopes, "Estimate"]),
                   CI_low = exp(ci[slopes, 1]), CI_high = exp(ci[slopes, 2]),
                   p_wald = co[slopes, "Pr(>|z|)"], row.names = NULL)

  po <- tryCatch(nominal_test(full), error = function(e) NULL)  # proportional odds check
  if (!is.null(po)) write.csv(as.data.frame(po),
        file.path(OUT_DIR, paste0("nominal_test_", dom, ".csv")))

  list(or = or,
       fit = data.frame(domain = dom, n = nrow(m),
                        LR_chisq = lr$LR.stat[2], df = lr$df[2], p_LR = lr$`Pr(>Chisq)`[2],
                        AIC = AIC(full),
                        McFadden_R2 = 1 - as.numeric(logLik(full)) / as.numeric(logLik(null))))
}

res  <- lapply(names(spec), fit_domain)
fits <- do.call(rbind, lapply(res, `[[`, "fit"))
fits$p_Holm <- p.adjust(fits$p_LR, method = "holm")   # family of four
ors  <- do.call(rbind, lapply(res, `[[`, "or"))

write.csv(fits, file.path(OUT_DIR, "primary_model_tests_Holm.csv"), row.names = FALSE)
write.csv(ors,  file.path(OUT_DIR, "primary_odds_ratios.csv"),      row.names = FALSE)
print(fits); print(ors)

# Optional supplement sensitivity: add Language (Arabic/English) as covariate
# full_lang <- clm(ability ~ belief + impair + sens + Language, data = m_with_language)
