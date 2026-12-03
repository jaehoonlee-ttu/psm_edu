###############################################################################
#  Supplementary Materials: R Code
#  "Beyond the Basics: A Modern Guide to Propensity Score Analysis in
#   Educational Research"
#
#  This script reproduces every analysis, table, and figure reported in the
#  article using the illustrative pay-for-performance (PFP) school data
#  (example_data.xlsx). Code sections follow the order of the Methods
#  (Section 2), and each section header also names the Results subsection
#  (Section 3) that reports its output. The code shown in the article is an
#  abridged version of this script; every object used in the article is
#  created here.
#
#  Contents                                          Role        Output
#    0      Setup, data, and sample flow ........... core        Table 1
#    2.3.2  Step 1: Estimation with BART ............ core        3.1.1, Figure 1
#    2.3.3  Step 1: Estimation with SuperLearner .... core        3.1.2, Table 4
#    2.4.3  Step 2: Overlap weights vs. IPW ......... core        3.2
#    2.5.3  Step 3: Balance and the Love plot ....... core        3.3, Figure 2
#    2.5.4  Step 3: Comparing propensity score models core        3.3, Table 5
#    2.6    Step 4: Treatment effect estimation ..... core        3.4
#    2.7.2  Step 5: Sensitivity analysis (E-value) .. core        3.5, Figure 3
#    2.8.1  Extension: Multilevel matching .......... extension   3.6, Figure 4
#    2.8.2  Extension: Multiple imputation .......... extension   3.7
#    3.8    Target populations and comparison ....... summary     3.8, Tables 6-7
#
#  "Core" sections implement the five-step workflow (Sections 2.3-2.7);
#  "extension" sections (Section 2.8) are modules that are needed only when
#  the design is clustered or covariates are missing.
#
#  Data: 9,084 schools (4,350 PFP; 4,734 non-PFP) nested in 1,208 districts.
#  The data are de-identified administrative data obtained from a state
#  education agency. The original teacher-level records were aggregated to
#  the school level for confidentiality, school and district names were
#  removed, and identifiers were replaced by de-identified keys.
#    DISTRICT_ID   District identifier (level at which PFP is assigned)
#    SCHOOL_ID     School (campus) identifier
#    PFP           Treatment: participation in the PFP program (1 = yes)
#    W_AVG_PCT_ME  Outcome: class-size-weighted proportion of students
#                  meeting or exceeding expectations, averaged over teachers
#    RURAL         Rural (1) vs. urban (0) school
#    TLEVEL        Teaching level (Elementary, Middle, High)
#    CPETALLC      School size (total enrollment)
#    CPETSIMP      % students with disabilities
#    CPETECOP      % economically disadvantaged students
#    CPETRSKP      % at-risk students
#    CPETWHIP      % White students
#    CPETMALP      % male students
#    (AVG_PCT_ME, AVG_ES, and W_AVG_ES are alternative outcome summaries
#     that are not used in the article.)
#
#  Software environment: R 4.3.3 with WeightIt 2.1.0, cobalt 5.0.0,
#  dbarts 0.9-34, SuperLearner 2.0-42, ranger 0.16.0, gam 1.22-3,
#  marginaleffects 1.0.0, sandwich 3.1-0, matchMulti 1.1.15, mice 3.16.0,
#  miceadds 3.21-8, MatchThem 1.2.1, EValue 4.1.4, and ggplot2 4.0.4. The full
#  session information is printed at the end of the script.
#
#  Run time and stochastic variation: on a single core, the whole script
#  takes roughly 1.5 hours when nothing is cached. The computationally demanding steps are
#    - the first stage of matchMulti() (within-pair school matching for all
#      365 x 821 treated-by-comparison district pairs; about 30 minutes;
#      the result is cached in output/matchMulti_result.rds),
#    - the cluster bootstrap with BART weights (Section 2.6; BART is refit in
#      every replicate; about 45 minutes for 200 replicates; cached), and
#    - the multiple-imputation sensitivity analyses (Section 2.8.2; BART is
#      refit in each of 40 imputed datasets; about 10 minutes).
#  BART (Markov chain Monte Carlo), SuperLearner (random cross-validation
#  folds), the bootstrap, and multiple imputation involve random number
#  generation. Seeds are set throughout, and BART is run on a single thread,
#  so results are reproducible on a given platform; numerical results can
#  differ slightly in the third or fourth decimal place across platforms and
#  package versions.
#
###############################################################################


## ===========================================================================
## 0. Setup, data, and sample flow                        (Methods Section 2.1)
##    Output reported in Table 1
## ===========================================================================

# Install once (uncomment as needed):
# install.packages(c("readxl", "WeightIt", "cobalt", "dbarts", "SuperLearner",
#                    "ranger", "gam", "marginaleffects", "sandwich",
#                    "matchMulti", "mice", "miceadds", "MatchThem", "EValue",
#                    "ggplot2"))

library(readxl)          # import the Excel data file
library(WeightIt)        # propensity score weighting (BART, SuperLearner, GLM)
library(cobalt)          # balance tables and Love plots
library(SuperLearner)    # ensemble learning (used by method = "super")
library(marginaleffects) # average treatment effects from outcome models
library(ggplot2)         # figure customization

dir.create("output", showWarnings = FALSE)   # folder for figures and tables

# Colour-blind-safe (Okabe-Ito) palette used in all figures
col_ctrl <- "#E69F00"    # non-PFP schools / unadjusted sample
col_trt  <- "#0072B2"    # PFP schools / adjusted sample
col_mid  <- "#009E73"    # intermediate sample (Figure 4)

# Import the data and set variable types
example_data <- as.data.frame(read_excel("example_data.xlsx"))
example_data$TLEVEL <- factor(example_data$TLEVEL,
                              levels = c("Elementary", "Middle", "High"))

# Descriptive statistics for the outcome (reported in Section 2.1)
summary(example_data$W_AVG_PCT_ME)
sum(is.na(example_data$W_AVG_PCT_ME))           # 944 schools without an outcome

# Missingness in the covariates (reported in Sections 2.1 and 2.8.2)
miss <- sapply(example_data, function(x) sum(is.na(x)))
data.frame(n.missing = miss,
           pct.missing = round(100 * miss / nrow(example_data), 2))

# Analytic sample: schools with an observed outcome. Outcome data are absent
# for campuses without tested grades (e.g., K-2 or alternative campuses), so
# these schools are outside the population to which the outcome applies.
analytic_data <- subset(example_data, !is.na(W_AVG_PCT_ME))
nrow(analytic_data)                              # 8,140 schools

# Complete-case sample used for didactic purposes in the main analyses
# (Steps 1-5, Sections 2.3-2.7) and in the multilevel matching (Section 2.8.1).
# Section 2.8.2 replaces this listwise deletion with multiple imputation.
cc_data <- analytic_data[complete.cases(analytic_data[, c("RURAL", "CPETSIMP")]), ]
nrow(cc_data)                                    # 8,082 schools
table(cc_data$PFP)                               # 3,959 PFP; 4,123 non-PFP

# Rurality is constant within districts (relevant to the imputation model in
# Section 2.8.2)
with(analytic_data, max(tapply(RURAL, DISTRICT_ID,
                               function(x) length(unique(na.omit(x))))))

# Propensity score model formula used throughout
ps_formula <- PFP ~ RURAL + TLEVEL + CPETALLC + CPETSIMP + CPETECOP +
  CPETRSKP + CPETWHIP + CPETMALP

# Readable covariate labels for tables and figures
covariate_labels <- c(
  RURAL             = "Rural school",
  TLEVEL_Elementary = "Elementary school",
  TLEVEL_Middle     = "Middle school",
  TLEVEL_High       = "High school",
  CPETALLC          = "School size (enrollment)",
  CPETSIMP          = "Students with disabilities (%)",
  CPETECOP          = "Economically disadvantaged (%)",
  CPETRSKP          = "At-risk students (%)",
  CPETWHIP          = "White students (%)",
  CPETMALP          = "Male students (%)",
  prop.score        = "Propensity score")

# Helper: number of schools and districts by treatment group
count_sample <- function(d, label) {
  data.frame(Sample = label,
             Schools.PFP = sum(d$PFP == 1), Schools.nonPFP = sum(d$PFP == 0),
             Districts.PFP = length(unique(d$DISTRICT_ID[d$PFP == 1])),
             Districts.nonPFP = length(unique(d$DISTRICT_ID[d$PFP == 0])))
}
# (Table 1 is assembled after the matched samples are created; see the end
#  of Section 2.8.1.)


## ===========================================================================
## 2.3.2 Step 1: Propensity score estimation with BART                 [core]
##       Output reported in Results Section 3.1.1 (Figure 1)
## ===========================================================================

W.bart <- weightit(
  ps_formula,             # Treatment ~ confounders; BART discovers
                          # non-linearities and interactions on its own
  data      = cc_data,
  method    = "bart",     # BART propensity scores via dbarts::bart2()
  estimand  = "ATO",      # overlap weights: 1 - e(x) treated, e(x) control
  seed      = 2026,       # passed to dbarts::bart2() for reproducibility
  n.threads = 1           # single thread: identical results on a platform
)
# Note: 'stabilize = TRUE' is not used. In WeightIt, stabilization applies
# only to ATE weights; overlap weights are already bounded between 0 and 1.

# Results 3.1.1: distribution of the weights and effective sample sizes
summary(W.bart)

# Results 3.1.1: propensity score overlap before and after weighting (Figure 1)
fig1 <- bal.plot(W.bart, var.name = "prop.score", which = "both",
                 type = "density", mirror = TRUE,
                 sample.names = c("Unweighted", "Overlap-weighted (BART)")) +
  labs(title = NULL, x = "Estimated propensity score (BART)",
       fill = "Group") +
  scale_fill_manual(values = c("0" = col_ctrl, "1" = col_trt),
                    labels = c("Non-PFP", "PFP")) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
ggsave("output/Figure1_PS_overlap_BART.png", fig1,
       width = 6.5, height = 3.6, dpi = 300)

# Results 3.1.1: propensity score summaries by group (medians and range)
tapply(W.bart$ps, cc_data$PFP, summary)


## ===========================================================================
## 2.3.3 Step 1: Propensity score estimation with SuperLearner ensembles [core]
##       Output reported in Results Section 3.1.2 (Table 4)
## ===========================================================================

# Candidate library. A random forest grown to small terminal nodes
# reproduces its training data almost perfectly, so its in-sample
# probabilities separate the groups artificially. We therefore require at
# least 100 schools per terminal node.
SL.ranger.reg <- function(...) SL.ranger(..., min.node.size = 100)

SL.lib <- c("SL.glm",          # logistic regression (main effects)
            "SL.gam",          # generalized additive model (smooth non-linearity)
            "SL.ranger.reg",   # random forest (interactions, thresholds)
            "SL.mean")         # intercept-only benchmark

set.seed(2026)                 # cross-validation folds are random
W.super <- weightit(
  ps_formula,
  data       = cc_data,
  method     = "super",        # SuperLearner propensity scores
  SL.library = SL.lib,         # candidate learners
  SL.method  = "method.NNLS",  # meta-learner: non-negative least squares (default)
  cvControl  = list(V = 10),   # 10-fold cross-validation
  estimand   = "ATO"
)

# Results 3.1.2: ensemble coefficients and cross-validated risk (Table 4)
sl_table <- data.frame(
  Learner        = c("Logistic regression", "Generalized additive model",
                     "Random forest", "Mean (intercept only)"),
  CV.risk        = round(W.super$info$cvRisk, 4),
  Ensemble.coef  = round(W.super$info$coef, 3))
sl_table
write.csv(sl_table, "output/Table4_SuperLearner.csv", row.names = FALSE)

# Results 3.1.2: weight distribution and effective sample size
summary(W.super)

# Optional: "Balance SuperLearner" chooses the ensemble that minimizes
# covariate imbalance rather than prediction error.
# W.superbal <- weightit(ps_formula, data = cc_data, method = "super",
#                        SL.library = SL.lib, SL.method = "method.balance",
#                        criterion = "smd.max", estimand = "ATO")


## ===========================================================================
## 2.4.3 Step 2: Conditioning - overlap weights versus inverse probability
##       weights                                                       [core]
##       Output reported in Results Section 3.2
## ===========================================================================

# Overlap weights from a logistic propensity score model
W.ato <- weightit(ps_formula, data = cc_data,
                  method   = "glm",   # or "bart" / "super"
                  estimand = "ATO")   # this argument requests overlap weights

# For comparison: conventional inverse probability weights for the ATE
W.ate <- weightit(ps_formula, data = cc_data, method = "glm",
                  estimand = "ATE", stabilize = TRUE)

# Results 3.2: with a logistic propensity score model, overlap weights balance
# the covariate means exactly (all differences are zero to rounding error).
bal.tab(W.ato, stats = "m", binary = "std", disp.v.ratio = FALSE)

# Results 3.2: weight distributions and effective sample sizes
summary(W.ato)
summary(W.ate)


## ===========================================================================
## 2.5.3 Step 3: Balance assessment and the Love plot (WWC Version 5.0) [core]
##       Output reported in Results Section 3.3 (Figure 2)
## ===========================================================================

# Balance table: standardized mean differences for all covariates
# (binary = "std" standardizes binary covariates as well, as the WWC does
#  for every baseline characteristic)
bal.tab(W.bart, stats = c("mean.diffs", "variance.ratios"),
        binary = "std", un = TRUE, thresholds = c(m = .05))

# Love plot with the WWC thresholds of 0.05 and 0.25 (Figure 2)
fig2 <- love.plot(
  W.bart,                      # the weightit object from Section 2.3.2
  stats      = "mean.diffs",   # standardized mean differences (SMDs)
  abs        = TRUE,           # absolute SMDs, compared with the thresholds
  binary     = "std",          # standardize binary covariates
  thresholds = c(m = .05),     # WWC: satisfied without adjustment
  drop.distance = TRUE,        # omit the propensity score itself
  var.order  = "unadjusted",   # sort by imbalance before weighting
  var.names  = covariate_labels,
  sample.names = c("Unweighted", "Overlap-weighted (BART)"),
  colors     = c(col_ctrl, col_trt),
  shapes     = c("circle", "triangle"),
  title      = NULL
) +
  geom_vline(xintercept = .25, linetype = "dotted") +   # WWC: not satisfied
  labs(x = "Absolute standardized mean difference") +
  theme(legend.position = "bottom")
fig2
ggsave("output/Figure2_LovePlot_BART.png", fig2,
       width = 6.5, height = 4.2, dpi = 300)

# Results 3.3: balance of all three weighting approaches side by side
bal.tab(ps_formula, data = cc_data,
        weights = list(GLM = W.ato, BART = W.bart, SuperLearner = W.super),
        stats = "m", binary = "std", abs = TRUE, s.d.denom = "pooled",
        disp.distance = FALSE)


## ===========================================================================
## 2.5.4 Step 3: Comparing propensity score models on explicit criteria [core]
##       Output reported in Results Section 3.3 (Table 5)
## ===========================================================================

# Criteria: prediction (in-sample c-statistic), mean balance (largest absolute
# SMD), distributional balance (largest Kolmogorov-Smirnov statistic),
# precision (effective sample size), and weight extremity (weight range).
# The c-statistic is reported only to show that it does not track balance.
ps_criteria <- function(W, label) {
  b   <- bal.tab(W, stats = c("mean.diffs", "ks.statistics"),
                 binary = "std", abs = TRUE, s.d.denom = "pooled")$Balance
  b   <- b[b$Type != "Distance", ]
  ps  <- W$ps; z <- W$treat; w <- W$weights
  n1  <- sum(z == 1); n0 <- sum(z == 0)
  auc <- (sum(rank(ps)[z == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  ess <- function(x) sum(x)^2 / sum(x^2)
  data.frame(Model = label,
             C.statistic = round(auc, 3),
             PS.range = sprintf("%.3f-%.3f", min(ps), max(ps)),
             Max.abs.SMD = round(max(b$Diff.Adj), 3),
             Max.KS = round(max(b$KS.Adj), 3),
             ESS.nonPFP = round(ess(w[z == 0])),
             ESS.PFP = round(ess(w[z == 1])),
             Weight.range = sprintf("%.3f-%.3f", min(w), max(w)))
}
ps_table <- rbind(ps_criteria(W.ato,   "Logistic regression, overlap weights"),
                  ps_criteria(W.bart,  "BART, overlap weights"),
                  ps_criteria(W.super, "SuperLearner, overlap weights"),
                  ps_criteria(W.ate,   "Logistic regression, stabilized IPW (ATE)"))
ps_table
write.csv(ps_table, "output/Table5_PS_model_comparison.csv", row.names = FALSE)

# Unadjusted largest KS statistic, for reference
ks.un <- bal.tab(W.bart, stats = "ks.statistics", un = TRUE)$Balance
max(ks.un$KS.Un[ks.un$Type != "Distance"])


## ===========================================================================
## 2.6 Step 4: Treatment effect estimation                              [core]
##     Output reported in Results Section 3.4
## ===========================================================================

# Naive (unadjusted) comparison, ignoring selection and clustering
naive <- lm(W_AVG_PCT_ME ~ PFP, data = cc_data)
summary(naive)$coefficients["PFP", ]                     # SE ignores clustering
sqrt(sandwich::vcovCL(naive, cluster = ~DISTRICT_ID)["PFP", "PFP"])  # clustered

# (a) Weighted difference in means. Because PFP is assigned to whole
#     districts, standard errors are clustered by district.
fit.bart <- lm_weightit(W_AVG_PCT_ME ~ PFP, data = cc_data,
                        weightit = W.bart, cluster = ~DISTRICT_ID)
summary(fit.bart)

# (b) Doubly robust estimate: the outcome model also includes the
#     covariates (and their interactions with treatment), and the effect is
#     averaged over the overlap-weighted sample with marginaleffects.
fit.bart.dr <- lm_weightit(
  W_AVG_PCT_ME ~ PFP * (RURAL + TLEVEL + CPETALLC + CPETSIMP + CPETECOP +
                          CPETRSKP + CPETWHIP + CPETMALP),
  data = cc_data, weightit = W.bart, cluster = ~DISTRICT_ID)
ato.bart <- avg_comparisons(fit.bart.dr, variables = "PFP")
ato.bart

# Weighted differences in means with the GLM and SuperLearner weights
# (used in Table 7, Results Section 3.8). For the GLM weights, lm_weightit()
# accounts for the estimation of the propensity scores by M-estimation.
fit.glm   <- lm_weightit(W_AVG_PCT_ME ~ PFP, data = cc_data,
                         weightit = W.ato, cluster = ~DISTRICT_ID)
fit.super <- lm_weightit(W_AVG_PCT_ME ~ PFP, data = cc_data,
                         weightit = W.super, cluster = ~DISTRICT_ID)

# (c) Cluster bootstrap. Whole districts are resampled with replacement, and
#     the propensity score model is refit in every replicate, so the standard
#     error reflects both the clustering and the estimation of the weights.
#     (BART does not accept sampling weights, so the fractional weighted
#     bootstrap, vcov = "FWB", cannot be used with method = "bart".)
#     Computationally intensive: about 45 minutes for R = 200; cached.
if (file.exists("output/bootstrap_fits.rds")) {
  bs <- readRDS("output/bootstrap_fits.rds")
  fit.glm.bs  <- bs$glm     # logistic PS, overlap weights, cluster bootstrap
  fit.bart.bs <- bs$bart    # BART PS, overlap weights, cluster bootstrap
} else {
  set.seed(2026)
  fit.glm.bs  <- lm_weightit(W_AVG_PCT_ME ~ PFP, data = cc_data, weightit = W.ato,
                             vcov = "BS", R = 500, cluster = ~DISTRICT_ID)
  fit.bart.bs <- lm_weightit(W_AVG_PCT_ME ~ PFP, data = cc_data, weightit = W.bart,
                             vcov = "BS", R = 200, cluster = ~DISTRICT_ID)
  saveRDS(list(glm = fit.glm.bs, bart = fit.bart.bs), "output/bootstrap_fits.rds")
}
se_pfp <- function(fit) sqrt(vcov(fit)["PFP", "PFP"])
round(c(GLM.Mestimation = se_pfp(fit.glm), GLM.bootstrap = se_pfp(fit.glm.bs),
        BART.fixed.weights = se_pfp(fit.bart), BART.bootstrap = se_pfp(fit.bart.bs)), 5)
# 95% CI for the BART estimate with the cluster bootstrap SE
coef(fit.bart.bs)["PFP"] + c(-1.96, 1.96) * se_pfp(fit.bart.bs)

# Express the effect as a standardized mean difference (Hedges' g scale)
# using the pooled within-group standard deviation of the outcome; these
# values are the inputs to the E-value analysis in Section 2.7.2
pooled_sd <- with(cc_data, sqrt(
  ((sum(PFP == 1) - 1) * var(W_AVG_PCT_ME[PFP == 1]) +
     (sum(PFP == 0) - 1) * var(W_AVG_PCT_ME[PFP == 0])) / (nrow(cc_data) - 2)))
d.est <- ato.bart$estimate  / pooled_sd
d.se  <- ato.bart$std.error / pooled_sd
round(c(pooled_sd = pooled_sd, d = d.est, se = d.se), 4)


## ===========================================================================
## 2.7.2 Step 5: Sensitivity analysis - the E-value                     [core]
##       Output reported in Results Section 3.5 (Figure 3)
## ===========================================================================

library(EValue)

# (a) Hypothetical illustration: d = 0.30, SE = 0.05
evalues.MD(est = 0.30, se = 0.05)

# (b) Empirical example: doubly robust BART/ATO estimate from Section 2.6
#     (Results 3.4), expressed as a standardized mean difference
ev <- evalues.MD(est = d.est, se = d.se)
ev

# (c) For a null finding, how strong would confounding have to be to mask a
#     true effect of d = 0.10 (i.e., to bias a true 0.10 down to the estimate)?
evalues.MD(est = d.est, se = d.se, true = 0.10)

# Figure 3: combinations of confounder-treatment (RR_EU) and
# confounder-outcome (RR_UD) risk ratios that would just explain away an
# observed effect, RR = RR_EU * RR_UD / (RR_EU + RR_UD - 1) (Equation 4).
# Any confounder lying on or above a curve could fully account for that
# estimate; the labeled points are the E-values, where RR_EU = RR_UD.
bias_curve <- function(RR, label, xmax = 4) {
  e  <- RR + sqrt(RR * (RR - 1))                    # E-value (Equation 6)
  x  <- seq(RR + 0.001, xmax, length.out = 400)
  data.frame(RR_EU = x, RR_UD = RR * (x - 1) / (x - RR), label = label,
             E = e)
}
RR.hyp <- exp(0.91 * 0.30)          # hypothetical d = 0.30 (Equation 5)
RR.obs <- exp(0.91 * d.est)         # empirical PFP estimate
curves <- rbind(
  bias_curve(RR.hyp, sprintf("Hypothetical d = 0.30 (E-value = %.2f)",
                             RR.hyp + sqrt(RR.hyp * (RR.hyp - 1)))),
  bias_curve(RR.obs, sprintf("PFP estimate, d = %.3f (E-value = %.2f)",
                             d.est, RR.obs + sqrt(RR.obs * (RR.obs - 1)))))
evals <- unique(curves[, c("label", "E")])
fig3 <- ggplot(curves, aes(RR_EU, RR_UD, linetype = label, colour = label)) +
  geom_line(linewidth = 0.8) +
  geom_point(data = evals, aes(x = E, y = E), size = 2.4) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70") +
  scale_colour_manual(values = c("#D55E00", col_trt)) +
  coord_cartesian(xlim = c(1, 4), ylim = c(1, 4)) +
  labs(x = expression("Confounder-treatment risk ratio (" * RR[EU] * ")"),
       y = expression("Confounder-outcome risk ratio (" * RR[UD] * ")"),
       linetype = NULL, colour = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "vertical")
fig3
ggsave("output/Figure3_Evalue_bias_plot.png", fig3,
       width = 6.0, height = 5.0, dpi = 300)


## ===========================================================================
## 2.8.1 Extension: Multilevel matching with matchMulti (districts, then
##       schools)                                                   [extension]
##       Output reported in Results Section 3.6 (Figure 4)
## ===========================================================================

library(matchMulti)

# matchMulti requires numeric unit-level covariates and no missing values
mm_data <- cc_data
mm_data$MIDDLE <- as.numeric(mm_data$TLEVEL == "Middle")
mm_data$HIGH   <- as.numeric(mm_data$TLEVEL == "High")
school_vars <- c("RURAL", "MIDDLE", "HIGH", "CPETALLC", "CPETSIMP",
                 "CPETECOP", "CPETRSKP", "CPETWHIP", "CPETMALP")
mm_data <- mm_data[, c("DISTRICT_ID", "SCHOOL_ID", "PFP", "W_AVG_PCT_ME",
                       school_vars)]

# Treatment must be constant within each cluster (district)
stopifnot(all(tapply(mm_data$PFP, mm_data$DISTRICT_ID,
                     function(x) length(unique(x))) == 1))

# The first stage matches schools within every treated-by-control district
# pair (here 365 x 821 pairs), so the call is slow (about 30 minutes);
# the result is cached.
if (file.exists("output/matchMulti_result.rds")) {
  match.out <- readRDS("output/matchMulti_result.rds")
} else {
  match.out <- matchMulti(
    data           = mm_data,
    treatment      = "PFP",          # binary treatment, constant in district
    school.id      = "DISTRICT_ID",  # cluster identifier (here, district)
    match.students = TRUE,           # also pair schools within district pairs
    student.vars   = school_vars,    # unit-level (school) covariates
    verbose        = TRUE)
  saveRDS(match.out, "output/matchMulti_result.rds")
}

# Results 3.6: size of the initial matched sample
matched_all <- match.out$matched
length(unique(matched_all$DISTRICT_ID[matched_all$PFP == 1]))  # 365 treated districts
nrow(matched_all)                                              # matched schools

# Results 3.6: school-level balance (and district-level aggregates),
# initial match
balanceMulti(match.out, student.cov = school_vars)

# Refinement: repeat only the (fast) district-level match, now with
# (i) refined fine balance on district-level quartiles of the percentage of
#     economically disadvantaged and White students, and
# (ii) optimal subset matching that keeps about 300 of the 365 treated
#     districts, dropping those without an adequate comparison district.
# ECO_Q and WHI_Q are the quartiles (1-4), across districts, of the district
# mean percentages of economically disadvantaged and White students;
# mm_data2 is mm_data with these two district-level variables added.
district_means <- aggregate(cbind(CPETECOP, CPETWHIP) ~ DISTRICT_ID,
                            data = mm_data, FUN = mean)
quartile <- function(x) cut(x, quantile(x, 0:4 / 4), include.lowest = TRUE,
                            labels = FALSE)
district_means$ECO_Q <- quartile(district_means$CPETECOP)
district_means$WHI_Q <- quartile(district_means$CPETWHIP)
mm_data2 <- merge(mm_data, district_means[, c("DISTRICT_ID", "ECO_Q", "WHI_Q")],
                  by = "DISTRICT_ID")

match.fb <- rematchSchools(
  match.out, students = mm_data2,
  school.fb   = list(c("ECO_Q"), c("ECO_Q", "WHI_Q")),  # refined fine balance
  keep.target = 300,                                    # target no. of treated districts
  tol         = 0.1)
matched_mm <- match.fb$matched
length(unique(matched_mm$DISTRICT_ID[matched_mm$PFP == 1]))  # treated districts kept
nrow(matched_mm)                                             # matched schools

# Results 3.6: school-level balance, refined match
balanceMulti(match.fb, student.cov = school_vars)

# Love plot of school-level balance: full sample, initial multilevel match,
# and refined match (Figure 4); matched schools receive weight 1
mm_data$match_all <- as.numeric(mm_data$SCHOOL_ID %in% matched_all$SCHOOL_ID)
mm_data$match_fb  <- as.numeric(mm_data$SCHOOL_ID %in% matched_mm$SCHOOL_ID)
fig4 <- love.plot(PFP ~ RURAL + MIDDLE + HIGH + CPETALLC + CPETSIMP +
                    CPETECOP + CPETRSKP + CPETWHIP + CPETMALP,
                  data = mm_data,
                  weights = list(Initial = mm_data$match_all,
                                 Refined = mm_data$match_fb),
                  s.d.denom = "pooled", binary = "std", abs = TRUE,
                  thresholds = c(m = .05), var.order = "unadjusted",
                  var.names = c(covariate_labels,
                                MIDDLE = "Middle school", HIGH = "High school"),
                  sample.names = c("Unmatched", "Multilevel match (all treated districts)",
                                   "Refined match (fine balance, subset)"),
                  colors = c(col_ctrl, col_mid, col_trt),
                  shapes = c("circle", "square", "triangle"), title = NULL) +
  geom_vline(xintercept = .25, linetype = "dotted") +
  labs(x = "Absolute standardized mean difference") +
  theme(legend.position = "bottom", legend.direction = "vertical")
fig4
ggsave("output/Figure4_LovePlot_matchMulti.png", fig4,
       width = 6.5, height = 4.6, dpi = 300)

# Results 3.6: treatment effect in the refined matched sample. Covariates
# with residual SMDs between 0.05 and 0.25 must be adjusted for (WWC), so all
# school covariates enter the outcome model; SEs are clustered by district.
fit.mm.raw <- lm(W_AVG_PCT_ME ~ PFP, data = matched_mm)
fit.mm <- lm(W_AVG_PCT_ME ~ PFP + RURAL + MIDDLE + HIGH + CPETALLC + CPETSIMP +
               CPETECOP + CPETRSKP + CPETWHIP + CPETMALP, data = matched_mm)
mm.vcov <- sandwich::vcovCL(fit.mm, cluster = ~DISTRICT_ID)
cbind(Estimate = coef(fit.mm), SE = sqrt(diag(mm.vcov)))["PFP", ]
cbind(Estimate = coef(fit.mm.raw),
      SE = sqrt(diag(sandwich::vcovCL(fit.mm.raw, cluster = ~DISTRICT_ID))))["PFP", ]

# matchMulti's own randomization-based estimate and Rosenbaum bounds
# matchMultioutcome(match.fb, out.name = "W_AVG_PCT_ME",
#                   schl_id_name = "DISTRICT_ID", treat.name = "PFP")
# matchMultisens(match.fb, out.name = "W_AVG_PCT_ME",
#                schl_id_name = "DISTRICT_ID", treat.name = "PFP", Gamma = 1.2)

# Table 1: sample flow from the full data set to each analytic sample
sample_flow <- rbind(
  count_sample(example_data,  "All schools in the data set"),
  count_sample(analytic_data, "Analytic sample: observed outcome (MI analysis)"),
  count_sample(cc_data,       "Complete-case sample (Steps 1-5)"),
  count_sample(matched_all,   "Multilevel match, all treated districts"),
  count_sample(matched_mm,    "Multilevel match, refined"))
sample_flow
write.csv(sample_flow, "output/Table1_sample_flow.csv", row.names = FALSE)


## ===========================================================================
## 2.8.2 Extension: Missing covariate data - multiple imputation + weighting
##       (MatchThem)                                                [extension]
##       Output reported in Results Section 3.7
## ===========================================================================

library(mice)
library(MatchThem)

# Use all 8,140 schools in the analytic sample (no listwise deletion)
mi_data <- analytic_data[, c("DISTRICT_ID", "PFP", "RURAL", "TLEVEL",
                             "CPETALLC", "CPETSIMP", "CPETECOP", "CPETRSKP",
                             "CPETWHIP", "CPETMALP", "W_AVG_PCT_ME")]
mi_data$RURAL <- factor(mi_data$RURAL, levels = c(0, 1),
                        labels = c("Urban", "Rural"))
colSums(is.na(mi_data))
round(100 * colMeans(is.na(mi_data)), 2)
round(100 * mean(!complete.cases(mi_data)), 2)   # % incomplete cases (0.71)

# Imputation model: the treatment and the outcome are included as
# predictors (recommended), but the district identifier is not used as a
# numeric predictor because it is an arbitrary label.
ini  <- mice(mi_data, maxit = 0)
pred <- ini$predictorMatrix
pred[, "DISTRICT_ID"] <- 0
ini$method            # pmm for CPETSIMP, logistic regression for RURAL

# 1. Impute: m = 5 completed datasets
imputed.data <- mice(mi_data, m = 5, maxit = 10, predictorMatrix = pred,
                     seed = 2026, printFlag = FALSE)

# 2. Weight within each imputed dataset ("within" approach)
weighted.datasets <- weightthem(
  ps_formula,
  datasets  = imputed.data,
  approach  = "within",   # estimate a propensity model in every dataset
  method    = "bart",     # BART in each dataset
  estimand  = "ATO",      # overlap weights
  seed      = 2026,
  n.threads = 1)

# 3. Results 3.7: balance and effective sample sizes across imputations
bal.tab(weighted.datasets, stats = "m", binary = "std",
        thresholds = c(m = .05))

# 4. Results 3.7: estimate the effect in each dataset and pool with
#    Rubin's rules
models <- with(weighted.datasets,
               glm_weightit(W_AVG_PCT_ME ~ PFP, cluster = ~DISTRICT_ID))
results <- pool(models)
summary(results, conf.int = TRUE)
results$pooled[results$pooled$term == "PFP", c("riv", "lambda", "fmi")]

# 5. Results 3.7: sensitivity analyses for the imputation model
#    Computationally intensive: BART is refit in each of 40 imputed datasets
#    (about 10 minutes).
mi_pool <- function(imp) {
  wd <- weightthem(ps_formula, datasets = imp, approach = "within",
                   method = "bart", estimand = "ATO", seed = 2026, n.threads = 1)
  s  <- summary(pool(with(wd, glm_weightit(W_AVG_PCT_ME ~ PFP,
                                           cluster = ~DISTRICT_ID))),
                conf.int = TRUE)
  s[s$term == "PFP", c("estimate", "std.error", "2.5 %", "97.5 %")]
}
# (a) More imputations: m = 20
imputed.20 <- mice(mi_data, m = 20, maxit = 10, predictorMatrix = pred,
                   seed = 2026, printFlag = FALSE)
# (b) Multilevel imputation: CPETSIMP is imputed with a two-level predictive
#     mean matching model with a random district intercept (miceadds::
#     mice.impute.2l.pmm), so that imputations borrow strength from other
#     schools in the same district. In the predictor matrix, -2 marks the
#     cluster identifier. RURAL is constant within districts, and the six
#     schools with missing RURAL are in districts with no other observed
#     school, so single-level logistic imputation is retained for RURAL.
library(miceadds)
pred.2l <- pred
pred.2l["CPETSIMP", "DISTRICT_ID"] <- -2
meth.2l <- ini$method
meth.2l["CPETSIMP"] <- "2l.pmm"
mi_data_2l <- mi_data
mi_data_2l$DISTRICT_ID <- as.integer(factor(mi_data_2l$DISTRICT_ID))
imputed.2l <- mice(mi_data_2l, m = 20, maxit = 10, method = meth.2l,
                   predictorMatrix = pred.2l, seed = 2026, printFlag = FALSE)
mi_main <- subset(summary(results, conf.int = TRUE), term == "PFP",
                  c("estimate", "std.error", "2.5 %", "97.5 %"))
mi_sens <- base::rbind(
  data.frame(Imputation = "Single-level, m = 5 (main analysis)", mi_main,
             check.names = FALSE),
  data.frame(Imputation = "Single-level, m = 20", mi_pool(imputed.20),
             check.names = FALSE),
  data.frame(Imputation = "Two-level (random district intercept), m = 20",
             mi_pool(imputed.2l), check.names = FALSE))
rownames(mi_sens) <- NULL
mi_sens
write.csv(mi_sens, "output/MI_sensitivity.csv", row.names = FALSE)


## ===========================================================================
## 3.8 Target populations and comparison of treatment-effect estimates
##     across approaches (Tables 6 and 7)                            [summary]
## ===========================================================================

# (base::cbind and base::rbind are used below because mice masks them.)
# Table 6: who is in each target population? Covariate means (percentages
# for binary characteristics) for PFP and non-PFP schools, the overlap
# population (both groups combined, weighted by the BART overlap weights),
# PFP schools retained by the refined multilevel match, and PFP schools in
# the treated districts that the refined match excluded.
pop_means <- function(d, w = rep(1, nrow(d))) {
  x <- with(d, base::cbind(Rural = 100 * RURAL,
                     Elementary = 100 * (TLEVEL == "Elementary"),
                     Middle = 100 * (TLEVEL == "Middle"),
                     High = 100 * (TLEVEL == "High"),
                     Enrollment = CPETALLC, Disabilities = CPETSIMP,
                     EconDisadv = CPETECOP, AtRisk = CPETRSKP,
                     White = CPETWHIP, Male = CPETMALP))
  c(round(colSums(x * w) / sum(w), 1), Schools = nrow(d))
}
pfp_cc     <- subset(cc_data, PFP == 1)
kept_dist  <- unique(matched_mm$DISTRICT_ID[matched_mm$PFP == 1])
pop_table <- base::cbind(
  PFP              = pop_means(pfp_cc),
  NonPFP           = pop_means(subset(cc_data, PFP == 0)),
  Overlap.ATO      = pop_means(cc_data, W.bart$weights),
  PFP.matched      = pop_means(subset(cc_data, SCHOOL_ID %in% matched_mm$SCHOOL_ID &
                                        PFP == 1)),
  PFP.excluded.districts = pop_means(subset(pfp_cc, !DISTRICT_ID %in% kept_dist)))
pop_table
write.csv(pop_table, "output/Table6_target_populations.csv")

# Table 7: estimates across approaches. Except for the doubly robust row
# (avg_comparisons) and the covariate-adjusted multilevel matching row, all
# rows are simple (weighted or matched) differences in means. Two standard
# errors are shown: clustered by district (the level of assignment) and
# treating schools as independent (classical OLS SE for the naive row;
# heteroskedasticity-robust sandwich SE otherwise).
est_se <- function(fit, vc = vcov(fit)) c(coef(fit)["PFP"], sqrt(vc["PFP", "PFP"]))
noclust_se <- function(f, w) se_pfp(lm_weightit(f, data = cc_data, weightit = w))
mi.sum <- summary(results, conf.int = TRUE)
mi.row <- unlist(mi.sum[mi.sum$term == "PFP", c("estimate", "std.error")])
mi.nc  <- summary(pool(with(weighted.datasets,
                            glm_weightit(W_AVG_PCT_ME ~ PFP))))
fit.bart.dr.nc <- lm_weightit(formula(fit.bart.dr), data = cc_data,
                              weightit = W.bart)
effects <- data.frame(
  Approach = c("Naive difference (no adjustment)",
               "Overlap weights, logistic regression PS",
               "Overlap weights, BART PS",
               "Overlap weights, SuperLearner PS",
               "Overlap weights, BART PS, doubly robust",
               "Multilevel matching (matchMulti), covariate-adjusted",
               "Multiple imputation + overlap weights, BART PS"),
  Estimand = c("None (descriptive difference)", "ATO", "ATO", "ATO", "ATO",
               "Effect in retained PFP districts (ATT-type)", "ATO"),
  Schools = c(rep(nrow(cc_data), 5), nrow(matched_mm), nrow(mi_data)),
  base::rbind(est_se(naive, sandwich::vcovCL(naive, cluster = ~DISTRICT_ID)),
        est_se(fit.glm), est_se(fit.bart), est_se(fit.super),
        c(ato.bart$estimate, ato.bart$std.error),
        est_se(fit.mm, mm.vcov),
        mi.row),
  SE.unclustered = c(
    summary(naive)$coefficients["PFP", "Std. Error"],
    noclust_se(W_AVG_PCT_ME ~ PFP, W.ato),
    noclust_se(W_AVG_PCT_ME ~ PFP, W.bart),
    noclust_se(W_AVG_PCT_ME ~ PFP, W.super),
    avg_comparisons(fit.bart.dr.nc, variables = "PFP")$std.error,
    sqrt(sandwich::vcovHC(fit.mm, type = "HC1")["PFP", "PFP"]),
    mi.nc$std.error[mi.nc$term == "PFP"]))
names(effects)[4:5] <- c("Estimate", "SE")
effects$CI.lower <- effects$Estimate - 1.96 * effects$SE
effects$CI.upper <- effects$Estimate + 1.96 * effects$SE
effects <- effects[, c("Approach", "Estimand", "Schools", "Estimate", "SE",
                       "CI.lower", "CI.upper", "SE.unclustered")]
effects[, 4:8] <- round(effects[, 4:8], 4)
rownames(effects) <- NULL
effects
write.csv(effects, "output/Table7_effect_estimates.csv", row.names = FALSE)

# Software environment used for the results reported in the article
sessionInfo()