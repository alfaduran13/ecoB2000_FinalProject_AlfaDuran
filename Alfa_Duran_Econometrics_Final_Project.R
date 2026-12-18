# ================================================================
# Alfa Duran | Econometrics Final Project
# Is College Still Worth It? The Changing Role of Higher Education
# in the U.S. Labor Market (2010-2026)
# ================================================================
# This script reconstructs my analysis from the saved project data
# and the results reported in my paper. The previously constructed
# state-year macroeconomic data are used as an input, not downloaded
# again, so that later revisions to source data do not change results.
#
# To run: put the script and young_workers_final.rds in the same folder.
# In RStudio: Session > Set Working Directory > To Source File Location.
# Click Source. If needed, R will ask me to select my saved data file.
# Outputs are saved in the folder econometrics_results.
#
# To reconstruct from CPS raw data instead, set use_saved_final <- FALSE
# and put the revised IPUMS XML/data and macroeconomic_data.csv in the
# working folder (or one of its subfolders).

# 1. Packages and settings -------------------------------------------------
packages <- c("dplyr", "ggplot2", "sandwich", "lmtest", "ipumsr")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(dplyr)
library(ggplot2)
library(sandwich)
library(lmtest)
library(ipumsr)

options(scipen = 5, contrasts = c("contr.treatment", "contr.poly"))
years <- 2010:2026
use_saved_final <- TRUE
out <- "econometrics_results"
dir.create(out, showWarnings = FALSE)
macro_vars <- c("gdp_growth", "job_creation", "job_destruction",
                "productivity_growth")
interaction_terms <- paste0("college_degree:", macro_vars)

find_input <- function(filename) {
  paths <- list.files(".", recursive = TRUE, full.names = TRUE,
                      all.files = FALSE)
  # I do not use files from a previous run's output directory as inputs.
  paths <- paths[!startsWith(paths, paste0("./", out, "/"))]
  found <- paths[basename(paths) == filename]
  if (length(found) > 1) {
    stop("More than one copy of ", filename,
         " was found. Keep the intended input in the working folder only.")
  }
  if (length(found) == 0) return(NULL)
  found[1]
}

number <- function(x) {
  if (is.factor(x)) return(as.numeric(as.character(x)))
  as.numeric(x)
}

# 2. Cleaning the IPUMS CPS data ------------------------------------------
# I include people ages 22-64 in the broader analysis and focus on 22-29
# in the final models. I keep only people in the labor force.
# EMPSTAT: 10/12 = employed; 21/22 = unemployed.
# EDUC: 111 = bachelor's, 123 = master's, 124 = professional degree,
#       125 = doctorate. College degree = bachelor's or higher.
# ASECWT is the person-level survey weight.

clean_cps <- function(raw) {
  cols <- c("YEAR", "AGE", "EDUC", "EMPSTAT", "ASECWT", "SEX", "RACE",
            "HISPAN", "NATIVITY", "STATEFIP", "METRO", "WORKLY", "OFFPOV")
  if (!all(cols %in% names(raw))) {
    stop("Missing CPS variables: ", paste(setdiff(cols, names(raw)), collapse = ", "))
  }
  raw %>%
    select(all_of(cols)) %>%
    mutate(across(everything(), number)) %>%
    filter(YEAR %in% years, AGE >= 22, AGE <= 64,
           EDUC >= 2, EDUC < 999, EMPSTAT %in% c(10, 12, 21, 22),
           is.finite(ASECWT), ASECWT > 0) %>%
    mutate(employed = as.integer(EMPSTAT %in% c(10, 12)),
           college_degree = as.integer(EDUC %in% c(111, 123, 124, 125)),
           age_squared = AGE^2,
           sex_factor = factor(SEX),
           race_factor = factor(RACE),
           hispanic = factor(HISPAN != 0),
           nativity_factor = factor(NATIVITY),
           state_factor = factor(STATEFIP),
           metro_factor = factor(METRO),
           work_history = factor(WORKLY),
           poverty_status = factor(OFFPOV))
}

load_cps <- function() {
  # Use the expanded extract, not the original shorter extract.
  raw_rds <- find_input("college_research_expanded.rds")
  if (!is.null(raw_rds)) return(clean_cps(readRDS(raw_rds)))
  xml <- find_input("cps_00002.xml")
  if (!is.null(xml)) {
    ddi <- read_ipums_ddi(xml)
    return(clean_cps(read_ipums_micro(ddi)))
  }
  cleaned <- find_input("college_cleaned_expanded.rds")
  if (!is.null(cleaned)) {
    d <- readRDS(cleaned)
    if (all(c("EDUC", "EMPSTAT", "SEX", "WORKLY", "OFFPOV") %in% names(d))) {
      return(clean_cps(d))
    }
    return(d)
  }
  NULL
}

# I use the saved final dataset if available. It contains the exact
# individual observations and previously merged state macroeconomic data.
final_path <- find_input("young_workers_final.rds")
if (use_saved_final && is.null(final_path)) {
  message("Select young_workers_final.rds from the original project folder.")
  final_path <- file.choose()
}

# 3. Macroeconomic data ---------------------------------------------------
# State GDP growth (BEA), job creation and destruction rates (BLS BED),
# and labor productivity growth (BLS) were prepared for 2009-2025.
# Macroeconomic variables are matched from the preceding year to the
# CPS survey year, by state. Rates remain in percentage-point units.
# The original download/aggregation stage was not recovered; the saved
# macroeconomic_data.csv is the prepared, frozen state-year input.

merge_macro <- function(d) {
  macro_path <- find_input("macroeconomic_data.csv")
  if (is.null(macro_path)) {
    message("Select the previously saved macroeconomic_data.csv.")
    macro_path <- file.choose()
  }
  macro <- read.csv(macro_path, check.names = FALSE)
  names(macro) <- tolower(names(macro))
  if (!all(macro_vars %in% names(macro))) {
    stop("The macro file must include: ", paste(macro_vars, collapse = ", "))
  }
  state_key <- intersect(c("statefip", "state_fip", "state_fips", "fips", "state_factor", "state"), names(macro))
  if (length(state_key) == 0) stop("State FIPS codes were not found in the macro file.")
  # A survey-year key takes priority if the file has both year keys.
  year_key <- intersect(c("cps_year", "survey_year", "year", "macro_year", "lag_year"), names(macro))
  if (length(year_key) == 0) stop("Year was not found in the macro file.")
  macro$STATEFIP <- number(macro[[state_key[1]]])
  macro$YEAR <- number(macro[[year_key[1]]])
  # The original file can store the macro year or the aligned CPS year.
  if (all(2009:2025 %in% macro$YEAR) && !2026 %in% macro$YEAR) {
    macro$YEAR <- macro$YEAR + 1
  }
  macro <- macro %>% select(STATEFIP, YEAR, all_of(macro_vars)) %>%
    filter(YEAR %in% years)
  if (anyNA(macro) || !all(years %in% macro$YEAR) ||
      anyDuplicated(macro[c("STATEFIP", "YEAR")])) {
    stop("Check the state-year keys and missing macroeconomic values before merging.")
  }
  if (!"STATEFIP" %in% names(d)) d$STATEFIP <- number(d$state_factor)
  left_join(d, macro, by = c("STATEFIP", "YEAR"))
}

if (use_saved_final) {
  young_macro <- readRDS(final_path)
} else {
  cps <- load_cps()
  if (is.null(cps)) stop("The expanded IPUMS extract was not found. Keep its XML and data together.")
  young_macro <- merge_macro(filter(cps, AGE >= 22, AGE <= 29))
}

# I use the same sample for all seven models so that the changes are
# not caused by changes in the number of observations.
required <- c("YEAR", "AGE", "age_squared", "employed", "college_degree",
              "ASECWT", "sex_factor", "race_factor", "hispanic",
              "nativity_factor", "state_factor", "metro_factor",
              "work_history", "poverty_status", macro_vars)
if (!all(required %in% names(young_macro))) {
  stop("The selected data are missing: ",
       paste(setdiff(required, names(young_macro)), collapse = ", "))
}
cat_vars <- c("sex_factor", "race_factor", "hispanic", "nativity_factor",
              "state_factor", "metro_factor", "work_history", "poverty_status")
num_vars <- setdiff(required, cat_vars)
young_macro <- young_macro %>%
  mutate(across(all_of(num_vars), number),
         across(all_of(cat_vars), factor)) %>%
  filter(YEAR %in% years, AGE >= 22, AGE <= 29,
         employed %in% c(0, 1), college_degree %in% c(0, 1),
         ASECWT > 0, is.finite(ASECWT))
young_macro <- droplevels(young_macro[complete.cases(young_macro[required]), ])
if (!all(years %in% young_macro$YEAR)) stop("One or more CPS years are missing.")
if (nrow(young_macro) != 217925) {
  stop("The paper used 217,925 observations. This input has ", nrow(young_macro),
       ". Please select the original final data before continuing.")
}
G <- nlevels(young_macro$state_factor)
if (G != 51) stop("The original model had 51 state/DC clusters.")
cat("Final sample:", nrow(young_macro), "observations.\n")

# 4. Weighted employment rates by year ----------------------------------
# I compare people with a bachelor's degree or higher to those without it.
employment_trends <- young_macro %>%
  group_by(YEAR, college_degree) %>%
  summarise(Employment_rate = 100 * weighted.mean(employed, ASECWT),
            Observations = n(), .groups = "drop")
write.csv(employment_trends, file.path(out, "young_employment_rates.csv"), row.names = FALSE)

# 5. Weighted linear probability models ----------------------------------
# My dependent variable is employment: 1 = employed, 0 = unemployed.
# The college-by-year interaction allows the association between education
# and employment to be different in each year. The reference year is 2010.
# Each new model adds another group of independent variables.

f1 <- employed ~ college_degree * factor(YEAR)
f2 <- update(f1, . ~ . + AGE + age_squared + sex_factor)
f3 <- update(f2, . ~ . + race_factor + hispanic + nativity_factor)
f4 <- update(f3, . ~ . + state_factor + metro_factor)
f5 <- update(f4, . ~ . + work_history)
f6 <- update(f5, . ~ . + poverty_status)
f7 <- update(f6, . ~ . + gdp_growth + job_creation + job_destruction +
               productivity_growth + college_degree:gdp_growth +
               college_degree:job_creation + college_degree:job_destruction +
               college_degree:productivity_growth)

formulas <- list(f1, f2, f3, f4, f5, f6, f7)
young_models <- lapply(formulas, function(f) {
  lm(f, data = young_macro, weights = ASECWT, na.action = na.fail)
})
names(young_models) <- paste0("Model_", 1:7)
young_model7 <- young_models[[7]]

# I use HC1 robust standard errors for Models 1-6 and cluster by state
# for Model 7 because the macro variables are measured at the state level.
vcovs <- lapply(young_models[1:6], function(m) vcovHC(m, type = "HC1"))
vcov7 <- vcovCL(young_model7, cluster = young_macro$state_factor, type = "HC1")
vcovs[[7]] <- vcov7
for (i in 1:7) {
  model <- young_models[[i]]
  df <- if (i == 7) G - 1 else df.residual(model)
  results <- coeftest(model, vcov. = vcovs[[i]], df = df)
  cat("\nMODEL", i, "\n")
  print(results)
  write.csv(as.data.frame(unclass(results)),
            file.path(out, paste0("model", i, "_regression_results.csv")))
}
model7_results <- coeftest(young_model7, vcov. = vcov7, df = G - 1)

# 6. The college employment advantage in each year ------------------------
# For 2010 I use the college coefficient. For other years I add its
# corresponding interaction. For Model 7 I also include the interactions
# with each year's weighted mean of the four macroeconomic variables.
make_contrast <- function(model, y, macro = FALSE) {
  L <- setNames(rep(0, length(coef(model))), names(coef(model)))
  L["college_degree"] <- 1
  if (y != 2010) {
    term <- paste0("college_degree:factor(YEAR)", y)
    if (!term %in% names(L)) stop("Missing year interaction: ", term)
    L[term] <- 1
  }
  if (macro) {
    d <- subset(young_macro, YEAR == y)
    for (v in macro_vars) {
      L[paste0("college_degree:", v)] <- weighted.mean(d[[v]], d$ASECWT)
    }
  }
  L
}

contrast_result <- function(L, model, V, df, critical) {
  estimate <- sum(L * coef(model))
  se <- sqrt(as.numeric(t(L) %*% V %*% L))
  t_value <- estimate / se
  data.frame(Gap_pp = 100 * estimate, SE_pp = 100 * se,
             T_value = t_value, P_value = 2 * pt(-abs(t_value), df),
             Lower_CI = 100 * (estimate - critical * se),
             Upper_CI = 100 * (estimate + critical * se))
}

all_results <- bind_rows(lapply(1:7, function(i) {
  m <- young_models[[i]]
  df <- if (i == 7) G - 1 else df.residual(m)
  critical <- if (i == 7) qt(0.975, G - 1) else 1.96
  bind_rows(lapply(years, function(y) {
    cbind(data.frame(Model = i, Year = y),
          contrast_result(make_contrast(m, y, i == 7), m, vcovs[[i]], df, critical))
  }))
}))
all_young_results <- filter(all_results, Model <= 6)
gap7 <- filter(all_results, Model == 7)
endpoint_results <- filter(all_results, Year %in% c(2010, 2026))
print(endpoint_results)
write.csv(all_results, file.path(out, "annual_college_advantage_all_models.csv"), row.names = FALSE)
write.csv(gap7, file.path(out, "model7_college_advantage.csv"), row.names = FALSE)
write.csv(endpoint_results, file.path(out, "endpoint_results.csv"), row.names = FALSE)

# 7. Testing the change from 2010 to 2026 ----------------------------------
# I test whether the college employment advantage has decreased.
decline_results <- bind_rows(lapply(1:7, function(i) {
  m <- young_models[[i]]
  L_change <- make_contrast(m, 2026, i == 7) - make_contrast(m, 2010, i == 7)
  df <- if (i == 7) G - 1 else df.residual(m)
  r <- contrast_result(L_change, m, vcovs[[i]], df, 1.96)
  data.frame(Model = i, Change_pp = r$Gap_pp, SE_pp = r$SE_pp,
             T_value = r$T_value, P_value = r$P_value)
}))
print(decline_results)
write.csv(decline_results, file.path(out, "decline_tests_all_models.csv"), row.names = FALSE)
write.csv(filter(decline_results, Model == 7),
          file.path(out, "model7_decline_test.csv"), row.names = FALSE)

# 8. Joint Wald tests for the macroeconomic variables ---------------------
wald_F <- function(terms) {
  b <- coef(young_model7)[terms]
  V <- vcov7[terms, terms, drop = FALSE]
  q <- length(terms)
  F_statistic <- as.numeric(crossprod(b, solve(V, b))) / q
  data.frame(F_statistic = F_statistic, DF1 = q, DF2 = G - 1,
             P_value = pf(F_statistic, q, G - 1, lower.tail = FALSE))
}
macro_joint_test <- wald_F(c(macro_vars, interaction_terms))
interaction_joint_test <- wald_F(interaction_terms)
print(macro_joint_test)
print(interaction_joint_test)
write.csv(macro_joint_test, file.path(out, "macro_joint_test.csv"), row.names = FALSE)
write.csv(interaction_joint_test, file.path(out, "macro_interaction_joint_test.csv"), row.names = FALSE)

# 9. Descriptive statistics and weighted correlation matrix ---------------
numeric_vars <- c("employed", "college_degree", "AGE", "age_squared", macro_vars)
descriptive_stats <- bind_rows(lapply(numeric_vars, function(v) {
  x <- young_macro[[v]]
  w <- young_macro$ASECWT
  m <- weighted.mean(x, w)
  data.frame(Variable = v, Observations = length(x), Mean = m,
             SD = sqrt(weighted.mean((x - m)^2, w)), Minimum = min(x), Maximum = max(x))
}))
categorical_stats <- bind_rows(lapply(cat_vars, function(v) {
  young_macro %>%
    group_by(Category = as.character(.data[[v]])) %>%
    summarise(Observations = n(), Weight = sum(ASECWT), .groups = "drop") %>%
    mutate(Variable = v, Percentage = 100 * Weight / sum(Weight)) %>%
    select(Variable, Category, Observations, Percentage)
}))
correlation_matrix <- cov.wt(as.matrix(young_macro[numeric_vars]),
                             wt = young_macro$ASECWT, cor = TRUE)$cor
print(descriptive_stats)
print(categorical_stats)
print(round(correlation_matrix, 3))
write.csv(descriptive_stats, file.path(out, "final_descriptive_statistics.csv"), row.names = FALSE)
write.csv(categorical_stats, file.path(out, "categorical_statistics.csv"), row.names = FALSE)
write.csv(correlation_matrix, file.path(out, "correlation_matrix.csv"))

# 10. Comparing the seven models -----------------------------------------
comparison_final <- bind_rows(lapply(1:7, function(i) {
  d <- filter(all_results, Model == i)
  data.frame(Model = i, Observations = nobs(young_models[[i]]),
             R_squared = summary(young_models[[i]])$r.squared,
             Gap_2010_pp = d$Gap_pp[d$Year == 2010],
             Gap_2026_pp = d$Gap_pp[d$Year == 2026])
})) %>% mutate(Decline_pp = Gap_2010_pp - Gap_2026_pp,
              Relative_decline = 100 * Decline_pp / Gap_2010_pp)
print(comparison_final)
write.csv(comparison_final, file.path(out, "final_model_comparison.csv"), row.names = FALSE)

# Check that the reconstructed analysis agrees with the numbers in my paper.
expected_2010 <- c(10.240237, 9.833540, 9.315905, 9.231924, 8.188763, 7.691646, 7.621870)
expected_2026 <- c(3.443515, 3.042867, 2.598469, 2.619065, 2.176216, 1.966612, 1.986080)
expected_r2 <- c(.01884684, .02056923, .02830576, .03031245, .13475254, .13851493, .13875423)
checks <- data.frame(Model = 1:7,
                     Gap_2010_matches = abs(comparison_final$Gap_2010_pp - expected_2010) < .001,
                     Gap_2026_matches = abs(comparison_final$Gap_2026_pp - expected_2026) < .001,
                     R_squared_matches = abs(comparison_final$R_squared - expected_r2) < .00001)
print(checks)
write.csv(checks, file.path(out, "reproduction_checks.csv"), row.names = FALSE)
if (!all(as.matrix(checks[-1]))) warning("Some estimates differ from the paper. Check input data and coding.")
if (abs(gap7$SE_pp[gap7$Year == 2010] - .5808010) > .001 ||
    abs(gap7$SE_pp[gap7$Year == 2026] - .5000264) > .001 ||
    abs(macro_joint_test$F_statistic - 7.477807) > .001 ||
    abs(interaction_joint_test$F_statistic - 6.289112) > .001) {
  warning("Model 7 inference differs from the saved output. Check cluster covariance settings.")
}

# 11. Graphs --------------------------------------------------------------
palette <- c("#8E9CCB", "#E8A0BF", "#8064A2")
caption_cps <- "Source: IPUMS CPS ASEC. Weighted estimates."

trend_plot_data <- employment_trends %>%
  mutate(Education = factor(college_degree, levels = c(0, 1),
                            labels = c("No bachelor's degree", "Bachelor's degree or higher")))
graph_employment <- ggplot(trend_plot_data, aes(YEAR, Employment_rate, color = Education)) +
  geom_line(linewidth = 1.2) + geom_point(size = 2) +
  scale_color_manual(values = palette[1:2]) +
  labs(title = "Employment Rates by Education Level", subtitle = "Workers ages 22-29 | 2010-2026",
       x = "Year", y = "Employment rate (%)", color = NULL, caption = caption_cps) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")

gap_plot <- function(models, labels, colors, caption) {
  d <- filter(all_results, Model %in% models) %>%
    mutate(Model = factor(Model, levels = models, labels = labels))
  ggplot(d, aes(Year, Gap_pp, color = Model)) +
    geom_line(linewidth = 1.2) + geom_point(size = 2) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_color_manual(values = colors) +
    labs(title = "The Changing College Employment Advantage",
         subtitle = "Workers Ages 22-29 | 2010-2026", x = "Year",
         y = "Employment Advantage (Percentage Points)", color = NULL,
         caption = caption) +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
}
graph_young <- gap_plot(c(1, 4, 6), c("Baseline", "Demographic and geographic controls", "All individual controls"),
                        palette, caption_cps)
graph_macro <- gap_plot(c(1, 6, 7), c("Baseline", "Individual controls", "Individual and macro controls"),
                        palette, "Sources: IPUMS CPS ASEC, BEA and BLS.")

control_plot <- filter(all_results, Year == 2026, Model <= 6) %>%
  mutate(Model = factor(Model, levels = 1:6,
                        labels = c("Baseline", "Age and sex", "Race, ethnicity, nativity",
                                   "State and metro status", "Previous employment", "Poverty status")))
graph_controls <- ggplot(control_plot, aes(Model, Gap_pp)) +
  geom_col(fill = "#E8A0BF", width = 0.65) +
  geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.15) +
  labs(title = "College Employment Advantage After Adding Controls", subtitle = "Ages 22-29, 2026",
       x = NULL, y = "Employment advantage (percentage points)", caption = caption_cps) +
  theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 25, hjust = 1))

macro_effects <- data.frame(Variable = interaction_terms,
                            Estimate = coef(young_model7)[interaction_terms],
                            SE = sqrt(diag(vcov7))[interaction_terms]) %>%
  mutate(Variable = factor(Variable, levels = interaction_terms,
                           labels = c("GDP growth", "Job creation", "Job destruction", "Labor productivity growth")),
         Lower = 100 * (Estimate - qt(0.975, G-1) * SE),
         Upper = 100 * (Estimate + qt(0.975, G-1) * SE),
         Estimate = 100 * Estimate)
graph_macro_effects <- ggplot(macro_effects, aes(Estimate, Variable)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), width = 0.15, orientation = "y") +
  geom_point(size = 4, color = "#E8A0BF") +
  labs(title = "Macroeconomic Conditions and the College Advantage",
       subtitle = "Interaction coefficients with 95% confidence intervals",
       x = "Change in College Advantage (Percentage Points)", y = NULL,
       caption = "State-clustered standard errors.") + theme_minimal(base_size = 12)

plots <- list(young_employment_trends = graph_employment,
              young_college_advantage = graph_young,
              college_advantage_after_controls = graph_controls,
              college_advantage_macro = graph_macro,
              macro_interaction_effects = graph_macro_effects)
for (nm in names(plots)) {
  print(plots[[nm]])
  ggsave(file.path(out, paste0(nm, ".png")), plots[[nm]], width = 10, height = 6, dpi = 300)
}

# 12. Broader age group (22-64), preliminary comparison -------------------
# This part is optional and requires the expanded raw or cleaned CPS file.
# The main results in the paper are the seven models for ages 22-29 above.
if (!exists("cps")) cps <- tryCatch(load_cps(), error = function(e) {
  message("Broader age group input could not be loaded: ", conditionMessage(e))
  NULL
})
if (!is.null(cps) && all(c("AGE", "YEAR", "ASECWT", "employed", "college_degree") %in% names(cps))) {
  broad <- cps %>% filter(AGE >= 22, AGE <= 64, YEAR %in% years,
                         ASECWT > 0, employed %in% c(0, 1), college_degree %in% c(0, 1))
  broad_model <- lm(f1, data = broad, weights = ASECWT, na.action = na.fail)
  broad_V <- vcovHC(broad_model, type = "HC1")
  broad_results <- bind_rows(lapply(years, function(y) {
    cbind(data.frame(Year = y), contrast_result(make_contrast(broad_model, y), broad_model,
           broad_V, df.residual(broad_model), 1.96))
  }))
  print(broad_results)
  write.csv(broad_results, file.path(out, "broader_age_group_college_advantage.csv"), row.names = FALSE)
  broad_trends <- broad %>% group_by(YEAR, college_degree) %>%
    summarise(Employment_rate = 100 * weighted.mean(employed, ASECWT),
              Observations = n(), .groups = "drop")
  write.csv(broad_trends, file.path(out, "broader_age_group_employment_rates.csv"), row.names = FALSE)
} else {
  message("Broader age group skipped: expanded CPS input not available.")
}

# 13. Saving the final analysis --------------------------------------------
# Save aggregate results and reproducibility information. Keep the original
# person-level data files and model objects locally with the project.
write.csv(macro_effects, file.path(out, "macro_interaction_effects.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
cat("\nANALYSIS COMPLETE. Results saved in:", normalizePath(out), "\n")
