input_file <- "C:\\Users\\prsin\\Downloads\\brahmaputra_climate_data_2026_2035.csv"
og_df <- read.csv(input_file, stringsAsFactors = FALSE)

n <- nrow(og_df)
month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
years_needed <- ceiling(n / 12) + 1
all_month_days <- rep(month_days, years_needed)
cumulative_days <- c(0, cumsum(all_month_days))[1:n]

og_df$Date <- format(seq.Date(from = as.Date(og_df$Date[1]), by = "month", length.out = n), "%Y-%m-%d")
og_df$days <- cumulative_days

library(car)
vars <- c("pr", "mrros", "mrso", "evspsbl")

transformed_og <- og_df
for (v in vars) {
  transformed_og[[v]] <- as.numeric(scale(og_df[[v]]))
}

lambda_vals <- sapply(vars, function(v) {
  pt <- powerTransform(transformed_og[[v]] + abs(min(transformed_og[[v]])) + 1e-6, family = "bcPower")
  coef(pt)
})

lambda_vec <- as.numeric(lambda_vals)
for (i in seq_along(vars)) {
  transformed_og[[vars[i]]] <- bcPower(transformed_og[[vars[i]]] + abs(min(transformed_og[[vars[i]]])) + 1e-6, lambda_vec[i])
}

for (v in vars) {
  transformed_og[[paste0(v, "_sq")]] <- transformed_og[[v]]^2
}

var_pairs <- combn(vars, 2, simplify = FALSE)
for (pair in var_pairs) {
  transformed_og[[paste0(pair[1], "_x_", pair[2])]] <- transformed_og[[pair[1]]] * transformed_og[[pair[2]]]
}

transformed_og$sin_monthly <- sin(2 * pi * transformed_og$days / 30.43)
transformed_og$cos_monthly <- cos(2 * pi * transformed_og$days / 30.43)
transformed_og$sin_annual <- sin(2 * pi * transformed_og$days / 365.25)
transformed_og$cos_annual <- cos(2 * pi * transformed_og$days / 365.25)
transformed_og$sin_weekly <- sin(2 * pi * transformed_og$days / 7)
transformed_og$cos_weekly <- cos(2 * pi * transformed_og$days / 7)

# ── Base variables ────────────────────────────────────────────────────────────
P <- transformed_og$pr
R <- transformed_og$mrros
E <- transformed_og$evspsbl
S <- transformed_og$mrso
A <- P - R - E
eps <- 1e-6

# ── Helper: rolling sum with expanding window fill ────────────────────────────
roll_sum_fill <- function(x, k) {
  result <- as.numeric(filter(x, rep(1, k), sides = 1))
  for (i in which(is.na(result))) result[i] <- sum(x[1:i], na.rm = TRUE)
  result
}

lag1 <- function(x) { out <- c(NA, head(x, length(x) - 1)); out[1] <- 0; out }

# ── Group A: Raw + Dynamics ───────────────────────────────────────────────────
transformed_og$A  <- A
transformed_og$dS <- c(0, diff(S))
transformed_og$net <- P - R - E

# ── Group B: Ratio features ───────────────────────────────────────────────────
transformed_og$runoff_ratio     <- R / (P + eps)
transformed_og$evap_ratio       <- E / (P + eps)
transformed_og$absorption_ratio <- A / (P + eps)

# ── Group C: Cumulative memory (flux variables only) ─────────────────────────
transformed_og$P_cum_7   <- roll_sum_fill(P, 7)
transformed_og$R_cum_7   <- roll_sum_fill(R, 7)
transformed_og$E_cum_7   <- roll_sum_fill(E, 7)
transformed_og$net_cum_7 <- roll_sum_fill(transformed_og$net, 7)

# ── Group D: Lag features ─────────────────────────────────────────────────────
transformed_og$P_lag1  <- lag1(P)
transformed_og$R_lag1  <- lag1(R)
transformed_og$E_lag1  <- lag1(E)
transformed_og$dS_lag1 <- lag1(transformed_og$dS)

# ── Group E: Nonlinear runoff trigger ─────────────────────────────────────────
tau <- quantile(P, 0.90, na.rm = TRUE)
transformed_og$runoff_threshold_flag <- as.integer(P > tau)

# ── Group F: Constraint / consistency features ────────────────────────────────
transformed_og$invalid_flag <- as.integer((R + E) > P)

# ── Train on first 100 entries ────────────────────────────────────────────────
train_df <- transformed_og[1:100, ]

# ── Drop non-feature columns ──────────────────────────────────────────────────
exclude_cols <- c("Date", "days")
feature_cols <- setdiff(names(train_df), c("pr", exclude_cols))

# ── Formula ───────────────────────────────────────────────────────────────────
formula_lm <- as.formula(paste("pr ~", paste(feature_cols, collapse = " + ")))

# ── Fit linear regression ─────────────────────────────────────────────────────
lm_model <- lm(formula_lm, data = train_df)

# ── Summary sorted by p-value ─────────────────────────────────────────────────
lm_summary <- summary(lm_model)
coef_table <- as.data.frame(lm_summary$coefficients)
coef_table <- coef_table[order(coef_table[["Pr(>|t|)"]]), ]

print(coef_table)
