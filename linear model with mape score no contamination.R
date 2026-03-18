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

# ── Scale using train rows only, apply to full ────────────────────────────────
vars_all <- c("pr", "mrros", "mrso", "evspsbl", "dS")
transformed_og <- og_df

transformed_og$dS <- c(0, diff(og_df$mrso)) / 30.436 * 24 * 60 * 60

scale_params <- list()
for (v in vars_all) {
  train_mean <- mean(transformed_og[1:100, v])
  train_sd   <- sd(transformed_og[1:100, v])
  transformed_og[[v]] <- (transformed_og[[v]] - train_mean) / train_sd
  scale_params[[v]] <- list(mean = train_mean, sd = train_sd)
}

# ── Box-Cox lambda fit on train only, apply to full ───────────────────────────
lambda_vals <- sapply(vars_all, function(v) {
  train_vals <- transformed_og[1:100, v]
  shifted <- train_vals + abs(min(train_vals)) + 1e-6
  coef(powerTransform(shifted, family = "bcPower"))
})

lambda_vec <- as.numeric(lambda_vals)
shift_vals <- sapply(vars_all, function(v) abs(min(transformed_og[1:100, v])) + 1e-6)

for (i in seq_along(vars_all)) {
  transformed_og[[vars_all[i]]] <- bcPower(transformed_og[[vars_all[i]]] + shift_vals[i], lambda_vec[i])
}

# ── Squared and interaction features (non-pr only) ────────────────────────────
vars <- vars_all[vars_all != "pr"]

for (v in vars) {
  transformed_og[[paste0(v, "_sq")]] <- transformed_og[[v]]^2
}

var_pairs <- combn(vars, 2, simplify = FALSE)
for (pair in var_pairs) {
  transformed_og[[paste0(pair[1], "_x_", pair[2])]] <- transformed_og[[pair[1]]] * transformed_og[[pair[2]]]
}

# ── Temporal encodings ────────────────────────────────────────────────────────
transformed_og$sin_annual <- sin(2 * pi * transformed_og$days / 365.25)
transformed_og$cos_annual <- cos(2 * pi * transformed_og$days / 365.25)
transformed_og$sin_monthly <- sin(2 * pi * transformed_og$days / 30.43)
transformed_og$cos_monthly <- cos(2 * pi * transformed_og$days / 30.43)

# ── Local references ──────────────────────────────────────────────────────────
R <- transformed_og$mrros
E <- transformed_og$evspsbl
S <- transformed_og$mrso
eps <- 1e-6

roll_sum_fill <- function(x, k) as.numeric(filter(x, rep(1, k), sides = 1))
lag1 <- function(x) c(NA, head(x, length(x) - 1))


# ── Memory ────────────────────────────────────────────────────────────────────
transformed_og$R_cum_7 <- roll_sum_fill(R, 7)
transformed_og$E_cum_7 <- roll_sum_fill(E, 7)

# ── Lag features ─────────────────────────────────────────────────────────────
transformed_og$R_lag1  <- lag1(R)
transformed_og$E_lag1  <- lag1(E)
transformed_og$S_lag1  <- lag1(S)
transformed_og$dS_lag1 <- lag1(transformed_og$dS)

for (v in c("mrros", "evspsbl", "mrso", "dS")) {
  transformed_og[[paste0(v, "_lag5")]] <- c(rep(NA, 5), head(transformed_og[[v]], n - 5))
}

# ── Interaction features ──────────────────────────────────────────────────────
transformed_og$R_x_dS  <- R * transformed_og$dS
transformed_og$E_x_dS  <- E * transformed_og$dS

# ── Threshold (fit on train quantile only) ────────────────────────────────────
tau <- quantile(R[1:100], 0.90, na.rm = TRUE)
transformed_og$runoff_high_flag <- as.integer(R > tau)

# ── Train / test split ────────────────────────────────────────────────────────

train_df <- transformed_og[1:100, ]
test_df  <- transformed_og[101:120, ]

impute_means <- list()
for (col in names(train_df)) {
  if (is.numeric(train_df[[col]]) && any(is.na(train_df[[col]]))) {
    col_mean <- mean(train_df[[col]], na.rm = TRUE)
    impute_means[[col]] <- col_mean
    train_df[[col]][is.na(train_df[[col]])] <- col_mean
  }
}

# ── Impute test with train means (no leakage) ─────────────────────────────────
for (col in names(test_df)) {
  if (is.numeric(test_df[[col]]) && col %in% names(impute_means)) {
    test_df[[col]][is.na(test_df[[col]])] <- impute_means[[col]]
  }
}

exclude_cols <- c("pr", "Date", "days")
features <- setdiff(names(train_df), exclude_cols)

train_clean <- train_df[, c("pr", features)]

for (col in names(transformed_og)) {
  if (is.numeric(transformed_og[[col]]) && any(is.na(transformed_og[[col]]))) {
    col_mean <- mean(transformed_og[1:100, col], na.rm = TRUE)
    transformed_og[[col]][is.na(transformed_og[[col]])] <- col_mean
  }
}

# ── Fit model ─────────────────────────────────────────────────────────────────
formula_str <- paste("pr ~", paste(setdiff(names(train_clean), "pr"), collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_clean, na.action = na.omit)

summary(lm_model)

# ── Test clean ────────────────────────────────────────────────────────────────
test_clean <- test_df[, names(train_clean)]

# ── Predictions ───────────────────────────────────────────────────────────────
pred_train <- predict(lm_model, newdata = train_clean)
pred_test  <- predict(lm_model, newdata = test_clean)

# ── Inverse transforms ────────────────────────────────────────────────────────
inv_bcPower <- function(y, lambda, shift) {
  if (abs(lambda) <= 1e-6) {
    x <- exp(y)
  } else {
    x <- (y * lambda + 1)^(1 / lambda)
  }
  x - shift
}

inv_scale <- function(x, mean, sd) x * sd + mean

pr_idx    <- which(vars_all == "pr")
pr_lambda <- lambda_vec[pr_idx]
pr_shift  <- shift_vals[pr_idx]
pr_mean   <- scale_params[["pr"]]$mean
pr_sd     <- scale_params[["pr"]]$sd

inv_transform <- function(y) {
  x <- inv_bcPower(y, pr_lambda, pr_shift)
  inv_scale(x, pr_mean, pr_sd)
}

pred_train_orig <- inv_transform(pred_train)
pred_test_orig  <- inv_transform(pred_test)
actual_train    <- inv_transform(train_clean$pr)
actual_test     <- inv_transform(test_clean$pr)

# ── Metrics ───────────────────────────────────────────────────────────────────
rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
mae  <- function(a, p) mean(abs(a - p), na.rm = TRUE)
r2   <- function(a, p) 1 - sum((a - p)^2, na.rm = TRUE) / sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)


# ── Residual diagnostics ──────────────────────────────────────────────────────
residuals_train <- actual_train - pred_train_orig

cat("\n── Residual Diagnostics ─────────────────\n")
cat(sprintf("Mean residual : %.6f\n", mean(residuals_train, na.rm = TRUE)))
cat(sprintf("Residual SD   : %.4f\n", sd(residuals_train, na.rm = TRUE)))
cat(sprintf("Skewness      : %.4f\n", mean((residuals_train - mean(residuals_train, na.rm = TRUE))^3, na.rm = TRUE) / sd(residuals_train, na.rm = TRUE)^3))

cat("── Train (original scale) ───────────────\n")
cat(sprintf("RMSE : %.2e\n", rmse(actual_train, pred_train_orig)))
cat(sprintf("MAE  : %.2e\n", mae(actual_train,  pred_train_orig)))
cat(sprintf("R2   : %.4f\n", r2(actual_train,   pred_train_orig)))
cat(sprintf("MAPE : %.2f%%\n", mean(abs((actual_train - pred_train_orig) / actual_train), na.rm = TRUE) * 100))

cat("── Test (original scale) ────────────────\n")
cat(sprintf("RMSE : %.2e\n", rmse(actual_test, pred_test_orig)))
cat(sprintf("MAE  : %.2e\n", mae(actual_test,  pred_test_orig)))
cat(sprintf("R2   : %.4f\n", r2(actual_test,   pred_test_orig)))
cat(sprintf("MAPE : %.2f%%\n", mean(abs((actual_test - pred_test_orig) / actual_test), na.rm = TRUE) * 100))

library(ppcor)

full_r2 <- summary(lm_model)$r.squared

partial_r2 <- lapply(features, function(v) {
  reduced <- lm(as.formula(paste("pr ~", paste(setdiff(features, v), collapse = " + "))),
                data = train_clean, na.action = na.omit)
  reduced_r2 <- summary(reduced)$r.squared
  list(
    partial_r2      = round(full_r2 - reduced_r2, 4),
    semi_partial_r2 = round(full_r2 - reduced_r2, 4),
    r2_without      = round(reduced_r2, 4)
  )
})

result <- data.frame(
  variable        = features,
  r2_without      = sapply(partial_r2, function(x) x$r2_without),
  partial_r2      = sapply(partial_r2, function(x) x$partial_r2),
  semi_partial_r2 = sapply(partial_r2, function(x) x$semi_partial_r2)
)
result <- result[order(result$partial_r2, decreasing = TRUE), ]

cat(sprintf("Full model R2 : %.4f\n", full_r2))
print(result, row.names = FALSE)