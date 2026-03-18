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

transformed_og$sin_annual <- sin(2 * pi * transformed_og$days / 365.25)
transformed_og$cos_annual <- cos(2 * pi * transformed_og$days / 365.25)

# ── Local references ──────────────────────────────────────────────────────────
R <- transformed_og$mrros
E <- transformed_og$evspsbl
S <- transformed_og$mrso
eps <- 1e-6

roll_sum_fill <- function(x, k) as.numeric(filter(x, rep(1, k), sides = 1))
lag1 <- function(x) c(NA, head(x, length(x) - 1))
lag2 <- function(x) c(rep(NA, 2), head(x, length(x) - 2))

# ── Lag features ─────────────────────────────────────────────────────────────
transformed_og$R_lag1 <- lag1(R)
transformed_og$E_lag1 <- lag1(E)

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

for (col in names(test_df)) {
  if (is.numeric(test_df[[col]]) && col %in% names(impute_means)) {
    test_df[[col]][is.na(test_df[[col]])] <- impute_means[[col]]
  }
}

for (col in names(transformed_og)) {
  if (is.numeric(transformed_og[[col]]) && any(is.na(transformed_og[[col]]))) {
    col_mean <- mean(transformed_og[1:100, col], na.rm = TRUE)
    transformed_og[[col]][is.na(transformed_og[[col]])] <- col_mean
  }
}

exclude_cols <- c("pr", "Date", "days", "mrso")
features <- setdiff(names(train_df), exclude_cols)

train_clean <- train_df[, c("pr", features)]

# ── Fit OLS model ─────────────────────────────────────────────────────────────
formula_str <- paste("pr ~", paste(setdiff(names(train_clean), "pr"), collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_clean, na.action = na.omit)
summary(lm_model)

test_clean <- test_df[, names(train_clean)]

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
mape <- function(a, p) mean(abs((a - p) / a), na.rm = TRUE) * 100

eval_metrics <- function(label, actual, predicted) {
  cat(sprintf("── %s ──────────────────────────────────\n", label))
  cat(sprintf("RMSE : %.2e\n", rmse(actual, predicted)))
  cat(sprintf("MAE  : %.2e\n", mae(actual,  predicted)))
  cat(sprintf("R2   : %.4f\n", r2(actual,   predicted)))
  cat(sprintf("MAPE : %.2f%%\n", mape(actual, predicted)))
}

# ── Residual diagnostics ──────────────────────────────────────────────────────
residuals_train <- actual_train - pred_train_orig

cat("\n── Residual Diagnostics ─────────────────\n")
cat(sprintf("Mean residual : %.2e\n", mean(residuals_train, na.rm = TRUE)))
cat(sprintf("Residual SD   : %.2e\n", sd(residuals_train, na.rm = TRUE)))
cat(sprintf("Skewness      : %.4f\n", mean((residuals_train - mean(residuals_train, na.rm = TRUE))^3, na.rm = TRUE) / sd(residuals_train, na.rm = TRUE)^3))

eval_metrics("OLS Train", actual_train, pred_train_orig)
eval_metrics("OLS Test",  actual_test,  pred_test_orig)

# ── Physics-based decomposition ───────────────────────────────────────────────
P_phys   <- transformed_og$dS + transformed_og$mrros + transformed_og$evspsbl
residual <- transformed_og$pr - P_phys

transformed_og$P_phys   <- P_phys
transformed_og$residual <- residual

cat(sprintf("\nVar(pr)       : %.6f\n", var(transformed_og$pr, na.rm = TRUE)))
cat(sprintf("Var(residual) : %.6f\n", var(residual, na.rm = TRUE)))
cat(sprintf("Var reduction : %.2f%%\n", (1 - var(residual, na.rm = TRUE) / var(transformed_og$pr, na.rm = TRUE)) * 100))

par(mfrow = c(1, 2))
plot(residual, type = "l", main = "Residual over time", ylab = "residual")
abline(h = 0, col = "red", lty = 2)
plot(density(residual, na.rm = TRUE), main = "Residual distribution")
abline(v = 0, col = "red", lty = 2)

# ── Train / test on residual ──────────────────────────────────────────────────
train_res <- transformed_og[1:100, ]
test_res  <- transformed_og[101:120, ]

res_features <- c("sin_annual", "cos_annual", "R_lag1", "E_lag1")

res_train <- train_res[, c("residual", res_features)]
res_test  <- test_res[,  c("residual", res_features)]

# ── Fit residual model ────────────────────────────────────────────────────────
res_model <- lm(residual ~ ., data = res_train, na.action = na.omit)
summary(res_model)

# ── Final predictions ─────────────────────────────────────────────────────────
P_phys_train <- train_res$P_phys
P_phys_test  <- test_res$P_phys

pred_res_train <- predict(res_model, newdata = res_train)
pred_res_test  <- predict(res_model, newdata = res_test)

pred_final_train <- P_phys_train + pred_res_train
pred_final_test  <- P_phys_test  + pred_res_test

pred_final_train_orig <- inv_transform(pred_final_train)
pred_final_test_orig  <- inv_transform(pred_final_test)
actual_train_res      <- inv_transform(train_res$pr)
actual_test_res       <- inv_transform(test_res$pr)

eval_metrics("Physics + Residual Train", actual_train_res, pred_final_train_orig)
eval_metrics("Physics + Residual Test",  actual_test_res,  pred_final_test_orig)

cat(sprintf("\nBaseline (physics only) Train MAPE : %.2f%%\n",
            mape(actual_train_res, inv_transform(P_phys_train))))
cat(sprintf("Baseline (physics only) Test MAPE  : %.2f%%\n",
            mape(actual_test_res,  inv_transform(P_phys_test))))

cat(sprintf("Train pr variance : %.25f\n", var(actual_train_res)))
cat(sprintf("Test  pr variance : %.25f\n", var(actual_test_res)))

cat(sprintf("Train P_phys MAPE : %.2f%%\n", mape(actual_train_res, inv_transform(P_phys_train))))
cat(sprintf("Test  P_phys MAPE : %.2f%%\n", mape(actual_test_res,  inv_transform(P_phys_test))))
