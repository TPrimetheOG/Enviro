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


transformed_og$cos_annual <- cos(2 * pi * transformed_og$days / 365.25)

# ── Local references ──────────────────────────────────────────────────────────
R <- transformed_og$mrros
E <- transformed_og$evspsbl
S <- transformed_og$mrso
eps <- 1e-6

roll_sum_fill <- function(x, k) as.numeric(filter(x, rep(1, k), sides = 1))
lag1 <- function(x) c(NA, head(x, length(x) - 1))
lag2 <- function(x) c(rep(NA, 2), head(x, length(x) - 2))

# ── Lag features
transformed_og$E_lag1  <- lag1(E)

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

exclude_cols <- c("pr", "Date", "days", "mrso", "evspsbl")
features <- setdiff(names(train_df), exclude_cols)

train_clean <- train_df[, c("pr", features)]

for (col in names(transformed_og)) {
  if (is.numeric(transformed_og[[col]]) && any(is.na(transformed_og[[col]]))) {
    col_mean <- mean(transformed_og[1:100, col], na.rm = TRUE)
    transformed_og[[col]][is.na(transformed_og[[col]])] <- col_mean
  }
}

# ── Test clean ────────────────────────────────────────────────────────────────
test_clean <- test_df[, names(train_clean)]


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

# ── Metrics ───────────────────────────────────────────────────────────────────
rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
mae  <- function(a, p) mean(abs(a - p), na.rm = TRUE)
r2   <- function(a, p) 1 - sum((a - p)^2, na.rm = TRUE) / sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)
mape <- function(a, p) mean(abs((a - p) / a), na.rm = TRUE) * 100

eval_metrics <- function(label, actual, predicted) {
  cat(sprintf("── %s ───────────────────────────────────\n", label))
  cat(sprintf("RMSE : %.2e\n", rmse(actual, predicted)))
  cat(sprintf("MAE  : %.2e\n", mae(actual,  predicted)))
  cat(sprintf("R2   : %.4f\n", r2(actual,   predicted)))
  cat(sprintf("MAPE : %.2f%%\n", mape(actual, predicted)))
}

# ── Actual values on original scale ──────────────────────────────────────────
actual_train <- inv_transform(train_clean$pr)
actual_test  <- inv_transform(test_clean$pr)

# ── Time series objects ───────────────────────────────────────────────────────
pr_train <- ts(train_clean$pr, frequency = 12)
pr_test  <- ts(test_clean$pr,  frequency = 12)

exog_vars  <- setdiff(features, "pr")
xreg_train <- as.matrix(train_clean[, exog_vars])
xreg_test  <- as.matrix(test_clean[,  exog_vars])

library(forecast)

# ── 1. ARIMA ──────────────────────────────────────────────────────────────────
cat("\n── ARIMA ────────────────────────────────\n")
arima_model <- auto.arima(pr_train, seasonal = FALSE,
                          stepwise = TRUE, approximation = FALSE)
print(arima_model)

pred_arima_train <- inv_transform(fitted(arima_model))
pred_arima_test  <- inv_transform(forecast(arima_model, h = 20)$mean)

eval_metrics("ARIMA Train", actual_train, pred_arima_train)
eval_metrics("ARIMA Test",  actual_test,  pred_arima_test)

# ── 2. ARIMAX ─────────────────────────────────────────────────────────────────
cat("\n── ARIMAX ───────────────────────────────\n")
arimax_model <- auto.arima(pr_train, xreg = xreg_train, seasonal = FALSE,
                           stepwise = TRUE, approximation = FALSE)
print(arimax_model)

pred_arimax_train <- inv_transform(fitted(arimax_model))
pred_arimax_test  <- inv_transform(forecast(arimax_model, xreg = xreg_test, h = 20)$mean)

eval_metrics("ARIMAX Train", actual_train, pred_arimax_train)
eval_metrics("ARIMAX Test",  actual_test,  pred_arimax_test)

# ── Comparison plot ───────────────────────────────────────────────────────────
par(mfrow = c(2, 2))

plot(actual_train, type = "l", col = "black", main = "ARIMA Train",
     ylab = "pr", xlab = "")
lines(pred_arima_train, col = "red", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "red"), lty = c(1, 2))

plot(actual_test, type = "l", col = "black", main = "ARIMA Test",
     ylab = "pr", xlab = "")
lines(pred_arima_test, col = "red", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "red"), lty = c(1, 2))

plot(actual_train, type = "l", col = "black", main = "ARIMAX Train",
     ylab = "pr", xlab = "")
lines(pred_arimax_train, col = "blue", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "blue"), lty = c(1, 2))

plot(actual_test, type = "l", col = "black", main = "ARIMAX Test",
     ylab = "pr", xlab = "")
lines(pred_arimax_test, col = "blue", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "blue"), lty = c(1, 2))


# ── 3. SARIMA ─────────────────────────────────────────────────────────────────
cat("\n── SARIMA ───────────────────────────────\n")
sarima_model <- auto.arima(pr_train, seasonal = TRUE, D = 1,
                           stepwise = FALSE, approximation = FALSE)
print(sarima_model)

pred_sarima_train <- inv_transform(fitted(sarima_model))
pred_sarima_test  <- inv_transform(forecast(sarima_model, h = 20)$mean)

eval_metrics("SARIMA Train", actual_train, pred_sarima_train)
eval_metrics("SARIMA Test",  actual_test,  pred_sarima_test)

# ── 4. SARIMAX ────────────────────────────────────────────────────────────────
cat("\n── SARIMAX ──────────────────────────────\n")
sarimax_model <- auto.arima(pr_train, xreg = xreg_train, seasonal = TRUE, D = 1,
                            stepwise = FALSE, approximation = FALSE)
print(sarimax_model)

pred_sarimax_train_raw <- fitted(sarimax_model)
pred_sarimax_test_raw  <- forecast(sarimax_model, xreg = xreg_test, h = 20)$mean

pred_sarimax_train <- inv_transform(as.numeric(pred_sarimax_train_raw))
pred_sarimax_test  <- inv_transform(as.numeric(pred_sarimax_test_raw))

# align actuals with non-NA fitted values
valid_idx <- !is.na(pred_sarimax_train)

eval_metrics("SARIMAX Train", actual_train[valid_idx], pred_sarimax_train[valid_idx])
eval_metrics("SARIMAX Test",  actual_test,              pred_sarimax_test)

# ── Comparison plot ───────────────────────────────────────────────────────────
par(mfrow = c(2, 2))

plot(actual_train, type = "l", col = "black", main = "SARIMA Train",
     ylab = "pr", xlab = "")
lines(pred_sarima_train, col = "darkgreen", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "darkgreen"), lty = c(1, 2))

plot(actual_test, type = "l", col = "black", main = "SARIMA Test",
     ylab = "pr", xlab = "")
lines(pred_sarima_test, col = "darkgreen", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "darkgreen"), lty = c(1, 2))

plot(actual_train, type = "l", col = "black", main = "SARIMAX Train",
     ylab = "pr", xlab = "")
lines(pred_sarimax_train, col = "purple", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "purple"), lty = c(1, 2))

plot(actual_test, type = "l", col = "black", main = "SARIMAX Test",
     ylab = "pr", xlab = "")
lines(pred_sarimax_test, col = "purple", lty = 2)
legend("topright", legend = c("Actual", "Predicted"), col = c("black", "purple"), lty = c(1, 2))
