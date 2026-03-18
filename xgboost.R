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


eval_metrics <- function(label, actual, predicted) {
  cat(sprintf("── %s ───────────────────────────────────\n", label))
  cat(sprintf("RMSE : %.2e\n", rmse(actual, predicted)))
  cat(sprintf("MAE  : %.2e\n", mae(actual,  predicted)))
  cat(sprintf("R2   : %.4f\n", r2(actual,   predicted)))
  cat(sprintf("MAPE : %.2f%%\n", mape(actual, predicted)))
}

rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
mae  <- function(a, p) mean(abs(a - p), na.rm = TRUE)
r2   <- function(a, p) 1 - sum((a - p)^2, na.rm = TRUE) / sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)
mape <- function(a, p) mean(abs((a - p) / a), na.rm = TRUE) * 100

library(xgboost)
library(SHAPforxgboost)

# ── Feature matrices ──────────────────────────────────────────────────────────
X_train <- as.matrix(train_clean[, features])
y_train <- as.numeric(train_clean$pr)
X_test  <- as.matrix(test_clean[, features])
y_test  <- as.numeric(test_clean$pr)

dtrain <- xgb.DMatrix(data = X_train, label = y_train)
dtest  <- xgb.DMatrix(data = X_test,  label = y_test)

params <- list(
  booster          = "gbtree",
  objective        = "reg:squarederror",
  eta              = 0.8,
  max_depth        = 3,
  subsample        = 0.5,
  colsample_bytree = 0.5,
  min_child_weight = 12,
  lambda           = 10,
  alpha            = 1,
  gamma            = 1
)

# ── Walk-forward CV ───────────────────────────────────────────────────────────
n_train        <- nrow(X_train)
min_train_size <- 60
eval_log       <- c()

for (i in min_train_size:(n_train - 1)) {
  
  X_wf_train <- X_train[1:i, , drop = FALSE]
  y_wf_train <- y_train[1:i]
  X_wf_val   <- X_train[(i + 1), , drop = FALSE]
  y_wf_val   <- y_train[i + 1]
  
  d_wf_train <- xgb.DMatrix(data = X_wf_train, label = y_wf_train)
  d_wf_val   <- xgb.DMatrix(data = X_wf_val,   label = y_wf_val)
  
  wf_model <- tryCatch(
    xgb.train(
      params                = params,
      data                  = d_wf_train,
      nrounds               = 300,
      watchlist             = list(val = d_wf_val),
      early_stopping_rounds = 20,
      verbose               = 0
    ),
    error = function(e) NULL
  )
  
  if (!is.null(wf_model)) {
    best_iter <- wf_model$best_iteration
    if (length(best_iter) == 1 && !is.na(best_iter) && best_iter > 0) {
      eval_log <- c(eval_log, best_iter)
    }
  }
}

if (length(eval_log) == 0) {
  best_nrounds <- 100
  cat("Walk-forward CV produced no valid iterations, defaulting to 100\n")
} else {
  best_nrounds <- max(1, round(median(eval_log)))
}
cat(sprintf("Best nrounds : %d\n", best_nrounds))

# ── Fit final model ───────────────────────────────────────────────────────────
xgb_model <- xgb.train(
  params  = params,
  data    = dtrain,
  nrounds = best_nrounds,
  verbose = 0
)

# ── Predictions ───────────────────────────────────────────────────────────────
pred_xgb_train <- as.numeric(predict(xgb_model, dtrain))
pred_xgb_test  <- as.numeric(predict(xgb_model, dtest))

# ── Inverse transform ─────────────────────────────────────────────────────────
pred_xgb_train_orig <- inv_transform(pred_xgb_train)
pred_xgb_test_orig  <- inv_transform(pred_xgb_test)
actual_train_orig   <- inv_transform(y_train)
actual_test_orig    <- inv_transform(y_test)

# ── Metrics ───────────────────────────────────────────────────────────────────
eval_metrics("XGBoost Train", actual_train_orig, pred_xgb_train_orig)
eval_metrics("XGBoost Test",  actual_test_orig,  pred_xgb_test_orig)

# ── Feature importance ────────────────────────────────────────────────────────
importance <- xgb.importance(model = xgb_model, feature_names = features)
cat("\n── Feature Importance ───────────────────\n")
print(importance)
xgb.plot.importance(importance, top_n = 10, main = "XGBoost Feature Importance")

# ── SHAP analysis ─────────────────────────────────────────────────────────────
shap_vals     <- shap.values(xgb_model = xgb_model, X_train = X_train)
shap_long     <- shap.prep(xgb_model = xgb_model, X_train = X_train)

shap_importance <- shap_vals$mean_shap_score
shap_df <- data.frame(
  feature   = names(shap_importance),
  mean_shap = round(shap_importance, 6)
)
shap_df <- shap_df[order(shap_df$mean_shap, decreasing = TRUE), ]

cat("\n── SHAP Importance ──────────────────────\n")
print(shap_df, row.names = FALSE)

shap.plot.summary.wrap1(xgb_model, X = X_train, top_n = 10)

top_feature    <- as.character(shap_df$feature[1])
second_feature <- as.character(shap_df$feature[2])

shap.plot.dependence(
  data_long     = shap_long,
  x             = top_feature,
  color_feature = second_feature
)

# ── Actual vs predicted plots ─────────────────────────────────────────────────
par(mfrow = c(1, 2))

plot(actual_train_orig, pred_xgb_train_orig,
     main = "XGBoost Train", xlab = "Actual", ylab = "Predicted",
     pch = 19, col = "steelblue")
abline(0, 1, col = "red", lty = 2)

plot(actual_test_orig, pred_xgb_test_orig,
     main = "XGBoost Test", xlab = "Actual", ylab = "Predicted",
     pch = 19, col = "darkorange")
abline(0, 1, col = "red", lty = 2)

