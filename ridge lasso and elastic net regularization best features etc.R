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
vars_all <- c("pr", "mrros", "mrso")
transformed_og <- og_df

scale_params <- list()
for (v in vars_all) {
  train_mean <- mean(og_df[1:100, v])
  train_sd   <- sd(og_df[1:100, v])
  transformed_og[[v]] <- (og_df[[v]] - train_mean) / train_sd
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

# ── Storage dynamics ──────────────────────────────────────────────────────────
transformed_og$dS <- c(0, diff(S))

# ── Lag features ─────────────────────────────────────────────────────────────
transformed_og$R_lag1  <- lag1(R)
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

exclude_cols <- c("pr", "Date", "days", "mrso")
features <- setdiff(names(train_df), exclude_cols)

train_clean <- train_df[, c("pr", features)]
test_clean  <- test_df[, c("pr", features)]

X_train <- as.matrix(train_clean[, features])
y_train <- train_clean$pr
X_test  <- as.matrix(test_clean[, features])
y_test  <- test_clean$pr

# ── Fit OLS ───────────────────────────────────────────────────────────────────
formula_str <- paste("pr ~", paste(features, collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_clean, na.action = na.omit)

# ── Inverse transforms ────────────────────────────────────────────────────────
inv_bcPower <- function(y, lambda, shift) {
  if (abs(lambda) <= 1e-6) x <- exp(y) else x <- (y * lambda + 1)^(1 / lambda)
  x - shift
}

pr_idx    <- which(vars_all == "pr")
pr_lambda <- lambda_vec[pr_idx]
pr_shift  <- shift_vals[pr_idx]
pr_mean   <- scale_params[["pr"]]$mean
pr_sd     <- scale_params[["pr"]]$sd

inv_transform <- function(y) {
  inv_bcPower(y, pr_lambda, pr_shift) * pr_sd + pr_mean
}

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

# ── OLS predictions ───────────────────────────────────────────────────────────
pred_train_orig <- inv_transform(predict(lm_model, newdata = train_clean))
pred_test_orig  <- inv_transform(predict(lm_model, newdata = test_clean))
actual_train    <- inv_transform(y_train)
actual_test     <- inv_transform(y_test)

eval_metrics("OLS Train", actual_train, pred_train_orig)
eval_metrics("OLS Test",  actual_test,  pred_test_orig)

# ── Ridge (alpha = 0) ─────────────────────────────────────────────────────────
library(glmnet)
cv_ridge    <- cv.glmnet(X_train, y_train, alpha = 0)
ridge_model <- glmnet(X_train, y_train, alpha = 0, lambda = cv_ridge$lambda.min)

eval_metrics("Ridge Train", actual_train, inv_transform(as.numeric(predict(ridge_model, newx = X_train))))
eval_metrics("Ridge Test",  actual_test,  inv_transform(as.numeric(predict(ridge_model, newx = X_test))))
cat(sprintf("Lambda: %.6f\n", cv_ridge$lambda.min))

# ── Lasso (alpha = 1) ─────────────────────────────────────────────────────────
cv_lasso    <- cv.glmnet(X_train, y_train, alpha = 1)
lasso_model <- glmnet(X_train, y_train, alpha = 1, lambda = cv_lasso$lambda.min)

eval_metrics("Lasso Train", actual_train, inv_transform(as.numeric(predict(lasso_model, newx = X_train))))
eval_metrics("Lasso Test",  actual_test,  inv_transform(as.numeric(predict(lasso_model, newx = X_test))))
cat(sprintf("Lambda: %.6f\n", cv_lasso$lambda.min))

# ── Lasso selected features ───────────────────────────────────────────────────
lasso_coef <- as.data.frame(as.matrix(coef(lasso_model)))
lasso_coef$variable <- rownames(lasso_coef)
lasso_coef <- lasso_coef[lasso_coef$s0 != 0 & rownames(lasso_coef) != "(Intercept)", ]
lasso_coef <- lasso_coef[order(abs(lasso_coef$s0), decreasing = TRUE), ]
names(lasso_coef)[1] <- "coefficient"
cat("\n── Lasso Selected Features ──────────────\n")
print(lasso_coef, row.names = FALSE)

# ── Partial R2 ────────────────────────────────────────────────────────────────
full_r2 <- summary(lm_model)$r.squared

partial_r2 <- lapply(features, function(v) {
  reduced    <- lm(as.formula(paste("pr ~", paste(setdiff(features, v), collapse = " + "))),
                   data = train_clean, na.action = na.omit)
  reduced_r2 <- summary(reduced)$r.squared
  list(partial_r2 = round(full_r2 - reduced_r2, 4),
       r2_without = round(reduced_r2, 4))
})

result <- data.frame(
  variable   = features,
  r2_without = sapply(partial_r2, function(x) x$r2_without),
  partial_r2 = sapply(partial_r2, function(x) x$partial_r2)
)
result <- result[order(result$partial_r2, decreasing = TRUE), ]
cat(sprintf("\nFull model R2 : %.4f\n", full_r2))
print(result, row.names = FALSE)

# ── Elastic Net tuning (alpha and lambda both tuned) ──────────────────────────
alpha_grid <- seq(0.1, 0.9, by = 0.1)

enet_results <- lapply(alpha_grid, function(a) {
  cv_fit <- cv.glmnet(X_train, y_train, alpha = a)
  list(
    alpha      = a,
    lambda     = cv_fit$lambda.min,
    cv_mse     = min(cv_fit$cvm)
  )
})

best_enet <- enet_results[[which.min(sapply(enet_results, function(x) x$cv_mse))]]
cat(sprintf("Best alpha  : %.1f\n", best_enet$alpha))
cat(sprintf("Best lambda : %.6f\n", best_enet$lambda))

enet_model <- glmnet(X_train, y_train, alpha = best_enet$alpha, lambda = best_enet$lambda)

eval_metrics("Elastic Net Train", actual_train, inv_transform(as.numeric(predict(enet_model, newx = X_train))))
eval_metrics("Elastic Net Test",  actual_test,  inv_transform(as.numeric(predict(enet_model, newx = X_test))))

# ── Elastic Net selected features ─────────────────────────────────────────────
enet_coef <- as.data.frame(as.matrix(coef(enet_model)))
enet_coef$variable <- rownames(enet_coef)
enet_coef <- enet_coef[enet_coef$s0 != 0 & rownames(enet_coef) != "(Intercept)", ]
enet_coef <- enet_coef[order(abs(enet_coef$s0), decreasing = TRUE), ]
names(enet_coef)[1] <- "coefficient"
cat("\n── Elastic Net Selected Features ────────\n")
print(enet_coef, row.names = FALSE)