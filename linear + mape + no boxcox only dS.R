input_file <- "C:\\Users\\prsin\\Downloads\\brahmaputra_climate_data_2026_2035.csv"
og_df <- read.csv(input_file, stringsAsFactors = FALSE)

n <- nrow(og_df)
month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
years_needed <- ceiling(n / 12) + 1
all_month_days <- rep(month_days, years_needed)
cumulative_days <- c(0, cumsum(all_month_days))[1:n]

og_df$Date <- format(seq.Date(from = as.Date(og_df$Date[1]), by = "month", length.out = n), "%Y-%m-%d")
og_df$days <- cumulative_days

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


# ── Train / test split ────────────────────────────────────────────────────────
train_df <- transformed_og[1:100, ]
test_df  <- transformed_og[101:120, ]

exclude_cols <- c("pr", "Date", "days")
features <- setdiff(names(train_df), exclude_cols)

train_clean <- train_df[, c("pr", features)]
train_clean <- train_clean[, colSums(is.na(train_clean)) == 0]

# ── Fit model ─────────────────────────────────────────────────────────────────
formula_str <- paste("pr ~", paste(setdiff(names(train_clean), "pr"), collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_clean, na.action = na.omit)

# ── Test clean ────────────────────────────────────────────────────────────────
test_clean <- test_df[, names(train_clean)]

# ── Predictions ───────────────────────────────────────────────────────────────
pred_train <- predict(lm_model, newdata = train_clean)
pred_test  <- predict(lm_model, newdata = test_clean)

# ── Inverse scale ─────────────────────────────────────────────────────────────
inv_scale <- function(x) x * scale_params$pr$sd + scale_params$pr$mean

pred_train_orig <- inv_scale(pred_train)
pred_test_orig  <- inv_scale(pred_test)
actual_train    <- inv_scale(train_clean$pr)
actual_test     <- inv_scale(test_clean$pr)

# ── Metrics ───────────────────────────────────────────────────────────────────
rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
mae  <- function(a, p) mean(abs(a - p), na.rm = TRUE)
r2   <- function(a, p) 1 - sum((a - p)^2, na.rm = TRUE) / sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)
mape <- function(a, p) mean(abs((a - p) / a), na.rm = TRUE) * 100

cat("── Train (original scale) ───────────────\n")
cat(sprintf("RMSE : %.2e\n", rmse(actual_train, pred_train_orig)))
cat(sprintf("MAE  : %.2e\n", mae(actual_train,  pred_train_orig)))
cat(sprintf("R2   : %.4f\n", r2(actual_train,   pred_train_orig)))
cat(sprintf("MAPE : %.2f%%\n", mape(actual_train, pred_train_orig)))

cat("── Test (original scale) ────────────────\n")
cat(sprintf("RMSE : %.2e\n", rmse(actual_test, pred_test_orig)))
cat(sprintf("MAE  : %.2e\n", mae(actual_test,  pred_test_orig)))
cat(sprintf("R2   : %.4f\n", r2(actual_test,   pred_test_orig)))
cat(sprintf("MAPE : %.2f%%\n", mape(actual_test, pred_test_orig)))

