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

vars <- vars[vars != "pr"]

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

P <- transformed_og$pr
R <- transformed_og$mrros
E <- transformed_og$evspsbl
S <- transformed_og$mrso
eps <- 1e-6

roll_sum_fill <- function(x, k) {
  as.numeric(filter(x, rep(1, k), sides = 1))
}

lag1 <- function(x) { c(NA, head(x, length(x) - 1)) }

# ── Storage dynamics ──────────────────────────────────────────────────────────
transformed_og$dS      <- c(NA, diff(S))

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

# ── Threshold ────────────────────────────────────────────────────────────────
transformed_og$runoff_high_flag <- as.integer(R > quantile(R, 0.90, na.rm = TRUE))

# ── Physics proxy ─────────────────────────────────────────────────────────────
transformed_og$dS_minus_flux <- transformed_og$dS - (R + E)

train_df <- transformed_og[1:100, ]

exclude_cols <- c("pr", "Date", "days")
features <- setdiff(names(train_df), exclude_cols)

formula_str <- paste("pr ~", paste(features, collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_df)

coef_table <- as.data.frame(summary(lm_model)$coefficients)
coef_table <- coef_table[order(coef_table[, 4]), ]
print(coef_table)

train_clean <- train_df[, c("pr", features)]
train_clean <- train_clean[, colSums(is.na(train_clean)) == 0]

formula_str <- paste("pr ~", paste(setdiff(names(train_clean), "pr"), collapse = " + "))
lm_model <- lm(as.formula(formula_str), data = train_clean)

# drop aliased coefficients
aliased <- names(which(is.na(coef(lm_model))))
if (length(aliased) > 0) {
  cat("Dropping aliased features:", paste(aliased, collapse = ", "), "\n")
  clean_features <- setdiff(setdiff(names(train_clean), "pr"), aliased)
  formula_str <- paste("pr ~", paste(clean_features, collapse = " + "))
  lm_model <- lm(as.formula(formula_str), data = train_clean)
}

coef_table <- as.data.frame(summary(lm_model)$coefficients)
coef_table <- coef_table[order(coef_table[, 4]), ]
print(coef_table)

vif_vals <- vif(lm_model)
vif_df <- as.data.frame(vif_vals)
vif_df <- vif_df[order(vif_df[, 1], decreasing = TRUE), , drop = FALSE]
print(vif_df)

test_df <- transformed_og[101:120, ]
test_clean <- test_df[, names(train_clean)]

pred_train <- predict(lm_model, newdata = train_clean)
pred_test  <- predict(lm_model, newdata = test_clean)

rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
mae  <- function(a, p) mean(abs(a - p), na.rm = TRUE)
r2   <- function(a, p) 1 - sum((a - p)^2, na.rm = TRUE) / sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)

cat("── Train ────────────────────────────────\n")
cat(sprintf("RMSE : %.4f\n", rmse(train_clean$pr, pred_train)))
cat(sprintf("MAE  : %.4f\n", mae(train_clean$pr,  pred_train)))
cat(sprintf("R2   : %.4f\n", r2(train_clean$pr,   pred_train)))

cat("── Test ─────────────────────────────────\n")
cat(sprintf("RMSE : %.4f\n", rmse(test_clean$pr, pred_test)))
cat(sprintf("MAE  : %.4f\n", mae(test_clean$pr,  pred_test)))
cat(sprintf("R2   : %.4f\n", r2(test_clean$pr,   pred_test)))

plot(pred_test, test_clean$pr - pred_test)

#the problem that test split is better is favourable splittage paired with physics leakage
