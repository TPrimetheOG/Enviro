library(terra)
library(sf)
library(dplyr)
library(ggplot2)
library(corrplot)
library(ppcor)
library(ggplot2)
library(reshape2)
library(tidyr)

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
# ── Use og_df as base (original unscaled values) ──────────────────────────────
data_num <- transformed_og[, c("pr", "mrros", "mrso", "evspsbl", "dS")]

# ── Time sequence ─────────────────────────────────────────────────────────────
data_num$time <- seq(as.Date("2026-01-01"), by = "month", length.out = nrow(data_num))

# ── Pearson and Spearman correlation ─────────────────────────────────────────
pearson_cor  <- cor(data_num[, c("pr","mrros","mrso","evspsbl")], method = "pearson")
spearman_cor <- cor(data_num[, c("pr","mrros","mrso","evspsbl")], method = "spearman")

p1 <- melt(pearson_cor);  p1$type <- "Pearson"
p2 <- melt(spearman_cor); p2$type <- "Spearman"
cor_data <- rbind(p1, p2)

ggplot(cor_data, aes(Var1, Var2, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 2)), size = 4) +
  facet_wrap(~type, ncol = 2) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato",
                       midpoint = 0, limits = c(-1, 1), name = "r") +
  labs(title = "Correlation Matrix — Brahmaputra Basin (SSP126)", x = "", y = "") +
  theme_minimal() +
  theme(plot.title   = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.text.x  = element_text(angle = 45, hjust = 1),
        strip.text   = element_text(size = 12, face = "bold"),
        panel.grid   = element_blank())

# ── Basin averaged time series ────────────────────────────────────────────────
data_long <- data_num %>%
  pivot_longer(cols = c(pr, mrso, mrros, evspsbl),
               names_to  = "variable",
               values_to = "value")

data_long$variable <- factor(data_long$variable,
                             levels = c("pr", "mrso", "mrros", "evspsbl"),
                             labels = c("Precipitation (kg/m²/s)",
                                        "Soil Moisture (kg/m²)",
                                        "Surface Runoff (kg/m²/s)",
                                        "Evapotranspiration (kg/m²/s)"))

ggplot(data_long, aes(x = time, y = value)) +
  geom_line(aes(color = variable), size = 0.8, show.legend = FALSE) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") +
  labs(title = "Basin-Averaged Time Series — Brahmaputra (SSP126, 2026–2035)",
       x = "Time", y = "Value") +
  theme_minimal() +
  theme(strip.text   = element_text(size = 11, face = "bold"),
        plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.text    = element_text(size = 9),
        axis.title   = element_text(size = 11))

# ── Partial correlations ──────────────────────────────────────────────────────
get_pcor <- function(x, y, z, name) {
  test <- pcor.test(data_num[[x]], data_num[[y]], data_num[[z]])
  data.frame(pair = name, r = test$estimate, p_value = test$p.value)
}

results <- rbind(
  get_pcor("pr",    "mrros",   "mrso",    "pr ~ mrros | mrso"),
  get_pcor("pr",    "evspsbl", "mrso",    "pr ~ evspsbl | mrso"),
  get_pcor("pr",    "mrso",    "mrros",   "pr ~ mrso | mrros"),
  get_pcor("mrso",  "evspsbl", "pr",      "mrso ~ evspsbl | pr"),
  get_pcor("mrso",  "mrros",   "evspsbl", "mrso ~ mrros | evspsbl"),
  get_pcor("mrros", "evspsbl", "pr",      "mrros ~ evspsbl | pr")
)

results$label  <- round(results$r, 4)
results$signif <- ifelse(results$p_value < 0.05, "*", "")
results$text   <- paste0(results$label, results$signif)

print(results)

ggplot(results, aes(x = r, y = reorder(pair, r), fill = r > 0)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = text),
            hjust = ifelse(results$r > 0, -0.2, 1.2)) +
  scale_fill_manual(values = c("TRUE" = "#E07A5F", "FALSE" = "#6D87B5")) +
  labs(title    = "Partial Correlations — Brahmaputra Basin",
       subtitle = "* = significant at p < 0.05",
       x = "Partial Correlation (r)", y = "Variable Pair") +
  xlim(min(results$r) - 0.2, max(results$r) + 0.2) +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

# ── Granger causality ─────────────────────────────────────────────────────────
library(lmtest)

granger_results <- data.frame(
  pair    = character(),
  f_stat  = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

pairs <- list(
  c("mrros",   "pr"),
  c("evspsbl", "pr"),
  c("mrso",    "pr"),
  c("pr",      "mrros"),
  c("pr",      "evspsbl"),
  c("pr",      "mrso")
)

for (p in pairs) {
  for (lag in 1:3) {
    test <- tryCatch(
      grangertest(data_num[[p[1]]], data_num[[p[2]]], order = lag),
      error = function(e) NULL
    )
    if (!is.null(test)) {
      granger_results <- rbind(granger_results, data.frame(
        pair    = paste0(p[1], " -> ", p[2], " (lag", lag, ")"),
        f_stat  = round(test$F[2], 4),
        p_value = round(test$`Pr(>F)`[2], 4)
      ))
    }
  }
}

granger_results$significant <- ifelse(granger_results$p_value < 0.05, "Yes", "No")
cat("\n── Granger Causality ────────────────────\n")
print(granger_results, row.names = FALSE)

ggplot(granger_results, aes(x = f_stat, y = reorder(pair, f_stat),
                            fill = significant)) +
  geom_bar(stat = "identity") +
  geom_vline(xintercept = 3, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("Yes" = "#E07A5F", "No" = "#6D87B5")) +
  labs(title = "Granger Causality — Brahmaputra Basin",
       subtitle = "Dashed line = F-stat threshold ~3",
       x = "F-statistic", y = "Causal Pair") +
  theme_minimal() +
  theme(plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))




