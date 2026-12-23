## =====================================================================
## Question 2: Do the associations between GDP and its factors differ
##             between developed and developing economies?
##
## Run from the repository root:   source("q2_group_differences/q2_analysis.R")
## Needs: readxl.  Everything else is base R.
##
## Sections
##   0. Setup
##   1. Data (20 countries x 2019-2025, n = 140)
##   2. Sanity check against Question 3
##   3. Final model: group x factor interactions, WLS
##   4. Research question: overall F-test and per-factor tests
##   5. Group-specific slopes (Table 1)
##   6. Reliability checks: country bootstrap and wild cluster bootstrap
##   7. AI extension (2025 cross-section)
##   8. Appendix a: model selection (AIC, BIC, MSE, MSPR, VIF)
##   9. Appendix b: diagnostics
## =====================================================================

## ---------------------------------------------------------------------
## 0. Setup
## ---------------------------------------------------------------------
library(readxl)
set.seed(4205)

data_dir  <- "data"                       # path to the repo's data folder
developed <- c("USA", "GBR", "DEU", "FRA", "JPN", "CAN", "ITA", "AUS", "KOR", "SGP")
B_boot    <- 2000                         # country (pairs) bootstrap replicates
B_wild    <- 5000                         # wild cluster bootstrap, overall test
B_wild_f  <- 2000                         # wild cluster bootstrap, per factor

## ---------------------------------------------------------------------
## 1. Data
##    cleaned_withoutAI.csv has 18 countries; Egypt and South Korea are
##    rebuilt from the raw sources (names differ in the WHR file).
## ---------------------------------------------------------------------
d0 <- read.csv(file.path(data_dir, "cleand_dataframe_withoutai", "cleaned_withoutAI.csv"),
               fileEncoding = "UTF-8-sig")
d <- data.frame(
  Year = d0$Year, country = d0$countryiso3code,
  social = d0$Explained.by..Social.support,
  hle_raw = d0$Explained.by..Healthy.life.expectancy,
  freedom = d0$Explained.by..Freedom.to.make.life.choices,
  generosity = d0$Explained.by..Generosity,
  corruption = d0$Explained.by..Perceptions.of.corruption,
  age1564 = d0$age_15_64_pct, age65 = d0$age_65_plus_pct,
  gdp_usd = d0$gdp_usd, population = d0$population)

rd  <- function(f) read.csv(file.path(data_dir, "gdp", f), fileEncoding = "UTF-8-sig")
age <- rd("ageStructure_year.csv"); gdp <- rd("gdp_2011_2025.csv"); pop <- rd("population_year.csv")

whr <- as.data.frame(read_excel(file.path(data_dir, "whr", "WHR26_Data_Figure_2.1.xlsx")))[, 1:13]
# columns: 1 Year, 3 Country name, 8 Social support, 9 HLE, 10 Freedom, 11 Generosity, 12 Corruption
w <- whr[whr[[3]] %in% c("Egypt", "Republic of Korea") & whr[[1]] >= 2019 & whr[[1]] <= 2025, ]
add <- data.frame(Year = as.integer(w[[1]]),
                  country = ifelse(w[[3]] == "Egypt", "EGY", "KOR"),
                  social = w[[8]], hle_raw = w[[9]], freedom = w[[10]],
                  generosity = w[[11]], corruption = w[[12]])
add <- merge(add, age[, c("iso3", "year", "age_15_64_pct", "age_65_plus_pct")],
             by.x = c("country", "Year"), by.y = c("iso3", "year"))
add <- merge(add, gdp[, c("iso3", "year", "gdp_usd")],
             by.x = c("country", "Year"), by.y = c("iso3", "year"))
add <- merge(add, pop[, c("country_code", "year", "population")],
             by.x = c("country", "Year"), by.y = c("country_code", "year"))
add$age1564 <- add$age_15_64_pct; add$age65 <- add$age_65_plus_pct
d <- rbind(d, add[, names(d)])
d <- d[order(d$country, d$Year), ]; rownames(d) <- NULL
stopifnot(nrow(d) == 140, length(unique(d$country)) == 20, !anyNA(d))

## response, predictors (same conventions as Question 3)
d$y <- log(d$gdp_usd / d$population)                         # log GDP per capita
zyear <- function(x) ave(x, d$Year, FUN = function(v) (v - mean(v)) / sd(v))
d$hle_z <- zyear(d$hle_raw)                                  # WHR rescales each edition
d$social_z <- zyear(d$social); d$freedom_z <- zyear(d$freedom)
d$generosity_z <- zyear(d$generosity); d$corruption_z <- zyear(d$corruption)
d$a65   <- d$age65 - mean(d$age65);  d$a65sq <- d$a65^2
d$a1564 <- d$age1564 - mean(d$age1564)
d$dev   <- as.numeric(d$country %in% developed)              # 1 = developed
n <- nrow(d)

F8 <- c("a65", "a65sq", "a1564", "social_z", "hle_z", "freedom_z", "generosity_z", "corruption_z")
f_none <- reformulate(F8, "y")                                               # common slopes, no group
f_red  <- reformulate(c(F8, "dev"), "y")                                     # common slopes + group shift
f_full <- reformulate(c(F8, "dev", paste0("dev:", F8)), "y")                 # final model

## ---------------------------------------------------------------------
## 2. Sanity check: reproduces Question 3 (HLE coef -0.068, F 0.72, p 0.396)
## ---------------------------------------------------------------------
d3 <- d
f3_red  <- y ~ a65 + a65sq + a1564
f3_full <- y ~ a65 + a65sq + a1564 + hle_z
ols3 <- lm(f3_full, d3)
sd3  <- lm(abs(resid(ols3)) ~ a1564 + I(a1564^2), d3)
d3$w <- 1 / fitted(sd3)^2
q3_red <- lm(f3_red, d3, weights = w); q3_full <- lm(f3_full, d3, weights = w)
cat("\n[Sanity check vs Q3]  HLE coef =", round(coef(q3_full)["hle_z"], 4), "\n")
print(anova(q3_red, q3_full))

## ---------------------------------------------------------------------
## 3. Final model
##    Weights: the OLS residual spread differs by group, so |e| is
##    regressed on the group indicator and w = 1 / fitted^2.
## ---------------------------------------------------------------------
ols <- lm(f_full, d)
cat("\nOLS residual SD by group (developing, developed):\n")
print(tapply(resid(ols), d$dev, sd))
vf  <- lm(abs(resid(ols)) ~ dev, d)
d$w <- 1 / fitted(vf)^2

levene <- function(e, g) {                      # Brown-Forsythe / median Levene test
  g <- factor(g); z <- abs(e - ave(e, g, FUN = median))
  anova(lm(z ~ g))[["Pr(>F)"]][1]
}
q4 <- cut(d$age1564, quantile(d$age1564, 0:4 / 4), include.lowest = TRUE, labels = FALSE)

m_none <- lm(f_none, d, weights = w)
m_red  <- lm(f_red,  d, weights = w)
m_full <- lm(f_full, d, weights = w)
cat("\n===== Final model (WLS) =====\n")
print(summary(m_full))

## ---------------------------------------------------------------------
## 4. Research question
##    H0: gamma_1 = ... = gamma_8 = 0   (same slopes; group shift allowed)
## ---------------------------------------------------------------------
cat("\n===== Overall F-test: common slopes + group shift vs. final model =====\n")
ov <- anova(m_red, m_full); print(ov)
cat("SSE(R) =", ov$RSS[1], " SSE(F) =", ov$RSS[2],
    " F(0.95; 8, 122) =", qf(0.95, ov$Df[2], df.residual(m_full)), "\n")

cat("\n===== Level difference (group shift) =====\n")
print(anova(m_none, m_red))
cat("exp(gamma_0) =", exp(coef(m_full)["dev"]), "\n")

## ---------------------------------------------------------------------
## 5. Group-specific slopes and per-factor tests (Table 1)
##    Effects are per +1 SD of the factor. For the 65+ share (quadratic) the
##    effect is the marginal effect at each group's own mean.
## ---------------------------------------------------------------------
cf <- coef(m_full); V <- vcov(m_full)
sd_scale <- c(a65 = sd(d$a65), a1564 = sd(d$a1564))
m0 <- mean(d$a65[d$dev == 0]); m1 <- mean(d$a65[d$dev == 1])   # centred group means

factor_terms <- list(a65 = c("a65", "a65sq"), a1564 = "a1564", social_z = "social_z",
                     hle_z = "hle_z", freedom_z = "freedom_z",
                     generosity_z = "generosity_z", corruption_z = "corruption_z")
factor_label <- c(a65 = "65+ share", a1564 = "15-64 share", social_z = "Social support",
                  hle_z = "Healthy life expectancy", freedom_z = "Freedom of choice",
                  generosity_z = "Generosity", corruption_z = "Low perceived corruption")

make_c <- function(fac) {                        # vectors c with c %*% beta = effect per SD
  c0 <- c1 <- setNames(numeric(length(cf)), names(cf))
  if (fac == "a65") {
    c0["a65"] <- 1; c0["a65sq"] <- 2 * m0
    c1[c("a65", "dev:a65")] <- 1; c1[c("a65sq", "dev:a65sq")] <- 2 * m1
  } else {
    c0[fac] <- 1; c1[c(fac, paste0("dev:", fac))] <- 1
  }
  s <- if (fac %in% names(sd_scale)) sd_scale[[fac]] else 1
  list(c0 = c0 * s, c1 = c1 * s)
}
reduced_f <- function(drop) reformulate(c(F8, "dev", paste0("dev:", setdiff(F8, drop))), "y")

tab1 <- do.call(rbind, lapply(names(factor_terms), function(fac) {
  cc <- make_c(fac)
  a  <- anova(lm(reduced_f(factor_terms[[fac]]), d, weights = w), m_full)
  est <- function(v) sum(v * cf); se <- function(v) sqrt(drop(t(v) %*% V %*% v))
  data.frame(factor = factor_label[fac],
             developing = est(cc$c0), se_developing = se(cc$c0),
             developed  = est(cc$c1), se_developed  = se(cc$c1),
             diff = est(cc$c1 - cc$c0), se_diff = se(cc$c1 - cc$c0),
             F = a$F[2], df1 = a$Df[2], df2 = df.residual(m_full), p = a[["Pr(>F)"]][2])
}))
tab1$holm <- p.adjust(tab1$p, "holm")
cat("\n===== Table 1: group-specific associations (per +1 SD) =====\n")
print(tab1, digits = 3, row.names = FALSE)

## ---------------------------------------------------------------------
## 6. Reliability: the 140 rows are 20 countries (not independent)
## ---------------------------------------------------------------------
## 6a. Share of weighted residual variation that is between countries
rw <- sqrt(d$w) * resid(m_full)
between_share <- 1 - sum(tapply(rw, d$country, function(v) sum((v - mean(v))^2))) / sum((rw - mean(rw))^2)
cat("\nBetween-country share of weighted residual SS:", round(between_share, 3), "\n")

## 6b. Country (pairs) bootstrap, stratified by group
X_full <- model.matrix(f_full, d)
idx <- split(seq_len(n), d$country)
dev_c <- intersect(names(idx), developed); ing_c <- setdiff(names(idx), developed)
cons  <- lapply(names(factor_terms), make_c); names(cons) <- names(factor_terms)
boot  <- matrix(NA_real_, B_boot, length(cons), dimnames = list(NULL, names(cons)))
for (b in seq_len(B_boot)) {
  pick <- c(sample(dev_c, length(dev_c), TRUE), sample(ing_c, length(ing_c), TRUE))
  ii   <- unlist(idx[pick], use.names = FALSE)
  bb   <- lm.wfit(X_full[ii, , drop = FALSE], d$y[ii], d$w[ii])$coefficients
  if (anyNA(bb)) next
  boot[b, ] <- sapply(cons, function(cc) sum((cc$c1 - cc$c0) * bb))
}
tab1$boot_lo <- apply(boot, 2, quantile, 0.025, na.rm = TRUE)
tab1$boot_hi <- apply(boot, 2, quantile, 0.975, na.rm = TRUE)
tab1$boot_sd <- apply(boot, 2, sd, na.rm = TRUE)
tab1$sd_ratio <- tab1$boot_sd / tab1$se_diff           # bootstrap SD / model SE
cat("\nCountry bootstrap (95% CI for developed - developing):\n")
print(tab1[, c("factor", "diff", "se_diff", "boot_sd", "sd_ratio", "boot_lo", "boot_hi")],
      digits = 3, row.names = FALSE)

## 6c. Restricted wild cluster bootstrap of an F-test:
##     fit the null model, multiply its residuals by a random +1/-1 drawn once
##     per country, refit null and full models, recompute F.
cl_id <- as.integer(factor(d$country)); n_cl <- max(cl_id)
rss_w <- function(X, y, w) { fit <- lm.wfit(X, y, w); sum(w * fit$residuals^2) }
wild_cluster_p <- function(f_r, f_f, B) {
  Xr <- model.matrix(f_r, d); Xf <- model.matrix(f_f, d)
  d1 <- ncol(Xf) - ncol(Xr); d2 <- n - ncol(Xf)
  Fstat <- function(y) { rr <- rss_w(Xr, y, d$w); rf <- rss_w(Xf, y, d$w)
                         ((rr - rf) / d1) / (rf / d2) }
  mr <- lm.wfit(Xr, d$y, d$w)
  F_obs <- Fstat(d$y)
  Fs <- replicate(B, { eps <- sample(c(-1, 1), n_cl, TRUE)[cl_id]
                       Fstat(mr$fitted.values + mr$residuals * eps) })
  list(F_obs = F_obs, p = (1 + sum(Fs >= F_obs)) / (1 + B),
       q95 = unname(quantile(Fs, 0.95)), fcrit = qf(0.95, d1, d2))
}
w_all   <- wild_cluster_p(f_red, f_full, B_wild)      # H0: all slope differences are 0
w_level <- wild_cluster_p(f_none, f_red,  B_wild)     # H0: no group shift
tab1$wild_p <- sapply(names(factor_terms), function(fac)
  wild_cluster_p(reduced_f(factor_terms[[fac]]), f_full, B_wild_f)$p)
cat("\nWild cluster bootstrap, overall slope test: p =", w_all$p,
    "| 95% critical value of F* =", round(w_all$q95, 1), "(F table:", round(w_all$fcrit, 2), ")\n")
cat("Wild cluster bootstrap, level difference:  p =", w_level$p, "\n")
cat("Per-factor wild cluster p-values:\n"); print(setNames(tab1$wild_p, tab1$factor))

## ---------------------------------------------------------------------
## 7. AI extension (2025 cross-section, n = 20)
## ---------------------------------------------------------------------
iso <- c("Australia" = "AUS", "Brazil" = "BRA", "Canada" = "CAN", "China" = "CHN",
         "Germany" = "DEU", "France" = "FRA", "United Kingdom" = "GBR", "Indonesia" = "IDN",
         "India" = "IND", "Italy" = "ITA", "Japan" = "JPN", "Kenya" = "KEN", "Mexico" = "MEX",
         "Nigeria" = "NGA", "Singapore" = "SGP", "United States" = "USA", "Vietnam" = "VNM",
         "South Africa" = "ZAF", "Egypt" = "EGY", "South Korea" = "KOR")
ai_raw <- read.csv(file.path(data_dir, "ai", "AI_Diffusion_Q22026_Update.csv"),
                   fileEncoding = "latin1")          # columns: Economy, H1.2025.AI.Diffusion, ...
pct <- function(x) as.numeric(sub("%", "", x))
ai <- data.frame(country = unname(iso[ai_raw$Economy]),
                 ai25 = (pct(ai_raw$H1.2025.AI.Diffusion) + pct(ai_raw$H2.2025.AI.Diffusion)) / 2)
ai <- ai[!is.na(ai$country), ]; stopifnot(nrow(ai) == 20)
ai$ai10 <- ai$ai25 / 10                                  # per 10 percentage points
dai <- merge(d, ai[, c("country", "ai10")], by = "country")

ai_test <- function(yr) {
  s <- dai[dai$Year == yr, ]
  fr <- lm(y ~ a65 + a65sq + a1564 + dev + ai10,           s, weights = w)
  ff <- lm(y ~ a65 + a65sq + a1564 + dev + ai10 + ai10:dev, s, weights = w)
  list(full = ff, test = anova(fr, ff))
}
a25 <- ai_test(2025)
b <- coef(a25$full); Vb <- vcov(a25$full)
cv <- setNames(numeric(length(b)), names(b)); cv[c("ai10", "ai10:dev")] <- 1
cat("\n===== AI extension, 2025 =====\n")
cat("AI slope, developing:", b["ai10"], "(SE", sqrt(Vb["ai10", "ai10"]), ")\n")
cat("AI slope, developed: ", sum(cv * b), "(SE", sqrt(drop(t(cv) %*% Vb %*% cv)), ")\n")
cat("Difference:", b["ai10:dev"], "(SE", sqrt(Vb["ai10:dev", "ai10:dev"]), ")\n")
print(a25$test)
cat("Placebo (2019 GDP on 2025 AI): difference coef, t, p =\n")
print(summary(ai_test(2019)$full)$coefficients["ai10:dev", c(1, 3, 4)])

## ---------------------------------------------------------------------
## 8. Appendix a: model selection (weighted; MSPR = leave-one-country-out)
## ---------------------------------------------------------------------
loco <- function(f, data) {
  sq <- numeric(0)
  for (cc in unique(data$country)) {
    tr <- data[data$country != cc, ]; te <- data[data$country == cc, ]
    m <- lm(f, tr, weights = w)
    sq <- c(sq, te$w * (te$y - predict(m, te))^2)
  }
  mean(sq)
}
f_age  <- reformulate(c(F8, "dev", paste0("dev:", c("a65", "a65sq", "a1564"))), "y")
f_whr  <- reformulate(c(F8, "dev", paste0("dev:", F8[4:8])), "y")
f_year <- reformulate(c(F8, "dev", "factor(Year)", paste0("dev:", F8)), "y")
cands <- list("Common slopes, no group" = f_none, "+ group intercept shift" = f_red,
              "+ group x age terms" = f_age, "+ group x WHR factors" = f_whr,
              "All interactions (final)" = f_full, "Final + year indicators" = f_year)
tab2 <- do.call(rbind, lapply(names(cands), function(nm) {
  m <- lm(cands[[nm]], d, weights = w)
  data.frame(model = nm, p = length(coef(m)), AIC = AIC(m), BIC = BIC(m),
             MSE = deviance(m) / df.residual(m), MSPR = loco(cands[[nm]], d))
}))
cat("\n===== Table 2: candidate models =====\n"); print(tab2, digits = 4, row.names = FALSE)
cat("\nYear indicators (F-test within the interaction model):\n")
print(anova(m_full, lm(f_year, d, weights = w)))
cat("Slope test with year indicators in both models:\n")
print(anova(lm(reformulate(c(F8, "dev", "factor(Year)"), "y"), d, weights = w),
            lm(f_year, d, weights = w)))

vif_manual <- function(X) {                              # X without intercept column
  sapply(seq_len(ncol(X)), function(k) {
    r2 <- summary(lm(X[, k] ~ X[, -k]))$r.squared; 1 / (1 - r2) })
}
v <- vif_manual(X_full[, -1])
cat("\nVIF: ", sum(v > 10), "of", length(v), "above 10; max =", round(max(v)),
    "(", colnames(X_full)[-1][which.max(v)], ")\n")
cat("VIF max without interactions:", round(max(vif_manual(model.matrix(f_red, d)[, -1])), 1), "\n")
cat("cor(dev, 65+ share) =", round(cor(d$dev, d$age65), 2),
    "| cor(HLE_z, 65+ share) =", round(cor(d$hle_z, d$a65), 2), "\n")

## ---------------------------------------------------------------------
## 9. Appendix b: diagnostics
## ---------------------------------------------------------------------
e_w <- sqrt(d$w) * resid(m_full)
cat("\n===== Diagnostics =====\n")
cat("Levene, OLS residuals:  group p =", levene(resid(ols), d$dev),
    "| 15-64 quartiles p =", levene(resid(ols), q4), "\n")
cat("Levene, WLS residuals:  15-64 quartiles p =", levene(e_w, q4),
    "| country p =", levene(e_w, d$country), "\n")
rs <- rstudent(m_full)
cat("Shapiro-Wilk (studentized deleted residuals): p =", shapiro.test(rs)$p.value, "\n")
cat("MSE =", deviance(m_full) / df.residual(m_full), "| MSPR =", tab2$MSPR[5],
    "| MSPR, group shift only =", tab2$MSPR[2], "\n")

p_par <- length(coef(m_full))
cat("Max Cook's D =", max(cooks.distance(m_full)),
    "| cutoff F(0.5; p, n-p) =", qf(0.5, p_par, n - p_par), "\n")
flag <- abs(dffits(m_full)) > 2 * sqrt(p_par / n)
cat("DFFITS flags", sum(flag), "country-years:", paste(sort(unique(d$country[flag])), collapse = ", "), "\n")
refit_F <- function(dd) { a <- anova(lm(f_red, dd, weights = w), lm(f_full, dd, weights = w)); a$F[2] }
cat("Overall F without flagged rows =", refit_F(d[!flag, ]),
    "| without Mexico =", refit_F(d[d$country != "MEX", ]), "\n")

## Optional plots (not needed for the write-up):
## plot(fitted(m_full), rs, col = ifelse(d$dev == 1, "blue", "orange")); abline(h = 0)
## qqnorm(rs); qqline(rs)
## boxplot(rs ~ d$country, las = 2)

## ---------------------------------------------------------------------
## 10. Figures (base R). Saved to q2_group_differences/figures/, which is where
##     q2_section.qmd looks for them (run this script, then render the qmd).
## ---------------------------------------------------------------------
fig_dir <- file.path("q2_group_differences", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"

## Figure 1: developed minus developing, model-based vs country-bootstrap 95% CI
tcrit <- qt(0.975, df.residual(m_full))
ypos  <- rev(seq_len(nrow(tab1)))
xlim  <- range(c(tab1$diff - tcrit * tab1$se_diff, tab1$diff + tcrit * tab1$se_diff,
                 tab1$boot_lo, tab1$boot_hi))
png(file.path(fig_dir, "fig_main.png"), width = 6.6, height = 2.35, units = "in", res = 220)
par(mar = c(3.6, 11, 0.5, 0.8), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)
plot(NA, xlim = xlim, ylim = c(0.5, nrow(tab1) + 0.5), yaxt = "n", bty = "n",
     xlab = "Developed minus developing: change in log GDP per capita per +1 SD of the factor",
     ylab = "")
abline(v = 0, col = "grey40", lwd = 0.8)
axis(2, at = ypos, labels = tab1$factor, tick = TRUE, lwd = 0.6)
segments(tab1$diff - tcrit * tab1$se_diff, ypos + 0.16, tab1$diff + tcrit * tab1$se_diff, ypos + 0.16,
         col = BLUE, lwd = 1.6)
segments(tab1$boot_lo, ypos - 0.16, tab1$boot_hi, ypos - 0.16, col = ORANGE, lwd = 1.6)
points(tab1$diff, ypos + 0.16, pch = 16, col = BLUE)
points(tab1$diff, ypos - 0.16, pch = 16, col = ORANGE)
legend("bottomleft", bty = "n", pch = 16, lty = 1, col = c(BLUE, ORANGE), cex = 0.9,
       legend = c("Model-based 95% CI (rows treated as independent)",
                  "Country-bootstrap 95% CI (countries resampled)"))
dev.off()

## Figure 2: diagnostics (studentized deleted residuals)
col_pt <- ifelse(d$dev == 1, BLUE, ORANGE)
ord <- names(sort(tapply(rs, d$country, mean)))
png(file.path(fig_dir, "fig_diag.png"), width = 6.6, height = 1.9, units = "in", res = 220)
par(mfrow = c(1, 3), mar = c(3.8, 3.2, 1.6, 0.6), mgp = c(1.8, 0.5, 0), cex = 0.6, las = 1)
plot(fitted(m_full), rs, col = col_pt, pch = 16, cex = 0.7, bty = "n",
     xlab = "Fitted", ylab = "Deleted resid.", main = "(a) Residuals vs fitted", adj = 0)
abline(h = 0, col = "grey40")
qq <- qqnorm(rs, plot.it = FALSE)
plot(qq$x, qq$y, col = BLUE, pch = 16, cex = 0.7, bty = "n", xlab = "Normal quantile",
     ylab = "", main = "(b) Normal Q-Q", adj = 0)
abline(0, 1, col = "grey40")
plot(match(d$country, ord), rs, col = col_pt, pch = 16, cex = 0.7, bty = "n", xaxt = "n",
     xlab = "", ylab = "", main = "(c) Residuals by country", adj = 0)
axis(1, at = seq_along(ord), labels = ord, las = 2, cex.axis = 0.6)
abline(h = 0, col = "grey40")
dev.off()
cat("\nFigures written to", fig_dir, "\n")
