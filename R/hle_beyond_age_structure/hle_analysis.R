# Research Question 3: 
# do healthy life expectancy (HLE) and AI adoption
# explain GDP beyond age structure? 

# ---- data: 20 countries x 7 years (2019-2025) ----
d <- read.csv("../../data/cleand_dataframe_withoutai/cleaned_withoutAI.csv")
keep <- c("Year", "countryiso3code", "Explained.by..Healthy.life.expectancy",
          "age_15_64_pct", "age_65_plus_pct", "gdp_usd", "population")

# the team merge drops Egypt and South Korea because WHR names them "Egypt"
# and "Republic of Korea"; rebuild their rows from the same sources
rd <- function(f) read.csv(file.path("../../data/gdp", f),
                           fileEncoding = "UTF-8-BOM")
whr <- readxl::read_excel("../../data/whr/WHR26_Data_Figure_2.1.xlsx")
whr <- whr[whr$`Country name` %in% c("Egypt", "Republic of Korea") &
             whr$Year %in% 2019:2025, ]
add <- data.frame(
  Year = whr$Year,
  countryiso3code = ifelse(whr$`Country name` == "Egypt", "EGY", "KOR"),
  Explained.by..Healthy.life.expectancy =
    whr$`Explained by: Healthy life expectancy`)
add <- merge(add, rd("ageStructure_year.csv"),
             by.x = c("countryiso3code", "Year"), by.y = c("iso3", "year"))
add <- merge(add, rd("gdp_2011_2025.csv"),
             by.x = c("countryiso3code", "Year"), by.y = c("iso3", "year"))
add <- merge(add, rd("population_year.csv"),
             by.x = c("countryiso3code", "Year"),
             by.y = c("country_code", "year"))
d <- rbind(d[, keep], add[, keep])
d <- d[order(d$countryiso3code, d$Year), ]
rownames(d) <- NULL

d$country   <- d$countryiso3code
d$gdppc     <- d$gdp_usd / d$population
d$log_gdppc <- log(d$gdppc)
d$hle_raw   <- d$Explained.by..Healthy.life.expectancy
d$age65     <- d$age_65_plus_pct
d$age1564   <- d$age_15_64_pct
d$year      <- factor(d$Year)

# WHR rescales HLE every edition, so standardise it within each year
d$hle_z <- ave(d$hle_raw, d$Year, FUN = function(x) (x - mean(x)) / sd(x))

# centre the age shares before squaring (reduces collinearity)
d$age65plus_c <- d$age65 - mean(d$age65)
d$age15to64_c <- d$age1564 - mean(d$age1564)

# AI user share starts in H1 2025; use the 2025 average, per 10 points
ai_raw <- read.csv("../../data/ai/AI_Diffusion_Q22026_Update.csv",
                   check.names = FALSE)
iso <- c(Australia = "AUS", Brazil = "BRA", Canada = "CAN", China = "CHN",
         Germany = "DEU", France = "FRA", "United Kingdom" = "GBR",
         Indonesia = "IDN", India = "IND", Italy = "ITA", Japan = "JPN",
         Kenya = "KEN", Mexico = "MEX", Nigeria = "NGA", Singapore = "SGP",
         "United States" = "USA", Vietnam = "VNM", "South Africa" = "ZAF",
         Egypt = "EGY", "South Korea" = "KOR")
ai_raw <- ai_raw[ai_raw$Economy %in% names(iso), ]
pct <- function(x) as.numeric(sub("%", "", x))
ai <- data.frame(country = unname(iso[ai_raw$Economy]),
                 ai25 = (pct(ai_raw[["H1 2025 AI Diffusion"]]) +
                         pct(ai_raw[["H2 2025 AI Diffusion"]])) / 2)
ai$ai10 <- ai$ai25 / 10

n   <- nrow(d)
ids <- unique(d$country)

# ---- models ----
f_red  <- log_gdppc ~ age65plus_c + I(age65plus_c^2) + age15to64_c
f_full <- update(f_red, . ~ . + hle_z)

# ---- constant variance (notes 5.3, 5.7) ----
# Levene's test: one-way ANOVA of |e - group median|
lev <- function(e, g) {
  g <- factor(g)
  a <- anova(lm(abs(e - ave(e, g, FUN = median)) ~ g))
  c(F = a$F[1], df1 = a$Df[1], df2 = a$Df[2], p = a$`Pr(>F)`[1])
}
q4 <- function(x) cut(x, quantile(x, 0:4 / 4), include.lowest = TRUE)
half <- function(x) x > median(x)
ols   <- lm(f_full, d)
e_ols <- resid(ols)
sd_q1564 <- tapply(e_ols, q4(d$age1564), sd)
lev_ols <- rbind(fitted = lev(e_ols, half(fitted(ols))),
                 age1564 = lev(e_ols, q4(d$age1564)),
                 country = lev(e_ols, d$country))

# |e| grows with the 15-64 share: s.hat from |e| on that share and its
# square, weights w = 1 / s.hat^2
sd_fun <- lm(abs(e_ols) ~ age15to64_c + I(age15to64_c^2), d)
d$w <- 1 / predict(sd_fun)^2
w_ratio <- max(d$w) / min(d$w)

red <- lm(f_red, d, weights = w)
fit <- eval(bquote(lm(.(f_full), data = d, weights = w)))
p   <- length(coef(fit))
e_w <- resid(fit) * sqrt(d$w)
lev_wls <- rbind(fitted = lev(e_w, half(fitted(fit))),
                 age1564 = lev(e_w, q4(d$age1564)),
                 country = lev(e_w, d$country))

# another variance function: |e| on the 15-64 share and the fitted values
s_alt <- predict(lm(abs(e_ols) ~ age15to64_c + fitted(ols), d))
s_alt_b <- coef(summary(lm(f_full, transform(d, wt = 1 / s_alt^2),
                           weights = wt)))["hle_z", ]

mse <- function(m) deviance(m) / df.residual(m)

# leave-one-country-out MSPR (weighted squared prediction errors)
loco <- function(f, data = d) {
  sq <- c()
  for (cc in ids) {
    tr <- data[data$country != cc, ]
    te <- data[data$country == cc, ]
    te$year <- factor(te$Year, levels = levels(data$year))
    y <- model.response(model.frame(f, te))
    sq <- c(sq, te$w * (y - predict(lm(f, tr, weights = w), te))^2)
  }
  mean(sq)
}

# ---- general linear F-test for HLE ----
ft  <- anova(red, fit)
F_h <- ft$F[2]
p_h <- ft$`Pr(>F)`[2]
ssr_h   <- ft$`Sum of Sq`[2]
sse_red <- ft$RSS[1]
b_h  <- coef(fit)["hle_z"]
ci_h <- confint(fit)["hle_z", ]

# HLE coefficient alone (multicollinearity)
m_alone <- lm(log_gdppc ~ hle_z, d, weights = w)
b_alone <- coef(m_alone)["hle_z"]
shrink  <- 1 - b_h / b_alone

# ---- multicollinearity ----
cor_x <- cor(cbind(d$age65, d$age65plus_c^2, d$age1564, d$hle_z,
                   d$log_gdppc))
ss_hle_first <- anova(lm(update(f_red, . ~ hle_z + .), d, weights = w))
ss_age_first <- anova(fit)
vif_of <- function(m) {
  X <- model.matrix(m)[, -1]
  sapply(seq_len(ncol(X)), function(k)
    1 / (1 - summary(lm(X[, k] ~ X[, -k]))$r.squared))
}
vif_c   <- vif_of(fit)
vif_raw <- vif_of(lm(log_gdppc ~ age65 + I(age65^2) + age1564 + hle_z, d))
r2_hle  <- summary(lm(update(f_red, hle_z ~ .), d))$r.squared

# ---- robustness ----
fit_nosgp <- lm(f_full, d[d$country != "SGP", ], weights = w)
s_nosgp <- coef(summary(fit_nosgp))["hle_z", ]

# bootstrap that resamples whole countries
set.seed(4205)
B <- 2000
boot_b <- replicate(B, {
  s  <- sample(ids, replace = TRUE)
  bd <- do.call(rbind, lapply(s, function(cc) d[d$country == cc, ]))
  coef(lm(f_full, bd, weights = w))["hle_z"]
})
boot_ci <- quantile(boot_b, c(0.025, 0.975))

# one row per country (country means), weight 1 / mean(s.hat^2)
cm <- aggregate(cbind(log_gdppc, age65plus_c, age15to64_c, hle_z,
                      v = 1 / w) ~ country, d, mean)
s_means <- coef(summary(lm(f_full, cm, weights = 1 / v)))["hle_z", ]

mspr_red  <- loco(f_red)
mspr_full <- loco(f_full)

# ---- model selection ----
bc <- MASS::boxcox(update(f_full, gdppc ~ .), data = d,
             lambda = seq(-1, 1, 0.01), plotit = FALSE)
lam    <- bc$x[which.max(bc$y)]
lam_ci <- range(bc$x[bc$y > max(bc$y) - qchisq(0.95, 1) / 2])
vertex <- mean(d$age65) -
  coef(fit)["age65plus_c"] / (2 * coef(fit)["I(age65plus_c^2)"])

# degree of the age65+ polynomial: Type I sums of squares
deg_t1 <- anova(lm(log_gdppc ~ age65plus_c + I(age65plus_c^2) +
                     I(age65plus_c^3), d, weights = w))

# the chosen model without the 15-64 share
f_no1564  <- log_gdppc ~ age65plus_c + I(age65plus_c^2)
mspr_no1564 <- loco(f_no1564)
ft_no1564 <- anova(lm(f_no1564, d, weights = w),
                   lm(update(f_no1564, . ~ . + hle_z), d, weights = w))

# year as 6 indicator variables
ft_year <- anova(fit, lm(update(f_full, . ~ . + year), d, weights = w))

# ---- diagnostics (weighted residuals) ----
e_fit <- e_w
# share of the residual sum of squares between countries (SSB / SST)
between_share <- summary(lm(e_fit ~ country, d))$r.squared
# countries whose seven residuals all have the same sign
n_same <- sum(tapply(e_fit > 0, d$country, function(x) all(x) | !any(x)))
sw       <- shapiro.test(rstudent(fit))
sw_nosgp <- shapiro.test(rstudent(fit_nosgp))
# mean residual of each country under the age-only model
e_ctry <- sort(tapply(resid(red), d$country, mean), decreasing = TRUE)
sgp_65 <- mean(d$age65[d$country == "SGP"])
# 65+ share of the other countries with GDP per capita above $30,000
rich <- tapply(d$gdppc, d$country, mean) > 30000 & ids != "SGP"
a65_rich <- range(tapply(d$age65, d$country, mean)[rich])

# influence cutoffs (n >= 30)
cut_h      <- 2 * p / n
cut_dffits <- 2 * sqrt(p / n)
cut_cook   <- qf(0.5, p, n - p)
cut_dfb    <- 2 / sqrt(n)
fl_h   <- hatvalues(fit) > cut_h
fl_dff <- abs(dffits(fit)) > cut_dffits
fl_ck  <- cooks.distance(fit) > cut_cook
fl_dfb <- abs(dfbetas(fit)[, "hle_z"]) > cut_dfb
fl_any <- fl_dff | fl_dfb
s_noinf <- coef(summary(lm(f_full, d[!fl_any, ], weights = w)))["hle_z", ]

drop1 <- do.call(rbind, lapply(ids, function(cc) {
  m  <- lm(f_full, d[d$country != cc, ], weights = w)
  ci <- confint(m)["hle_z", ]
  data.frame(country = cc, b = coef(m)["hle_z"], lo = ci[1], hi = ci[2],
             t = coef(summary(m))["hle_z", 3],
             p = coef(summary(m))["hle_z", 4])
}))

# ---- AI extension: 2025 cross-section ----
c25 <- merge(d[d$Year == 2025, ], ai, by = "country")
f_ai_h <- f_full
f_ai_a <- update(f_red, . ~ . + ai10)
f_ai   <- update(f_full, . ~ . + ai10)
m25_age <- lm(f_red, c25, weights = w)
m25_h   <- lm(f_ai_h, c25, weights = w)
m25_a   <- lm(f_ai_a, c25, weights = w)
fit_ai  <- eval(bquote(lm(.(f_ai), data = c25, weights = w)))
n25  <- nrow(c25)
p_ai <- length(coef(fit_ai))

gl <- function(r, f) {
  a <- anova(r, f)
  c(F = a$F[2], df2 = a$Res.Df[2], p = a$`Pr(>F)`[2])
}
t_ai_age <- gl(m25_age, m25_a)
t_ai     <- gl(m25_h, fit_ai)
t_h25    <- gl(m25_age, m25_h)
t_h_ai   <- gl(m25_a, fit_ai)
b_ai     <- coef(fit_ai)["ai10"]

s_ai_nosgp <- coef(summary(lm(f_ai, c25[c25$country != "SGP", ],
                              weights = w)))["ai10", ]
s_ai_age   <- coef(summary(m25_a))["ai10", ]
s_h25_ai   <- coef(summary(fit_ai))["hle_z", ]
cook_ai     <- setNames(cooks.distance(fit_ai), c25$country)
# added-variable plot for AI, given age structure and HLE
avp <- data.frame(country = c25$country, ey = resid(m25_h),
                  ex = resid(lm(update(f_ai_h, ai10 ~ .), c25,
                                weights = w)))
cut_cook_ai <- qf(0.5, p_ai, n25 - p_ai)

# 2025 AI shares against GDP in each year 2019-2025 (pre-AI check)
plc <- do.call(rbind, lapply(2019:2025, function(yr) {
  cy <- merge(d[d$Year == yr, ], ai, by = "country")
  m  <- lm(f_ai, cy, weights = w)
  ci <- confint(m)["ai10", ]
  data.frame(year = yr, b = coef(m)["ai10"], lo = ci[1], hi = ci[2],
             t = coef(summary(m))["ai10", 3],
             p = anova(lm(f_ai_h, cy, weights = w), m)$`Pr(>F)`[2])
}))
plc19 <- plc[plc$year == 2019, ]

# real GDP per capita (constant 2015 USD)
rg  <- read.csv("../../data/gdp/WB_GDP_constant2015USD.csv")
pop <- read.csv("../../data/gdp/population_year.csv")
rg  <- merge(rg, pop, by.x = c("ISO3", "Year"),
             by.y = c("country_code", "year"))
rg$lrpc <- log(rg$GDP_const2015_USD / rg$population)

pd <- merge(d, rg[, c("ISO3", "Year", "lrpc")],
            by.x = c("country", "Year"), by.y = c("ISO3", "Year"))

# HLE with log real GDP per capita as the response
f_real <- update(f_full, lrpc ~ .)
s_real <- coef(summary(lm(f_real, pd, weights = w)))["hle_z", ]
s_real_nosgp <- coef(summary(lm(f_real, pd[pd$country != "SGP", ],
                                weights = w)))["hle_z", ]

# leave-one-out over the countries
loo25 <- function(f) sapply(seq_len(n25), function(i)
  c25$w[i] * (c25$log_gdppc[i] -
                predict(lm(f, c25[-i, ], weights = w), c25[i, ]))^2)
sq_h  <- loo25(f_ai_h)
sq_ai <- loo25(f_ai)
