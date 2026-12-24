'''
**Question 1: Which factors are associated with GDP, and which matter most?**
  
  **Data Collection and Cleaning**
  
  Before beginning the linear model fitting, we first conduct data collection and cleaning (data clean). We obtain World Happiness Report (WHR) related data, AI diffusion data(shows how widely AI is used), national population structure and population count data, and total GDP data from the World Bank and the official WHR report website. In this study, we use several indicators from the World Happiness Report (WHR), including Social Support and Healthy Life Expectancy. Since social support encompasses many aspects and forms, we use the WHR's composite score data for this variable in the subsequent linear model fitting.

After acquiring the data, we clean it in R by removing missing values (NA), selecting rows for the years 2019 to 2025, and retaining valid columns (such as country abbreviation, year, GDP, etc.). We then use a left join to merge all datasets. The GDP data is transformed into GDP percapita then tranfromed to log GDP. Since the AI data available to us consists only of 2025 statistics, we split the data into two groups: one without AI data (df_WNAI_data_clean, covering 2019 to 2025) and one with AI data (df_WAI_data_clean, covering only 2025).
'''
library(dplyr)
setwd("C:/Users/SUNCHENGYU/Desktop/5205/final project/multi_linear_model_selection")
df_WNAI_data <- read.csv("cleaned_withoutAI.csv")
country_list <- unique(df_WNAI_data$countryiso3code)
#we need to consider the gdt per capital:
gdp_value <- df_WNAI_data["gdp_usd"]/df_WNAI_data["population"]
#we don't need Year and countryiso3code
#unique(df_WNAI_data$countryiso3code)
df_WNAI_data_clean <- df_WNAI_data %>% select(-c("Year","countryiso3code","gdp_usd"))
#gdp_value is gdp per capital
df_WNAI_data_clean["gdp_value"] <- log(gdp_value)

'''
**Correlation Check**
  
  To identify potential multicollinearity among explanatory variables, we examine pairwise correlations. When two variables exhibit a high absolute correlation (|r| > 0.7), we consider retaining the variable with greater substantive relevance.
'''
# step one, correlation check to prevent overfitting
#install.packages("tidyr")
library(tidyr)

# get all feature without target gdp_value
feature_cols <- setdiff(names(df_WNAI_data_clean), "gdp_value")

# get feature df to check correlation
feat_df <- df_WNAI_data_clean[, feature_cols]

cor_mat <- cor(feat_df, use = "pairwise.complete.obs")
# find cor > 0.7 pairs
# high_cor <- abs(cor_mat) > 0.7 (this one for checking data manually, the following code is better option by AI)
high_cor <- as.data.frame(as.table(cor_mat)) %>%
  rename(feature1 = Var1, feature2 = Var2, cor = Freq) %>%
  filter(feature1 != feature2) %>%
  mutate(feature1 = as.character(feature1),
         feature2 = as.character(feature2)) %>%
  filter(as.character(feature1) < as.character(feature2)) %>%  # 
  filter(abs(cor) > 0.7) %>%
  arrange(desc(abs(cor)))

knitr::kable(
  high_cor[, c("feature1", "feature2", "cor")],
  digits = 3,
  row.names = FALSE,
  col.names = c("Feature 1", "Feature 2", "Correlation")
)

# here we see the age_0_14_pct is highly correlated with age_65_plus_pct and Healthy.life.expectancy
# we will drop age_0_14_pct
drop_cols <- c("age_0_14_pct","age_65_plus_pct")
df_WNAI_data_corchecked <- df_WNAI_data_clean %>% select(-all_of(drop_cols))
'''
So we will remove age_0_14_pct and age_65_plus which is the age structure data about 0-14 and 65+ years old percentage in a country.

**Model fitting and parameter selection**
  
  **Model without AI_diffusion data**
  
  We will check the full model, and see whether there are any insignificant variable. set significant level 0.05, any variable's p-value larger then 0.05 are likely insignificant, but we will not drop these variables.
'''

full <- lm(gdp_value~., data = df_WNAI_data_corchecked)
sumfull <- summary(full)
#sumfull$coefficients


#We fit linear models to the possible combinations of these variables and record each model's parameters, adjusted R-squared, AIC, and BIC. All candidate models are fitted to the same response variable (GDP per capita) and the same sample so that the criteria are comparable. We rank models by adjusted R-squared as a screening step, retain the top one model. We will check AIC and BIC, while adjusted R-squared retains the highest priority.

# steo two all model check

model_data <- df_WNAI_data_corchecked %>%
  select(gdp_value, everything())

feature_cols2 <- setdiff(names(model_data), "gdp_value")
p <- length(feature_cols2)
#cat("Feature number:", p, " total model count:", 2^p - 1, "\n")

# get all combinations
all_combos <- unlist(
  lapply(1:p, function(k) combn(feature_cols2, k, simplify = FALSE)),
  recursive = FALSE
)

# fit all lm and get adj R2
fit_one <- function(vars, data, target = "gdp_value") {
  f <- as.formula(paste(target, "~", paste(vars, collapse = " + ")))
  m <- lm(f, data = data)
  data.frame(
    n_features = length(vars),
    adj_r2     = summary(m)$adj.r.squared,
    AIC        = AIC(m),
    BIC        = BIC(m),
    formula    = paste(vars, collapse = " + "),
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, lapply(all_combos, fit_one, data = model_data))

# order by adj R2 take top1
top1_info <- results %>%
  arrange(desc(adj_r2)) %>%
  slice_head(n = 1)

#top1_info
print("top1 model has: n_features = 6, adj_r2 = 0.7925285	, AIC = 258.9027	, BIC = 282.4358")

# get model1
make_model <- function(which_str, data, target = "gdp_value") {
  f <- as.formula(paste(target, "~", which_str))
  lm(f, data = data)
}

model1 <- make_model(top1_info$formula[1], model_data)

#It is clear that model1 is the best model. The following is the coefficients for all parameters.

sum1 <- summary(model1)
coef_tab <- as.data.frame(sum1$coefficients)
coef_tab$Term <- rownames(coef_tab)
knitr::kable(coef_tab[, c("Term", "Pr(>|t|)")], digits = 4, row.names = FALSE)
'''
In this model, we can see the most significant variable is Perceptions.of.corruption. The second is Social.support. Then we will use Standardized Coefficients to check which variable matter the most. By following formula, we can check how much the variable matters, higher the coefficient means more the variable matters.
$$
  \beta_j^* = \hat{\beta}_j \frac{SD(X_j)}{SD(Y)}
$$
'''  

# Standardize Y and all X variables
standardized_data <- as.data.frame(
  scale(model_data)
)

# Fit standardized regression model
standardized_model <- lm(
  gdp_value ~ .,
  data = standardized_data
)

# Display standardized coefficients
sum2<-summary(standardized_model)
coef_tab <- as.data.frame(sum2$coefficients)
coef_tab$Term <- rownames(coef_tab)
knitr::kable(coef_tab[, c("Term", "Estimate")], digits = 4, row.names = FALSE)

#We can clearly see that Perceptions.of.corruption has the highest coefficient, which means this variable matter the most


par(mfrow = c(1, 2))
qqnorm(residuals(model1))
qqline(residuals(model1), col = "red")
plot(fitted(model1), resid(model1),
     xlab = "Fitted values",
     ylab = "Residuals",
     main = "Residuals vs Fitted")
abline(h = 0, lty = 2, col = "grey50")

'''
**Residual Diagnostics**
  
  The Normal Q-Q plot shows that the residuals deviate from the reference line in both tails. This suggests that the residuals may not follow a normal distribution perfectly.

Furthermore, the Residuals vs Fitted plot shows point gathered in mid line, although in the may not be perfectly random.

**Model with AI diffusion data**
  
  We will now run the same process to the Data with AI_diffusion data. Again, we can not comparing previous model with the model below, because these two models has different sample size. We develop this model which contains AI diffusion data to see how significant AI_diffusion is in 2025 compare to other variables.
'''
#now we develop the model with AI data
AI_data <- read.csv("AI_Diffusion_Q22026_Update.csv")
iso_map <- c(
  "Australia"        = "AUS",
  "Brazil"           = "BRA",
  "Canada"           = "CAN",
  "China"            = "CHN",
  "Egypt, Arab Rep." = "EGY",
  "France"           = "FRA",
  "Germany"          = "DEU",
  "India"            = "IND",
  "Indonesia"        = "IDN",
  "Italy"            = "ITA",
  "Japan"            = "JPN",
  "Kenya"            = "KEN",
  "Korea, Rep."      = "KOR",
  "Mexico"           = "MEX",
  "Nigeria"          = "NGA",
  "Singapore"        = "SGP",
  "South Africa"     = "ZAF",
  "United Kingdom"   = "GBR",
  "United States"    = "USA",
  "Viet Nam"         = "VNM"
)

AI_data$Economy <- unname(iso_map[AI_data$Economy])
AI_data <- AI_data[AI_data$Economy %in% country_list, ]
#we just need data of 2025
AI_data <- AI_data %>% select(-c("Q1.2026.AI.Diffusion","Q2.2026.AI.Diffusion"))
AI_data$H1.2025.AI.Diffusion <- as.numeric(gsub("%", "", AI_data$H1.2025.AI.Diffusion))/100
AI_data$H2.2025.AI.Diffusion <- as.numeric(gsub("%", "", AI_data$H2.2025.AI.Diffusion))/100



df_WNAI_data2025 <- df_WNAI_data %>%
  filter(Year == 2025) %>%
  mutate(
    gdp_value = log(gdp_usd / population)
  )

df_WNAI_data_clean1 <- df_WNAI_data2025 %>%
  left_join(AI_data, by = c("countryiso3code" = "Economy")) %>%
  select(-Year, -countryiso3code, -gdp_usd)
df_WAI_data_clean <- df_WNAI_data_clean1[-11,]


#We will check the correlation for the dataframe which contains AI data, following parameters are highly correlated. Notice the list looks different from the list we found. Because this data only covers 2025 data. And we checked full model, most variables are insignificant, so we will temporary keep these variables, only drop the highly correlated variables.

# step one, correlation check to prevent overfitting

# get all feature without target gdp_value
feature_cols <- setdiff(names(df_WAI_data_clean), "gdp_value")

# get feature df to check correlation
feat_df <- df_WAI_data_clean[, feature_cols]

cor_mat <- cor(feat_df, use = "pairwise.complete.obs")
# find cor > 0.7 pairs
# high_cor <- abs(cor_mat) > 0.75 (this one for checking data manually, the following code is better option by AI)
# here we use 75% due to too many variables are correlated, delete too many cols making the model too simple
high_cor <- as.data.frame(as.table(cor_mat)) %>%
  rename(feature1 = Var1, feature2 = Var2, cor = Freq) %>%
  filter(feature1 != feature2) %>%
  mutate(feature1 = as.character(feature1),
         feature2 = as.character(feature2)) %>%
  filter(as.character(feature1) < as.character(feature2)) %>%  # 
  filter(abs(cor) > 0.7) %>%
  arrange(desc(abs(cor)))

knitr::kable(
  high_cor[, c("feature1", "feature2", "cor")],
  digits = 3,
  row.names = FALSE,
  col.names = c("Feature 1", "Feature 2", "Correlation")
)

# we will drop following
drop_cols <- c("Explained.by..Perceptions.of.corruption","age_65_plus_pct","H2.2025.AI.Diffusion","age_0_14_pct","population")
df_WAI_data_corchecked <- df_WAI_data_clean %>% select(-all_of(drop_cols))

#We will drop this list: "Explained.by..Perceptions.of.corruption","age_65_plus_pct","H2.2025.AI.Diffusion","age_0_14_pct","population" due to high correlation.

# step two all model check

model_data <- df_WAI_data_corchecked %>%
  select(gdp_value, everything())

feature_cols2 <- setdiff(names(model_data), "gdp_value")
p <- length(feature_cols2)
#cat("Feature number:", p, " total model count:", 2^p - 1, "\n")

# get all combinations
all_combos <- unlist(
  lapply(1:p, function(k) combn(feature_cols2, k, simplify = FALSE)),
  recursive = FALSE
)

# fit all lm and get adj R2
fit_one <- function(vars, data, target = "gdp_value") {
  f <- as.formula(paste(target, "~", paste(vars, collapse = " + ")))
  m <- lm(f, data = data)
  data.frame(
    n_features = length(vars),
    adj_r2     = summary(m)$adj.r.squared,
    AIC        = AIC(m),
    BIC        = BIC(m),
    formula    = paste(vars, collapse = " + "),
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, lapply(all_combos, fit_one, data = model_data))

# order by adj R2 take top5
top1_info <- results %>%
  arrange(desc(adj_r2)) %>%
  slice_head(n = 1)

#print(top1_info)
print("top1 model has: n_features = 3, adj_r2 = 0.8652235, AIC = 34.02174, BIC = 38.74394")

# get model1 ~ model5
make_model <- function(which_str, data, target = "gdp_value") {
  f <- as.formula(paste(target, "~", which_str))
  lm(f, data = data)
}

model1 <- make_model(top1_info$formula[1], model_data)

#We can see the model1 is the best model. Checking the summary of the model1

sum1 <- summary(model1)
coef_tab <- as.data.frame(sum1$coefficients)
coef_tab$Term <- rownames(coef_tab)
knitr::kable(coef_tab[, c("Term", "Pr(>|t|)")], digits = 4, row.names = FALSE)

#We can see in this model, Social support shows to be highly significant. Then we will use Standardized Coefficients to check which variable matter the most.

# Standardize Y and all X variables
standardized_data <- as.data.frame(
  scale(model_data)
)

# Fit standardized regression model
standardized_model <- lm(
  gdp_value ~ .,
  data = standardized_data
)

# Display standardized coefficients
sum2<-summary(standardized_model)
coef_tab <- as.data.frame(sum2$coefficients)
coef_tab$Term <- rownames(coef_tab)
knitr::kable(coef_tab[, c("Term", "Estimate")], digits = 4, row.names = FALSE)

#Here, we can see that Social.support matter the most.

par(mfrow = c(1, 2))
qqnorm(residuals(model1))
qqline(residuals(model1), col = "red")
plot(fitted(model1), resid(model1),
     xlab = "Fitted values",
     ylab = "Residuals",
     main = "Residuals vs Fitted")
abline(h = 0, lty = 2, col = "grey50")
'''
**Residual Diagnostics**
  
  The Normal Q-Q plot shows that most residuals lie approximately along the reference line, suggesting that the normality assumption is reasonably satisfied. 

Residuals vs Fitted plot shows a pattern that gathered in middle line in the residuals.the linearity assumption  satisfied.
'''
