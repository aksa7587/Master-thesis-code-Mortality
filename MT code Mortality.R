library(demography)
library(dplyr)
library(tidyr)
library(ggplot2)
library(zoo)
library(fields)
library(viridis)
library(scales)
library(fda)
library(lm.beta)
library(rainbow)


# reading the data
mort_file <- 'Death_rates.txt'
mortality_data <-read.demogdata(mort_file, type="mortality", label="Lithuania mortality", skip=2, lambda=0, scale=1)

# Exploratory Data Analysis
# checking NA values
na_male   <- sum(is.na(mortality_data$rate$male))
na_female <- sum(is.na(mortality_data$rate$female))
na_total  <- sum(is.na(mortality_data$rate$total))

na_male
na_female
na_total

rowSums(is.na(mortality_data$rate$total))
rowSums(is.na(mortality_data$rate$male))
rowSums(is.na(mortality_data$rate$female))

# Raw Data
par(mfrow=c(1,3))
par(mar = c(5, 4, 2, 2)) 
matplot(
  x = mortality_data$age,
  y = mortality_data$rate$female, 
  type = "l",
  lty = 1,
  col = viridis::viridis(ncol(mortality_data$rate$total)),
  xlab = "Age",
  ylab = "Female mortality rate",
  main = ""
)
abline(h=1, col="gray40", lty=2)
matplot(
  x = mortality_data$age,
  y = mortality_data$rate$male, 
  type = "l",
  lty = 1,
  col = viridis::viridis(ncol(mortality_data$rate$total)),
  xlab = "Age",
  ylab = "Male mortality rate",
  main = ""
)
abline(h=1, col="gray40", lty=2)
par(mar = c(5, 4, 2, 6))   
matplot(
  x = mortality_data$age,
  y = mortality_data$rate$total,  
  type = "l",
  lty = 1,
  col = viridis::viridis(ncol(mortality_data$rate$total)),
  xlab = "Age",
  ylab = "Total mortality rate",
  main = ""
)
abline(h=1, col="gray40", lty=2)

image.plot(legend.only = TRUE,
           zlim = range(mortality_data$year),
           col = colorRampPalette(viridis::viridis(100))(100),
           legend.lab = "Year",
           legend.line = 5,
           legend.mar =6)



# Zero counts per age
zero_male_by_age   <- rowSums(mortality_data$rate$male   == 0, na.rm = FALSE)
zero_female_by_age <- rowSums(mortality_data$rate$female == 0, na.rm = FALSE)
zero_total_by_age  <- rowSums(mortality_data$rate$total  == 0, na.rm = FALSE)
ages <- mortality_data$age

zero_df_age <- data.frame(
  age = ages,
  male = zero_male_by_age,
  female = zero_female_by_age,
  total = zero_total_by_age
) %>%
  pivot_longer(cols = c(male, female, total),
               names_to = "group",
               values_to = "zero_count")

ggplot(zero_df_age, aes(x = age, y = zero_count, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("male"="darkblue", "female"="darkgreen", "total"="brown")) +
  xlim(0, 19) +
  labs(
    x = "Age",
    y = "Count",
    fill = "Gender",
  ) +
  theme_minimal()

# linear interpolation
mortality_data$rate$total[mortality_data$rate$total == 0] <- NA
mortality_data$rate$male[mortality_data$rate$male == 0] <- NA
mortality_data$rate$female[mortality_data$rate$female == 0] <- NA

mortality_data$rate$total <- apply(
  mortality_data$rate$total, 2, 
  function(x) na.approx(x, na.rm = FALSE)
)
mortality_data$rate$female <- apply(
  mortality_data$rate$female, 2, 
  function(x) na.approx(x, na.rm = FALSE)
)
mortality_data$rate$male <- apply(
  mortality_data$rate$male, 2, 
  function(x) na.approx(x, na.rm = FALSE)
)
mortality_data <- extract.ages(mortality_data, ages = 0:80)

# creating fake population of ones for demography package functions
fake_pop <- mortality_data$rate$total
fake_pop[,] <- 1
mortality_data$pop <- list(female = fake_pop, male = fake_pop, total = fake_pop)


# Compare male and female mortality for 2024 year
par(mfrow=c(1,3))
par(mar = c(4, 4, 0, 1))
matplot(mortality_data$age,
        log(mortality_data$rate$male[, 2024 - 1959 + 1]),
        type="l", col="darkblue", lwd=2, ylim=range(-10.5, max(log(mortality_data$rate$total))),
        xlab="Age", ylab="Log mortality rate")
lines(mortality_data$age,
      log(mortality_data$rate$female[, 2024 - 1959 + 1]),
      col="darkgreen", lwd=2)
lines(mortality_data$age,
      log(mortality_data$rate$total[, 2024 - 1959 + 1]),
      col="brown", lwd=2)
legend("bottomright", legend=c("female","male","total"), col=c("darkgreen","darkblue","brown"), lwd=2)

# Age-specific mortality curves for different years
years_to_plot <- c(1960, 1980, 2000, 2020)
matplot(mortality_data$age,
        log(mortality_data$rate$total[, mortality_data$year %in% years_to_plot]),
        type="l", lwd=2, lty=1,
        col=viridis::viridis(length(years_to_plot)),
        xlab="Age", ylab="Log moortality rate")
legend("bottomright", legend=years_to_plot, col=viridis::viridis(length(years_to_plot)), lwd=2)

# Mortality by selected ages through the years
ages_to_plot <- c(0, 20, 40, 60, 80)
matplot(mortality_data$year,
        t(log(mortality_data$rate$total[which(mortality_data$age %in% ages_to_plot), ])),
        type="l", lwd=2, lty=1,
        col=viridis::viridis(length(ages_to_plot)),
        xlab="Year", ylab="Log mortality rate")
legend("bottomleft", legend=ages_to_plot, col=viridis::viridis(length(ages_to_plot)), 
       lwd=2, horiz=TRUE,cex=0.8,)

# Correlation between female and male
male   <- mortality_data$rate$male    
female <- mortality_data$rate$female  

# Correlation across years for each age
corr_by_age <- sapply(1:nrow(male), function(i) {
  cor(male[i, ], female[i, ], use = "complete.obs")
})
corr_by_age

# Correlation across ages for each year
corr_by_year <- sapply(1:ncol(male), function(j) {
  cor(male[, j], female[, j], use = "complete.obs")
})
corr_by_year

#overall correlation
corr_overall <- cor(as.vector(male), as.vector(female), use = "complete.obs")
corr_overall

par(mfrow=c(1,2))
plot(mortality_data$year, corr_by_year,
     type="l", col="brown", lwd=2,
     ylab="Correlation", xlab="Year")
abline(h=mean(corr_by_year), col="grey", lwd=2, lty=2)
plot(mortality_data$age, corr_by_age,
     type="l", col="brown", lwd=2,
     ylab="Correlation", xlab="Age")
abline(h=mean(corr_by_age), col="grey", lwd=2, lty=2)
mean(corr_by_year)
mean(corr_by_age)

# Box-plots
par(mfrow=c(1,2))
par(mar = c(4, 4, 0, 1))
boxplot(
  split(as.vector(log(mortality_data$rate$total)), rep(mortality_data$age, ncol(mortality_data$rate$total))),
  xlab = "Age",
  ylab = "Log mortality rate",
  outline = TRUE,
  col = "sandybrown",
  border = "brown"
)

boxplot(
  split(as.vector(log(mortality_data$rate$total)), rep(mortality_data$year, each = nrow(mortality_data$rate$total))),
  xlab = "Year",
  ylab = "Log mortality rate",
  outline = TRUE,
  col = "sandybrown",
  border = "brown"
)


# Lexis heatmap
par(mfrow=c(1,1))
par(mar = c(4, 4, 0, 5))  
image(y = mortality_data$year,
      x = mortality_data$age,
      z = log(mortality_data$rate$total),
      xlab = "Age",
      ylab = "Year",
      col = viridis::viridis(100))

image.plot(legend.only = TRUE,
           zlim = range(mortality_data$rate),
           col = colorRampPalette(viridis::viridis(100))(100),
           legend.lab = "Log mortality rate",
           legend.line = 2.5,
           legend.mar =5)



# raw log mortality data
par(mfrow=c(1,1))
par(mar = c(5, 4, 0, 7))  
plot(mortality_data,
     plot.type = "functions",
     series="total",
     transform = TRUE,
     data.type = mortality_data$rate,
     main = "",
     col = viridis(length(mortality_data$year)),
     ylab="Log mortality rate"
)
image.plot(legend.only = TRUE,
           zlim = range(mortality_data$year),
           col = colorRampPalette(viridis::viridis(100))(100),
           legend.lab = "Year",
           legend.line = 3,
           legend.mar =6)


# Smoothing data
smooth_mortality_data <- smooth.demogdata(mortality_data, 
                                          method="mspline", 
                                          weight=TRUE,
                                          k=40)
par(mfrow=c(1,1))
par(mar = c(4, 4, 0, 5))
plot(smooth_mortality_data, 
     series = "total", 
     main="",
     ylab="Log mortality rate",
     col = viridis(length(smooth_mortality_data$year)))
lines(smooth_mortality_data, series="total", years=2020, col="darkblue", lwd=3)
lines(smooth_mortality_data, series="total", years=2021, col="darkgreen", lwd=3)
lines(smooth_mortality_data, series="total", years=2019, col="brown", lwd=3)
# Smoothed mean mortality function
mean_smooth_fun <- rowMeans(smooth_mortality_data$rate$total)
lines(y=log(mean_smooth_fun), x=smooth_mortality_data$age, col="brown", lty=2, lwd=4)
legend(
  "bottomright",
  legend = c("2019", "2020", "2021", "mean function"),
  col = c("brown", "darkblue", "darkgreen", "brown"),
  lty = c(1,1,1,2),
  lwd = c(3,3,3,4),
  s=c(6,6,6,6),
  bty = "n",
)
image.plot(legend.only = TRUE,
           zlim = range(smooth_mortality_data$year),
           col = colorRampPalette(viridis::viridis(100))(100),
           legend.lab = "Year",
           legend.line = 2.8,
           legend.mar =5)

# Creating functional time series object
rainbow_ts <- rainbow::fts(
  y = log(smooth_mortality_data$rate$total),
  x = smooth_mortality_data$age,
  start=1,
  frequency=1
)


# Functional and bivariate boxplots and bagplots
par(  mfrow = c(2, 2),  mar = c(4, 4, 3, 2), oma = c(0, 0, 2, 0))
par(fig = c(0, 0.5, 0.5, 1), mar = c(4, 4, 0, 1), new = FALSE,cex = 0.7)
fboxplot(rainbow_ts,
         type="hdr",
         xlab= "Age",
         ylab= "Log mortality rate",
         legendpos = "bottomright",
         plot.type = "functional",
         projmethod = "PCAproj")

par(fig = c(0.5, 1, 0.5, 1), mar = c(4, 4, 0, 1), new = TRUE, cex = 0.7)
fboxplot(rainbow_ts,
         type="hdr",
         xlab= "Age",
         ylab= "Log mortality rate",
         legendpos = "bottomright",
         plot.type = "bivariate",
         projmethod = "PCAproj",
         xlim=c(-4, 4),
         ylim=c(-2.5, 6.5))

par(fig = c(0, 0.5, 0, 0.5), mar = c(4, 4, 0, 1), new = TRUE,cex = 0.7)
fboxplot(rainbow_ts, 
         type="bag",
         xlab= "Age",
         ylab= "Log mortality rate",
         legendpos = "bottomright",
         plot.type = "functional",
         projmethod = "PCAproj")

par(fig = c(0.5, 1, 0, 0.5), mar = c(4, 4, 0, 1), new = TRUE,cex = 0.7)
fboxplot(rainbow_ts, 
         type="bag",
         xlab= "Age",
         ylab= "Log mortality rate",
         legendpos = "bottomright",
         plot.type = "bivariate",
         projmethod = "PCAproj",
         xlim=c(-4, 4),
         ylim=c(-2.5, 6.5))




# Read historical data
gdp_per_capita_2017_file <- 'gdp_per_capita_2017.txt'
population_hist_file <- 'population_hist.txt'
gdp_per_capita_2017 <- read.table(gdp_per_capita_2017_file, sep ="\t", header= TRUE)
population_hist <- read.table(population_hist_file, sep ="\t", header= TRUE)
exogeneous_hist_data <- merge(population_hist, gdp_per_capita_2017, by ="year")

# Forecast external factors up to 2024 with ARIMA
exo_forecasts <- lapply(exogeneous_hist_data[, -1], function(z) {
  fit <- auto.arima(z)
  forecast(fit, h = 2)$mean
})
exo_future <- as.data.frame(lapply(exo_forecasts, as.numeric))
exo_future$year <- 2023:2024
exo_full_hist <- rbind(exogeneous_hist_data, exo_future)
exo_full_hist <- exo_full_hist[exo_full_hist$year >=1959,]

# Correlation of exogenous factors
data.frame(exo_full_hist)
cor_matrix_all <- cor(exo_full_hist[,-1], use = "pairwise.complete.obs", method = "pearson")
cor_matrix_all

par(mfrow=c(2,2))
par(mar = c(4, 4, 0, 1)) 
plot(exo_full_hist$year, exo_full_hist$population_hist,
     type = "l",
     col = "brown",
     lwd = 2,
     xlab = "Year",
     ylab = "POP",
     ylim = range(exo_full_hist$population_hist, na.rm = TRUE)
)
abline(v=2022, col="grey", lty=2)

pop_change <- c(NA, diff(exo_full_hist$population_hist))
barplot(pop_change,
        names.arg = exo_full_hist$year,
        col = "brown",
        border = NA,
        xlab = "Year",
        ylab = "POP change",
        las = 3
)
abline(h = 0, col = "black")

plot(exo_full_hist$year, exo_full_hist$Gdp_Per_Capita_2017,
     type = "l",
     col = "brown",
     lwd = 2,
     xlab = "Year",
     ylab = "GDP"
)
abline(v=2022, col="grey", lty=2)

gdp_growth <- c(NA, (exo_full_hist$Gdp_Per_Capita_2017[-1] /
                       exo_full_hist$Gdp_Per_Capita_2017[-nrow(exo_full_hist)] - 1) * 100)
barplot(gdp_growth,
        names.arg = exo_full_hist$year,
        col = "brown",
        border = NA,
        xlab = "Year",
        ylab = "GDP growth (%)",
        las = 2
)
abline(h = 0, col = "black")



###### MODELS' CALCULATION ######
mort_train_1 <- extract.years(smooth_mortality_data, years= 1959:2018)
mort_test_1 <- extract.years(smooth_mortality_data, years = 2019:2024)

mort_train_2 <- extract.years(smooth_mortality_data, years= 1959:2020)
mort_test_2 <- extract.years(smooth_mortality_data, years = 2021:2024)


# Lee-Carter model
par(mfrow=c(1,1))
lca_model_1 <- lca(mort_train_1,
                 series = "total",
                 restype = "logrates",
                 adjust = "dt"
                 )

lca_model_2 <- lca(mort_train_2,
                 series = "total",
                 restype = "logrates",
                 adjust = "dt"
)

par(mfrow=c(1,3))
par(mar = c(4,4, 0, 1)) 
plot(lca_model_1$ax, type="l", xlab = "Age", ylab = "a(x)", col="darkgreen", cex.lab=1.25)
lines(lca_model_2$ax, type="l", xlab = "Age", ylab = "a(x)", col="darkblue", cex.lab=1.25)
plot(lca_model_1$bx, type="l", xlab = "Age", ylab = "b(x)", col="darkgreen", cex.lab=1.25)
lines(lca_model_2$bx, type="l", xlab = "Age", ylab = "b(x)",col="darkblue", cex.lab=1.25)
plot(lca_model_2$kt, type="l", xlab = "Year", ylab = "k(t)", col="darkblue", cex.lab=1.25)
lines(lca_model_1$kt, type="l", xlab = "Year", ylab = "k(t)", col="darkgreen", cex.lab=1.25)

summary(lca_model_1)  
summary(lca_model_2)  

# plot(lca_model_1$fitted)     
# plot(mort_train_1, series="Total") 
# plot(lca_model_2$fitted)     
# plot(mort_train_2, series="Total")  

forecast_lca_1 <- forecast(lca_model_1, h=ncol(mort_test_1$rate$total))
# plot(forecast_lca_1)
# plot(mort_test_1)
compare_lca_test_1 <- compare.demogdata(mort_test_1, forecast_lca_1, series = "total")
# plot(compare_lca_test_1)
compare_lca_test_1
compare_lca_test_1$mean.error

forecast_lca_2 <- forecast(lca_model_2, h=ncol(mort_test_2$rate$total))
# plot(forecast_lca_2)
# plot(mort_test_2)
compare_lca_test_2 <- compare.demogdata(mort_test_2, forecast_lca_2, series = "total")
# plot(compare_lca_test_2)
compare_lca_test_2
compare_lca_test_2$mean.error


# Hyndman-Ullah model - Functional Demography Model FDM
# ISFE calculations 
isfe_result <- isfe(smooth_mortality_data, 
                      series = "Total",
                      max.order=6,
                      method="M",
                      fmethod="arima",
                      h=5:10,
                      N=20,,
                      lambda=3)
summary(isfe_result)
par(mfrow=c(1,1))
plot(isfe_result[,1], type="l")
lines(isfe_result[,2], type="l")
lines(isfe_result[,3], type="l")
lines(isfe_result[,4], type="l")
lines(isfe_result[,5], type="l")
lines(isfe_result[,6], type="l")
# from the graph it is notable that the best order = 3

# FDM training
fdm_model_1 <- fdm(mort_train_1,
                 series = "total",
                 order=3,
                 method="M",
                 lambda=3)

fdm_model_2 <- fdm(mort_train_2,
                 series = "total",
                 order=3,
                 method="M",
                 lambda=3)

fdm_model_total <- fdm(smooth_mortality_data,
                 series = "total",
                 order=3,
                 method="M",
                 lambda=3)

summary(fdm_model_1)
fdm_model_1
summary(fdm_model_2)
fdm_model_2

# plot(fdm_model_1$fitted)     
# plot(mort_train_1, series="Total")   
# plot(fdm_model_2$fitted)     
# plot(mort_train_2, series="Total")   

# Forecasting mortality
forecast_fdm_1 <- forecast(fdm_model_1, h=ncol(mort_test_1$rate$total))
# plot(forecast_fdm_1)
# plot(mort_test_1)
compare_fdm_1 <- compare.demogdata(mort_test_1, forecast_fdm_1, series="total")
# plot(compare_fdm_1)
compare_fdm_1

forecast_fdm_2 <- forecast(fdm_model_2, h=ncol(mort_test_2$rate$total))
# plot(forecast_fdm_2)
# plot(mort_test_2)
compare_fdm_2 <- compare.demogdata(mort_test_2, forecast_fdm_2, series="total")
# plot(compare_fdm_2)
compare_fdm_2

# str(fdm_model_1)
# fdm_model_1
# compare_fdm_1$mean.error*100
# plot(fdm_model_1$coeff)
# plot(fdm_model_1$mean)
# plot(fdm_model_1$basis[, 1], type="l",xlab="Age", ylab="mean")
# 
# str(fdm_model_2)
# fdm_model_2
# compare_fdm_2$mean.error*100
# plot(fdm_model_2$coeff)
# plot(fdm_model_2$mean)
# plot(fdm_model_2$basis[, 1], type="l",xlab="Age", ylab="mean")

par(mar = c(4, 4.2, 0, 0.8))
layout(matrix(c(1,2,3,
                4,5,6,
                7,7,7), nrow=3, byrow=TRUE))
plot(fdm_model_2$basis[, 2], 
     type="l",
     xlab="Age", 
     ylab = expression(beta[1](x)),
     col="darkblue",
     cex.lab=1.3)
lines(fdm_model_1$basis[, 2], 
      type="l", 
      col="darkgreen")
plot(fdm_model_2$basis[, 3], 
     type="l",
     xlab="Age", 
     ylab = expression(beta[2](x)),
     col="darkblue",
     cex.lab=1.3)
lines(fdm_model_1$basis[, 3], 
      type="l",
      col="darkgreen")
plot(fdm_model_1$basis[, 4], 
     type="l",
     xlab="Age", 
     ylab = expression(beta[3](x)), 
     col="darkgreen",
     cex.lab=1.3)
lines(fdm_model_2$basis[, 4], 
      type="l",
      col="darkblue")
par(mar = c(4, 4.2, 0.3, 0.8))
plot(fdm_model_1$coeff[, 2], 
     type="l",
     xlab="Year", 
     ylab = expression(kappa['1,t']),
     col="darkgreen",
     cex.lab=1.3)
lines(fdm_model_2$coeff[, 2], 
      type="l",
      col="darkblue")
plot(fdm_model_1$coeff[, 3], 
     type="l",
     xlab="Year", 
     ylab = expression(kappa['2,t']), 
     col="darkgreen",
     cex.lab=1.3)
lines(fdm_model_2$coeff[, 3], 
      type="l",
      col="darkblue")
plot(fdm_model_1$coeff[, 4], 
     type="l",
     xlab="Year", 
     ylab = expression(kappa['3,t']), 
     col="darkgreen",
     cex.lab=1.3)
lines(fdm_model_2$coeff[, 4], 
      type="l",
      col="darkblue")
par(mar = c(4, 4.4, 0.3, 0.8))  
plot(fdm_model_1$basis[, 1], type="l",xlab="Age", ylab="μ(x)", col="darkgreen",cex.lab=1.3)
lines(fdm_model_2$basis[, 1], type="l",xlab="Age", ylab="μ(x)", col="darkblue")






# FDM with Regression of Exogenous factors
scores_k_1 <- fdm_model_1$coeff
years_fdm_1 <- fdm_model_1$year
scores_k_2 <- fdm_model_2$coeff
years_fdm_2 <- fdm_model_2$year

exogeneous_hist_data_1 <- merge(population_hist, gdp_per_capita_2017, by ="year")
score_exo_hist_1 <- merge(data.frame(year=years_fdm_1, scores_k_1), exogeneous_hist_data_1, by="year")

exogeneous_hist_data_2 <- merge(population_hist, gdp_per_capita_2017, by ="year")
score_exo_hist_2 <- merge(data.frame(year=years_fdm_2, scores_k_2), exogeneous_hist_data_2, by="year")

# Fit external factor regression to scores
score_list_1 <- list()
contri_list_1 <- list()
stand_coef_list_1 <- list()
for (k in 1:ncol(scores_k_1)) {
  formula_k <- as.formula(paste0("PC", k, " ~ population_hist  + Gdp_Per_Capita_2017"))
  colnames(score_exo_hist_1)[k+1] <- paste0("PC", k)
  score_list_1[[k]] <- lm.beta(lm(formula_k, data=score_exo_hist_1))
  stand_coef_list_1[[k]] <- abs(score_list_1[[k]]$standardized.coefficients[-1])
  contri_list_1[[k]] <- 100 * stand_coef_list_1[[k]] / sum(stand_coef_list_1[[k]])
}

score_list_2 <- list()
contri_list_2 <- list()
stand_coef_list_2 <- list()
for (k in 1:ncol(scores_k_2)) {
  formula_k <- as.formula(paste0("PC", k, " ~ population_hist  + Gdp_Per_Capita_2017"))
  colnames(score_exo_hist_2)[k+1] <- paste0("PC", k)
  score_list_2[[k]] <- lm.beta(lm(formula_k, data=score_exo_hist_2))
  stand_coef_list_2[[k]] <- abs(score_list_2[[k]]$standardized.coefficients[-1])
  contri_list_2[[k]] <- 100 * stand_coef_list_2[[k]] / sum(stand_coef_list_2[[k]])
}


score_list_1
summary(score_list_1[[1]])
summary(score_list_1[[2]])
summary(score_list_1[[3]])
summary(score_list_1[[4]])
contri_list_1

score_list_2
summary(score_list_2[[1]])
summary(score_list_2[[2]])
summary(score_list_2[[3]])
summary(score_list_2[[4]])
contri_list_2


# FDM regression score calculation
exo_test_1 <-exo_full_hist[exo_full_hist$year %in% mort_test_1$year,-1]
pred_scores_1 <- sapply(score_list_1, function(mod) {
  predict(mod, newdata = exo_test_1)
})

pred_scores_df_1 <- as.data.frame(pred_scores_1)
pred_scores_df_1$year <- mort_test_1$year

fdm_forecast_1_kappa1 <- as.data.frame(forecast_fdm_1$coeff[[2]])
fdm_forecast_1_kappa1$year <- as.numeric(rownames(fdm_forecast_1_kappa1))
fdm_forecast_1_kappa2 <- as.data.frame(forecast_fdm_1$coeff[[3]])
fdm_forecast_1_kappa2$year <- as.numeric(rownames(fdm_forecast_1_kappa2))
fdm_forecast_1_kappa3 <- as.data.frame(forecast_fdm_1$coeff[[4]])
fdm_forecast_1_kappa3$year <- as.numeric(rownames(fdm_forecast_1_kappa3))


exo_test_2 <-exo_full_hist[exo_full_hist$year %in% mort_test_2$year,-1]
pred_scores_2 <- sapply(score_list_2, function(mod) {
  predict(mod, newdata = exo_test_2)
})

pred_scores_df_2 <- as.data.frame(pred_scores_2)
pred_scores_df_2$year <- mort_test_2$year

fdm_forecast_2_kappa1 <- as.data.frame(forecast_fdm_2$coeff[[2]])
fdm_forecast_2_kappa1$year <- as.numeric(rownames(fdm_forecast_2_kappa1))
fdm_forecast_2_kappa2 <- as.data.frame(forecast_fdm_2$coeff[[3]])
fdm_forecast_2_kappa2$year <- as.numeric(rownames(fdm_forecast_2_kappa2))
fdm_forecast_2_kappa3 <- as.data.frame(forecast_fdm_2$coeff[[4]])
fdm_forecast_2_kappa3$year <- as.numeric(rownames(fdm_forecast_2_kappa3))


par(mfrow=c(2,3))
par(mar = c(4, 4.5, 0, 0.8))
plot(fdm_model_1$year,
     fdm_model_1$coeff[, 2],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['1,t']),
     col = "darkgreen",
     xlim = c(1959, 2024),
     ylim = c(-6.2, 3.8),
     cex.lab=1.4,
     lwd=2)
lines(fdm_model_total$year,
      fdm_model_total$coeff[, 2],
      type = "l",
      col = "brown",
      lwd=2)
lines(pred_scores_df_1$year,
      pred_scores_df_1[, 2],
      col = "darkorange",
      lwd=2)
last_year_k1_1 <- tail(fdm_model_1$year, 1)
last_value_k1_1 <- tail(fdm_model_1$coeff[, 2], 1)
first_year_pred_k1_1 <- pred_scores_df_1$year[1]
first_value_pred_k1_1 <- pred_scores_df_1[1, 2]
lines(c(last_year_k1_1, first_year_pred_k1_1),
      c(last_value_k1_1, first_value_pred_k1_1),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_1_kappa1$year,
      fdm_forecast_1_kappa1$`Point Forecast`,
      col = "seagreen2",
      lwd=2)
first_year_pred_fdm_k1_1 <- fdm_forecast_1_kappa1$year[1]
first_value_pred_fdm_k1_1 <- fdm_forecast_1_kappa1[1, 1]
lines(c(last_year_k1_1, first_year_pred_fdm_k1_1),
      c(last_value_k1_1, first_value_pred_fdm_k1_1),
      col = "seagreen2",
      lwd=2)
abline(v = 2018, lty = 2, col = "gray40")


plot(fdm_model_1$year,
     fdm_model_1$coeff[, 3],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['2,t']),
     col = "darkgreen",
     xlim = c(1959, 2024),
     ylim = c(-2.2, 2.4),
     cex.lab=1.4,
     lwd=2)
lines(fdm_model_total$year,
      fdm_model_total$coeff[, 3],
      type = "l",
      col = "brown",
      lwd=2)
lines(pred_scores_df_1$year,
      pred_scores_df_1[, 3],
      col = "darkorange",
      lwd=2)
last_year_k2_1 <- tail(fdm_model_1$year, 1)
last_value_k2_1 <- tail(fdm_model_1$coeff[, 3], 1)
first_year_pred_k2_1 <- pred_scores_df_1$year[1]
first_value_pred_k2_1 <- pred_scores_df_1[1, 3]
lines(c(last_year_k2_1, first_year_pred_k2_1),
      c(last_value_k2_1, first_value_pred_k2_1),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_1_kappa2$year,
      fdm_forecast_1_kappa2$`Point Forecast`,
      col = "seagreen2",
      lwd=2)
first_year_pred_fdm_k2_1 <- fdm_forecast_1_kappa2$year[1]
first_value_pred_fdm_k2_1 <- fdm_forecast_1_kappa2[1, 1]
lines(c(last_year_k2_1, first_year_pred_fdm_k2_1),
      c(last_value_k2_1, first_value_pred_fdm_k2_1),
      col = "seagreen2",
      lwd=2)
abline(v = 2018, lty = 2, col = "gray40")

plot(fdm_model_1$year,
     fdm_model_1$coeff[, 4],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['3,t']),
     col = "darkgreen",
     xlim = c(1959, 2024),
     ylim = c(-0.8, 0.65),
     cex.lab=1.4,
     lwd=2)
lines(fdm_model_total$year,
      fdm_model_total$coeff[, 4],
      type = "l",
      col = "brown",
      lwd=2)
lines(pred_scores_df_1$year,
      pred_scores_df_1[, 4],
      col = "darkorange",
      lwd=2)
last_year_k3_1 <- tail(fdm_model_1$year, 1)
last_value_k3_1 <- tail(fdm_model_1$coeff[, 4], 1)
first_year_pred_k3_1 <- pred_scores_df_1$year[1]
first_value_pred_k3_1 <- pred_scores_df_1[1, 4]
lines(c(last_year_k3_1, first_year_pred_k3_1),
      c(last_value_k3_1, first_value_pred_k3_1),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_1_kappa3$year,
      fdm_forecast_1_kappa3$`Point Forecast`,
      col = "seagreen2",
      lwd=2)
first_year_pred_fdm_k3_1 <- fdm_forecast_1_kappa3$year[1]
first_value_pred_fdm_k3_1 <- fdm_forecast_1_kappa3[1, 1]
lines(c(last_year_k3_1, first_year_pred_fdm_k3_1),
      c(last_value_k3_1, first_value_pred_fdm_k3_1),
      col = "seagreen2",
      lwd=2)
abline(v = 2018, lty = 2, col = "gray40")

par(mar = c(4, 4.5, 1, 0.8))
plot(fdm_model_2$year,
     fdm_model_2$coeff[, 2],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['1,t']),
     col = "darkblue",
     xlim = c(1959, 2024),
     ylim = c(-6.2, 3.8),
     cex.lab=1.4,
     lwd=2)
lines(fdm_model_total$year,
     fdm_model_total$coeff[, 2],
     type = "l",
     col = "brown",
     lwd=2)
lines(pred_scores_df_2$year,
      pred_scores_df_2[, 2],
      col = "darkorange",
      lwd=2)
last_year_k1_2 <- tail(fdm_model_2$year, 1)
last_value_k1_2 <- tail(fdm_model_2$coeff[, 2], 1)
first_year_pred_k1_2 <- pred_scores_df_2$year[1]
first_value_pred_k1_2 <- pred_scores_df_2[1, 2]
lines(c(last_year_k1_2, first_year_pred_k1_2),
      c(last_value_k1_2, first_value_pred_k1_2),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_2_kappa1$year,
      fdm_forecast_2_kappa1$`Point Forecast`,
      col = "dodgerblue",
      lwd=2)
first_year_pred_fdm_k1_2 <- fdm_forecast_2_kappa1$year[1]
first_value_pred_fdm_k1_2 <- fdm_forecast_2_kappa1[1, 1]
lines(c(last_year_k1_2, first_year_pred_fdm_k1_2),
      c(last_value_k1_2, first_value_pred_fdm_k1_2),
      col = "dodgerblue",
      lwd=2)
abline(v = 2020, lty = 2, col = "gray40")

plot(fdm_model_2$year,
     fdm_model_2$coeff[, 3],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['2,t']),
     cex.lab=1.4,
     col = "darkblue",
     xlim = c(1959, 2024),
     ylim = c(-2.2, 2.4),
     lwd=2)
lines(fdm_model_total$year,
      fdm_model_total$coeff[, 3],
      type = "l",
      col = "brown",
      lwd=2)
lines(pred_scores_df_2$year,
      pred_scores_df_2[, 3],
      col = "darkorange",
      lwd=2)
last_year_k2_2 <- tail(fdm_model_2$year, 1)
last_value_k2_2 <- tail(fdm_model_2$coeff[, 3], 1)
first_year_pred_k2_2 <- pred_scores_df_2$year[1]
first_value_pred_k2_2 <- pred_scores_df_2[1, 3]
lines(c(last_year_k2_2, first_year_pred_k2_2),
      c(last_value_k2_2, first_value_pred_k2_2),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_2_kappa2$year,
      fdm_forecast_2_kappa2$`Point Forecast`,
      col = "dodgerblue",
      lwd=2)
first_year_pred_fdm_k2_2 <- fdm_forecast_2_kappa2$year[1]
first_value_pred_fdm_k2_2 <- fdm_forecast_2_kappa2[1, 1]
lines(c(last_year_k2_2, first_year_pred_fdm_k2_2),
      c(last_value_k2_2, first_value_pred_fdm_k2_2),
      col = "dodgerblue",
      lwd=2)
abline(v = 2020, lty = 2, col = "gray40")

plot(fdm_model_2$year,
     fdm_model_2$coeff[, 4],
     type = "l",
     xlab = "Year",
     ylab = expression(kappa['3,t']),
     col = "darkblue",
     xlim = c(1959, 2024),
     ylim = c(-0.8, 0.65),
     cex.lab=1.4,
     lwd=2)
lines(fdm_model_total$year,
      fdm_model_total$coeff[, 4],
      type = "l",
      col = "brown",
      lwd=2)
lines(pred_scores_df_2$year,
      pred_scores_df_2[, 4],
      col = "darkorange",
      lwd=2)
last_year_k3_2 <- tail(fdm_model_2$year, 1)
last_value_k3_2 <- tail(fdm_model_2$coeff[, 4], 1)
first_year_pred_k3_2 <- pred_scores_df_2$year[1]
first_value_pred_k3_2 <- pred_scores_df_2[1, 4]
lines(c(last_year_k3_2, first_year_pred_k3_2),
      c(last_value_k3_2, first_value_pred_k3_2),
      col = "darkorange",
      lwd=2)
lines(fdm_forecast_2_kappa3$year,
      fdm_forecast_2_kappa3$`Point Forecast`,
      col = "dodgerblue",
      lwd=2)
first_year_pred_fdm_k3_2 <- fdm_forecast_2_kappa3$year[1]
first_value_pred_fdm_k3_2 <- fdm_forecast_2_kappa3[1, 1]
lines(c(last_year_k3_2, first_year_pred_fdm_k3_2),
      c(last_value_k3_2, first_value_pred_fdm_k3_2),
      col = "dodgerblue",
      lwd=2)
abline(v = 2020, lty = 2, col = "gray40")


# Getting mortality data from the predictions
# Extracting fitted components
ax_1 <- fdm_model_1$basis[,1]    
bx_1 <- fdm_model_1$basis[,-1]    
ages_1 <- fdm_model_1$age

pred_scores_mtx_1 <- as.matrix(pred_scores_df_1[,2:4])
years_pred_1 <- pred_scores_df_1$year

# Reconstruct log mortality for future years
log_mort_forecast_1 <- ax_1 + bx_1 %*% t(pred_scores_mtx_1)

mort_forecast_1 <- exp(log_mort_forecast_1)
colnames(mort_forecast_1) <- years_pred_1
rownames(mort_forecast_1) <- ages_1

pred_mort_exo_1 <- demogdata(
  data = mort_forecast_1,  
  pop = matrix(1, nrow = length(ages_1), ncol = length(years_pred_1)), 
  ages = ages_1,
  years = years_pred_1,
  type = "mortality",
  label = "ER1 forecast",
  name="total"
)

# Compare predictions of model with external factors and FDM forecasts with real smoothed data
compare.demogdata(smooth_mortality_data, pred_mort_exo_1, series = "total")
# compare.demogdata(smooth_mortality_data, pred_mort_exo_1, series = "total")$mean
# plot(compare.demogdata(smooth_mortality_data, pred_mort_exo_1, series = "total"))

compare.demogdata(smooth_mortality_data, forecast_fdm_1, series = "total")
# compare.demogdata(smooth_mortality_data, forecast_fdm_1, series = "total")$mean
# plot(compare.demogdata(smooth_mortality_data, forecast_fdm_1, series = "total"))


# Getting mortality data from the predictions
# Extracting fitted components
ax_2 <- fdm_model_2$basis[,1]     
bx_2 <- fdm_model_2$basis[,-1]  
ages_2 <- fdm_model_2$age

pred_scores_mtx_2 <- as.matrix(pred_scores_df_2[,2:4])
years_pred_2 <- pred_scores_df_2$year

# Reconstruct log mortality for future years
log_mort_forecast_2 <- ax_2 + bx_2 %*% t(pred_scores_mtx_2)

mort_forecast_2 <- exp(log_mort_forecast_2)
colnames(mort_forecast_2) <- years_pred_2
rownames(mort_forecast_2) <- ages_2

pred_mort_exo_2 <- demogdata(
  data = mort_forecast_2,  
  pop = matrix(1, nrow = length(ages_2), ncol = length(years_pred_2)), 
  ages = ages_2,
  years = years_pred_2,
  type = "mortality",
  label = "Exogenous regression forecast 2",
  name="total"
)

# Compare predictions of model with external factors and FDM forecasts with real smoothed data
compare.demogdata(smooth_mortality_data, pred_mort_exo_2, series = "total")
# compare.demogdata(smooth_mortality_data, pred_mort_exo_2, series = "total")$mean
# plot(compare.demogdata(smooth_mortality_data, pred_mort_exo_2, series = "total"))

compare.demogdata(smooth_mortality_data, forecast_fdm_2, series = "total")
# compare.demogdata(smooth_mortality_data, forecast_fdm_2, series = "total")$mean
# plot(compare.demogdata(smooth_mortality_data, forecast_fdm_2, series = "total"))


# Future mortality forecasts
#Lee-Carter model
lca_model_all <- lca(smooth_mortality_data,
                 series = "total",
                 restype = "logrates",
                 adjust = "dt"
)

summary(lca_model_all)     
# plot(lca_model_all$fitted)     
forecast_lca_all <- forecast(lca_model_all, h=6)
# plot(forecast_lca_all)
# Getting the life expectancy at the age 0
lt_fcast_lca_all <- lifetable(forecast_lca_all, series = "total")
e0_forecast_lca <- lt_fcast_lca_all$ex[1, ]
e0_forecast_lca


# FDM
fdm_model_all <- fdm(smooth_mortality_data,
                 series = "total",
                 order=3,
                 method="M",
                 lambda=3)

summary(fdm_model_all)
# plot(fdm_model_all$fitted)     
fdm_model_all

forecast_fdm_all <- forecast(fdm_model_all, h=6)
# plot(forecast_fdm_all)
# Getting the life expectancy at the age 0
lt_fcast_fdm_all <- lifetable(forecast_fdm_all, series = "total")
e0_forecast_fdm <- lt_fcast_fdm_all$ex[1, ]
e0_forecast_fdm


# Model with exogenous factors regression
# Forecast external factors up to 2030
exo_forecasts_all <- lapply(exo_full_hist[, -1], function(z) {
  fit <- auto.arima(z)
  forecast(fit, h = 6)$mean
})
exo_future_all <- as.data.frame(lapply(exo_forecasts_all, as.numeric))
exo_future_all$year <- 2025:2030
exo_full_hist_all <- rbind(exo_full_hist, exo_future_all)

par(mfrow=c(1,2))
plot(exo_full_hist_all$population_hist, 
     x=exo_full_hist_all$year, 
     type="l", 
     xlim = c(1959, 2030),
     ylab='POP',
     xlab='Year',
     col='brown',
     lwd=2)
abline(v = 2024, lty = 2, col = "gray40")
abline(v = 2022, lty = 2, col = "gray70")

plot(exo_full_hist_all$Gdp_Per_Capita_2017, 
     x=exo_full_hist_all$year, 
     type="l", 
     xlim = c(1959, 2030),
     ylab='GDP',
     xlab='Year',
     col='brown',
     lwd=2)
abline(v = 2024, lty = 2, col = "gray40")
abline(v = 2022, lty = 2, col = "gray70")

# Model calculation
scores_k_all <- fdm_model_all$coeff
score_list_all <- list()
contri_list_all <- list()
stand_coef_list_all <- list()
score_exo_hist_all <- merge(data.frame(year=fdm_model_all$year, scores_k_all), exo_full_hist_all, by="year")

for (k in 1:ncol(scores_k_all)) {
  formula_k <- as.formula(paste0("PC", k, " ~ population_hist  + Gdp_Per_Capita_2017"))
  colnames(score_exo_hist_all)[k+1] <- paste0("PC", k)
  score_list_all[[k]] <- lm.beta(lm(formula_k, data=score_exo_hist_all))
  stand_coef_list_all[[k]] <- abs(score_list_all[[k]]$standardized.coefficients[-1])
  contri_list_all[[k]] <- 100 * stand_coef_list_all[[k]] / sum(stand_coef_list_all[[k]])
}

score_list_all
summary(score_list_all[[1]])
summary(score_list_all[[2]])
summary(score_list_all[[3]])
summary(score_list_all[[4]])
contri_list_all

exo_future_all <-exo_full_hist_all[67:72,-1]
pred_scores_all <- sapply(score_list_all, function(mod) {
  predict(mod, newdata = exo_future_all)
})

pred_scores_df_all <- as.data.frame(pred_scores_all)
pred_scores_df_all$year <- c(2025:2030)

# Getting mortality from the predictions of exogenous regression
# Extracting fitted components
ax_all <- fdm_model_all$basis[,1]       
bx_all <- fdm_model_all$basis[,-1]  
ages_all <- fdm_model_all$age

pred_scores_mtx_all <- as.matrix(pred_scores_df_all[,2:4]) 
years_pred_all <- pred_scores_df_all$year

# Reconstruct log mortality for future years
log_mort_forecast_all <- ax_all + bx_all %*% t(pred_scores_mtx_all)

mort_forecast_all <- exp(log_mort_forecast_all)
colnames(mort_forecast_all) <- years_pred_all
rownames(mort_forecast_all) <- ages_all

pred_mort_exo_all <- demogdata(
  data = mort_forecast_all, 
  pop = matrix(1, nrow = length(ages_all), ncol = length(years_pred_all)),
  ages = ages_all,
  years = years_pred_all,
  type = "mortality",
  label = "Exogenous regression forecast",
  name="total"
)

# Getting the life expectancy at the age 0
lt_fcast_exo_all <- lifetable(pred_mort_exo_all, series = "total")
e0_forecast_exo_all <- lt_fcast_exo_all$ex[1, ]

e0_forecast_exo_all
e0_forecast_lca
e0_forecast_fdm


par(mfrow=c(1,1))
layout(
  matrix(c(1, 2, 3, 4), nrow = 1),
  widths = c(5, 1, 1, 1)
)

par(fig = c(0, 0.7, 0, 1), mar = c(4, 4, 0.5, 0), new = FALSE)
plot(
  smooth_mortality_data,
  col = "grey",
  ylim = c(-10.2, -2.2),
  main = "",
  series = "total",
  ylab= "Log mortality rate",
  cex.lab=1.3
)
legend(
  "bottomright",
  legend = c("Smoothed historical data"),
  col = c("grey"),
  cex=1.3,
  bty='n',
  lty=c(1),
  lwd=c(3)
)

col_lca <- colorRampPalette(c("lightblue", "darkblue"))(length(forecast_lca_all$year))
for (i in 1:length(forecast_lca_all$year)) {
  lines(
    smooth_mortality_data$age,
    log(forecast_lca_all$rate$total)[,i],
    col = col_lca[i],
    lwd = 2
  )
}

col_fdm <- colorRampPalette(c("lightgreen", "darkgreen"))(length(forecast_fdm_all$year))
for (i in 1:length(forecast_fdm_all$year)) {
  lines(
    smooth_mortality_data$age,
    log(forecast_fdm_all$rate$total)[,i],
    col = col_fdm[i],
    lwd = 2
  )
}

col_er <- colorRampPalette(c("chocolate", "brown"))(length(pred_mort_exo_all$year))
for (i in 1:length(pred_mort_exo_all$year)) {
  lines(
    smooth_mortality_data$age,
    log(pred_mort_exo_all$rate$total)[,i],
    col = col_er[i],
    lwd = 2
  )
}
par(fig = c(0.40, 0.75, 0.08, 1), mar = c(0,0,0,1), new=TRUE)
image.plot(
  legend.only = TRUE,
  zlim = range(forecast_lca_all$year),
  col = colorRampPalette(c("lightblue", "darkblue"))(100),
  legend.lab = "LC",
  legend.line = 2,
  legend.mar = 3
)

par(fig = c(0.4, 0.85, 0.08, 1), mar = c(0,0,0,1), new=TRUE)
image.plot(
  legend.only = TRUE,
  zlim =  range(forecast_fdm_all$year),
  col = colorRampPalette(c("lightgreen", "darkgreen"))(100),
  legend.lab = "FDM",
  legend.line = 2,
  legend.mar = 3
)

par(fig = c(0.6, 0.95, 0.08, 1), mar = c(0,0,0,1), new=TRUE)
image.plot(
  legend.only = TRUE,
  zlim = range(pred_mort_exo_all$year),
  col = colorRampPalette(c("chocolate", "brown"))(100),
  legend.lab = "ER",
  legend.line = 2,
  legend.mar = 3
)

