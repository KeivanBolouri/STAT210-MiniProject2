# Appendix H. Main regression models and sensitivity checks
# The full script attached to the report repeats selection and validation.

# H1. County data and region
path <- "https://raw.githubusercontent.com/yu-zhaoxia/STAT210/main/data/CDI.csv"
if (file.exists("CDI.csv")) path <- "CDI.csv"
cdi <- read.csv(path)
cdi$rate <- 1000 * cdi$crimes / cdi$population
cdi$density <- cdi$population / cdi$land_area
cdi$region <- factor(cdi$region, levels = 1:4, labels = c("NE", "NC", "S", "W"))
summary(cdi$rate)
aggregate(rate ~ region, data = cdi, FUN = mean)
pairs(~ poverty + population + density + rate, data = cdi, pch = 20)

# H2. Predictor scales and initial regression
cdi$P <- log2(cdi$poverty / 5)
cdi$N <- log2(cdi$population / 200000)
cdi$D <- log2(cdi$density / 300)
cdi$C <- cdi$capita_income / 1000 - 20
cdi$A <- cdi$X18.34 - 28
cdi$doctors <- 1000 * cdi$physicians / cdi$population
cdi$beds <- 1000 * cdi$hospitals / cdi$population
pairs(~ P + N + D + rate, data = cdi, pch = 20)

initial <- lm(rate ~ P + N + D + C + A + X65plus + high_school +
              bachelor + unemployment + doctors + beds + region, data = cdi)
summary(initial)
plot(initial, which = 1)
library(MASS)
bc <- boxcox(initial, lambda = seq(-2, 2, by = 0.01))
bc$x[which.max(bc$y)]
cdi$Z <- sqrt(cdi$rate)

# H3. Compare the reported models
additive <- lm(Z ~ P + N + D + C + A + region +
               I(N^2) + I(D^2) + I(C^2), data = cdi)
final <- lm(Z ~ P * N + D + C + A + region +
            I(N^2) + I(D^2) + I(C^2), data = cdi)
no.squares <- lm(Z ~ P * N + D + C + A + region, data = cdi)
no.density <- lm(Z ~ P * N + C + A + region + I(N^2) + I(C^2), data = cdi)
anova(additive, final)
anova(no.squares, final)
anova(no.density, final)
BIC(final) - BIC(additive)
summary(final)

# H4. Diagnostics and influence
plot(final, which = 1)
plot(final, which = 2)
plot(cooks.distance(final), type = "h", ylab = "Cook's distance")
k <- which.max(cooks.distance(final))
cdi[k, c("county_name", "state", "rate")]
cooks.distance(initial)[k]
cooks.distance(final)[k]
rstudent(final)[k]
hatvalues(final)[k]
dffits(final)[k]
dfbetas(final)[k, ]

# VIF for log population
aux <- lm(N ~ P + D + C + A + region + I(N^2) + I(D^2) + I(C^2) +
          I(P * N), data = cdi)
1 / (1 - summary(aux)$r.squared)

# H5. Kings County sensitivity checks with the same formula
omit <- lm(formula(final), data = cdi[-k, ])
ny <- cdi
ny$crimes[k] <- 202009  # New York State, 1990, p. 14
ny$rate[k] <- 1000 * ny$crimes[k] / ny$population[k]
ny$Z[k] <- sqrt(ny$rate[k])
state.count <- lm(formula(final), data = ny)
coef(final)["P:N"]
coef(omit)["P:N"]
coef(state.count)["P:N"]

# H6. Fitted mean rates for 5% and 10% poverty
profile <- data.frame(P = c(0, 1), N = 0, D = 0, C = 0, A = 0, region = "NE")
z.hat <- predict(final, newdata = profile)
mean.rate <- z.hat^2 + summary(final)$sigma^2
mean.rate
diff(mean.rate)

# H7. Supplementary check with standard errors clustered by state
library(sandwich)
library(lmtest)
G <- length(unique(cdi$state))
V <- vcovCL(final, cluster = cdi$state, type = "HC1")
coeftest(final, vcov. = V, df = G - 1)
