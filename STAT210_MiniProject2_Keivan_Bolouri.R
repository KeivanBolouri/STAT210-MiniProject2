# CDI data
options(width = 84, digits = 7, scipen = 2, na.action = "na.fail",
        contrasts = c("contr.treatment", "contr.poly"),
        useFancyQuotes = FALSE, show.signif.stars = FALSE)
library(MASS)
src <- "https://raw.githubusercontent.com/yu-zhaoxia/STAT210/main/data/CDI.csv"
cdi <- read.csv(if (file.exists("CDI.csv")) "CDI.csv" else src)
stopifnot(nrow(cdi)==440, !anyNA(cdi), !anyDuplicated(cdi$county_ID),
          all(cdi$population>0), all(cdi$land_area>0), all(cdi$poverty>0))
cat("B1. County descriptions and correlations\n")
print(c(rows = nrow(cdi), fields = ncol(cdi), missing = sum(is.na(cdi)),
        unique_IDs = length(unique(cdi$county_ID))))
d <- transform(cdi, rate = 1000 * crimes / population,
               density = population / land_area, young = X18.34,
               older = X65plus, hs = high_school, B = bachelor,
               U = unemployment, income = capita_income / 1000,
               doctors = 1000 * physicians / population,
               beds = 1000 * hospitals / population)
d$region <- factor(d$region, levels = 1:4, labels = c("NE", "NC", "S", "W"))
k <- which(d$county_name == "Kings" & d$state == "NY")
stopifnot(length(k) == 1)
regions <- c("Northeast", "North Central", "South", "West")
describe <- function(y) {
  c(n = length(y), mean = mean(y), min = min(y),
    quantile(y, c(.25, .5, .75)), max = max(y))
}
reg <- t(sapply(split(d$rate, d$region), describe))
rownames(reg) <- regions
print(round(rbind(reg, All = describe(d$rate)), 3))
print(sapply(d[c("poverty", "population", "density", "income", "young")], describe))
print(d[c(1, k), c("county_name", "state", "crimes", "population", "rate")])

# Pairwise plots
ink <- "#19374D"
blue <- "#155486"
teal <- "#007D76"
red <- "#B53136"
openPDF <- function(file, height, width=6.5, pt=9.5)
  pdf(file, width=width, height=height, pointsize=pt, useDingbats=FALSE)
closePDF <- function() invisible(dev.off())
pairPlot <- function(file, vars, lab, full = FALSE) {
  openPDF(file, if (full) 6.5 else 3.42, pt=10)
  par(fg = "#B8CDDB", col.axis = ink, col = "#B7CBDA", las = 1,
      mgp = c(1.4, .27, 0), tcl = -.14, cex.axis = if (full) .77 else 1.17)
  scatter <- function(x, y, ...) {
    points(x, y, pch = 16, col = adjustcolor(teal, .42),
           cex = if (full) .32 else .55)
    abline(lm(y ~ x), col = blue, lwd = if (full) .65 else 1.2)
    points(x[k], y[k], pch = 16, col = red, cex = if (full) .46 else .82)
  }
  pearson <- function(x, y, ...) {
    u <- par("usr")
    v <- cor(x, y)
    text(mean(u[1:2]), mean(u[3:4]), sprintf("%.2f", v),
         cex = if (full) 1.22 else 1.65, font = 2,
         col = if (v < 0) "#963C1F" else blue)
  }
  label <- function(x, y, txt, cex, font) text(x, y, txt, cex=cex, font=2, col=ink)
  pairs(vars, text.panel = label, lower.panel = scatter,
        upper.panel = pearson, labels = lab, gap = if (full) .19 else .38,
        cex.labels = if (full) .91 else 1.25, font.labels = 2,
        oma = c(1.75, 2.55, 1.7, 2.55))
  closePDF()
}
raw4 <- data.frame(poverty=d$poverty, popM=d$population/1e6,
                   densityK=d$density/1000, rate=d$rate)
rawLabels <- c("Poverty\n(%)", "Population\n(millions)",
               "Density\n(thousands)", "Crime\nrate")
pairPlot("pairs-raw.pdf", raw4, rawLabels)
rawAll <- cbind(raw4[1:3], d[c("land_area","young","older","physicians",
             "hospitals","crimes","hs","B","U","capita_income","total_income")],
             rate=d$rate)
rawNames <- c("Poverty\n%", "Pop.\nM", "Density\nK", "Area", "Age\n18-34",
              "Age\n65+", "Doctors", "Beds", "Crimes", "High\nschool",
              "BA", "Unemp.", "Income\nper cap.", "Total\nincome", "Crime\nrate")
pairPlot("pairs-raw-all.pdf", rawAll, rawNames, TRUE)
print(round(cor(raw4), 4))
d <- transform(d, P=log2(poverty/5), N=log2(population/200000),
               D=log2(density/300), C=income-20, A=young-28)
vars <- d[c("P", "N", "D", "young", "older", "hs", "B", "U", "income",
            "doctors", "beds", "rate")]
lab <- c("P\nPoverty", "N\nPopulation", "D\nDensity", "Age\n18-34",
         "Age\n65+", "High\nschool", "BA", "Unemp.", "Income",
         "Doctors", "Beds", "Crime\nrate")
focus <- c(1:3, 12)
pairPlot("pairs-focus.pdf", vars[focus], lab[focus])
pairPlot("pairs-all.pdf", vars, lab, TRUE)
print(round(cor(vars[focus]), 4))
print(round(cor(d[c("P", "hs", "B", "U", "income", "doctors", "beds")]), 3))

# Predictor scales
scales <- expand.grid(logP=0:1, logN=0:1, logD=0:1)
scoreScale <- function(i) {
  j <- unlist(scales[i, ]) + 1
  terms3 <- c(c("poverty","P")[j[1]], c("population","N")[j[2]],
              c("density","D")[j[3]])
  rest <- c("C","A","older","B","U","hs","doctors","beds","region")
  m <- lm(reformulate(c(terms3, rest), "rate"), data=d)
  h <- hatvalues(m)
  errors <- resid(m)/(1-h)
  c(R2=summary(m)$r.squared, maxHat=max(h), RMSE=sqrt(mean(errors^2)))
}
scaleTab <- cbind(scales, t(sapply(1:8, scoreScale)))
cat("\nB1b. Same response and covariates across eight scale choices\n")
print(round(scaleTab, 5))

# Initial model and Box-Cox profile
initial <- lm(rate ~ P + N + D + C + A + older + B + U + hs +
                doctors + beds + region, data = d)
cat("\nB2. Initial fit on the rate scale\n")
print(summary(initial))
spread <- function(fit) {
  group <- cut(fitted(fit), quantile(fitted(fit), 0:4/4), include.lowest = TRUE)
  setNames(as.numeric(tapply(resid(fit), group, sd)), paste0("Q", 1:4))
}
print(spread(initial))
bc <- boxcox(initial, lambda = seq(-2, 2, by = .01), plotit = FALSE)
best <- bc$x[which.max(bc$y)]
print(c(best_lambda = best))
show <- which(round(bc$x, 2) %in% c(0, .4, .44, .5, .6, 1))
print(round(cbind(lambda = bc$x[show], logLik = bc$y[show]), 4))
d$root <- sqrt(d$rate)
straight <- update(initial, root ~ .)
print(spread(straight))
full <- update(straight, . ~ . + I(P^2) + I(N^2) + I(D^2) + I(C^2))
n <- nrow(d)
X <- model.matrix(full)
vif <- function(model) {
  x <- model.matrix(model)[,-1,drop=FALSE]
  sapply(colnames(x), function(j) {
    fit <- lm(x[,j] ~ x[,colnames(x)!=j,drop=FALSE])
    1/(1-summary(fit)$r.squared)
  })
}

# Subset selection
grid <- expand.grid(P=0:2, N=0:2, D=0:2, C=0:2, A=0:1, older=0:1,
                    B=0:1, U=0:1, hs=0:1, doctors=0:1, beds=0:1, region=0:1)
squares <- function(v) paste0("I(",names(v),"^2)")[v==2]
columns <- function(v) {
  main <- setdiff(names(v)[v>0],"region")
  ind <- if (v["region"]==1) c("regionNC","regionS","regionW")
  c("(Intercept)", main, ind, squares(v))
}
rhs <- function(i) {
  v <- unlist(grid[i, ])
  reformulate(c(names(v)[v>0], squares(v)), "root")
}
sets <- lapply(seq_len(nrow(grid)), function(i)
  match(columns(unlist(grid[i, ])), colnames(X)))
score <- function(j) {
  f <- lm.fit(X[,j,drop=FALSE], d$root)
  e <- f$residuals
  h <- lm.influence(f, do.coef = FALSE)$hat
  p <- f$rank
  s <- sum(e^2)
  c(p = p, SSE = s, adjR2 = 1 - s / (n-p) / var(d$root),
    AIC = n * log(s/n) + 2*p, BIC = n * log(s/n) + log(n)*p,
    PRESS = sum((e/(1-h))^2))
}
scores <- t(sapply(sets, score))
id <- c(AdjR2 = which.max(scores[, "adjR2"]), AIC = which.min(scores[, "AIC"]),
        BIC = which.min(scores[, "BIC"]), PRESS = which.min(scores[, "PRESS"]))
cat("\nB3. Candidate models and criterion winners\n")
print(nrow(grid))
winners <- grid[id, ]
rownames(winners) <- names(id)
print(winners)
show <- rbind(Linear = scores[which(rowSums(grid == 1) == ncol(grid)), ],
              Full = scores[nrow(grid), ], scores[id, ])
rownames(show) <- c("Linear", "Full", names(id))
print(round(show, 5))
print(head(sort(scores[, "BIC"]), 3))

# Additive model
base <- lm(root ~ P + N + D + C + A + region + I(N^2) + I(D^2) + I(C^2),
            data = d)
aicFit <- update(base, . ~ . + beds)
stopifnot(abs(deviance(base)-scores[id["BIC"],"SSE"])<1e-6)
cat("\nB4. Additive model and 95% intervals\n")
print(summary(base))
print(confint(base))
print(c(SSE = deviance(base), MSE = deviance(base)/df.residual(base)))
press <- scores[id["BIC"],"PRESS"]
print(c(PRESS=unname(press), MSPE=unname(press)/n))

# Nested tests
ic <- function(f) nobs(f)*log(deviance(f)/nobs(f)) + f$rank*log(nobs(f))
compare <- function(small, large, bic=FALSE) {
  t <- anova(small,large)
  res <- c(SSE_R=t$RSS[1], SSE_F=t$RSS[2], q=t$Df[2],
           df=t$Res.Df[2], F=t$F[2], p=t[["Pr(>F)"]][2],
           partialR2=1-t$RSS[2]/t$RSS[1])
  if (bic) c(res,dBIC=ic(large)-ic(small)) else res
}
noRegion <- update(base, . ~ . - region)
noD <- update(base, . ~ . - D - I(D^2))
linear <- update(base, . ~ . - I(N^2) - I(D^2) - I(C^2))
inter <- update(base, . ~ . + P:region)
cubic <- update(base, . ~ . + I(N^3) + I(D^3) + I(C^3))
cat("\nB5. Nested comparisons and examples\n")
print(signif(rbind(squares = compare(linear, base),
   extra = compare(base, full), beds = compare(base, aicFit),
   poverty = compare(update(base, . ~ . - P), base),
   region = compare(noRegion, base), density = compare(noD, base),
   interaction = compare(base, inter), cubic = compare(base, cubic)), 5))
print(anova(noRegion, base))

# Interactions
mods <- c("region", "N", "D", "C", "A")
products <- function(base) {
  eligible <- intersect(mods, attr(terms(base), "term.labels"))
  if (!"P" %in% attr(terms(base), "term.labels")) eligible <- character()
  candidates <- list(none = base)
  for (m in eligible) {
    z <- lapply(candidates, function(f) update(f, paste(". ~ . + P:", m, sep="")))
    names(z) <- paste(names(candidates), m, sep = "+")
    candidates <- c(candidates, z)
  }
  names(candidates) <- sub("^none\\+", "", names(candidates))
  candidates
}
models <- products(base)
values <- vapply(models, ic, numeric(1))
final <- models[[which.min(values)]]
joint <- models[[length(models)]]
cat("\nB5b. Poverty interactions on the square-root scale\n")
print(head(sort(values), 6))
check <- function(f) compare(base,f,TRUE)
print(round(t(sapply(c(models[mods], list(joint = joint)), check)), 5))
regInt <- update(final,. ~ . + P:region)
print(rbind(remaining=compare(final,joint),
            region=compare(final,regInt),
            full=compare(full,update(full,. ~ . + P:N))))
print(summary(final))
noD <- update(final, . ~ . - D - I(D^2))
noRegion <- update(final, . ~ . - region)
print(compare(noD, final))
print(compare(noRegion, final))
print(c(MSE = sigma(final)^2, BIC = ic(final)))
extra <- update(final, . ~ . + I(N^3) + I(D^3) + I(C^3))
print(compare(final, extra))

# Fitted values and diagnostics
profile <- expand.grid(P = 0:1, region = levels(d$region),
                       N = 0, D = 0, C = 0, A = 0)
mu <- predict(final, newdata = profile)
print(data.frame(region = profile$region, poverty = 5 * 2^profile$P,
                 root_fit = mu, mean_rate = mu^2 + sigma(final)^2))
print(c(delta_NE = unname(mu[2]^2 - mu[1]^2),
        delta_South = unname(mu[6]^2 - mu[5]^2)))
b <- coef(final)
print(c(pop_change = unname(b["N"] + b["I(N^2)"]),
        density_change = unname(b["D"] + b["I(D^2)"]),
        income_change = unname(5*b["C"] + 25*b["I(C^2)"])))
print(round(rbind(initial = spread(initial), straight = spread(straight),
                  final = spread(final)), 4))
cat("\nB6. Collinearity, leverage, outliers and influence\n")
print(round(vif(initial), 3))
print(round(vif(full), 3))
print(round(vif(final), 3))
diagnostics <- function(m) {
  list(h=hatvalues(m), r=rstudent(m), cook=cooks.distance(m),
       ff=dffits(m), db=dfbetas(m), delta=dfbeta(m))
}
fin <- diagnostics(final)
h <- fin$h
cd <- fin$cook
tstar <- fin$r
hlim <- 2 * final$rank / n
tlim <- qt(1 - .05/(2*n), df.residual(final) - 1)
print(c(hlim = hlim, high = sum(h > hlim), tlim = tlim,
        extreme = sum(abs(tstar) > tlim), Cook_over_half = sum(cd > .5)))
i <- unique(c(which.max(h), head(order(-cd), 5), which(abs(tstar) > tlim)))
print(data.frame(d[i, c("county_name", "state")], h = h[i],
                 t = tstar[i], Cook = cd[i]))
sens <- update(final, data = d[-k, ])
print(round(cbind(all = coef(final), without_Kings = coef(sens)), 5))
density439 <- compare(update(noD,data=d[-k,]),sens)
print(density439)
print(c(AIC_poverty = unname(coef(aicFit)["P"]),
        cubic_PRESS = sum((resid(extra)/(1-hatvalues(extra)))^2),
        cubic_BIC = ic(extra)))
stateFit <- update(noRegion, . ~ . + factor(state))
print(compare(final, stateFit))
print(c(state_poverty = unname(coef(stateFit)["P"]),
        state_BIC = n * log(deviance(stateFit)/n) + log(n)*stateFit$rank))
print(R.version.string)
print(packageVersion("MASS"))

# Residual plots
page <- function(file, nr, height) {
  openPDF(file,height)
  par(mfrow = c(nr, 2), mar = c(3.2, 3.55, 2, .95), bty = "l",
      mgp = c(2, .55, 0), tcl = -.23, las = 1, cex = 1,
      col.axis = ink, col.lab = ink, fg = ink, cex.axis = .89)
}
heading <- function(txt) {
  mtext(txt, 3, line = .5, adj = 0, font = 2, col = ink, cex = 1)
}
dots <- function(x, y) {
  points(x, y, col = adjustcolor(teal, .53), pch = 16, cex = .56)
  points(x[k], y[k], col = red, pch = 16, cex = .85)
}
resPlot <- function(x, y, lab, title, mark = FALSE) {
  plot(x, y, type = "n", xlab = lab, ylab = "Residual")
  abline(h = 0, lty = 2, col = blue)
  dots(x, y)
  if (mark) text(x[k], y[k], "Kings, NY", pos = 2, cex = .83, col = red)
  heading(title)
}
diagnose <- function(fit, title, xlab) {
  resPlot(fitted(fit), resid(fit), xlab, title, TRUE)
  z <- rstandard(fit)
  q <- qqnorm(z, plot.it = FALSE)
  plot(q$x, z, xlab = "Theoretical normal quantile", type = "n",
       ylab = "Standardized residual")
  abline(0, 1, col = blue, lwd = 1.2)
  dots(q$x, z)
  heading("Normal Q-Q plot")
}
page("before.pdf", 2, 4.72)
diagnose(initial, "A   Original rate", "Fitted rate per 1,000")
diagnose(straight, "B   Square root, same predictors", "Fitted square root of rate")
closePDF()
page("diagnostics.pdf", 1, 2.32)
diagnose(final, "Final residuals vs. fitted values", "Fitted square root of rate")
closePDF()

# Box-Cox and regional profiles
page("power.pdf", 1, 2.50)
par(mar = c(3.2, 4.3, 2, .95), mgp = c(2.95, .55, 0))
ix <- bc$x >= -.10 & bc$x <= 1.01
plot(bc$x[ix], bc$y[ix], type = "l", xlab = "", ylim = c(-890, -812),
     ylab = "Profile log likelihood", col = blue, lwd = 1.6)
mtext(expression(lambda), 1, line = 2, las = 1, col = ink)
segments(best, -900, best, max(bc$y), col = red, lty = 2)
points(best, max(bc$y), col = red, pch = 16)
text(best, max(bc$y), sprintf("%.2f",best), pos = 3, col = red)
heading("C   Box-Cox profile")
par(mar = c(3.2, 3.55, 2, .95), mgp = c(2, .55, 0))
x <- seq(3, 15, length.out = 241)
plot(x, x, xlab = "Poverty (%)", ylab = "Fitted mean per 1,000",
     type = "n", ylim = c(15, 100), xaxt = "n")
axis(1, at = c(3, 5, 7, 10, 12, 15))
for (r in c("NE", "S")) {
  ref <- data.frame(P = log2(x/5), N = 0, D = 0, C = 0, A = 0, region = r)
  j <- which(profile$region == r)
  col <- if (r == "NE") blue else teal
  lines(x, predict(final, ref)^2 + sigma(final)^2, col = col, lwd = 1.75)
  rates <- mu[j]^2 + sigma(final)^2
  points(c(5, 10), rates, col = col, pch = 16)
  text(c(5, 10), rates, sprintf("%.1f", rates), pos = 3, col = col)
}
legend("topleft", c("South", "Northeast"), col = c(teal, blue),
       lwd = 2, bty = "n", cex = .9)
heading("D   Matched county profiles")
closePDF()
e <- resid(final)
page("residuals.pdf", 3, 6.92)
focusVars <- c("P","N","D","C","A")
focusLab <- c("A   Poverty","B   Population","C   Density",
              "D   Income","E   Young adults")
for (j in seq_along(focusVars))
  resPlot(d[[focusVars[j]]], e, focusVars[j], focusLab[j])
hist(e, breaks = seq(-4, 7, .5), xlab = "Residual", ylab = "Counties",
     main = "", col = teal, border = "white")
heading("F   Residual distribution")
closePDF()

# Influence and selection
page("influence.pdf", 1, 2.40)
plot(h, tstar, type = "n", xlab = "Leverage", ylab = "Studentized residual",
     ylim = c(-4.6, 7.6))
abline(h = c(-tlim, tlim), v = hlim, lty = 2, col = blue)
dots(h, tstar)
text(h[k], tstar[k], "Kings, NY", pos = 2, cex = .84, col = red)
i <- which.max(h)
text(h[i], tstar[i], "Los Angeles, CA", pos = 2, cex = .82, col = ink)
heading("A   Leverage and extreme residuals")
plot(d$county_ID, cd, type = "h", col = teal, xlab = "County ID",
     ylab = "Cook's distance", ylim = c(0, 1))
abline(h = .5, lty = 2, col = blue)
points(d$county_ID[k], cd[k], col = red, pch = 16)
text(d$county_ID[k], cd[k], "Kings, NY", pos = 4, col = red, cex = .88)
heading("B   Influence on the fitted model")
closePDF()
page("selection.pdf", 1, 2.65)
for (metric in c("BIC", "PRESS")) {
  lo <- tapply(scores[, metric], scores[, "p"], min)
  x <- as.numeric(names(lo))
  plot(x, lo, type = "b", xlab = "Number of coefficients",
       ylab = metric, col = teal, pch = 16, cex = .75, lwd = 1.3)
  j <- which.min(lo)
  points(x[j], lo[j], pch = 16, cex = 1.1, col = red)
  text(x[j], lo[j], labels = paste("p =", x[j]), pos = 3, col = red)
  heading(paste("Lowest", metric, "at each size"))
}
closePDF()
page("distributions.pdf", 1, 2.40)
hist(d$rate, breaks = seq(0, 300, 10), xlab = "Crimes per 1,000",
     ylab = "Counties", main = "", col = teal, border = "white")
heading("A   Crime rate")
hist(d$poverty, breaks = seq(0, 38, 2), xlab = "Population in poverty (%)",
     ylab = "Counties", main = "", col = blue, border = "white")
heading("B   Poverty")
closePDF()

# Validation by state
size <- lengths(sets)
chooseBIC <- function(x, y) {
  m <- length(y)
  Q <- crossprod(x)
  b <- drop(crossprod(x, y))
  ss <- sum(y^2)
  rss <- vapply(sets, function(j) {
    u <- backsolve(chol(Q[j, j, drop = FALSE]), b[j], transpose = TRUE)
    ss - sum(u^2)
  }, numeric(1))
  stopifnot(all(rss > 0))
  which.min(m * log(rss/m) + size * log(m))
}
countForm <- update(formula(full), crimes ~ . + offset(log(population/1000)))
countFit <- function(data, nb = TRUE, form = countForm) {
  if (nb) {
    z <- glm.nb(form, data = data, control = glm.control(maxit = 80))
    stopifnot(is.null(z$th.warn), z$theta > 0)
  } else {
    z <- glm(form, data = data, family = poisson())
  }
  stopifnot(z$converged)
  z
}
po <- countFit(d, FALSE)
nb <- countFit(d)
disp <- function(m) sum(residuals(m, type = "pearson")^2)/df.residual(m)
cat("\nB7. Count regression and state-blocked prediction\n")
print(c(Poisson = disp(po), NB = disp(nb), theta = nb$theta))
print(coef(nb))

# Held-out predictions
states <- sort(unique(d$state))
G <- length(states)
methods <- c("RawFull", "RootFull", "Poisson", "NB", "RawBIC", "RootBIC",
             "RootInt", "NB_PN", "Root_PN")
pred <- matrix(NA_real_, n, length(methods), dimnames = list(NULL, methods))
chosen <- integer(G)
choice <- character(G)
storeCoef <- function(f) {
  matrix(NA_real_, G, length(coef(f)), dimnames = list(states, names(coef(f))))
}
nbForm <- update(countForm, . ~ . + P:N)
nbInt <- countFit(d, form = nbForm)
rootBeta <- storeCoef(final)
nbBeta <- storeCoef(nbInt)
regional <- storeCoef(inter)
for (g in seq_along(states)) {
  out <- d$state == states[g]
  train <- d[!out, ]
  test <- d[out, ]
  x <- X[!out, , drop = FALSE]
  held <- X[out, , drop = FALSE]
  olsPred <- function(y, root = FALSE, j = seq_len(ncol(x))) {
    fit <- lm.fit(x[, j, drop = FALSE], y)
    mu <- drop(held[, j, drop = FALSE] %*% fit$coefficients)
    if (!root) return(mu)
    mu^2 + sum(fit$residuals^2) / fit$df.residual
  }
  pred[out, 1] <- olsPred(train$rate)
  pred[out, 2] <- olsPred(train$root, TRUE)
  ratePred <- function(f) predict(f,test,type="response")*1000/test$population
  pred[out,3] <- ratePred(countFit(train,FALSE))
  pred[out,4] <- ratePred(countFit(train))
  rawId <- chooseBIC(x, train$rate)
  chosen[g] <- chooseBIC(x, train$root)
  pred[out, 5] <- olsPred(train$rate, FALSE, sets[[rawId]])
  pred[out, 6] <- olsPred(train$root, TRUE, sets[[chosen[g]]])
  pool <- products(lm(rhs(chosen[g]),data=train))
  win <- which.min(vapply(pool, ic, numeric(1)))
  choice[g] <- names(pool)[win]
  fit <- pool[[win]]
  pred[out, 7] <- predict(fit, test)^2 + sigma(fit)^2
  rich <- update(full, . ~ . + P:N, data = train)
  pred[out, 9] <- predict(rich, test)^2 + sigma(rich)^2
  nbg <- countFit(train, form = nbForm)
  pred[out, 8] <- ratePred(nbg)
  rootBeta[g, ] <- coef(update(final, data = train))
  regional[g, ] <- coef(update(inter, data = train))
  nbBeta[g, ] <- coef(nbg)
}
stopifnot(all(is.finite(pred)))
err <- sweep(pred, 1, d$rate)
print(round(rbind(RMSE = sqrt(colMeans(err^2)), MAE = colMeans(abs(err)),
                  bias = colMeans(err), negatives = colSums(pred < 0)), 4))
cat("\nB8. Selection stability and state jackknife intervals\n")
same <- chosen == id["BIC"]
print(c(groups = G, sameBase = sum(same), sameFinal = sum(same & choice == "N")))
print(table(choice))
print(rbind(included = colSums(grid[chosen, ] > 0),
            squared = colSums(grid[chosen, ] == 2)))
jack <- function(b, leave) {
  stopifnot(length(b) == ncol(leave), nrow(leave) == G)
  diff <- sweep(leave, 2, colMeans(leave))
  se <- sqrt((G-1) / G * colSums(diff^2))
  half <- qt(.975, G-1) * se
  cbind(estimate = b, SE = se, low = b-half, high = b+half)
}
j <- jack(coef(final), rootBeta)
print(round(j, 5))
print(round(tail(jack(coef(inter), regional), 3), 4))
print(round(apply(rootBeta[, c("P","P:N")], 2, range), 4))
print(round(coef(stateFit)[c("P","P:N")], 4))

# Matched contrasts
mat <- function(f) matrix(coef(f), nrow=1, dimnames=list(NULL, names(coef(f))))
effects <- function(m) {
  b <- m[, "P"]
  slope <- b + 2*m[, "P:N"]
  z <- m[, "(Intercept)"]
  high <- z + 2*m[, "N"] + 4*m[, "I(N^2)"]
  cbind(slope200 = b, slope800 = slope, slopeDiff = slope-b,
        gap200 = (2*z+b)*b, gap800 = (2*high+slope)*slope)
}
print(round(jack(effects(mat(final))[1, ], effects(rootBeta)), 4))
nbEffects <- function(m) {
  b <- m[, "P"] + m[, "I(P^2)"]
  cbind(RR200 = b, RR800 = b + 2*m[, "P:N"], ratioPerDoubling = m[, "P:N"])
}
jn <- jack(nbEffects(mat(nbInt))[1, ], nbEffects(nbBeta))
print(round(exp(jn[, c("estimate","low","high")]), 4))
print(c(nb_dBIC = BIC(nbInt)-BIC(nb), nb_PN = coef(nbInt)["P:N"]))
print(compare(update(sens, . ~ . - P:N), sens))
print(c(sens_dBIC = ic(sens)-ic(update(sens, . ~ . - P:N))))
ex <- expand.grid(P = 0:1, N = c(0,2), D = 0, C = 0, A = 0, region = "NE")
print(data.frame(ex, meanRate = predict(final, ex)^2 + sigma(final)^2))

# Poverty by population
page("interaction.pdf", 1, 2.75)
for (scale in c("root", "rate")) {
  par(mar = c(3.3, 3.8, 2, 1), mgp = c(2.15, .6, 0))
  x <- seq(-.5, 1.5, length.out = 101)
  limits <- if (scale == "root") c(4.5, 9.4) else c(18, 88)
  label <- if (scale == "root") "Square root of rate" else "Crimes per 1,000"
  plot(x, x, type = "n", xlab = "Poverty (%) on a log scale", ylab = label,
       ylim = limits, xaxt = "n")
  ticks <- c(4, 5, 7, 10, 13)
  axis(1, at = log2(ticks/5), labels = ticks)
  for (v in c(0, 2)) {
    prof <- data.frame(P = x, N = v, D = 0, C = 0, A = 0, region = "NE")
    line <- predict(final, prof)
    if (scale == "rate") line <- line^2 + sigma(final)^2
    col <- if (v == 0) blue else teal
    lines(x, line, col = col, lwd = 1.8, lty = 1 + v/2)
    at <- which(x %in% 0:1)
    points(x[at], line[at], col = col, pch = 16)
  }
  legend("topleft", c("800,000", "200,000"), col = c(teal, blue),
         lty = 2:1, lwd = 1.8, bty = "n", cex = .88)
  heading(if (scale == "root") "A   Fitted slopes" else "B   Mean rates")
}
closePDF()

# County diagnostics
p <- final$rank
ff <- fin$ff
db <- fin$db
limF <- 2*sqrt(p/n)
limB <- 2/sqrt(n)
maxB <- apply(abs(db), 1, max)
fit1 <- function(i) {
  m <- update(final, data=d[-i, ])
  z <- unname(predict(m,d[i, ]))
  c(root=z,rate=z^2+sigma(m)^2)
}
heldOut <- t(vapply(seq_len(n),fit1,numeric(2)))
checkData <- data.frame(d[c("county_ID","county_name","state")],
  observed = d$rate, zFull = fitted(final), zHoldout = heldOut[,1],
  meanFull = fitted(final)^2 + sigma(final)^2, meanHoldout = heldOut[,2],
  leverage = h, t = tstar, Cook = cd, DFFITS = ff, maxAbsDFBETAS = maxB)
write.csv(cbind(checkData, db), "CDI_influence.csv", row.names = FALSE)
cat("\nB9. Influence diagnostics with one county held out at a time\n")
print(round(c(leverage=hlim, studentized=tlim, Cook=.5,
              DFFITS=limF, DFBETAS=limB), 5))
print(c(high=sum(h>hlim), outliers=sum(abs(tstar)>tlim), Cook=sum(cd>.5),
        DFFITS=sum(abs(ff)>limF), anyDFBETAS=sum(maxB>limB)))
print(checkData[c(k, which.max(h)), ])
print(round(cbind(full=coef(final), noKings=coef(sens), DFBETA=fin$delta[k,],
                  DFBETAS=db[k,], flagged=colSums(abs(db)>limB)), 5))
page("holdouts.pdf", 1, 2.48)
for (tag in c("DFFITS", "Maximum absolute DFBETAS")) {
  first <- tag == "DFFITS"
  val <- if (first) ff else maxB
  plot(d$county_ID, val, xlab="County ID", ylab=tag, type="n", main="")
  abline(h=if (first) c(-limF,limF) else limB, lty=2, col=red)
  dots(d$county_ID, val)
  text(d$county_ID[k], val[k], "Kings, NY", pos=4, cex=.85, col=red)
  heading(if (first) "A   Own fitted value" else "B   Individual coefficients")
}
closePDF()

# Kings County sensitivity
small <- d[-k, ]
sensBeta <- t(vapply(states, function(g) {
  coef(update(final, data=small[small$state != g, ]))
}, coef(final)))
ci <- function(m, leave) {
  z <- rbind(mat(m), leave)
  a <- cbind(z[, c("P","regionS","P:N")], effects(z)[, c("gap200","gap800")])
  round(jack(a[1, ], a[-1, ]), 5)
}
cat("\nB10. Primary fit (all 440), then sensitivity fit (439 without Kings)\n")
print(ci(final, rootBeta))
print(ci(sens, sensBeta))
summaryFit <- function(m) {
  c(n=nobs(m), R2=summary(m)$r.squared, adjR2=summary(m)$adj.r.squared,
    MSE=sigma(m)^2, maxVIF=max(vif(m)), dBIC=ic(m)-ic(update(m,.~.-P:N)))
}
print(round(rbind(all=summaryFit(final), noKings=summaryFit(sens)), 5))
print(signif(rbind(density440=compare(noD,final),
  density439=density439,
  region440=compare(noRegion,final),
  region439=compare(update(noRegion,data=small),sens)), 5))
print(round(cbind(ex[,1:2], all=predict(final,ex)^2+sigma(final)^2,
    noKings=predict(sens,ex)^2+sigma(sens)^2), 4))
subID <- chooseBIC(X[-k, ], small$root)
smPool <- products(lm(rhs(subID),data=small))
smIC <- vapply(smPool, ic, numeric(1))
best439 <- smPool[[which.min(smIC)]]
print(head(sort(smIC), 4))
print(round(coef(best439), 5))

# Flagged counties
flag <- which(abs(ff) > limF)
flag <- flag[order(-abs(ff[flag]))]
cat("\nB11. Predictions with each DFFITS-flagged county in and held out\n")
flags <- data.frame(county=gsub("_"," ", d$county_name[flag]),
                    ST=d$state[flag], obs=checkData$observed[flag],
                    all440=checkData$meanFull[flag],
                    other439=checkData$meanHoldout[flag],
                    DFFITS=ff[flag], Cook=cd[flag])
flags[3:7] <- round(flags[3:7], 4)
print(flags, row.names=FALSE)
print(max(abs(flags$all440[-1] - flags$other439[-1])))
countyEffects <- function(m, diag, a, z) {
  h <- diag$h
  r <- diag$r
  f <- diag$ff
  b <- diag$db
  cd <- diag$cook
  lim <- qt(1-.05/(2*n),df.residual(m)-1)
  hit <- abs(f) > 2*sqrt(m$rank/n)
  keep <- hit | abs(r)>lim | cd>.5 | h==max(h)
  ids <- which(keep)
  ids <- ids[order(-abs(f[ids]))]
  cat(sprintf("DFFITS flags %d   High leverage %d   Outliers %d   Cook > 0.5 %d\n",
      sum(hit), sum(h>2*m$rank/n), sum(abs(r)>lim), sum(cd>.5)))
  cat("County, state            Rate+   Rate-    Diff DFFITS  Cook ",
      " Term      Beta+    Beta- DFBETAS\n",sep="")
  for (i in ids) {
    j <- which.max(abs(b[i, ]))
    nm <- paste(gsub("_"," ",d$county_name[i]),d$state[i],sep=", ")
    if (d$state[i]=="DC") nm <- "District of Columbia"
    term <- sub("(Intercept)","Constant",names(coef(m))[j],fixed=TRUE)
    fmt <- "%-24s%6.2f %7.2f %+7.2f %6.2f %5.3f  %-8s%7.4f %8.4f %+7.2f\n"
    cat(sprintf(fmt,nm,a[i],z[i],a[i]-z[i],f[i],cd[i],term,
        coef(m)[j],coef(m)[j]-diag$delta[i,j],b[i,j]))
  }
  print(round(c(Kings_t=unname(r[k]), max_h=max(h),
                Kings_Cook=unname(cd[k])),4))
}
cat("D1. Initial model\n")
ini <- diagnostics(initial)
countyEffects(initial,ini,fitted(initial),
              d$rate-resid(initial)/(1-ini$h))
cat("D2. Final model\n")
countyEffects(final,fin,checkData$meanFull,checkData$meanHoldout)

# Fitted rates
pr <- data.frame(P=0,N=0,D=0,C=0,A=0,region="NE")
examples <- rbind(reference=pr, poverty10=transform(pr,P=1),
                  pop400k=transform(pr,N=1), density600=transform(pr,D=1),
                  income25k=transform(pr,C=5), young33=transform(pr,A=5),
                  NorthCentral=transform(pr,region="NC"),
                  South=transform(pr,region="S"), West=transform(pr,region="W"))
rates <- function(fit) {
  m <- predict(fit, newdata=examples)
  m^2 + sigma(fit)^2
}
mainRate <- rates(final)
sensRate <- rates(sens)
cat("\nB12. Mean rates and differences from the baseline profile\n")
print(round(cbind(mainRate, mainDiff=mainRate-mainRate[1],
                  sensRate, sensDiff=sensRate-sensRate[1]), 4))

# Additional figures
originalX <- cbind(raw4[1:3], vars[4:12])
origLab <- c(rawNames[1:3],lab[4:12])
pairPlot("pairs-all-linear.pdf",originalX,origLab,TRUE)
openPDF("pairs-region.pdf",6.55,pt=9)
par(mfrow=c(4,3), mar=c(2,2.8,1.95,.65), las=1, mgp=c(1.4,.35,0),
    tcl=-.22, cex=1, cex.axis=.84, bty="l", col.axis=ink, fg=ink)
titles <- c("Log poverty (P)", "Log population (N)", "Log density (D)",
            "Age 18-34 (%)", "Age 65+ (%)", "High school (%)",
            "Bachelor's (%)", "Unemployment (%)", "Income ($1,000s)",
            "Doctors per 1,000", "Beds per 1,000", "Crimes per 1,000")
for (i in seq_along(vars)) {
  y <- vars[[i]]
  boxplot(split(y, d$region), col="#D7EDEB", border=blue,
          outline=TRUE, outpch=16, outcex=.47, outcol=teal,
          boxwex=.57, whisklty=1, medlwd=1.6, staplewex=.6)
  points(as.integer(d$region[k]), y[k], pch=16, cex=.78, col=red)
  mtext(titles[i], side=3, adj=0, line=.44, cex=1.0, col=ink, font=2)
}
closePDF()
page("response-spread.pdf", 1, 2.18)
resPlot(fitted(initial), resid(initial), "Fitted crimes per 1,000",
        "A   Original rate", TRUE)
resPlot(fitted(straight), resid(straight), "Fitted square root of rate",
        "B   Square root of rate", TRUE)
closePDF()

# Quadratic and interaction tests
noSquares <- update(final, . ~ . - I(N^2) - I(D^2) - I(C^2))
noProduct <- update(final, . ~ . - P:N)
cat("\nE1. Three squares given the population interaction\n")
print(anova(noSquares, final))
cat("\nE2. Poverty by population given the three squares\n")
print(anova(noProduct, final))
testBlock <- function(reduced,full) compare(reduced,full,TRUE)
cat("\nE3. Nested tests on all 440 counties\n")
blocks <- rbind(
  squares=testBlock(noSquares, final),
  N2=testBlock(update(final, . ~ . - I(N^2)), final),
  D2=testBlock(update(final, . ~ . - I(D^2)), final),
  C2=testBlock(update(final, . ~ . - I(C^2)), final),
  PN=testBlock(noProduct, final),
  allSeven=testBlock(base, joint),
  otherSix=testBlock(final, joint),
  PDgivenPN=testBlock(final, update(final, . ~ . + P:D)),
  PCgivenPN=testBlock(final, update(final, . ~ . + P:C)),
  PAgivenPN=testBlock(final, update(final, . ~ . + P:A)),
  PRgivenPN=testBlock(final, regInt))
print(signif(blocks, 5))
cat("\nE4. Sensitivity check on 439 counties\n")
sensTests <- rbind(
  squares=testBlock(update(sens, . ~ . - I(N^2) - I(D^2) - I(C^2)),sens),
  PN=testBlock(update(sens, . ~ . - P:N),sens))
print(signif(sensTests, 5))

# Observed and fitted rates
y <- d$rate
muRate <- checkData$meanFull
idx <- order(muRate)
rk <- seq_along(idx)
openPDF("final-rates.pdf",1.95,3.48,9)
par(mar=c(2.98,3.65,.38,.8), mgp=c(1.91,.45,0), las=1, tcl=-.20,
    fg=ink, col.axis=ink, col.lab=ink, bty="l", cex.axis=.91)
plot(rk, y[idx], type="n", xlim=c(1,440), ylim=c(0,310), xaxt="n",
     xlab="County rank by fitted rate", ylab="Crimes per 1,000")
axis(1, at=c(1,100,200,300,440))
abline(h=seq(0,300,50), col="#E1E8ED", lwd=.65)
points(rk, y[idx], pch=16, col=adjustcolor(teal,.60), cex=.53)
lines(rk, muRate[idx], col=blue, lwd=1.9)
j <- match(k, idx)
segments(j, muRate[k], j, y[k], col=red, lty=3)
points(j, y[k], pch=16, col=red, cex=.85)
points(j, muRate[k], pch=21, col=blue, bg="white", lwd=1.4)
text(j, y[k], "Kings, NY", pos=2, col=red, cex=.86)
legend("topleft", c("Observed rate","Fitted mean rate"),
       pch=c(16,NA), lty=c(NA,1), lwd=c(NA,1.9), col=c(teal,blue),
       pt.cex=.8, bty="n", cex=.95)
closePDF()

# New York State index counts, 1990 (NCJ 134959, pp. 14 and 16)
alt <- d
alt$crimes[k] <- 202009
alt$rate[k] <- 1000 * alt$crimes[k] / alt$population[k]
alt$root[k] <- sqrt(alt$rate[k])
print(round(c(countyMean=mean(d$rate), pooled=1000*sum(d$crimes)/sum(d$population),
  cityPct=100*d$crimes[k]/711556, KingsNY=alt$rate[k]), 4))
print(intersect(c("Bronx","Kings","New_York","Queens","Richmond"),
                d$county_name[d$state=="NY"]))
profileCI <- function(dat) {
  fit <- update(initial, data=dat, y=TRUE)
  q <- boxcox(fit, lambda=seq(-2,2,.001), plotit=FALSE)
  lim <- range(q$x[q$y >= max(q$y)-qchisq(.95,1)/2])
  c(peak=q$x[which.max(q$y)], low=lim[1], high=lim[2],
    drop50=max(q$y)-q$y[which.min(abs(q$x-.5))])
}
cases <- list(CDI=d, omit=small, NY=alt)
print(round(t(vapply(cases, profileCI, numeric(4))), 4))
nyFit <- update(final, data=alt)
nyBeta <- t(vapply(states, function(g) {
  coef(update(final, data=alt[alt$state!=g, ]))
}, coef(final)))
print(ci(nyFit, nyBeta))
checks <- function(m, dat) {
  z <- predict(m, profile)^2 + sigma(m)^2
  c(S_NE=unname(z[5]-z[1]), density=compare(update(noD,data=dat),m)["p"],
    region=compare(update(noRegion,data=dat),m)["p"],
    dBIC_PN=ic(m)-ic(update(m,.~.-P:N,data=dat)))
}
print(signif(rbind(CDI=checks(final,d), omit=checks(sens,small),
                   NY=checks(nyFit,alt)), 5))
print(signif(c(CookNY=unname(cooks.distance(nyFit)[k]),
               tNY=unname(rstudent(nyFit)[k])),5))
nyPool <- products(lm(rhs(chooseBIC(X,alt$root)), data=alt))
nyIC <- vapply(nyPool, ic, numeric(1))
nyBest <- nyPool[[which.min(nyIC)]]
print(signif(rbind(density=compare(update(noD,data=alt),nyFit),
                   region=compare(update(noRegion,data=alt),nyFit)),5))
print(head(sort(nyIC), 3))
print(round(coef(nyBest), 5))

# G6. State-clustered inference, fixed equation
clusterTest <- function(m, dat) {
  g <- length(unique(dat$state))
  stopifnot(g == 48, nobs(m) == nrow(dat))
  V <- sandwich::vcovCL(m, cluster=dat$state, type="HC1", cadjust=TRUE)
  ct <- lmtest::coeftest(m, vcov.=V, df=g-1)
  tab <- cbind(beta=coef(m), OLS_SE=sqrt(diag(vcov(m))),
               HC1_SE=ct[,2], t=ct[,3], p=ct[,4])
  nm <- c("D", "I(D^2)")
  bD <- coef(m)[nm]
  Fd <- drop(crossprod(bD, solve(V[nm,nm], bD))) / 2
  list(tab=tab, tests=c(PN_p=unname(ct["P:N",4]), density_F=Fd,
                        density_p=pf(Fd,2,g-1,lower.tail=FALSE)))
}
cl <- clusterTest(final,d)
print(signif(cl$tab,5))
print(signif(rbind(CDI=cl$tests, omit=clusterTest(sens,small)$tests,
                   NY=clusterTest(nyFit,alt)$tests),5))
