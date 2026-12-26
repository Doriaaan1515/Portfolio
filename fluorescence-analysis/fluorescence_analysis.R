# Fluorescence Data Analysis in R
#
# The data used for this analysis was previously processed using Python. I used R to perform the statistical calculations and compare the results.


# 1. Importing the dataset

data <- read.csv("processed_fluorescence.csv")

print(head(data))
print(dim(data))


# 2. Descriptive statistics

groups <- split(
    data,
    list(data$concentration_uM, data$gain),
    drop = TRUE
)

summary_R <- do.call(rbind, lapply(groups, function(group) {

    values <- na.omit(group$fluorescence)

    mean_value <- mean(values)
    sd_value <- sd(values)

    data.frame(
        concentration_uM = group$concentration_uM[1],
        gain = group$gain[1],
        valid = length(values),
        mean_intensity = mean_value,
        sd = sd_value,
        cv_percent = (sd_value / mean_value) * 100
    )
}))

summary_R <- summary_R[
    order(summary_R$concentration_uM, summary_R$gain),
]

rownames(summary_R) <- NULL

print(summary_R)


# 3. Linear regression
#
# I performed linear regression separately for each gain to see if the results are similar to those obtained using Python.

regression_R <- data.frame()

for (g in c(50, 60, 70, 80)) {

    group <- subset(
        summary_R,
        gain == g & valid > 0
    )

    model <- lm(
        mean_intensity ~ concentration_uM,
        data = group
    )

    regression_R <- rbind(
        regression_R,
        data.frame(
            gain = g,
            slope = unname(coef(model)[2]),
            intercept = unname(coef(model)[1]),
            R_squared = summary(model)$r.squared
        )
    )
}

print(regression_R)


# 4. Data visualization
#
# To see how the fluorescence signal changes with concentration at different gain levels, I plotted the mean fluorescence intensity for each gain.

png(
    "R_calibration.png",
    width = 2400,
    height = 1500,
    res = 250
)

colors <- c("blue", "orange", "darkgreen", "red")

plot(
    NA,
    xlim = range(summary_R$concentration_uM),
    ylim = c(
        0,
        max(summary_R$mean_intensity, na.rm = TRUE)
    ),
    xlab = "Fluorescein concentration (µM)",
    ylab = "Fluorescence intensity (a.u.)",
    main = "Fluorescence Calibration Curves"
)

for (i in seq_along(c(50, 60, 70, 80))) {

    g <- c(50, 60, 70, 80)[i]

    group <- subset(
        summary_R,
        gain == g & valid > 0
    )

    lines(
        group$concentration_uM,
        group$mean_intensity,
        type = "b",
        pch = 19,
        col = colors[i]
    )
}

legend(
    "topleft",
    legend = paste("Gain", c(50, 60, 70, 80)),
    col = colors,
    lty = 1,
    pch = 19
)

dev.off()


# 5. Exporting results

write.csv(
    summary_R,
    "R_summary.csv",
    row.names = FALSE
)

write.csv(
    regression_R,
    "R_regression.csv",
    row.names = FALSE
)

print("R analysis is complete!")
