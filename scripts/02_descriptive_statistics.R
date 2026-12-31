# Step 2. Table 1 and Figures 1-3. Run from the repository root:  Rscript scripts/02_descriptive_statistics.R
library(ggplot2)

d <- read.csv("output/sample_data.csv")
groups <- c("Control", "AD", "HD")
d$disease <- factor(d$disease, levels = groups)
d$sex <- factor(d$sex, levels = c("female", "male"), labels = c("Female", "Male"))
stopifnot(nrow(d) == 624, !anyDuplicated(d$sample_id), !anyNA(d))

# Table 1: n (%) for sex; mean, SD, median and quartiles (R type 7) for numeric variables.
describe <- function(x) c(n = length(x), mean = mean(x), sd = sd(x), median = median(x),
                          q1 = unname(quantile(x, 0.25)), q3 = unname(quantile(x, 0.75)))
variables <- c("age", "neuroimmune_score", "synaptic_score")
numeric_table <- do.call(rbind, lapply(variables, function(v) {
  data.frame(variable = v, disease = groups,
             do.call(rbind, lapply(split(d[[v]], d$disease), describe)), row.names = NULL)
}))
sex_table <- as.data.frame(table(disease = d$disease, sex = d$sex), responseName = "n")
sex_table$percent <- 100 * sex_table$n / ave(sex_table$n, sex_table$disease, FUN = sum)
write.csv(numeric_table, "output/table1_numeric.csv", row.names = FALSE)
write.csv(sex_table, "output/table1_sex.csv", row.names = FALSE)

# Age range shared by all three groups.
ages <- split(d$age, d$disease)
lower <- max(sapply(ages, min))
upper <- min(sapply(ages, max))
cat("Shared age range:", lower, "to", upper, "\n")
print(table(d$disease[d$age >= lower & d$age <= upper]))

# Figure 1: age distribution by group and sex, as a percentage of each group.
d$weight <- 100 / ave(d$age, d$disease, FUN = length)
figure1 <- ggplot(d, aes(age, weight = weight, fill = sex)) +
  geom_histogram(binwidth = 5, boundary = 0, color = "white", linewidth = 0.35) +
  facet_wrap(~ disease) +
  scale_fill_manual(values = c(Female = "#E9C46A", Male = "#299D8F")) +
  labs(x = "Age at death (years)", y = "Within-group percentage", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"))
ggsave("output/figure1_age_sex.png", figure1, width = 10, height = 4.5, dpi = 300, bg = "white")

# Figures 2 and 3: each score by group, and against age.
scores <- c("neuroimmune_score", "synaptic_score")
titles <- c("Neuroimmune score", "Postsynaptic score")
cols <- c("#287D82", "#AD472F", "#4B5BA6")

png("output/figure2_scores.png", width = 1500, height = 690, res = 150)
par(mfrow = c(1, 2), mar = c(4.6, 4.5, 2.5, 1))
set.seed(42)  # reproducible horizontal jitter
for (i in 1:2) {
  y <- d[[scores[i]]]
  boxplot(y ~ d$disease, col = adjustcolor(cols, 0.30), outline = FALSE, ylim = range(y),
          names = paste0(groups, "\n(n=", table(d$disease), ")"),
          xlab = "", ylab = "Mean gene-wise z-score", main = titles[i])
  abline(h = 0, lty = 2, col = "gray55")
  points(jitter(as.numeric(d$disease), amount = 0.16), y,
         pch = 16, col = adjustcolor(cols[d$disease], 0.32), cex = 0.55)
}
invisible(dev.off())

png("output/figure3_scores_by_age.png", width = 1500, height = 730, res = 150)
par(mfrow = c(1, 2), mar = c(4.4, 4.5, 2.5, 1))
for (i in 1:2) {
  y <- d[[scores[i]]]
  plot(d$age, y, type = "n", xlab = "Age at death (years)",
       ylab = "Mean gene-wise z-score", main = titles[i])
  rect(lower, par("usr")[3], upper, par("usr")[4], col = "#EFF2F5", border = NA)
  points(d$age, y, pch = 16, col = adjustcolor(cols[d$disease], 0.48), cex = 0.63)
  legend("bottomleft", legend = groups, col = cols, pch = 16, bty = "n", cex = 0.77)
}
invisible(dev.off())
