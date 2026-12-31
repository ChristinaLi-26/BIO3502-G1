# Step 3. Coding, age centering, screening for unusual values (Table 2) and rechecks.
# Run from the repository root:  Rscript scripts/03_preprocessing.R [series_matrix.txt.gz] [annotation.tsv]
args <- commandArgs(trailingOnly = TRUE)
matrix_file <- if (length(args) >= 1) args[1] else "data/GSE33000_series_matrix.txt.gz"
annotation_file <- if (length(args) >= 2) args[2] else "data/GPL4372_annotation.tsv"

d <- read.csv("output/sample_data.csv")
d$disease <- factor(d$disease, levels = c("Control", "AD", "HD"))          # Control = reference
d$sex <- factor(d$sex, levels = c("female", "male"), labels = c("Female", "Male"))
stopifnot(!anyNA(d), !anyDuplicated(d$sample_id))
center <- mean(d$age)
d$age_centered <- d$age - center
cat("Age centering constant:", format(center, digits = 9), " range:", range(d$age), "\n")

# Screens: mean +/- 3 SD and 1.5 x IQR, in the full cohort and within each group.
variables <- c("age", "neuroimmune_score", "synaptic_score")
rules <- list(
  mean_3sd = function(x) mean(x) + c(-3, 3) * sd(x),
  iqr_1.5  = function(x) quantile(x, c(0.25, 0.75), type = 7) + c(-1.5, 1.5) * IQR(x, type = 7)
)
counts <- NULL
flagged <- setNames(vector("list", length(variables)), variables)
for (v in variables) {
  for (rule in names(rules)) {
    for (scope in c("cohort", levels(d$disease))) {
      rows <- if (scope == "cohort") seq_len(nrow(d)) else which(d$disease == scope)
      limits <- rules[[rule]](d[[v]][rows])
      hit <- rows[d[[v]][rows] < limits[1] | d[[v]][rows] > limits[2]]
      flagged[[v]] <- union(flagged[[v]], d$sample_id[hit])
      counts <- rbind(counts, data.frame(variable = v, screen = rule, scope = scope,
                                         flagged = length(hit)))
    }
  }
}
# Scores outside the plotting range used for the first score figure.
for (v in variables[-1]) flagged[[v]] <- union(flagged[[v]], d$sample_id[abs(d[[v]]) > 1])
for (v in variables) d[[paste0("flag_", v)]] <- d$sample_id %in% flagged[[v]]
all_flagged <- Reduce(union, flagged)
extreme <- d[abs(d$neuroimmune_score) > 1 | abs(d$synaptic_score) > 1, ]
print(counts, row.names = FALSE)
cat("Distinct flagged per variable:", lengths(flagged), " total:", length(all_flagged), "\n")
print(extreme[c("sample_id", "disease", "age", "sex", variables[-1])], row.names = FALSE)

# Recheck flagged specimens: rebuild their gene medians from the probe values.
probes <- read.delim(gzfile(matrix_file), comment.char = "!", check.names = FALSE,
                     colClasses = c(ID_REF = "character"))
annotation <- read.delim(annotation_file, colClasses = "character")
entrez <- trimws(annotation$EntrezGeneID[match(probes$ID_REF, annotation$ID)])
keep <- grepl("^[1-9][0-9]*$", entrez)          # exactly one Entrez Gene ID
genes <- read.csv("output/gene_expression.csv", check.names = FALSE)
rows_by_gene <- split(which(keep), entrez[keep])
rows_by_gene <- rows_by_gene[as.character(genes$EntrezGeneID)]
array_check <- do.call(rbind, lapply(all_flagged, function(id) {
  p <- probes[[id]]
  rebuilt <- vapply(rows_by_gene, function(i) median(p[i], na.rm = TRUE), 0)
  data.frame(sample_id = id, probe_median = median(p, na.rm = TRUE),
             probe_iqr = IQR(p, na.rm = TRUE), probes_missing = sum(is.na(p)),
             gene_medians_match = isTRUE(all.equal(unname(rebuilt), genes[[id]], tolerance = 1e-12)))
}))
stopifnot(all(array_check$gene_medians_match))
cat("Gene medians reproduced for all", nrow(array_check), "flagged specimens\n")

# All specimens are retained; flags allow refits without them.
write.csv(d, "output/model_ready.csv", row.names = FALSE)
write.csv(counts, "output/table2_screen_counts.csv", row.names = FALSE)
write.csv(array_check, "output/flagged_array_check.csv", row.names = FALSE)
