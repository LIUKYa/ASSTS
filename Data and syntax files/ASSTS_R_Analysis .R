# 00. Input, scoring keys and output ----

# RStudio: Source this file and select the analysis .sav.
# CLI: Rscript ASSTS_R_Analysis.R analysis.sav
required_packages <- c("foreign", "lavaan", "EGAnet", "semTools")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
  unavailable <- missing_packages[!vapply(missing_packages, requireNamespace,
                                          logical(1), quietly = TRUE)]
  if (length(unavailable)) {
    stop("Unable to load these packages after installation: ",
         paste(unavailable, collapse = ", "), ". See the installation messages above.")
  }
}
ega_version <- as.character(utils::packageVersion("EGAnet"))
if (ega_version != "2.4.1") {
  message("Installed EGAnet version: ", ega_version, ". The reviewed analysis used 2.4.1.")
}

# Input codes: Random_grouping 1 = exploratory, 2 = confirmatory;
# Q1 1 = boys, 2 = girls, 3 = preferred not to disclose.
args <- commandArgs(trailingOnly = TRUE)
sav_file <- if (length(args)) args[1] else file.choose()
sav_file <- normalizePath(sav_file, mustWork = TRUE)
dat <- foreign::read.spss(sav_file, to.data.frame = TRUE, use.value.labels = FALSE,
                          use.missings = TRUE, trim.factor.names = TRUE)

orig <- paste0("item", 1:36)
final <- paste0("final_item", 1:30)
pab <- paste0("Q", 42:61)
items <- paste0("Item", 1:30)
scales <- c("PST", "AST", "NVT", "TMT", "ACT", "FRT")
key <- list(PST = c(7, 11, 13, 17, 18), AST = c(3, 5, 9, 15, 21, 30),
            NVT = c(2, 10, 22, 27, 28), TMT = c(1, 6, 12, 25),
            ACT = c(16, 19, 20, 26, 29), FRT = c(4, 8, 14, 23, 24))
name_communities <- function(wc) {
  ids <- sort(unique(as.integer(wc)))
  labels <- vapply(ids, function(id) {
    member <- names(wc)[wc == id]
    match_scale <- scales[vapply(key, function(i) setequal(member, items[i]), logical(1))]
    if (length(match_scale) == 1L) match_scale else paste("Community", id)
  }, character(1))
  setNames(labels, ids)
}
# Within each subscale, the original items follow the ordered questionnaire.
key36 <- list(PST = c(20, 21, 8, 16, 14, 3), AST = c(36, 25, 18, 4, 6, 11),
              NVT = c(12, 2, 13, 32, 26, 33), TMT = c(30, 15, 1, 22, 7, 9),
              ACT = c(34, 35, 23, 24, 19, 31), FRT = c(5, 10, 27, 29, 28, 17))
pab_key <- list(PT = c(42, 49, 53, 56), PO = c(45, 47, 51),
                AT = c(44, 48, 52, 55, 59), AO = c(43, 46, 50, 54, 57, 58, 60, 61))
dropped <- c(3, 9, 12, 22, 27, 34)
retained_orig <- setdiff(seq_len(36), dropped)
required <- c("index", "Random_grouping", "Q1", "Q2", "Q3", "Q4", "Q5", orig, pab)
stopifnot(all(required %in% names(dat)), !anyNA(dat$index), !anyDuplicated(dat$index))
if (!any(final %in% names(dat))) dat[final] <- dat[orig[retained_orig]]
stopifnot(all(final %in% names(dat)),
          all(vapply(dat[c(orig, final, pab)], is.numeric, logical(1))),
          all(as.matrix(dat[c(orig, final, pab)]) %in% 1:5),
          all(as.matrix(dat[final]) == as.matrix(dat[orig[retained_orig]])),
          setequal(dat$Random_grouping, 1:2), all(dat$Q1 %in% 1:3))
is_efa <- dat$Random_grouping == 1L
is_cfa <- dat$Random_grouping == 2L
efa36 <- dat[is_efa, orig, drop = FALSE]
efa30 <- dat[is_efa, final, drop = FALSE]
cfa_data <- dat[is_cfa, final, drop = FALSE]

out_dir <- tempfile(paste0("ASSTS_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
                    tmpdir = dirname(sav_file))
stopifnot(dir.create(out_dir))
message("Results: ", out_dir)
report <- function(x, name) {
  write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
  print(x, row.names = FALSE)
  invisible(x)
}
matrix_csv <- function(x, name) {
  write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = TRUE)
}
seed_main <- 20261215L
B_ega <- 5000L
B_ci <- 2000L
# Preserve the source identifier and the SPSS file label (including simulation labels).
header <- readBin(sav_file, "raw", n = 173L)
label_bytes <- header[110:173]
source_label <- trimws(iconv(rawToChar(label_bytes[label_bytes != as.raw(0)]),
                             from = "", to = "UTF-8", sub = "?"))
report(data.frame(File = basename(sav_file), MD5 = unname(tools::md5sum(sav_file)),
                  SPSS_label = source_label, N = nrow(dat), EFA = sum(is_efa),
                  CFA = sum(is_cfa)), "00_input")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "00_session_start.txt"))

# 01. Sample characteristics and split comparisons ----

summ_age <- function(v) c(N = length(v), Mean = mean(v), SD = sd(v),
                          Min = min(v), Max = max(v))
age <- rbind(Full = summ_age(dat$Q2), EFA = summ_age(dat$Q2[is_efa]),
             CFA = summ_age(dat$Q2[is_cfa]))
report(data.frame(Sample = rownames(age), age), "01_age")
split_group <- factor(dat$Random_grouping, 1:2, c("EFA", "CFA"))
categorical <- function(v, name, exact) {
  tab <- table(v, split_group)
  test <- if (exact) fisher.test(tab, workspace = 1e7) else chisq.test(tab, correct = FALSE)
  data.frame(Variable = name, Level = rownames(tab), Full = rowSums(tab),
             Full_pct = 100 * rowSums(tab) / sum(tab), EFA = tab[, 1],
             EFA_pct = 100 * tab[, 1] / sum(tab[, 1]), CFA = tab[, 2],
             CFA_pct = 100 * tab[, 2] / sum(tab[, 2]), p = test$p.value)
}
report(rbind(categorical(dat$Q2, "Age", TRUE), categorical(dat$Q1, "Gender", FALSE),
             categorical(dat$Q3, "Grade", TRUE), categorical(dat$Q5, "Frequency", FALSE)),
       "01_demographics")
sport_patterns <- c(Track_running = "\u8dd1|\u7530\u5f84|[0-9]+\u7c73|\u63a5\u529b|\u8df3\u8fdc|\u8df3\u9ad8",
                    Badminton = "\u7fbd\u6bdb", Basketball = "\u7bee\u7403|\u84dd\u7403",
                    Rope_skipping = "\u8df3\u7ef3", Table_tennis = "\u4e52",
                    Football = "\u8db3\u7403", Shooting = "\u5c04\u51fb", Swimming = "\u6e38\u6cf3",
                    Other_specified = "\u6500\u5ca9|\u6392\u7403|\u62d4\u6cb3|\u62f3|\u6563\u6253|\u5065\u7f8e|\u5566\u5566|\u745c\u4f3d|\u6563\u6b65")
sport <- vapply(sport_patterns, function(p) grepl(p, trimws(dat$Q4)), logical(nrow(dat)))
sport_table <- data.frame(Sport = colnames(sport), Full = colSums(sport),
                          EFA = colSums(sport[is_efa, , drop = FALSE]),
                          CFA = colSums(sport[is_cfa, , drop = FALSE]))
sport_table$Full_pct <- 100 * sport_table$Full / nrow(dat)
sport_table$EFA_pct <- 100 * sport_table$EFA / sum(is_efa)
sport_table$CFA_pct <- 100 * sport_table$CFA / sum(is_cfa)
report(sport_table, "01_sports")
print(table(Categories_per_participant = rowSums(sport)))

# 02. Item analysis and internal consistency for the initial pool ----

raw_alpha <- function(x) {
  k <- ncol(x)
  k / (k - 1) * (1 - sum(diag(cov(x))) / var(rowSums(x)))
}
item_descriptives <- function(x) {
  n <- length(x)
  z <- (x - mean(x)) / sd(x)
  c(Mean = mean(x), SD = sd(x), Min = min(x), Max = max(x),
    Skewness = n * sum(z^3) / ((n - 1) * (n - 2)),
    Excess_kurtosis = n * (n + 1) * sum(z^4) / ((n - 1) * (n - 2) * (n - 3)) -
      3 * (n - 1)^2 / ((n - 2) * (n - 3)))
}
for (sample_name in c("Full", "EFA")) {
  x <- if (sample_name == "Full") dat[orig] else efa36
  report(data.frame(Item = names(x), t(vapply(x, item_descriptives, numeric(6)))),
         paste0("02_item_descriptives_", sample_name))
}
item_stats <- do.call(rbind, lapply(scales, function(s) {
  x <- efa36[orig[key36[[s]]]]
  total <- rowSums(x)
  alpha <- raw_alpha(x)
  r <- cor(x)
  do.call(rbind, lapply(names(x), function(item) {
    rest <- total - x[[item]]
    bounds <- quantile(rest, c(.27, .73), type = 1, names = FALSE)
    stopifnot(bounds[1] < bounds[2])
    high <- x[[item]][rest >= bounds[2]]
    low <- x[[item]][rest <= bounds[1]]
    nh <- length(high)
    nl <- length(low)
    tt <- t.test(high, low, var.equal = FALSE)
    pooled_sd <- sqrt(((nh - 1) * var(high) + (nl - 1) * var(low)) / (nh + nl - 2))
    data.frame(Subscale = s, Item = item, CITC = cor(x[[item]], rest),
               Mean_interitem_r = mean(r[upper.tri(r)]), Alpha = alpha,
               Alpha_deleted = raw_alpha(x[setdiff(names(x), item)]),
               n_high = nh, n_low = nl, m_high = mean(high), m_low = mean(low),
               t_w = unname(tt$statistic), df_w = unname(tt$parameter),
               cohen_d = (mean(high) - mean(low)) / pooled_sd, p = tt$p.value)
  }))
}))
item_stats <- item_stats[match(orig, item_stats$Item), ]
item_stats$p_holm <- p.adjust(item_stats$p, "holm")
report(item_stats, "02_item_analysis")
report(data.frame(Subscale = scales,
                  Alpha_EFA = sapply(key, function(i) raw_alpha(efa30[final[i]])),
                  Alpha_CFA = sapply(key, function(i) raw_alpha(cfa_data[final[i]]))),
       "02_final_subscale_alpha")

# 03. Common-factor permutation parallel analysis: 36 then 30 items ----

parallel_analysis <- function(x, seed, repetitions = 5000L) {
  smc_eigen <- function(z) {
    r <- cor(z)
    diag(r) <- 1 - 1 / diag(chol2inv(chol(r)))
    eigen(r, symmetric = TRUE, only.values = TRUE)$values
  }
  observed <- smc_eigen(x)
  set.seed(seed)
  permuted <- replicate(repetitions, smc_eigen(vapply(x, sample, numeric(nrow(x)))))
  p95 <- apply(permuted, 1, quantile, probs = .95, type = 7, names = FALSE)
  above <- observed > p95
  retained <- match(FALSE, above, nomatch = length(above) + 1L) - 1L
  data.frame(Factor = seq_along(observed), Observed = observed, Permutation_P95 = p95,
             Above_P95 = above, Retained = seq_along(observed) <= retained)
}
pa36 <- parallel_analysis(efa36[orig[unlist(key36, use.names = FALSE)]], 20261251L)
pa30 <- parallel_analysis(efa30, 20261245L)
report(pa36, "03_PA36")
report(pa30, "03_PA30")

# 04. Principal axis factoring and Promax rotation: 36 then 30 items ----

paf <- function(x, groups, tag) {
  r <- cor(x)
  inv <- solve(r)
  partial <- cov2cor(inv)
  off <- upper.tri(r)
  kmo <- sum(r[off]^2) / (sum(r[off]^2) + sum(partial[off]^2))
  p <- ncol(x)
  df <- p * (p - 1) / 2
  chi <- -(nrow(x) - 1 - (2 * p + 5) / 6) * as.numeric(determinant(r)$modulus)
  initial_eigen <- eigen(r, symmetric = TRUE, only.values = TRUE)$values
  h0 <- 1 - 1 / diag(inv)
  h <- h0
  reduced <- r
  for (iteration in 1:100) {
    diag(reduced) <- h
    e <- eigen(reduced, symmetric = TRUE)
    stopifnot(all(e$values[1:6] > 0))
    loading <- sweep(e$vectors[, 1:6], 2, sqrt(e$values[1:6]), "*")
    next_h <- rowSums(loading^2)
    delta <- max(abs(next_h - h))
    h <- next_h
    if (delta < .001) break
  }
  stopifnot(delta < .001)
  orthogonal <- unclass(varimax(loading, normalize = TRUE, eps = 1e-9)$loadings)
  normalized <- orthogonal / sqrt(rowSums(orthogonal^2))
  target <- normalized * abs(normalized)^3
  transform <- qr.coef(qr(orthogonal), target)
  transform <- sweep(transform, 2, sqrt(diag(solve(crossprod(transform)))), "*")
  pattern <- orthogonal %*% transform
  # Orient arbitrary signs for readability; columns remain in the rotation's order.
  signs <- sign(pattern[cbind(apply(abs(pattern), 2, which.max), 1:6)])
  pattern <- sweep(pattern, 2, signs, "*")
  phi <- solve(crossprod(transform)) * outer(signs, signs)
  structure_matrix <- pattern %*% phi
  rownames(pattern) <- rownames(structure_matrix) <- names(x)
  colnames(pattern) <- colnames(structure_matrix) <- paste0("F", 1:6)
  dimnames(phi) <- list(colnames(pattern), colnames(pattern))
  matrix_csv(pattern, paste0(tag, "_pattern"))
  matrix_csv(structure_matrix, paste0(tag, "_structure"))
  matrix_csv(phi, paste0(tag, "_phi"))
  # Match factor columns to the intended subscales only when the best matches are unique.
  matched <- vapply(groups, function(g) which.max(colMeans(abs(pattern[g, , drop = FALSE]))), integer(1))
  if (!anyDuplicated(matched)) {
    direction <- vapply(names(groups), function(s)
      sign(mean(pattern[groups[[s]], matched[[s]]])), numeric(1))
    named_pattern <- sweep(pattern[, matched, drop = FALSE], 2, direction, "*")
    named_phi <- phi[matched, matched, drop = FALSE] * outer(direction, direction)
    colnames(named_pattern) <- names(groups)
    dimnames(named_phi) <- list(names(groups), names(groups))
    target_col <- integer(p)
    for (j in seq_along(groups)) target_col[groups[[j]]] <- j
    target_value <- named_pattern[cbind(seq_len(p), target_col)]
    cross <- abs(named_pattern)
    cross[cbind(seq_len(p), target_col)] <- 0
    max_cross <- apply(cross, 1, max)
    report(data.frame(Item = names(x), Intended = names(groups)[target_col], named_pattern,
                      Target_loading = target_value, Max_abs_cross_loading = max_cross,
                      Target_minus_cross = abs(target_value) - max_cross, h2 = h),
           paste0(tag, "_item_review"))
    matrix_csv(named_phi, paste0(tag, "_named_factor_correlations"))
  }
  report(data.frame(Item = names(x), Initial = h0, Extraction = h), paste0(tag, "_h2"))
  report(data.frame(Factor = 1:p, Initial_eigenvalue = initial_eigen,
                    Extracted_SS = c(e$values[1:6], rep(NA_real_, p - 6)),
                    Extracted_pct = c(100 * e$values[1:6] / p, rep(NA_real_, p - 6))),
         paste0(tag, "_variance"))
  report(data.frame(N = nrow(x), Items = p, KMO = kmo, Bartlett_chisq = chi, df = df,
                    p = pchisq(chi, df, lower.tail = FALSE), Iterations = iteration,
                    Cumulative_extracted_pct = 100 * sum(h) / p), paste0(tag, "_summary"))
  invisible(list(pattern = pattern, phi = phi, structure = structure_matrix, h2 = h))
}
efa36_fit <- paf(efa36, key36, "04_EFA36")
efa30_fit <- paf(efa30, key, "04_EFA30")

# 05. Exploratory graph analysis and signed edges ----

ega_data <- efa30
names(ega_data) <- items
set.seed(seed_main)
ega30 <- EGAnet::EGA(
  data = ega_data, corr = "auto", ordinal.categories = 5, model = "glasso",
  gamma = .50, algorithm = "walktrap", seed = seed_main, plot.EGA = FALSE
)
W <- ega30$network[items, items, drop = FALSE]
stopifnot(isSymmetric(unname(W)), all(is.finite(W)))
community <- setNames(as.integer(ega30$wc[items]), items)
stopifnot(!anyNA(community))
intended <- setNames(character(30), items)
for (s in scales) intended[items[key[[s]]]] <- s
community_names <- name_communities(community)
report(data.frame(Item = items, Intended = unname(intended), Community = unname(community),
                  Empirical_label = unname(community_names[as.character(community)])),
       "05_EGA_membership")
ij <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
edges <- data.frame(Item_1 = rownames(W)[ij[, 1]], Item_2 = colnames(W)[ij[, 2]], Weight = W[ij])
matrix_csv(W, "05_EGA_network")
report(edges, "05_EGA_edges")
report(data.frame(N = nrow(ega_data), Communities = ega30$n.dim, Positive = sum(edges$Weight > 0),
                  Negative = sum(edges$Weight < 0)), "05_EGA_summary")
if (any(edges$Weight < 0)) print(edges[which.min(edges$Weight), , drop = FALSE])
saveRDS(ega30, file.path(out_dir, "05_ega30.rds"))

# 06. Bootstrap EGA, dimension count and exact 30-item partition ----

set.seed(seed_main)
boot30 <- EGAnet::bootEGA(
  data = ega_data, corr = "auto", ordinal.categories = 5, model = "glasso",
  gamma = .50, algorithm = "walktrap", iter = B_ega, type = "resampling",
  ncores = 1, seed = seed_main, plot.itemStability = FALSE, verbose = TRUE
)
saveRDS(boot30, file.path(out_dir, "06_boot30.rds"))
k <- boot30$boot.ndim
members <- boot30$boot.wc
stopifnot(length(k) == B_ega, !anyNA(k), nrow(members) == B_ega,
          setequal(colnames(members), items))
members <- members[, items, drop = FALSE]
partition_key <- function(v) match(v, unique(v))
ref_key <- partition_key(community)
exact_match <- apply(members, 1, function(z) !anyNA(z) && identical(partition_key(z), ref_key))
freq <- as.data.frame(table(Communities = k))
freq$Percent <- 100 * freq$Freq / B_ega
report(freq, "06_community_counts")
counts <- c(sum(k == 6L), sum(exact_match), sum(!complete.cases(members)))
report(data.frame(Result = c("Six communities", "Exact 30-item partition", "Incomplete partition"),
                  Count = counts, Total = B_ega, Percent = 100 * counts / B_ega),
       "06_partition_replication")

# 07. Structural consistency and item stability ----

stability <- EGAnet::dimensionStability(boot30, IS.plot = FALSE)
boot_ref <- boot30$EGA$wc[items]
names(boot_ref) <- items
stopifnot(identical(partition_key(boot_ref), ref_key))
boot_labels <- name_communities(boot_ref)
dimension_replication <- stability$dimension.stability$structural.consistency
item_replication <- stability$item.stability$item.stability$empirical.dimensions
stopifnot(setequal(names(dimension_replication), names(boot_labels)), setequal(names(item_replication), items),
          all(is.finite(dimension_replication)), all(is.finite(item_replication)))
dimension_table <- data.frame(Subscale = unname(boot_labels[names(dimension_replication)]),
                              Structural_consistency_pct = 100 * unname(dimension_replication))
item_table <- data.frame(Item = items, Subscale = unname(intended[items]),
                         Community = unname(community[items]),
                         Item_stability_pct = 100 * unname(item_replication[items]))
report(dimension_table, "07_dimension_stability")
report(item_table, "07_item_stability")

# 08. Figure 1: fixed edge colors, weight-dependent line widths ----

# After Section 00, reuse ega30 from memory or load the saved object to redraw only Figure 1:
# ega30 <- readRDS(file.choose())  # Select 05_ega30.rds.
scale_titles <- c(PST = "Prosocial tendency", AST = "Antisocial tendency",
                  NVT = "Nervousness tendency", TMT = "Teamwork tendency",
                  ACT = "Achievement tendency", FRT = "Friendship tendency")
fills <- c(PST = "#FAA29B", AST = "#BDEBF5", NVT = "#E1ECB9",
           TMT = "#F6C588", ACT = "#FDE57E", FRT = "#DC9FE1")
borders <- c(PST = "#C6534B", AST = "#4898AA", NVT = "#8C9E40",
             TMT = "#CB822C", ACT = "#C19E18", FRT = "#A24BAB")
export_plot <- function(stem, width, height, draw) {
  file <- file.path(out_dir, stem)
  png(paste0(file, ".png"), width = width, height = height, units = "in",
      res = 300, pointsize = 12, bg = "white")
  tryCatch(draw(), finally = dev.off())
  pdf(paste0(file, ".pdf"), width = width, height = height, pointsize = 12,
      useDingbats = FALSE, bg = "white")
  tryCatch(draw(), finally = dev.off())
}

draw_ega_network <- function(ega) {
  W <- ega$network[items, items, drop = FALSE]
  wc <- setNames(as.integer(ega$wc[items]), items)
  labels <- name_communities(wc)
  node_label <- unname(labels[as.character(wc)])
  other <- setdiff(unname(labels), scales)
  extra <- setNames(grDevices::hcl.colors(length(other), "Dark 3"), other)
  palette <- c(fills, extra)
  rim <- c(borders, extra)
  legend_labels <- c(intersect(scales, unname(labels)), other)
  titles <- c(scale_titles, setNames(other, other))

  # Fixed node coordinates in final item order, as in the manuscript figure.
  x <- c(234,364,508,45,614,337,468,55,692,457,524,197,585,157,740,
         79,532,392,209,113,631,375,54,204,307,215,516,406,193,715)
  y <- 641 - c(58,461,355,179,312,38,148,243,276,502,79,127,140,238,339,
               423,204,236,411,506,408,532,312,299,136,495,564,604,567,409)
  ij <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  weight <- W[ij]
  par(mar = rep(0, 4), family = "sans", lend = "round", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 997), c(0, 641), asp = 1)
  if (length(weight)) {
    edge_color <- ifelse(weight > 0, "#367C52", "#C64949")
    edge_width <- 0.45 + 4 * abs(weight) / max(abs(weight))
    order_w <- order(abs(weight))
    a <- ij[order_w, 1]
    b <- ij[order_w, 2]
    segments(x[a], y[a], x[b], y[b], col = edge_color[order_w], lwd = edge_width[order_w])
  }
  symbols(x, y, circles = rep(21, length(x)), inches = FALSE, add = TRUE,
          fg = unname(rim[node_label]), bg = unname(palette[node_label]), lwd = 1.2)
  text(x, y, items, cex = .69)
  ly <- seq(463, 185, length.out = length(legend_labels))
  symbols(rep(812, length(ly)), ly, circles = rep(14, length(ly)),
          inches = FALSE, add = TRUE, fg = unname(rim[legend_labels]),
          bg = unname(palette[legend_labels]), lwd = 1)
  text(840, ly, unname(titles[legend_labels]), adj = 0, cex = .76)
}
export_plot("Figure_1_EGA_fixed_colors", 10.5, 6.75, function() draw_ega_network(ega30))

# 09. Figure B1: bootstrap item stability ----

draw_item_stability <- function(d) {
  d$Subscale <- as.character(d$Subscale)
  stopifnot(nrow(d) == 30, setequal(d$Item, items), all(d$Subscale %in% scales),
            all(is.finite(d$Item_stability_pct)), all(d$Item_stability_pct >= 0),
            all(d$Item_stability_pct <= 100))
  d <- d[order(match(d$Subscale, scales), as.integer(sub("^Item", "", d$Item))), ]
  stability <- d$Item_stability_pct / 100
  groups <- match(d$Subscale, scales)
  y <- rev(seq_len(nrow(d))) + .50 * (length(scales) - groups)
  top <- max(y)
  par(mar = c(.25, .25, .2, .25), family = "sans", bg = "white",
      xaxs = "i", yaxs = "i", lend = "round")
  plot.new()
  plot.window(c(-.14, 1.18), c(-1.60, top + 4.45))
  lx <- rep(c(-.095, .339, .755), 2)
  ly <- rep(c(top + 3.85, top + 2.70), each = 3)
  points(lx, ly, pch = 21, cex = 1.35, lwd = .95, bg = fills[scales], col = borders[scales])
  text(lx + .026, ly, scale_titles[scales], adj = c(0, .5), cex = .79, col = "#29323A")
  ticks <- seq(0, 1, .25)
  segments(ticks, .40, ticks, top + .34, col = "#EBEEF0", lwd = .70)
  segments(0, y, 1, y, col = "#E2E5E7", lwd = .85)
  text(-.025, top + 1.16, "Item", adj = c(1, .5), font = 2, cex = .78)
  text(1.16, top + 1.16, "Replication", adj = c(1, .5), font = 2, cex = .78)
  text(-.025, y, d$Item, adj = c(1, .5), cex = .77, col = "#29323A")
  points(stability, y, pch = 21, cex = 1.38, lwd = .9,
         bg = fills[d$Subscale], col = borders[d$Subscale])
  text(1.16, y, sprintf("%.4f", stability), adj = c(1, .5), cex = .74, col = "#29323A")
  segments(0, .40, 1, .40, col = "#63707A", lwd = .85)
  segments(ticks, .40, ticks, .21, col = "#63707A", lwd = .85)
  text(ticks, -.12, sprintf("%.2f", ticks), cex = .76, col = "#34414B")
  text(.5, -1.10, "Item replication proportion", cex = .89, col = "#253039")
}
export_plot("Figure_B1_item_stability", 8.4, 8.9, function() draw_item_stability(item_table))

# 10. Correlated six-factor CFA: normal-theory ML ----

model_syntax <- function(keys) {
  lines <- vapply(keys, function(i) paste(final[i], collapse = " + "), character(1))
  paste(names(keys), "=~", lines, collapse = "\n")
}
model_6f <- model_syntax(key)
fit_ml <- lavaan::cfa(model_6f, data = cfa_data, estimator = "ML", std.lv = TRUE)
check_fit <- function(fit, n) {
  stopifnot(lavaan::lavInspect(fit, "converged"), lavaan::lavInspect(fit, "post.check"),
            identical(as.integer(lavaan::lavInspect(fit, "nobs")), as.integer(n)))
}
check_fit(fit_ml, nrow(cfa_data))
idx <- c("chisq", "df", "pvalue", "cfi", "rfi", "tli", "rmsea",
         "rmsea.ci.lower", "rmsea.ci.upper", "srmr", "aic", "bic")
fit_row <- function(fit, indices = idx) {
  as.data.frame(as.list(unclass(lavaan::fitMeasures(fit, indices))))
}
fit_summary <- function(fit, label) {
  row <- fit_row(fit)
  data.frame(Model = label, row, Chisq_df = row$chisq / row$df)
}
std_loadings <- function(fit) {
  tab <- lavaan::standardizedSolution(fit, type = "std.all", ci = TRUE)
  tab[tab$op == "=~", c("lhs", "rhs", "est.std", "se", "pvalue", "ci.lower", "ci.upper")]
}
loadings_ml <- std_loadings(fit_ml)
report(fit_summary(fit_ml, "Correlated_6F"), "10_ML_fit")
report(loadings_ml, "10_ML_loadings")

# 11. Ordered-item six-factor CFA: WLSMV sensitivity analysis ----

fit_ord <- lavaan::cfa(model_6f, data = cfa_data, ordered = final,
                       estimator = "WLSMV", std.lv = TRUE)
check_fit(fit_ord, nrow(cfa_data))
ord_idx <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled", "tli.scaled", "rmsea.scaled",
             "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "srmr")
report(fit_row(fit_ord, ord_idx), "11_WLSMV_fit")
report(std_loadings(fit_ord), "11_WLSMV_loadings")

# 12. AST observed and model-implied correlation residuals ----

ast_items <- final[key$AST]
observed_ast <- cor(cfa_data[ast_items])
implied_ast <- cov2cor(lavaan::lavInspect(fit_ml, "cov.ov"))[ast_items, ast_items]
ij_ast <- which(upper.tri(observed_ast), arr.ind = TRUE)
ast_table <- data.frame(Item_1 = ast_items[ij_ast[, 1]], Item_2 = ast_items[ij_ast[, 2]],
                        Shared_stem = ij_ast[, 1] != match("final_item3", ast_items) &
                          ij_ast[, 2] != match("final_item3", ast_items),
                        Observed = observed_ast[ij_ast], Implied = implied_ast[ij_ast])
ast_table$Residual <- ast_table$Observed - ast_table$Implied
report(ast_table, "12_AST_residuals")

# 13. Higher-order CFA and higher-order CR/AVE: six first-order factors ----

cr_ave <- function(v) {
  c(CR = sum(v)^2 / (sum(v)^2 + sum(1 - v^2)), AVE = mean(v^2))
}
higher_order_results <- function(fit, tag) {
  ld <- std_loadings(fit)
  second <- ld[ld$lhs == "General", ]
  report(second, paste0(tag, "_loadings"))
  report(as.data.frame(as.list(cr_ave(second$est.std))), paste0(tag, "_CR_AVE"))
}
nested_test <- function(fit_a, fit_b, tag) {
  result <- as.data.frame(lavaan::lavTestLRT(fit_a, fit_b))
  report(data.frame(Model = rownames(result), result, check.names = FALSE), tag)
}
higher_model <- function(keys) {
  paste(model_syntax(keys), paste("General =~", paste(names(keys), collapse = " + ")), sep = "\n")
}
fit_2nd <- lavaan::cfa(higher_model(key), data = cfa_data, estimator = "ML", std.lv = TRUE)
check_fit(fit_2nd, nrow(cfa_data))
report(rbind(fit_summary(fit_ml, "Correlated_6F"), fit_summary(fit_2nd, "Second_order_6F")),
       "13_higher_order_6F_fit")
nested_test(fit_ml, fit_2nd, "13_higher_order_6F_LRT")
higher_order_results(fit_2nd, "13_higher_order_6F")

# 14. Higher-order sensitivity analysis: omit the six AST items ----

key5 <- key[setdiff(scales, "AST")]
data24 <- cfa_data[final[sort(unlist(key5, use.names = FALSE))]]
fit_5f <- lavaan::cfa(model_syntax(key5), data = data24, estimator = "ML", std.lv = TRUE)
fit_5f_2nd <- lavaan::cfa(higher_model(key5), data = data24, estimator = "ML", std.lv = TRUE)
for (fit in list(fit_5f, fit_5f_2nd)) check_fit(fit, nrow(data24))
report(rbind(fit_summary(fit_5f, "Correlated_5F_24"), fit_summary(fit_5f_2nd, "Second_order_5F_24")),
       "14_higher_order_5F_fit")
nested_test(fit_5f, fit_5f_2nd, "14_higher_order_5F_LRT")
higher_order_results(fit_5f_2nd, "14_higher_order_5F")

# 15. Competing models on the same 30 items ----

merged_key <- c(list(PST_TMT = c(key$PST, key$TMT)), key[setdiff(scales, c("PST", "TMT"))])
fit_merged <- lavaan::cfa(model_syntax(merged_key), data = cfa_data, estimator = "ML", std.lv = TRUE)
fit_single <- lavaan::cfa(model_syntax(list(General = 1:30)), data = cfa_data, estimator = "ML",
                          std.lv = TRUE)
models <- list(Correlated_6F = fit_ml, Merged_PST_TMT = fit_merged, Single_factor = fit_single)
comparison <- do.call(rbind, lapply(names(models), function(label) {
  fit <- models[[label]]
  check_fit(fit, nrow(cfa_data))
  stopifnot(setequal(lavaan::lavNames(fit, "ov"), final))
  fit_summary(fit, label)
}))
comparison$delta_AIC <- comparison$aic - comparison$aic[1]
comparison$delta_BIC <- comparison$bic - comparison$bic[1]
report(comparison, "15_competing_models")

# 16. Subscale reliability and convergent validity: alpha, omega, CR and AVE ----

omega_stat <- function(fit) {
  w <- unlist(semTools::compRelSEM(fit, tau.eq = FALSE, obs.var = FALSE, return.total = FALSE))
  stopifnot(all(scales %in% names(w)))
  w[scales]
}
omega_est <- omega_stat(fit_ml)
reliability_table <- do.call(rbind, lapply(scales, function(s) {
  lambda <- loadings_ml$est.std[loadings_ml$lhs == s]
  data.frame(Subscale = s, Items = length(lambda), Alpha = raw_alpha(cfa_data[final[key[[s]]]]),
             Omega = unname(omega_est[s]), as.list(cr_ave(lambda)))
}))
report(reliability_table, "16_reliability")

# 17. Omega percentile confidence intervals ----

boot_omega <- lavaan::bootstrapLavaan(fit_ml, R = B_ci, type = "ordinary", FUN = omega_stat,
                                     parallel = "no", iseed = seed_main)
stopifnot(nrow(boot_omega) == B_ci, identical(colnames(boot_omega), scales))
excluded <- unique(c(attr(boot_omega, "error.idx"), attr(boot_omega, "nonadmissible")))
valid <- apply(boot_omega, 1, function(z) all(is.finite(z)))
valid[as.integer(excluded)] <- FALSE
stopifnot(sum(valid) >= 2L)
ci <- apply(boot_omega[valid, , drop = FALSE], 2, quantile,
            probs = c(.025, .975), names = FALSE, type = 7)
report(data.frame(Subscale = scales, Omega = unname(omega_est), CI_low = ci[1, ],
                  CI_high = ci[2, ], Requested = B_ci, Valid = sum(valid),
                  Excluded = sum(!valid)), "17_omega_CI")

# 18. ASSTS-PABSS correlations, Fisher confidence intervals and Holm adjustment ----

assts_scores <- vapply(key, function(i) rowMeans(dat[final[i]]), numeric(nrow(dat)))
pabss_scores <- vapply(pab_key, function(i) rowMeans(dat[paste0("Q", i)]), numeric(nrow(dat)))
pairs24 <- data.frame(ASSTS = rep(scales, each = length(pab_key)),
                      PABSS = rep(names(pab_key), times = length(scales)))
external24 <- do.call(rbind, lapply(seq_len(nrow(pairs24)), function(i) {
  a <- pairs24$ASSTS[i]
  b <- pairs24$PABSS[i]
  test <- cor.test(assts_scores[, a], pabss_scores[, b], method = "pearson",
                   alternative = "two.sided", conf.level = .95)
  data.frame(ASSTS = a, PABSS = b, N = nrow(dat), r = unname(test$estimate),
             CI_low = test$conf.int[1], CI_high = test$conf.int[2], p = test$p.value)
}))
external24$p_holm <- p.adjust(external24$p, "holm")
report(external24, "18_external_correlations")

# 19. Independent exploratory versus confirmatory correlations ----

pair_r <- function(rows) {
  vapply(seq_len(nrow(pairs24)), function(i)
    cor(assts_scores[rows, pairs24$ASSTS[i]], pabss_scores[rows, pairs24$PABSS[i]]), numeric(1))
}
r_efa <- pair_r(is_efa)
r_cfa <- pair_r(is_cfa)
z_diff <- (atanh(r_efa) - atanh(r_cfa)) / sqrt(1 / (sum(is_efa) - 3) + 1 / (sum(is_cfa) - 3))
p_diff <- 2 * pnorm(-abs(z_diff))
report(data.frame(pairs24, n_EFA = sum(is_efa), n_CFA = sum(is_cfa), r_EFA = r_efa,
                  r_CFA = r_cfa, z = z_diff, p = p_diff, p_holm = p.adjust(p_diff, "holm")),
       "19_split_correlation_comparison")

# 20. Discriminant validity: latent correlations and traditional absolute HTMT ----

ss <- lavaan::standardizedSolution(fit_ml, type = "std.all", ci = TRUE)
latent15 <- subset(ss, op == "~~" & lhs %in% scales & rhs %in% scales & lhs != rhs)
s1 <- latent15$lhs
s2 <- latent15$rhs
hm <- semTools::htmt(model = model_6f, data = cfa_data, absolute = TRUE, htmt2 = FALSE)
ri <- match(s1, rownames(hm))
ci2 <- match(s2, rownames(hm))
stopifnot(nrow(latent15) == 15L, !anyNA(ri), !anyNA(ci2),
          identical(rownames(hm), colnames(hm)))
htmt_est <- hm[cbind(pmax(ri, ci2), pmin(ri, ci2))]
report(data.frame(Scale_1 = s1, Scale_2 = s2, Latent_r = latent15$est.std,
                  CI_low = latent15$ci.lower, CI_high = latent15$ci.upper, HTMT = htmt_est),
       "20_discriminant_validity")

# 21. HTMT percentile confidence intervals ----

htmt_stat <- function(x) {
  r <- abs(cor(x))
  within <- vapply(key, function(i) {
    block <- r[i, i]
    mean(block[upper.tri(block)])
  }, numeric(1))
  vapply(seq_along(s1), function(i) {
    a <- s1[i]
    b <- s2[i]
    mean(r[key[[a]], key[[b]], drop = FALSE]) / sqrt(within[[a]] * within[[b]])
  }, numeric(1))
}
stopifnot(isTRUE(all.equal(unname(htmt_est), unname(htmt_stat(cfa_data)), tolerance = 1e-8)))
set.seed(seed_main)
boot_htmt <- replicate(B_ci, {
  rows <- sample.int(nrow(cfa_data), nrow(cfa_data), replace = TRUE)
  htmt_stat(cfa_data[rows, , drop = FALSE])
})
valid <- apply(boot_htmt, 2, function(v) all(is.finite(v)))
stopifnot(sum(valid) >= 2L)
ci_htmt <- t(apply(boot_htmt[, valid, drop = FALSE], 1, quantile,
                   probs = c(.025, .975), names = FALSE, type = 7))
report(data.frame(Scale_1 = s1, Scale_2 = s2, HTMT = htmt_est,
                  CI_low = ci_htmt[, 1], CI_high = ci_htmt[, 2],
                  Requested = B_ci, Valid = sum(valid), Excluded = sum(!valid)), "21_HTMT_CI")

# 22. Gender invariance: single-group baselines and configural, metric, scalar, strict ----

gender_rows <- dat$Q1 %in% c(1, 2)
gender_data <- dat[gender_rows, final, drop = FALSE]
gender_data$gender <- factor(dat$Q1[gender_rows], levels = 1:2, labels = c("Boys", "Girls"))
n_gender <- as.integer(table(gender_data$gender))
gender_idx <- setdiff(idx, c("aic", "bic"))
gender_fit_row <- function(fit, label) {
  data.frame(Model = label, N = sum(lavaan::lavInspect(fit, "nobs")), fit_row(fit, gender_idx))
}
baselines <- do.call(rbind, lapply(levels(gender_data$gender), function(g) {
  group_data <- gender_data[gender_data$gender == g, final, drop = FALSE]
  fit <- lavaan::cfa(model_6f, data = group_data, estimator = "ML", std.lv = TRUE, meanstructure = TRUE)
  check_fit(fit, nrow(group_data))
  gender_fit_row(fit, g)
}))
fit_gender <- function(equal) {
  fit <- lavaan::cfa(model_6f, data = gender_data, group = "gender", group.label = c("Boys", "Girls"),
                     group.equal = equal, estimator = "ML", std.lv = TRUE, meanstructure = TRUE)
  check_fit(fit, n_gender)
  fit
}
fit_config <- fit_gender(character(0))
fit_metric <- fit_gender("loadings")
fit_scalar <- fit_gender(c("loadings", "intercepts"))
fit_strict <- fit_gender(c("loadings", "intercepts", "residuals"))
fits <- list(Configural = fit_config, Metric = fit_metric, Scalar = fit_scalar, Strict = fit_strict)
gender_table <- do.call(rbind, lapply(names(fits), function(n) gender_fit_row(fits[[n]], n)))
report(rbind(baselines, gender_table), "22_gender_models")
gender_changes <- do.call(rbind, lapply(2:length(fits), function(i) {
  previous <- fits[[i - 1]]
  current <- fits[[i]]
  test <- lavaan::lavTestLRT(previous, current)
  data.frame(Comparison = paste(names(fits)[i], "minus", names(fits)[i - 1]),
             delta_CFI = gender_table$cfi[i] - gender_table$cfi[i - 1],
             delta_RMSEA = gender_table$rmsea[i] - gender_table$rmsea[i - 1],
             delta_SRMR = gender_table$srmr[i] - gender_table$srmr[i - 1],
             delta_chisq = test[2, "Chisq diff"], delta_df = test[2, "Df diff"],
             p = test[2, "Pr(>Chisq)"])
}))
gender_changes$Approximate_fit_criteria <- with(gender_changes, delta_CFI > -.010 & delta_RMSEA < .015)
report(gender_changes, "22_gender_changes")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Results: ", normalizePath(out_dir))

# 23. Expert content validity (separate expert ratings, when available) ----

# One row per expert, item and criterion. Agreement is 0 or 1 according to the original rubric.
# RStudio: content_validity(read.csv(file.choose(), stringsAsFactors = FALSE))
# CLI: an optional second argument supplies the expert-rating CSV.
content_validity <- function(ratings) {
  id <- c("Subscale", "Item", "Criterion", "Expert")
  stopifnot(all(c(id, "Agreement") %in% names(ratings)), !anyNA(ratings[c(id, "Agreement")]),
            !anyDuplicated(ratings[id]), all(ratings$Agreement %in% 0:1))
  experts <- unique(ratings$Expert)
  criteria <- unique(ratings$Criterion)
  stopifnot(length(experts) == 6L, length(criteria) == 4L,
            nrow(unique(ratings[c("Subscale", "Item")])) == 36L,
            nrow(ratings) == 36L * length(criteria) * length(experts))
  item <- aggregate(Agreement ~ Subscale + Item + Criterion, ratings, sum)
  item$Experts <- length(experts)
  item$I_CVI <- item$Agreement / item$Experts
  pc <- dbinom(item$Agreement, size = item$Experts, prob = .5)
  item$Modified_kappa <- (item$I_CVI - pc) / (1 - pc)
  report(item, "23_CVI_items")
  dim_cvi <- aggregate(I_CVI ~ Subscale + Criterion, item, mean)
  names(dim_cvi)[3] <- "D_CVI"
  report(dim_cvi, "23_CVI_dimensions")
  item$Unanimous <- as.numeric(item$Agreement == item$Experts)
  scale_cvi <- aggregate(cbind(I_CVI, Unanimous) ~ Criterion, item, mean)
  names(scale_cvi)[2:3] <- c("S_CVI_Ave", "S_CVI_UA")
  report(scale_cvi, "23_CVI_scale")
}
if (length(args) >= 2L) content_validity(read.csv(args[2], stringsAsFactors = FALSE))
