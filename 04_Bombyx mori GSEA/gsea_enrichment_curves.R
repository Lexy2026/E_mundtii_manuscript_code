input_dir <- "填写本地输入数据目录"

# Plot matched GSEA exports without rerunning enrichment tests.
pathways <- data.frame(
  panel = LETTERS[1:4], id = c("bmor04624", "bmor04215", "bmor04146", "bmor00980"),
  title = c("Toll and IMD\nsignaling pathway", "Apoptosis", "Peroxisome",
            "Metabolism of xenobiotics\nby cytochrome P450"),
  direction = c("EM", "EM", "CK", "CK"),
  color = c("#B58AC4", "#EF8679", "#00B5BE", "#80AD30"))
score_tol <- 1e-12
es_tol <- 1e-10

check <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}
read_input <- function(directory, name, columns) {
  x <- read.csv(file.path(directory, name), check.names = FALSE,
                colClasses = "character", na.strings = NULL, fileEncoding = "UTF-8-BOM")
  check(nrow(x) > 0 && all(columns %in% names(x)), paste(name, "empty or missing columns"))
  x
}
numbers <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  check(all(is.finite(y)), "Non-finite numeric input")
  y
}
integers <- function(x) {
  y <- numbers(x)
  check(all(y == floor(y) & abs(y) <= .Machine$integer.max), "Non-integer or out-of-range rank")
  as.integer(y)
}

load_and_validate <- function(directory) {
  ranked <- read_input(directory, "Ranked_gene_list_3124.csv",
                       c("Gene_ID", "Rank", "Rank_metric_score"))
  statistics <- read_input(directory, "GSEA_statistics.csv",
    c("id", "direction", "SIZE", "ES", "NES", "NOM p-val", "FDR q-val", "RANK AT MAX", "CORE ENRICHMENT"))
  details <- read_input(directory, "GSEA_pathway_original_details.csv",
    c("pathway", "Gene ID", "RANK IN GENE LIST", "RANK METRIC SCORE", "RUNNING ES", "CORE ENRICHMENT"))
  n <- nrow(ranked)
  ids <- ranked$Gene_ID
  ranks <- integers(ranked$Rank)
  scores <- numbers(ranked$Rank_metric_score)
  check(all(nzchar(trimws(ids))) && !anyDuplicated(ids), "Empty or duplicate Gene ID")
  check(identical(ranks, seq_len(n)), "Ranks must be continuous 1..N")
  check(all(diff(scores) <= 0), "Rank metric must be descending")
  # Preserve the verified order, including tied scores.
  results <- lapply(seq_len(nrow(pathways)), function(i) {
    id <- pathways$id[i]
    st <- statistics[statistics$id == id, , drop = FALSE]
    check(nrow(st) == 1 && st$direction == pathways$direction[i], paste(id, "statistics/direction mismatch"))
    keys <- c("SIZE", "ES", "NES", "NOM p-val", "FDR q-val", "RANK AT MAX")
    v <- setNames(numbers(unlist(st[1, keys], use.names = FALSE)), keys)
    check(all(v[c("NOM p-val", "FDR q-val")] >= 0 & v[c("NOM p-val", "FDR q-val")] <= 1),
          paste(id, "P/FDR out of range"))
    h <- details[details$pathway == id, , drop = FALSE]
    m <- nrow(h)
    check(m > 0 && m < n && m == v["SIZE"], paste(id, "SIZE mismatch"))
    genes <- h[["Gene ID"]]
    j <- match(genes, ids)
    check(!anyDuplicated(genes) && !anyNA(j), paste(id, "duplicate or absent hit gene"))
    r <- integers(h[["RANK IN GENE LIST"]])
    s <- numbers(h[["RANK METRIC SCORE"]])
    observed <- numbers(h[["RUNNING ES"]])
    check(all(r >= 1 & r <= n) && all(diff(r) > 0), paste(id, "invalid hit positions"))
    check(identical(r, ranks[j]), paste(id, "rank mismatch"))
    check(max(abs(s - scores[j])) <= score_tol, paste(id, "rank-metric mismatch"))
    check(sum(abs(s)) > 0, paste(id, "zero hit weight"))
    # Recheck the previously verified p=1 rule against every exported hit.
    exponents <- c(0, 0.5, 1, 1.5, 2)
    errors <- vapply(exponents, function(p) {
      w <- abs(s)^p
      max(abs(cumsum(w) / sum(w) - (r - seq_len(m)) / (n - m) - observed))
    }, numeric(1))
    check(errors[exponents == 1] < es_tol && all(errors[exponents != 1] > 1e-6),
          paste(id, "original p=1 rule not verified"))
    increments <- rep(-1 / (n - m), n)
    increments[r] <- abs(s) / sum(abs(s))
    running <- c(0, cumsum(increments))
    peak <- which.max(abs(running)) - 1L
    es <- running[peak + 1L]
    check(max(abs(running[r + 1L] - observed)) < es_tol, paste(id, "Running ES mismatch"))
    check(abs(es - v["ES"]) < es_tol, paste(id, "signed ES mismatch"))
    check(abs(tail(running, 1)) < es_tol, paste(id, "non-zero terminal ES"))
    platform_peak <- if (es >= 0) peak else n - peak + 1L
    check(platform_peak == v["RANK AT MAX"], paste(id, "RANK AT MAX mismatch"))
    check(if (st$direction == "EM") es > 0 && v["NES"] > 0 else es < 0 && v["NES"] < 0,
          paste(id, "inconsistent ES/NES sign"))
    flags <- tolower(h[["CORE ENRICHMENT"]])
    check(all(flags %in% c("yes", "no")), paste(id, "invalid core flags"))
    core <- flags == "yes"
    check(identical(core, if (es > 0) r <= peak else r > peak), paste(id, "core-boundary mismatch"))
    check(setequal(genes[core], strsplit(st[["CORE ENRICHMENT"]], "/", fixed = TRUE)[[1]]),
          paste(id, "core-gene mismatch"))
    list(metadata = pathways[i, ], ranks = r, running = running, statistics = st)
  })
  list(scores = scores, results = results)
}

make_plots <- function(data) {
  library(ggplot2)
  library(patchwork)
  n <- length(data$scores)
  theme_base <- theme_classic(base_size = 8, base_family = "Arial") + theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
    axis.line = element_blank(), panel.grid = element_blank(),
    axis.ticks = element_line(linewidth = 0.3), axis.ticks.length = grid::unit(1, "mm"),
    axis.text = element_text(size = 6.4), plot.title = element_text(size = 9, face = "bold"),
    plot.subtitle = element_text(size = 8), plot.margin = margin(2, 5, 2, 2, "mm"))
  lapply(data$results, function(z) {
    meta <- z$metadata
    st <- z$statistics
    xs <- scale_x_continuous(limits = c(0, n), breaks = c(0, 1000, 2000, n), expand = c(0, 0))
    upper <- ggplot(data.frame(rank = 0:n, ES = z$running), aes(rank, ES)) +
      geom_hline(yintercept = 0, colour = "#999999", linetype = "dashed", linewidth = 0.3) +
      geom_line(colour = meta$color, linewidth = 0.55) + xs +
      scale_y_continuous(limits = c(-0.7, 0.5), breaks = c(-0.6, -0.3, 0, 0.3),
                         labels = c("-0.6", "-0.3", "0", "0.3"), expand = c(0, 0)) +
      labs(title = paste0(meta$panel, ". ", meta$title),
           subtitle = sprintf("NES = %.3f   FDR = %.3g", as.numeric(st$NES), as.numeric(st[["FDR q-val"]])),
           x = NULL, y = "Running ES") + theme_base +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    hits <- ggplot(data.frame(rank = z$ranks), aes(rank)) +
      geom_segment(aes(xend = rank, y = 0, yend = 1), colour = meta$color, linewidth = 0.28) + xs +
      scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(x = NULL, y = "Hits") +
      theme_base + theme(axis.text = element_blank(), axis.ticks = element_blank())
    metric <- ggplot(data.frame(rank = seq_len(n), score = data$scores), aes(rank, score)) +
      geom_hline(yintercept = 0, colour = "#999999", linewidth = 0.25) +
      geom_area(fill = "#D7D7D7") + geom_line(colour = "#555555", linewidth = 0.3) + xs +
      scale_y_continuous(breaks = c(-5, 0, 5), expand = expansion(mult = c(0.04, 0.04))) +
      labs(x = "Rank in ordered gene list", y = "log2FC (EM/CK)") + theme_base
    upper / hits / metric + plot_layout(heights = c(3.6, 0.6, 1.6))
  })
}

save_plot <- function(p, stem, width_mm, height_mm) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
  tryCatch(print(p), finally = grDevices::dev.off())
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "Arial")
  tryCatch(print(p), finally = grDevices::dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
  tryCatch(print(p), finally = grDevices::dev.off())
}

main <- function(directory = input_dir, output_dir = NULL) {
  check(dir.exists(directory), "Set input_dir to the directory containing the three CSV files")
  directory <- normalizePath(directory, winslash = "/", mustWork = TRUE)
  data <- load_and_validate(directory)
  packages <- c("ggplot2", "patchwork", "svglite", "ragg")
  check(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)),
        paste("Install required packages:", paste(packages, collapse = ", ")))
  if (is.null(output_dir)) output_dir <- file.path(directory, paste0("GSEA_R_figures_", format(Sys.time(), "%Y%m%d_%H%M%OS6")))
  check(!file.exists(output_dir), "Output directory already exists; no files overwritten")
  check(dir.create(output_dir, recursive = TRUE), "Cannot create output directory")
  individual <- file.path(output_dir, "Individual_pathways")
  dir.create(individual)
  plots <- make_plots(data)
  for (i in seq_along(plots)) save_plot(plots[[i]],
    file.path(individual, paste0(pathways$panel[i], "_", pathways$id[i])), 102, 110)
  save_plot(patchwork::wrap_plots(plots, nrow = 1), file.path(output_dir, "GSEA_combined_1x4"), 360, 110)
  save_plot(patchwork::wrap_plots(plots, ncol = 2), file.path(output_dir, "GSEA_combined_2x2"), 190, 220)
  message("QC passed for all four pathways. Figures saved to: ", output_dir)
  invisible(output_dir)
}

if (sys.nframe() == 0L) main()
