# Show the fraction of matched calls within each absolute start-coordinate difference.
library(ggplot2)

# Truvari annotates matched caller records with signed StartDistance values.
# Use absolute distances to measure localization accuracy in either direction.
# These distributions describe detected variants only; they do not measure recall.
read_errors <- function(path) {
  connection <- gzfile(path, "rt")
  on.exit(close(connection))
  lines <- readLines(connection)
  records <- strsplit(lines[!startsWith(lines, "#")], "\t", fixed = TRUE)

  errors <- vapply(records, function(record) {
    fields <- strsplit(record[8], ";", fixed = TRUE)[[1]]
    distance <- fields[startsWith(fields, "StartDistance=")]
    if (length(distance) != 1L) stop("Missing or repeated StartDistance in ", path)
    value <- suppressWarnings(as.numeric(sub("StartDistance=", "", distance, fixed = TRUE)))
    if (!is.finite(value)) stop("Invalid StartDistance in ", path)
    abs(value)
  }, numeric(1))

  if (!length(errors)) stop("No matched variants in ", path)
  errors
}

callers <- c("dysgu", "cutesv", "sniffles")
analyses <- c("primary", "dup-to-ins")

plot_data <- do.call(rbind, lapply(analyses, function(analysis) {
  do.call(rbind, lapply(callers, function(caller) {
    errors <- read_errors(file.path(
      "results/truvari", caller, analysis, "tp-comp.vcf.gz"
    ))

    # Evaluate the empirical cumulative distribution at every observed error.
    # At x bp, the curve gives the proportion of matched calls with error <= x.
    # Include zero explicitly so exact matches remain visible on the curve.
    thresholds <- sort(unique(c(0, errors)))
    data.frame(
      caller = caller, analysis = analysis, error = thresholds,
      fraction = ecdf(errors)(thresholds)
    )
  }))
}))

plot_data$caller <- factor(
  plot_data$caller, levels = callers,
  labels = c("dysgu", "cuteSV", "Sniffles")
)
plot_data$analysis <- factor(
  plot_data$analysis, levels = analyses,
  labels = c("Primary", "DUP-INS matching")
)

# Both panels share axes and caller styles. The log(1 + error) transformation
# includes zero and spreads small errors out while retaining the full range.
# Permissive DUP/INS matches can have large coordinate differences because the
# two representations can place their start coordinates at different positions.
breakpoint_plot <- ggplot(
  plot_data, aes(x = error, y = fraction, colour = caller)
) +
  geom_step(linewidth = 0.7) +
  facet_wrap(~analysis, nrow = 1) +
  scale_colour_manual(values = c(
    "dysgu" = "#4B0092", "cuteSV" = "#156f15", "Sniffles" = "#116070"
  )) +
  scale_x_continuous(
    trans = scales::transform_log1p(),
    # Label ticks only through 500 bp, without truncating the observed curves.
    breaks = c(0, 1, 5, 10, 50, 100, 500)
  ) +
  scale_y_continuous(
    limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0%", "25%", "50%", "75%", "100%")
  ) +
  labs(
    x = "Absolute start-coordinate difference (bp)",
    y = "Matched calls within difference", colour = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(4, "lines"),
    axis.title.x = element_text(size = 14, margin = margin(t = 18)),
    axis.title.y = element_text(margin = margin(r = 12)),
    strip.text = element_text(face = "bold", size = 14),
    legend.position = "bottom",
    legend.key.width = grid::unit(2, "lines"),
    plot.margin = margin(12, 16, 12, 12)
  )

# Export only a PNG, at 600 dpi with a white background, for thesis inclusion.
# Run from the project root: pixi run Rscript scripts/plots/breakpoint_accuracy.R
dir.create("results/report/plots", recursive = TRUE, showWarnings = FALSE)
ggsave(
  "results/report/plots/breakpoint_accuracy.png", breakpoint_plot,
  width = 11, height = 5.5, units = "in", dpi = 600, bg = "white"
)
