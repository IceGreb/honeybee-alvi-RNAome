# Port of the colour rules in workflow/transRNA_pipeline/bin/plot_top10_taxa_global_colors.py,
# so app and deliverable colours agree. Keep both in step.

TAX_RANKS <- c("Domain", "Kingdom", "Order", "Species")

OTHER_COLOR <- "#c7c7c7"
UNCLASSIFIED_COLOR <- "#7f7f7f"
BASE_COLOR_POOL <- c("#ff7f0e", "#1f77b4", "#2b9c2b", "#dbdb8d", "#c49c94", "#aec7e8",
                     "#c5b0d5", "#bcbd22", "#d62728", "#8c564b", "#f7b6d2", "#2ca02c",
                     "#ffbb78", "#ff9896", "#9edae5", "#17becf", "#e377c2", "#98df8a")
BASE_TAXA_COLORS <- c(eukaryota = "#1f77b4", bacteria = "#ff7f0e",
                      archaea = "#2ca02c", viruses = "#d62728")
BASE_FONT <- "Helvetica"
DATASET_COLORS <- c(RJ = "#1f77b4", SLT = "#ff7f0e", Gut = "#2b9c2b")

# Python colorsys equivalents
rgb_to_hls <- function(r, g, b) {
  mx <- max(r, g, b); mn <- min(r, g, b); l <- (mx + mn) / 2
  if (mx == mn) return(c(0, l, 0))
  rg <- mx - mn
  s <- if (l <= 0.5) rg / (mx + mn) else rg / (2 - mx - mn)
  rc <- (mx - r) / rg; gc <- (mx - g) / rg; bc <- (mx - b) / rg
  h <- if (r == mx) bc - gc else if (g == mx) 2 + rc - bc else 4 + gc - rc
  c((h / 6) %% 1, l, s)
}
hls_to_rgb <- function(h, l, s) {
  if (s == 0) return(c(l, l, l))
  m2 <- if (l <= 0.5) l * (1 + s) else l + s - l * s
  m1 <- 2 * l - m2
  v <- function(hue) {
    hue <- hue %% 1
    if (hue < 1 / 6) m1 + (m2 - m1) * hue * 6
    else if (hue < 0.5) m2
    else if (hue < 2 / 3) m1 + (m2 - m1) * (2 / 3 - hue) * 6
    else m1
  }
  c(v(h + 1 / 3), v(h), v(h - 1 / 3))
}

vary_color <- function(hex, step, total) {
  if (total <= 1) return(hex)
  rgb <- grDevices::col2rgb(hex)[, 1] / 255
  hls <- rgb_to_hls(rgb[1], rgb[2], rgb[3])
  lo <- c(0.15, -0.10, 0.25, -0.20, 0.05, -0.05, 0.30, -0.25)
  so <- c(0.10, -0.10, 0.05, -0.05, 0.15, -0.15, 0.08, -0.08)
  i <- step %% length(lo) + 1
  out <- hls_to_rgb(hls[1], max(0.20, min(0.85, hls[2] + lo[i])), max(0.35, min(1, hls[3] + so[i])))
  out <- pmax(0, pmin(255, round(out * 255)))
  sprintf("#%02x%02x%02x", out[1], out[2], out[3])
}

expand_palette <- function(n, pool) {
  if (n <= length(pool)) return(pool[seq_len(n)])
  out <- pool; idx <- 0
  while (length(out) < n) {
    v <- vary_color(pool[idx %% length(pool) + 1], idx, n)
    if (!tolower(v) %in% tolower(out)) out <- c(out, v)
    idx <- idx + 1
  }
  out
}

# Named colours for one rank, keyed by the names as shown in plots
taxon_palette <- function(taxa) {
  taxa <- unique(taxa)
  taxa <- taxa[order(tolower(taxa), method = "radix")]
  key <- tolower(trimws(taxa))
  special <- key %in% c("other", "unassigned", "unclassified")
  pal <- character(); used <- character()
  if (any(key == "other")) { pal["Other"] <- OTHER_COLOR; used <- c(used, OTHER_COLOR) }
  if (any(key %in% c("unassigned", "unclassified"))) {
    pal["Unclassified"] <- UNCLASSIFIED_COLOR; used <- c(used, UNCLASSIFIED_COLOR)
  }
  normals <- taxa[!special]
  fixed <- character()
  for (t in normals) {
    col <- BASE_TAXA_COLORS[tolower(trimws(t))]
    if (!is.na(col) && !col %in% used) { fixed[t] <- col; used <- c(used, col) }
  }
  rest <- setdiff(normals, names(fixed))
  cols <- expand_palette(length(rest), setdiff(BASE_COLOR_POOL, used))
  c(pal, fixed, stats::setNames(cols, rest))
}

theme_transrna <- function() {
  ggplot2::theme_minimal(base_size = 11, base_family = BASE_FONT) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "right")
}

# SVG and PNG download buttons for a reactive ggplot
plot_download_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "d-flex gap-2 mt-2",
             shiny::downloadButton(ns("svg"), "SVG", class = "btn-sm"),
             shiny::downloadButton(ns("png"), "PNG", class = "btn-sm"))
}
plot_download_server <- function(id, plot, name, width = 8, height = 5) {
  shiny::moduleServer(id, function(input, output, session) {
    mk <- function(ext, dev) shiny::downloadHandler(
      filename = function() paste0(name(), ".", ext),
      content = function(file) ggplot2::ggsave(file, plot(), device = dev, width = width, height = height, dpi = 300)
    )
    output$svg <- mk("svg", grDevices::svg)
    output$png <- mk("png", "png")
  })
}
