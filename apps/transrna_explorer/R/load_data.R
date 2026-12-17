# Readers. All paths come from config.yml; a missing file gives NULL, not an error.

read_config <- function(path) {
  cfg <- yaml::read_yaml(path)
  stopifnot(!is.null(cfg$runs), !is.null(cfg$datasets))
  if (is.null(cfg$default_run)) cfg$default_run <- names(cfg$runs)[1]
  cfg
}

resolve_path <- function(cfg, run, p) {
  if (is.null(p)) return(NULL)
  p <- path.expand(p)
  if (startsWith(p, "/")) p else file.path(path.expand(cfg$data_root), run$dir, p)
}

read_tsv <- function(path, header = TRUE) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  utils::read.delim(path, header = header, quote = "", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE)
}

sample_dataset <- function(cfg) {
  out <- character()
  for (ds in names(cfg$datasets)) out[unlist(cfg$datasets[[ds]]$samples)] <- ds
  out
}

read_taxonomy <- function(dir, datasets) {
  if (is.null(dir) || !dir.exists(dir)) return(NULL)
  rows <- list()
  for (ds in datasets) for (rk in TAX_RANKS) {
    df <- read_tsv(file.path(dir, sprintf("%s_combined_%s_summary.tsv", ds, rk)))
    if (is.null(df)) next
    df$Dataset <- ds
    df$Rank <- rk
    rows[[length(rows) + 1]] <- df[, c("Dataset", "Rank", "Taxonomy", "RPM", "Percentage")]
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

read_hists <- function(dir, samples) {
  if (is.null(dir) || !dir.exists(dir)) return(NULL)
  files <- list.files(dir, pattern = "_ge5_detected\\.hist$", recursive = TRUE, full.names = TRUE)
  rows <- list()
  for (f in files) {
    s <- sub("_ge5_detected\\.hist$", "", basename(f))
    if (!s %in% samples) next
    df <- read_tsv(f, header = FALSE)
    rows[[s]] <- data.frame(sample = s, length = df[[1]], count = df[[2]])
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

load_run <- function(cfg, run_id) {
  run <- cfg$runs[[run_id]]
  f <- run$files
  p <- function(key) resolve_path(cfg, run, f[[key]])
  samples <- names(sample_dataset(cfg))
  list(
    id = run_id,
    run = run,
    read_counts = read_tsv(p("read_counts")),
    dataset_summary = read_tsv(p("dataset_summary")),
    cascade = read_tsv(p("cascade")),
    taxonomy = read_taxonomy(p("taxonomy_dir"), names(cfg$datasets)),
    rfam = read_tsv(p("rfam_breakdown")),
    rfam_norrna = read_tsv(p("rfam_breakdown_norrna")),
    rfam_hit_rate = read_tsv(p("rfam_hit_rate")),
    overlap = read_tsv(p("overlap")),
    core_rpm = read_tsv(p("core_log2fc_rpm")),
    core_relpct = read_tsv(p("core_log2fc_relpct")),
    hists = read_hists(p("length_hist_dir"), samples)
  )
}

run_status <- function(run) {
  r <- run$run
  sprintf("Run: %s | BLAST rule: %s | min_occ >= %s | min_len >= %s nt | Source: %s",
          r$label, r$blast_rule, r$min_occ, r$min_len, r$dir)
}

missing_note <- function(x, what) {
  if (is.null(x)) shiny::div(class = "alert alert-warning",
                             sprintf("%s is not available for this run (file missing or not set in config.yml).", what))
}

# Top N taxa by RPM. "Other" collects the rest; "Unclassified" stays separate, as in the parser.
top_n_taxa <- function(df, n) {
  key <- tolower(trimws(df$Taxonomy))
  unc <- key %in% c("unassigned", "unclassified")
  oth <- key == "other"
  normal <- df[!unc & !oth, , drop = FALSE]
  normal <- normal[order(-normal$RPM), , drop = FALSE]
  keep <- utils::head(normal, n)
  rest <- normal[-seq_len(nrow(keep)), , drop = FALSE]
  extra <- data.frame(
    Taxonomy = c("Other", "Unclassified"),
    RPM = c(sum(rest$RPM) + sum(df$RPM[oth]), sum(df$RPM[unc])),
    Percentage = c(sum(rest$Percentage) + sum(df$Percentage[oth]), sum(df$Percentage[unc]))
  )
  out <- rbind(keep[, c("Taxonomy", "RPM", "Percentage")], extra[extra$RPM > 0, ])
  rownames(out) <- NULL
  out
}
