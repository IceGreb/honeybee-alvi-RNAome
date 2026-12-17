# Run from apps/transrna_explorer/:  Rscript tests/run_tests.R
# Fixture tests always run. Checks against real outputs run only if config.yml exists.
suppressPackageStartupMessages({ library(shiny); library(bslib); library(ggplot2); library(plotly); library(DT) })
for (f in list.files("R", full.names = TRUE)) source(f)

n_fail <- 0
check <- function(name, ok) {
  cat(if (isTRUE(ok)) "PASS" else { n_fail <<- n_fail + 1; "FAIL" }, name, "\n")
}
fx <- "tests/fixtures"

pal_exp <- read_tsv(file.path(fx, "palette_expected.tsv"), header = FALSE)
pal <- taxon_palette(c("Bacteria", "Eukaryota", "unassigned", "other", "Viruses",
                       sprintf("Taxon%02d", 0:21), "apis", "Zeta"))
pal_names <- ifelse(tolower(pal_exp$V1) %in% c("unassigned"), "Unclassified", pal_exp$V1)
check("palette matches plot_top10_taxa_global_colors.py", identical(unname(pal[pal_names]), pal_exp$V2))

tax <- read_tsv(file.path(fx, "taxonomy/RJ_combined_Kingdom_summary.tsv"))
top <- top_n_taxa(tax, 2)
check("top N keeps the N largest", identical(top$Taxonomy, c("Alpha", "Beta", "Other", "Unclassified")))
check("Other = rest + existing other", top$RPM[top$Taxonomy == "Other"] == 5 + 3 + 2)
check("Unclassified kept separate", top$RPM[top$Taxonomy == "Unclassified"] == 20)
check("top N preserves the total", sum(top$RPM) == sum(tax$RPM))

t2 <- read_taxonomy(file.path(fx, "taxonomy"), c("RJ", "ST"))
check("taxonomy reader skips missing files", nrow(t2) == 6 && all(t2$Rank == "Kingdom"))
h <- read_hists(file.path(fx, "hist"), c("S1", "S2"))
check("hist reader", nrow(h) == 5 && sum(h$count[h$sample == "S1"]) == 100)
check("hist reader filters samples", all(read_hists(file.path(fx, "hist"), "S2")$sample == "S2"))
check("missing file gives NULL", is.null(read_tsv("does/not/exist.tsv")))

if (file.exists("config.yml")) {
  cat("-- real outputs (config.yml) --\n")
  cfg <- read_config("config.yml")
  for (rid in names(cfg$runs)) {
    d <- load_run(cfg, rid)
    for (k in setdiff(names(d), c("id", "run")))
      check(sprintf("[%s] %s loaded", rid, k), !is.null(d[[k]]))

    tdir <- resolve_path(cfg, cfg$runs[[rid]], cfg$runs[[rid]]$files$taxonomy_dir)
    for (ds in names(cfg$datasets)) for (rk in TAX_RANKS) {
      ref <- read_tsv(file.path(tdir, sprintf("%s_combined_%s_top10.tsv", ds, rk)))
      if (is.null(ref)) next
      ref <- ref[ref$RPM > 0, ]
      mine <- top_n_taxa(d$taxonomy[d$taxonomy$Dataset == ds & d$taxonomy$Rank == rk, ], 10)
      ref$Taxonomy[tolower(ref$Taxonomy) %in% c("unassigned", "unclassified")] <- "Unclassified"
      ref$Taxonomy[tolower(ref$Taxonomy) == "other"] <- "Other"
      m <- merge(mine, ref, by = "Taxonomy", all = TRUE)
      check(sprintf("[%s] %s %s top 10 matches the deliverable", rid, ds, rk),
            nrow(m) == nrow(ref) && nrow(m) == nrow(mine) && all(abs(m$RPM.x - m$RPM.y) < 1e-6 * pmax(1, m$RPM.y)))
    }

    ctx <- list(cfg = cfg, data = reactive(d),
                datasets = reactive(names(cfg$datasets)),
                samples = reactive(unlist(lapply(cfg$datasets, `[[`, "samples"))))
    mods <- list(overview = mod_overview_server, taxonomy = mod_taxonomy_server,
                 lengths = mod_lengths_server, rfam = mod_rfam_server,
                 overlap = mod_overlap_server, core = mod_core_server)
    inputs <- list(overview = list(), taxonomy = list(rank = "Species", n = 10, unit = "RPM"),
                   lengths = list(by = "dataset", scale = "frac", logy = TRUE, range = c(15, 100)),
                   rfam = list(level = "Biotype", norrna = FALSE, n = 15), overlap = list(),
                   core = list(metric = "rpm", cmp = "log2FC_Gut_to_RJ"))
    outs <- list(overview = c("boxes", "cascade", "table"), taxonomy = c("bar", "table"),
                 lengths = "plot", rfam = c("bar", "hits"), overlap = c("bar", "table"),
                 core = c("bar", "table"))
    for (m in names(mods)) {
      ok <- tryCatch({
        testServer(mods[[m]], args = list(ctx = ctx), {
          do.call(session$setInputs, inputs[[m]])
          for (o in outs[[m]]) output[[o]]
        })
        TRUE
      }, error = function(e) { message("  ", m, ": ", conditionMessage(e)); FALSE })
      check(sprintf("[%s] %s tab renders", rid, m), ok)
    }
  }
}

cat(sprintf("\n%d failed\n", n_fail))
quit(status = as.integer(n_fail > 0))
