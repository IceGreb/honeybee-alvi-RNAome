CASCADE_COLS <- c(bee = "Bee (STAR mapped)", contaminants = "Contaminants (BBSplit)",
                  metagenome = "Metagenome (MAGs)", invertebrates = "Invertebrates",
                  not_classified = "Not classified", transRNAs = "transRNAs")

mod_overview_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("boxes")),
    card(card_header("Fate of trimmed reads per sample (%)"),
         uiOutput(ns("cascade_note")), plotlyOutput(ns("cascade"), height = "380px"),
         plot_download_ui(ns("dl_cascade"))),
    card(card_header("Read counts per sample"),
         DTOutput(ns("table")), downloadButton(ns("csv"), "CSV", class = "btn-sm mt-2"))
  )
}

mod_overview_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    output$boxes <- renderUI({
      ds <- ctx$data()$dataset_summary
      if (is.null(ds)) return(missing_note(ds, "The dataset summary"))
      ds <- ds[ds$Dataset %in% ctx$datasets(), , drop = FALSE]
      fmt <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d, big.mark = ",")
      boxes <- lapply(seq_len(nrow(ds)), function(i) {
        r <- ds[i, ]
        lab <- ctx$cfg$datasets[[r$Dataset]]$label
        list(
          value_box(sprintf("%s: transRNAs after all filters", lab),
                    paste0(fmt(r[["Avg Total transRNAs after all filters %"]]), "%"),
                    sprintf("%s samples, mean", r$n_samples)),
          value_box(sprintf("%s: representative sequences (RPM)", lab),
                    fmt(r[["Avg Transmissible RNA representative seqs (RPM)"]], 0), "mean"),
          value_box(sprintf("%s: classified (Kraken2 + BLAST)", lab),
                    paste0(fmt(r[["Avg Classified total %"]]), "%"), "mean")
        )
      })
      do.call(layout_column_wrap, c(list(width = 1 / 3), unlist(boxes, recursive = FALSE)))
    })

    cascade_df <- reactive({
      cc <- ctx$data()$cascade
      req(cc)
      cc <- cc[cc$sample %in% ctx$samples(), , drop = FALSE]
      req(nrow(cc) > 0)
      long <- do.call(rbind, lapply(names(CASCADE_COLS), function(k)
        data.frame(sample = cc$sample, step = CASCADE_COLS[[k]], pct = cc[[k]], total = cc$SUM)))
      long$step <- factor(long$step, levels = rev(unname(CASCADE_COLS)))
      long$sample <- factor(long$sample, levels = rev(cc$sample))
      long
    })
    cascade_plot <- reactive({
      d <- cascade_df()
      ggplot(d, aes(pct, sample, fill = step,
                    text = sprintf("%s\n%s: %.3f%%\nRow sum: %.2f%%", sample, step, pct, total))) +
        geom_col(width = 0.75) +
        scale_fill_manual(values = stats::setNames(
          c("#e0c068", "#d62728", "#8c564b", "#9467bd", "#7f7f7f", "#2b9c2b"), CASCADE_COLS),
          breaks = unname(CASCADE_COLS)) +
        labs(x = "% of trimmed reads", y = NULL, fill = NULL) + theme_transrna()
    })
    output$cascade_note <- renderUI({
      cc <- ctx$data()$cascade
      if (is.null(cc)) return(missing_note(cc, "The pipeline cascade table"))
      off <- cc[abs(cc$SUM - 100) > 0.5, ]
      if (nrow(off)) div(class = "small text-muted",
        sprintf("Rows do not sum exactly to 100%% in the source table (%s). Shown as given.",
                paste(sprintf("%s %.2f%%", off$sample, off$SUM), collapse = ", ")))
    })
    output$cascade <- renderPlotly(ggplotly(cascade_plot(), tooltip = "text"))
    plot_download_server("dl_cascade", cascade_plot, function() paste0(ctx$data()$id, "_cascade"))

    table_df <- reactive({
      rc <- ctx$data()$read_counts
      req(rc)
      rc[rc$Sample %in% ctx$samples(), , drop = FALSE]
    })
    output$table <- renderDT(datatable(table_df(), rownames = FALSE,
                                       options = list(scrollX = TRUE, pageLength = 15, dom = "tip")))
    output$csv <- downloadHandler(
      filename = function() paste0(ctx$data()$id, "_read_counts.csv"),
      content = function(file) utils::write.csv(table_df(), file, row.names = FALSE)
    )
  })
}
