mod_overlap_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-info small",
        "Both sides are taxonomy-confirmed candidate sets (after all filters), re-inflated by duplicate weight.",
        "Comparing a filtered set with a raw read pool would give misleading numbers."),
    card(card_header("RJ vs SLT: share of each dataset's candidates found in the other (MMseqs2)"),
         uiOutput(ns("note")), plotlyOutput(ns("bar"), height = "340px"), plot_download_ui(ns("dl"))),
    card(card_header("Overlap summary"), DTOutput(ns("table"))),
    div(class = "small text-muted",
        "Shared taxa and sample-level overlap need per-candidate data (Phase 2).")
  )
}

mod_overlap_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    output$note <- renderUI(missing_note(ctx$data()$overlap, "The MMseqs2 overlap summary"))
    dat <- reactive({
      o <- ctx$data()$overlap
      req(o)
      o$label <- vapply(o$dataset, function(x) ctx$cfg$datasets[[x]]$label, "")
      rbind(
        data.frame(label = o$label, measure = "By count", pct = o$overlap_pct_by_count,
                   n = o$aligned_candidates, total = o$total_candidates),
        data.frame(label = o$label, measure = "By weight", pct = o$overlap_pct_by_weight,
                   n = o$aligned_weighted_reads, total = o$total_weighted_reads)
      )
    })
    bar_plot <- reactive({
      ggplot(dat(), aes(label, pct, fill = measure,
                        text = sprintf("%s, %s\n%s of %s\n%.2f%%", label, tolower(measure),
                                       format(n, big.mark = ","), format(total, big.mark = ","), pct))) +
        geom_col(position = position_dodge(width = 0.75), width = 0.7) +
        scale_fill_manual(values = c("By count" = "#aec7e8", "By weight" = "#1f77b4")) +
        scale_y_continuous(limits = c(0, 100)) +
        labs(x = NULL, y = "% aligned to the other dataset", fill = NULL) + theme_transrna()
    })
    output$bar <- renderPlotly(ggplotly(bar_plot(), tooltip = "text"))
    plot_download_server("dl", bar_plot, function() paste0(ctx$data()$id, "_overlap"), width = 6, height = 4)
    output$table <- renderDT(datatable(ctx$data()$overlap, rownames = FALSE, options = list(dom = "t")))
  })
}
