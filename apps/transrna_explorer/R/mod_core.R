mod_core_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "small text-muted mb-2",
        "Core gut genera from the Kraken2 profiles, compared as dataset means; the sample selection does not apply."),
    layout_columns(
      radioButtons(ns("metric"), "Measure",
                   c("RPM of all reads" = "rpm", "% of core genera" = "relpct"), inline = TRUE),
      radioButtons(ns("cmp"), "Comparison",
                   c("Gut to RJ" = "log2FC_Gut_to_RJ", "RJ to SLT" = "log2FC_RJ_to_SLT"), inline = TRUE)
    ),
    card(card_header("log2 fold change of core genera"), uiOutput(ns("note")),
         div(class = "small text-muted", textOutput(ns("formula"))),
         plotlyOutput(ns("bar"), height = "420px"), plot_download_ui(ns("dl"))),
    card(card_header("Dataset means"), DTOutput(ns("table")))
  )
}

mod_core_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    tab <- reactive(if (input$metric == "rpm") ctx$data()$core_rpm else ctx$data()$core_relpct)
    output$note <- renderUI(missing_note(tab(), "The core-genus table"))
    pair <- reactive(if (input$cmp == "log2FC_Gut_to_RJ") c("Gut", "RJ") else c("RJ", "SLT"))
    # pseudocounts reproduce the source tables exactly
    output$formula <- renderText(sprintf(
      "log2FC = log2((%s mean + %s) / (%s mean + %s)). Positive: higher in %s; negative: higher in %s.",
      pair()[2], if (input$metric == "rpm") "0.001" else "0.01", pair()[1],
      if (input$metric == "rpm") "0.001" else "0.01", pair()[2], pair()[1]))
    bar_plot <- reactive({
      d <- tab()
      req(d)
      p <- pair()
      d$fc <- d[[input$cmp]]
      d <- d[is.finite(d$fc), ]
      d$Genus <- factor(d$Genus, levels = d$Genus[order(d$fc)])
      d$higher <- factor(ifelse(d$fc > 0, p[2], p[1]), levels = rev(p))
      ggplot(d, aes(fc, Genus, fill = higher,
                    text = sprintf("%s\nlog2FC %.2f\nGut mean %.4g\nRJ mean %.4g\nSLT mean %.4g",
                                   Genus, fc, Gut_mean, RJ_mean, SLT_mean))) +
        geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.3) +
        scale_fill_manual(values = DATASET_COLORS[p], drop = FALSE) +
        labs(x = sprintf("log2 fold change (%s / %s)", p[2], p[1]), y = NULL, fill = "Higher in") +
        theme_transrna()
    })
    output$bar <- renderPlotly(ggplotly(bar_plot(), tooltip = "text"))
    plot_download_server("dl", bar_plot, function()
      sprintf("%s_core_%s_%s", ctx$data()$id, input$metric, input$cmp), width = 7, height = 5)
    output$table <- renderDT({
      d <- tab()
      validate(need(d, "Not available for this run."))
      datatable(d, rownames = FALSE, options = list(dom = "t")) |>
        formatSignif(setdiff(names(d), "Genus"), 4)
    })
  })
}
