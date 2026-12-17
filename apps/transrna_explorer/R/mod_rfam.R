mod_rfam_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "small text-muted mb-2",
        "Rfam tables are pooled per dataset; the hit-rate table below is per sample."),
    layout_columns(
      radioButtons(ns("level"), "Group by", c("Biotype" = "Biotype", "Rfam family" = "family"), inline = TRUE),
      checkboxInput(ns("norrna"), "Exclude rRNA (the deliverable's noRNA tables)", FALSE),
      sliderInput(ns("n"), "Top N", min = 5, max = 40, value = 15)
    ),
    card(card_header("Share of Rfam hits (%)"), uiOutput(ns("note")),
         plotlyOutput(ns("bar"), height = "480px"), plot_download_ui(ns("dl"))),
    card(card_header("Rfam hit rate per sample"), DTOutput(ns("hits")))
  )
}

mod_rfam_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    tab <- reactive({
      d <- if (input$norrna) ctx$data()$rfam_norrna else ctx$data()$rfam
      req(d)
      d[d$Dataset %in% ctx$datasets(), , drop = FALSE]
    })
    output$note <- renderUI(missing_note(
      if (input$norrna) ctx$data()$rfam_norrna else ctx$data()$rfam, "The Rfam biotype table"))

    agg <- reactive({
      d <- tab()
      d$key <- if (input$level == "Biotype") d$Biotype else sprintf("%s %s", d$RFAM, d$Description)
      a <- stats::aggregate(Percentage ~ Dataset + key, d, sum)
      tot <- stats::aggregate(Percentage ~ key, a, sum)
      # the source already has an "Other" biotype; it joins the Other bucket
      tot <- tot[tot$key != "Other", ]
      keep <- utils::head(tot$key[order(-tot$Percentage)], input$n)
      a$key[!a$key %in% keep] <- "Other"
      a <- stats::aggregate(Percentage ~ Dataset + key, a, sum)
      a$key <- factor(a$key, levels = rev(c(keep, "Other")))
      a$Dataset <- vapply(a$Dataset, function(x) ctx$cfg$datasets[[x]]$label, "")
      a
    })
    bar_plot <- reactive({
      ggplot(agg(), aes(Percentage, key, fill = Dataset,
                        text = sprintf("%s\n%s: %.4f%%", Dataset, key, Percentage))) +
        geom_col(position = position_dodge(width = 0.8), width = 0.75) +
        scale_fill_manual(values = DATASET_COLORS) +
        labs(x = "% of Rfam hits", y = NULL, fill = NULL) + theme_transrna()
    })
    output$bar <- renderPlotly(ggplotly(bar_plot(), tooltip = "text"))
    plot_download_server("dl", bar_plot, function()
      sprintf("%s_rfam_%s%s", ctx$data()$id, input$level, if (input$norrna) "_noRNA" else ""),
      width = 9, height = 7)

    output$hits <- renderDT({
      h <- ctx$data()$rfam_hit_rate
      validate(need(h, "Hit-rate table not available for this run."))
      h <- h[h$sample %in% ctx$samples(), , drop = FALSE]
      datatable(h, rownames = FALSE, options = list(dom = "t", scrollX = TRUE)) |>
        formatRound(grep("^pct", names(h), value = TRUE), 2)
    })
  })
}
