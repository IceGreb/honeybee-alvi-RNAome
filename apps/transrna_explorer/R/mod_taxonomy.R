mod_taxonomy_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "small text-muted mb-2",
        "Taxonomy tables are pooled per dataset; the sample selection does not apply here."),
    layout_columns(
      selectInput(ns("rank"), "Rank", TAX_RANKS, selected = "Kingdom"),
      sliderInput(ns("n"), "Top N taxa", min = 3, max = 30, value = 10, step = 1),
      radioButtons(ns("unit"), "Units", c("RPM" = "RPM", "% of transRNAs" = "Percentage"), inline = TRUE)
    ),
    card(card_header(textOutput(ns("title"), inline = TRUE)),
         uiOutput(ns("note")), plotlyOutput(ns("bar"), height = "460px"), plot_download_ui(ns("dl"))),
    card(card_header("All taxa at this rank"), DTOutput(ns("table")),
         downloadButton(ns("csv"), "CSV", class = "btn-sm mt-2"))
  )
}

mod_taxonomy_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    tax <- reactive({
      t <- ctx$data()$taxonomy
      req(t)
      t[t$Rank == input$rank & t$Dataset %in% ctx$datasets(), , drop = FALSE]
    })
    output$note <- renderUI(missing_note(ctx$data()$taxonomy, "Taxonomy"))
    output$title <- renderText(sprintf("Top %d taxa at %s rank", input$n, input$rank))

    top <- reactive({
      t <- tax()
      req(nrow(t) > 0)
      do.call(rbind, lapply(split(t, t$Dataset), function(d)
        cbind(Dataset = d$Dataset[1], top_n_taxa(d, input$n))))
    })
    bar_plot <- reactive({
      d <- top()
      pal <- taxon_palette(d$Taxonomy)
      lev <- c(setdiff(names(pal), c("Other", "Unclassified")), intersect(c("Other", "Unclassified"), names(pal)))
      d$Taxonomy <- factor(d$Taxonomy, levels = rev(lev))
      d$Dataset <- vapply(d$Dataset, function(x) ctx$cfg$datasets[[x]]$label, "")
      d$value <- d[[input$unit]]
      ylab <- if (input$unit == "RPM") "RPM" else "% of transRNAs"
      ggplot(d, aes(Dataset, value, fill = Taxonomy,
                    text = sprintf("%s\n%s\nRPM: %s\n%.3f%%", Dataset, Taxonomy,
                                   format(round(RPM), big.mark = ","), Percentage))) +
        geom_col(width = 0.6) + scale_fill_manual(values = pal, breaks = lev) +
        labs(x = NULL, y = ylab, fill = input$rank) + theme_transrna()
    })
    output$bar <- renderPlotly(ggplotly(bar_plot(), tooltip = "text"))
    plot_download_server("dl", bar_plot, function()
      sprintf("%s_taxonomy_%s_top%d", ctx$data()$id, input$rank, input$n), width = 9, height = 6)

    output$table <- renderDT({
      t <- tax()[, c("Dataset", "Taxonomy", "RPM", "Percentage")]
      datatable(t[order(t$Dataset, -t$RPM), ], rownames = FALSE, filter = "top",
                options = list(pageLength = 15)) |>
        formatRound(c("RPM", "Percentage"), 3)
    })
    output$csv <- downloadHandler(
      filename = function() sprintf("%s_taxonomy_%s.csv", ctx$data()$id, input$rank),
      content = function(file) utils::write.csv(tax(), file, row.names = FALSE)
    )
  })
}
