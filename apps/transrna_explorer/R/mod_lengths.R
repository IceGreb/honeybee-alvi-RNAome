mod_lengths_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("source")),
    layout_columns(
      radioButtons(ns("by"), "Show", c("Per sample" = "sample", "Dataset mean" = "dataset"), inline = TRUE),
      radioButtons(ns("scale"), "Y axis", c("Fraction of total" = "frac", "Count" = "count"), inline = TRUE),
      checkboxInput(ns("logy"), "Log y", FALSE),
      sliderInput(ns("range"), "Length (nt)", min = 15, max = 150, value = c(15, 100))
    ),
    card(card_header("Length distribution of candidates (>=5 duplicates)"),
         uiOutput(ns("note")), plotlyOutput(ns("plot"), height = "440px"), plot_download_ui(ns("dl")))
  )
}

mod_lengths_server <- function(id, ctx) {
  moduleServer(id, function(input, output, session) {
    output$note <- renderUI(missing_note(ctx$data()$hists, "Length histograms"))
    output$source <- renderUI({
      s <- ctx$data()$run$files$length_hist_note
      if (!is.null(s)) div(class = "alert alert-info small", s)
    })
    dat <- reactive({
      h <- ctx$data()$hists
      req(h)
      h <- h[h$sample %in% ctx$samples(), , drop = FALSE]
      req(nrow(h) > 0)
      h$frac <- h$count / ave(h$count, h$sample, FUN = sum)
      h$dataset <- sample_dataset(ctx$cfg)[h$sample]
      h <- h[h$length >= input$range[1] & h$length <= input$range[2], ]
      if (input$by == "dataset") {
        h <- stats::aggregate(cbind(count, frac) ~ dataset + length, h, mean)
        h$group <- vapply(h$dataset, function(x) ctx$cfg$datasets[[x]]$label, "")
      } else h$group <- h$sample
      h$value <- h[[input$scale]]
      h
    })
    len_plot <- reactive({
      d <- dat()
      p <- ggplot(d, aes(length, value, colour = group, group = group,
                         text = sprintf("%s\n%d nt\ncount: %s\nfraction: %.4f",
                                        group, length, format(round(count), big.mark = ","), frac))) +
        geom_line() + labs(x = "Length (nt)", colour = NULL,
                           y = if (input$scale == "frac") "Fraction of candidates" else "Count") +
        theme_transrna()
      if (input$logy) p <- p + scale_y_log10()
      p
    })
    output$plot <- renderPlotly(ggplotly(len_plot(), tooltip = "text"))
    plot_download_server("dl", len_plot, function() paste0(ctx$data()$id, "_lengths_", input$by))
  })
}
