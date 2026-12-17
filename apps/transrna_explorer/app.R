library(shiny)
library(bslib)
library(ggplot2)
library(plotly)
library(DT)

cfg_path <- Sys.getenv("TRANSRNA_EXPLORER_CONFIG", "config.yml")
if (!file.exists(cfg_path)) stop("No config.yml: copy config.example.yml to config.yml and set data_root.")
cfg <- read_config(cfg_path)

run_choices <- stats::setNames(names(cfg$runs), vapply(cfg$runs, `[[`, "", "label"))
ds_choices <- stats::setNames(names(cfg$datasets), vapply(cfg$datasets, `[[`, "", "label"))

ui <- page_sidebar(
  title = "transRNA Candidate Explorer",
  theme = bs_theme(version = 5, base_font = font_collection("Helvetica", "Arial", "sans-serif")),
  sidebar = sidebar(
    width = 300,
    selectInput("run", "Run", run_choices, selected = cfg$default_run),
    checkboxGroupInput("datasets", "Datasets", ds_choices, selected = names(cfg$datasets)),
    selectizeInput("samples", "Samples", choices = NULL, multiple = TRUE),
    div(class = "small text-muted", "Read-only. Values are the pipeline's own outputs for the chosen run.")
  ),
  div(class = "small text-muted mb-2", textOutput("status")),
  navset_card_underline(
    nav_panel("Overview", mod_overview_ui("overview")),
    nav_panel("Taxonomy", mod_taxonomy_ui("taxonomy")),
    nav_panel("Lengths", mod_lengths_ui("lengths")),
    nav_panel("Rfam biotypes", mod_rfam_ui("rfam")),
    nav_panel("Overlap", mod_overlap_ui("overlap")),
    nav_panel("Core genera", mod_core_ui("core"))
  )
)

server <- function(input, output, session) {
  data <- reactive(load_run(cfg, req(input$run)))
  observeEvent(input$datasets, {
    s <- unlist(lapply(input$datasets, function(d) cfg$datasets[[d]]$samples))
    updateSelectizeInput(session, "samples", choices = s, selected = s)
  }, ignoreNULL = FALSE)
  ctx <- list(cfg = cfg, data = data,
              datasets = reactive(input$datasets), samples = reactive(input$samples))
  output$status <- renderText(run_status(data()))
  mod_overview_server("overview", ctx)
  mod_taxonomy_server("taxonomy", ctx)
  mod_lengths_server("lengths", ctx)
  mod_rfam_server("rfam", ctx)
  mod_overlap_server("overlap", ctx)
  mod_core_server("core", ctx)
}

shinyApp(ui, server)
