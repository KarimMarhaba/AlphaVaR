# Minimal test: Report tab is FIRST tab, auto-click via JS after 2 seconds
library(shiny)
library(bslib)

devtools::load_all(".")

ui <- page_sidebar(
  sidebar = sidebar(title = "Test"),
  # Report tab is FIRST so it's immediately visible
  navset_card_tab(
    id = "main_tabs",
    nav_panel(
      title = "Report",
      icon = icon("file-pdf"),
      av_ui_report_builder()
    ),
    nav_panel(
      title = "Other",
      p("Some other tab content")
    )
  ),
  # Auto-click rb_add_block after 2 seconds
  tags$script(HTML("
    $(document).ready(function() {
      setTimeout(function() {
        console.log('Auto-clicking rb_add_block...');
        var btn = document.getElementById('rb_add_block');
        if (btn) {
          console.log('Button found, clicking...');
          btn.click();
        } else {
          console.log('Button NOT found in DOM!');
        }
      }, 2000);
    });
  "))
)

server <- function(input, output, session) {
  current_obj <- reactiveVal(NULL)

  message("[SERVER] About to call av_server_report_builder...")
  tryCatch({
    rb <- av_server_report_builder(input, output, session, current_obj)
    message("[SERVER] av_server_report_builder returned successfully")
  }, error = function(e) {
    message("[SERVER] ERROR in av_server_report_builder: ", conditionMessage(e))
  })

  # CONTROL: direct observer in same server function
  observeEvent(input$rb_add_block, {
    message("[SERVER-DIRECT] rb_add_block fired! value=", input$rb_add_block)
  })
}

shiny::shinyApp(ui, server, options = list(port = 4569L))
