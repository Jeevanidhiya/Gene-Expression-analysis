hieUI <- function(id8) {
  ns <- NS(id8)
  tabPanel("Hierarchical Clustering",
           titlePanel("Hierarchical Clustering"),
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("hfile"), label = "Upload the Data File:",
                         accept = c(
                           "text/csv",
                           "text/comma-separated-values,text/plain",
                           ".csv")),
               actionButton(ns("run_analysis"), label = "Run Clustering")
             ),
             mainPanel(
               tabPanel("HC", plotOutput(ns("hclust_plot")), downloadButton(ns("downloadhclust_plot"), label = "Download", style = "position: absolute; right:0; top:0; "))
             )
           ))
}



hieServer <- function(id8) {
  moduleServer(id8, function(input, output, session) {
    data_reactive <- reactive({
      req(input$hfile)
      inFile <- input$hfile
      if (is.null(inFile)) return(NULL)
      df <- read.csv(inFile$datapath, row.names = 1, header = FALSE, sep = ",")
      df <- t(df)
      rownames(df) <- df[, 1]
      df <- df[, -1]
      mode(df) <- "numeric"
      return(df)
    }) 
    
    observeEvent(input$run_analysis, {
      
      plothclust_plot= function(){
        data_df <- data_reactive()
        if (!is.null(data_df)) {
          d <- dist(as.matrix(data_df))
          hc <- hclust(d)
          plot(hc)
        }
      }
      output$hclust_plot <- renderPlot({
        plothclust_plot()
      }) 
      
      output$downloadhclust_plot <- downloadHandler(
        filename = "hc_plot.png",
        content = function(file) {
          png(file)
          plothclust_plot()
          dev.off()
        }
      )
    })
  })
}