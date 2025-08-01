
library(cluster)

KmeansUI <- function(id7) {
  ns <- NS(id7)
  tabPanel("K-means Clustering", 
           titlePanel("K-Means Clustering"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("kfile"), "Upload the Data File"),
               numericInput(ns("clusters"), "Enter the Number of Clusters", value = 3, min = 1, max = 10, step = 1),
               selectInput(ns("gene_col1"), "Select the Gene Names Column", choices = NULL, selected = NULL),
               actionButton(ns("analyzekmeans"), "Run Clustering")
             ),
             mainPanel(
               tabsetPanel(
                 tabPanel("Cluster Plot", plotOutput(ns("cluster_plot")), downloadButton(ns("downloadcluster_plot"), label = "Download")),
                 tabPanel("Cluster Table", tableOutput(ns("ktable")))
               )
             )
           ))
}




KmeansServer <- function(id7) {
  moduleServer(id7, function(input, output, session) {
    observeEvent(input$kfile, {
      req(input$kfile)
      
      # Read the uploaded CSV file
      data <- read.csv(input$kfile$datapath)
      
      # Update choices for gene_col selectInput
      updateSelectInput(session, "gene_col1", choices = colnames(data))
    })
    observeEvent(input$analyzekmeans, {
      req(input$kfile)
      req(input$clusters)
      data = read.csv(input$kfile$datapath, header = TRUE, stringsAsFactors = FALSE)
      
      
      gene_col1 <- input$gene_col1
      # Extract gene names from the selected column
      gene_names <- data[[gene_col1]]
      
      # Remove the selected column from the data
      data <- data[, -which(names(data) %in% c(gene_col1))]
      
      # Transpose the data
      data <- t(data)
      
      # Perform k-means clustering
      set.seed(123) # for reproducibility
      k <- input$clusters
      km <- kmeans(data, centers = k)
      #km = kmeans(df, centers = k, nstart = 25) 
      
      
      plotcluster_plot= function(){
        p <- fviz_cluster(km, data = data, geom = "point", stand = FALSE, 
                          ggtheme = theme_minimal(), main = paste("k-means clustering (k =", k, ")"),
                          label = "none")
        
        # Extract cluster centers
        centers <- as.data.frame(km$centers)
        
        # Add sample names as labels
        p + geom_text(data = centers, aes(x = V1, y = V2, label = rownames(centers)), vjust = -1)
      }
      
      # Plot the clusters
      output$cluster_plot <- renderPlot({
        plotcluster_plot()
      }) 
      
      output$downloadcluster_plot <- downloadHandler(
        filename = "kmean_plot.png",
        content = function(file) {
          png(file)
          plotcluster_plot()
          dev.off()
        }
      )
      
      output$ktable <- renderTable({ 
        # Print cluster assignments
        data_with_clusters <- cbind(gene_names, cluster = km$cluster)
        data_with_clusters
      }) 
      
      
      
    }) 
    
  })
}