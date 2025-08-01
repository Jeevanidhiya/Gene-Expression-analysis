library(glmnet)  #
library(e1071) #
library(pROC)
library(GGally) #
library(Amelia) #
library(mice) #

pcaUI <- function(id11) {
  ns <- NS(id11)
  tabPanel("Principal Component Analysis (PCA) ", 
           
           titlePanel("Principal Component Analysis (PCA) "),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("pcafile1"), "Upload the Data File"),
               selectInput(ns("gene_col"), "Select the Gene Names Column", choices = NULL, selected = NULL),
               actionButton(ns('pcaanalyze'),'Run Analysis')
             ),
             
             mainPanel(
               tabsetPanel(
                 tabPanel("Bi Plot", plotOutput(ns("biplotpca")),downloadButton(ns("downloadbiplotpca"), label = "Download",style="position: absolute; right:0; top:0; ")),
                 tabPanel("Scree plot", plotOutput(ns("scree_plotpca")),downloadButton(ns("downloadscree_plotpca"), label = "Download",style="position: absolute; right:0; top:0; ")),
                 tabPanel("Variable importance Plot", plotOutput(ns("variable_importance_plotpca")),downloadButton(ns("downloadvariable_importance_plotpca"), label = "Download",style="position: absolute; right:0; top:0; ")),
                 tabPanel("Individuals plot", plotOutput(ns("individuals_plotpca")),downloadButton(ns("downloadindividuals_plotpca"), label = "Download",style="position: absolute; right:0; top:0; "))
               )
             )   ) )
  
} 


pcaServer <- function(id11) {
  moduleServer(id11, function(input, output, session) {
    
    observeEvent(input$pcafile1, {
      req(input$pcafile1)
      
      # Read the uploaded CSV file
      data <- read.csv(input$pcafile1$datapath)
      
      # Update choices for gene_col selectInput
      updateSelectInput(session, "gene_col", choices = colnames(data))
    })
    
    observeEvent(input$pcaanalyze, {
      req(input$pcafile1)
      req(input$gene_col)
      data <- read.csv(input$pcafile1$datapath)
      
      gene_col <- input$gene_col
      # Extract gene names from the selected column
      gene_names <- data[[gene_col]]
      
      # Remove the selected column from the data
      data <- data[, -which(names(data) %in% c(gene_col))]
      
      # Calculate principal components
      results <- prcomp(data, scale = TRUE)
      
      # Reverse the signs
      results$rotation <- -1 * results$rotation 
      rownames(results$rotation) <- colnames(data)
      
      # Display principal components
      results$rotation 
      
      # Reverse the signs of the scores
      results$x <- -1 * results$x
      
      output$biplotpca<- renderPlot({
        biplot(results, scale = 0)
        legend("bottomright", legend = c("Group 1", "Group 2"), col = c("black", "pink"), pch = 1, title = "Groups", cex = 0.8)
      })
      
      output$downloadbiplotpca <- downloadHandler(
        filename = "biplot.png",
        content = function(file) {
          png(file)
          biplot(results, scale = 0)
          legend("bottomright", legend = c("Group 1", "Group 2"), col = c("black", "pink"), pch = 1, title = "Groups", cex = 0.8)
          dev.off()
        }
      ) 
      
      plotscree_plotpca= function(){
        var_explained = results$sdev^2 / sum(results$sdev^2)
        plot(1:length(var_explained), var_explained, type = "b", 
             xlab = "Principal Component", ylab = "Proportion of Variance Explained",
             main = "Scree Plot")
      }
      
      output$scree_plotpca<- renderPlot({
        plotscree_plotpca()
      }) 
      
      output$downloadscree_plotpca <- downloadHandler(
        filename = "screeplot.png",
        content = function(file) {
          png(file)
          plotscree_plotpca()
          dev.off()
        }
      )
      
      plotvariable_importance_plotpca = function(){
        variance_ratio <- results$sdev^2 / sum(results$sdev^2)
        var_importance <- t(results$rotation[,1:2]) * sqrt(variance_ratio[1:2])
        barplot(abs(var_importance), beside = TRUE, col = c("blue", "red"),
                names.arg = colnames(data), 
                main = "Variable Importance Plot",
                xlab = "Principal Component", ylab = "Variable Importance")
        legend("topright", legend = c("PC1", "PC2"), fill = c("blue", "red"), 
               x = "topright", y = 1, bty = "n")
      }
      
      
      output$variable_importance_plotpca<- renderPlot({
        plotvariable_importance_plotpca()
      }) 
      
      output$downloadvariable_importance_plotpca <- downloadHandler(
        filename = "variable.png",
        content = function(file) {
          png(file)
          plotvariable_importance_plotpca()
          dev.off()
        }
      )
      
      plotindividuals_plotpca = function(){
        # Individuals Plots
        plot(results$x[,1], results$x[,2], 
             xlab = "Principal Component 1", ylab = "Principal Component 2",
             main = "Individuals Plot", pch = 19, col = 1:length(gene_names))  
        
        # Add legends for gene names
        legend("topright", legend = gene_names, col = 1:length(gene_names), pch = 19, title = "Gene Names", cex = 0.8)
        
      }
      
      
      output$individuals_plotpca<- renderPlot({
        plotindividuals_plotpca()
      }) 
      
      output$downloadindividuals_plotpca <- downloadHandler(
        filename = "individual.png",
        content = function(file) {
          png(file)
          plotindividuals_plotpca()
          dev.off()
        }
      )
      
    })
    
    
    
    
  })
}