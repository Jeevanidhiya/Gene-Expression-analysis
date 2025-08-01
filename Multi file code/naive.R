library(randomForest) #
library(cluster) #
library(ggplot2)
library(tidyr) #
library(neuralnet) #
library(caret) #
library(tidyverse) #
library(factoextra) #
library(glmnet)  #

options(shiny.maxRequestSize = 100*1024^2)
#install.packages("e1071") 
library(e1071)
naiveUI <- function(id10) {
  ns <- NS(id10)
  
  tabPanel("Naive Bayes",
           titlePanel("Naive Bayes Classifier"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("nvfile"), "Upload the Data File",
                         accept = c( "text/csv", "text/comma-separated-values,text/plain",".csv")),
               numericInput(ns("pp"), "Enter the Percentage for data partitioning", value = 60),
               numericInput(ns("features"), "Enter the Feature to display", value = 1),
               actionButton(ns("run_naive"), "Run Analysis")
             ),
             mainPanel(
               tabsetPanel(
                 tabPanel("Missingness Plot", plotOutput(ns("miss_plot")), 
                          downloadButton(ns("downloadmiss_plot"), label = "Download")),
                 tabPanel("Pairs Plot", plotOutput(ns("ggp_plot")), 
                          downloadButton(ns("downloadggp_plot"), label = "Download")),
                 tabPanel("Feature Plot", plotOutput(ns("feature_plot")), 
                          downloadButton(ns("downloadfeature_plot"), label = "Download")),
                 tabPanel("Roc Plot", plotOutput(ns("roc_plot")), 
                          downloadButton(ns("downloadroc_plot"), label = "Download")),
                 tabPanel("Confusion Matrix", verbatimTextOutput(ns("confusion_matrixx3")), 
                          downloadButton(ns("downloadconfusion_matrixx3"), label = "Download"))
               )
             )
           ))
}



naiveServer <- function(id10) {
  moduleServer(id10, function(input, output, session) {
    
    observeEvent(input$run_naive, {
      req(input$nvfile)
      req(input$pp)
      req(input$features)
      data_nv <- read.csv(input$nvfile$datapath)
      
      # Convert the last column to factor
      data_nv[, ncol(data_nv)] <- as.factor(data_nv[, ncol(data_nv)])
      
      # Split data into train and test sets
      indexes <- createDataPartition(data_nv[[ncol(data_nv)]], p = input$pp / 100, list = FALSE)
      train <- data_nv[indexes, ]
      test <- data_nv[-indexes, ]
      
      # Train Naive Bayes model
      nb_model <- naiveBayes(train[, -ncol(train)], train[, ncol(train)])
      
      # Make predictions on the test set
      nb_pred <- predict(nb_model, test[, -ncol(test)])
      
      # Compute accuracy
      accuracy <- mean(nb_pred == test[, ncol(test)])
      output$accuracyy3 <- renderText(paste("Accuracy:", accuracy)) 
      
      
      plotfeature_plot = function(){
        feature_index <- input$features
        class_colors <- c("red", "blue", "green", "purple", "orange") 
        par(mfrow=c(1,2))
        for (j in 1:length(levels(train[, ncol(train)]))) {
          class_data <- train[train[, ncol(train)] == levels(train[, ncol(train)])[j], feature_index]
          plot(density(class_data), col = class_colors[j], 
               main = paste("Feature", feature_index, "Distribution for", levels(train[, ncol(train)])[j]))
        }
        legend("topright", legend = levels(train[, ncol(train)]), fill = class_colors)
      }
      
      # Display plots for Feature 1
      output$feature_plot <- renderPlot({
        plotfeature_plot()
      })
      
      output$downloadfeature_plot <- downloadHandler(
        filename = "feature_plot.png",
        content = function(file) {
          png(file)
          plotfeature_plot()
          dev.off()
        }
      )
      # Confusion matrix
      conf_matrix <- confusionMatrix(nb_pred, test[, ncol(test)])
      output$confusion_matrixx3 <- renderPrint(conf_matrix)
      
      output$downloadconfusion_matrixx3 <- downloadHandler(
        filename = "confusion_matrix.txt",
        content = function(file) {
          writeLines(capture.output(conf_matrix), file)
        }
      )
      
      # ROC curve
      output$roc_plot <- renderPlot({
        roc_curve <- roc(test[, ncol(test)], as.numeric(nb_pred))
        plot(roc_curve, col = "blue")
      }) 
      
      output$downloadroc_plot <- downloadHandler(
        filename = "roc_plot.png",
        content = function(file) {
          png(file)
          roc_curve <- roc(test[, ncol(test)], as.numeric(nb_pred))
          plot(roc_curve, col = "blue")
          dev.off()
        }
      )
      
      output$ggp_plot <- renderPlot({
        ggpairs(data_nv)
      })
      
      output$downloadggp_plot <- downloadHandler(
        filename = "ggp_plot.png",
        content = function(file) {
          png(file)
          ggpairs(data_nv)
          dev.off()
        }
      )
      
      
      output$miss_plot <- renderPlot({
        missmap(data_nv)
      })
      
      output$downloadmiss_plot <- downloadHandler(
        filename = "miss_plot.png",
        content = function(file) {
          png(file)
          missmap(data_nv)
          dev.off()
        }
      )
      
    }) 
  })
}