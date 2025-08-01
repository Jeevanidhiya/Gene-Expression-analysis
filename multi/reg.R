
library(tidyr) #
library(neuralnet) #
library(caret) #
library(tidyverse) #
library(factoextra) #
library(glmnet)  #
library(e1071)

regUI <- function(id12) {
  ns <- NS(id12)
  tabPanel("Regression",
           titlePanel("LASSO and Ridge Regression"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("regfile"), "Upload the Data File",
                         accept = c("text/csv", "text/comma-separated-values,text/plain", ".csv")),
               actionButton(ns("regButton"), "Run Analysis")
             ),
             mainPanel(
               tabsetPanel(
                 tabPanel("LASSO Coefficients", plotOutput(ns("lasso_plot")),downloadButton(ns("downloadlasso_plot"), label = "Download",style="position: absolute; right:0; top:0; ")),
                 tabPanel("Ridge Coefficients", plotOutput(ns("ridge_plot")),downloadButton(ns("downloadridge_plot"), label = "Download",style="position: absolute; right:0; top:0; "))
               ) ) )) 
  
} 


regServer <- function(id12) {
  moduleServer(id12, function(input, output, session) {
    
    observeEvent(input$regButton, {
      data <- reactive({
        req(input$regfile)
        read.csv(input$regfile$datapath)
      })
      
      # Perform LASSO and Ridge regression
      
      plotlasso_plot=function(){
        data_matrix <- as.matrix(data()[, c("logFC", "AveExpr", "t", "P.Value")])
        y <- as.numeric(data()$adj.P.Val)
        lasso_model <- cv.glmnet(data_matrix, y, alpha = 1)
        plot(lasso_model, xvar = "lambda", label = TRUE, col = rainbow(ncol(data_matrix)))
        #legend("topright", legend = colnames(data_matrix), col = rainbow(ncol(data_matrix)), lty = 1)
      }
      
      output$lasso_plot <- renderPlot({
        plotlasso_plot()
      }) 
      
      output$downloadlasso_plot <- downloadHandler(
        filename = "lasso_plot.png",
        content = function(file) {
          png(file)
          plotlasso_plot()
          dev.off()
        }
      )
      
      plotridge_plot = function(){
        data_matrix <- as.matrix(data()[, c("logFC", "AveExpr", "t", "P.Value")])
        y <- as.numeric(data()$adj.P.Val)
        ridge_model <- cv.glmnet(data_matrix, y, alpha = 0)
        plot(ridge_model, xvar = "lambda", label = TRUE, col = rainbow(ncol(data_matrix)))
        #legend("topright", legend = colnames(data_matrix), col = rainbow(ncol(data_matrix)), lty = 1)
      }
      
      output$ridge_plot <- renderPlot({
        plotridge_plot()
      })
      
      output$downloadridge_plot <- downloadHandler(
        filename = "ridge_plot.png",
        content = function(file) {
          png(file)
          plotridge_plot()
          dev.off()
        }
      )
      
    })
    
  })
}