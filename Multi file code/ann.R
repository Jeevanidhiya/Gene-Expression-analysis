
library(neuralnet) #
library(caret) #

annUI <- function(id9) {
  ns <- NS(id9)
  tabPanel("Artificial Neural Network(ANN)",
           titlePanel("Artificial Neural Network(ANN)"),
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("annfile"), "Upload the Data File",
                         accept = c(".csv")),
               numericInput(ns("p"), "Enter the Percentage for data partitioning", value = 60),
               textInput(ns("hidden_layers"), "Enter the Number of neurons in hidden layers (comma-separated)"),
               actionButton(ns("train_model"), "Run Analysis")
             ),
             mainPanel(
               tabsetPanel(
                 tabPanel("Neural Network", plotOutput(ns("neuralnet_plot")), 
                          downloadButton(ns("downloadneuralnet_plot"), label = "Download")),
                 tabPanel("Confusion Matrix", verbatimTextOutput(ns("confusion_matrix22")), 
                          downloadButton(ns("downloadconfusion_matrix22"), label = "Download"))
               ) 
             )
           )
  )
}

annServer <- function(id9) {
  moduleServer(id9, function(input, output, session) {
    observeEvent(input$train_model, {
      req(input$annfile)
      req(input$p)
      req(input$hidden_layers)
      
      data <- read.csv(input$annfile$datapath)
      
      last_column_name <- names(data)[ncol(data)]
      
      indexes <- createDataPartition(data[[last_column_name]], p = input$p / 100, list = FALSE)
      train <- data[indexes, ]
      test <- data[-indexes, ]
      
      xtest <- test[, -ncol(test)]
      ytest <- test[[last_column_name]]
      
      hidden_layers <- as.numeric(unlist(strsplit(input$hidden_layers, ",")))
      
      nnet <- neuralnet(formula = as.formula(paste(last_column_name, "~ .")), 
                        data = train, hidden = hidden_layers, linear.output = FALSE)
      
      output$neuralnet_plot <- renderPlot({
        req(nnet)
        plot(nnet, rep = "best")
        #plot(nnet)
      })
      
      output$downloadneuralnet_plot <- downloadHandler(
        filename = "ann_plot.png",
        content = function(file) {
          png(file)
          req(nnet)
          plot(nnet, rep = "best")
          dev.off()
        }
      )
      
      
      ypred <- neuralnet::compute(nnet, xtest)
      
      yhat <- data.frame("yhat" = ifelse(ypred$net.result[, 1] > ypred$net.result[, 2], 
                                         levels(factor(ytest))[1], levels(factor(ytest))[2]))
      
      yhat$yhat <- factor(yhat$yhat, levels = levels(factor(ytest)))
      
      output$confusion_matrix22 <- renderPrint({
        confusionMatrix(factor(ytest), yhat$yhat)
      })
      
      output$downloadconfusion_matrix22 <- downloadHandler(
        filename = "confusion_matrix.txt",
        content = function(file) {
          writeLines(capture.output(confusionMatrix(factor(ytest), yhat$yhat)), file)
        }
      )
      
      
    }) 
    
  })
}