options(shiny.maxRequestSize = 100*1024^2) # Set max request size to 30MB

library(affy) # af
library(oligo) # af 
library(limma) # rna, af
library(DT) #rna , affy ,go , kegg ,
library(Glimma)# rna ,af

affyUI <- function(id) {
  ns <- NS(id)
  
  tabPanel("Affymetrix Microarray Analysis",
           titlePanel("Affymetrix Microarray Analysis"),
           sidebarLayout(
             sidebarPanel(
               # Input: Choose directory containing CEL files
               fileInput(ns("celDir"), label = "Upload CEL Files", multiple = TRUE),
               textInput(ns("groups"), label = "Enter Group Labels (comma-separated)"),
               actionButton(ns("analyzeBtn"), label = "Perform Analysis")
             ),
             mainPanel(
               # Tumor,Tumor,Tumor,Tumor,Tumor,Normal,Normal,Normal,Normal,Normal
               tabsetPanel(
                 tabPanel("MA Plot", plotOutput(ns("maPlot_ma")), downloadButton(ns("downloadmaPlot_ma"))),
                 tabPanel("BOX Plot", plotOutput(ns("boxPlot_affy")), downloadButton(ns("downloadboxPlot_affy"))),
                 tabPanel("PCA Plot", plotOutput(ns("pcaPlot_affy")), downloadButton(ns("downloadpcaPlot_affy"))),
                 tabPanel("Volcano Plot", plotOutput(ns("vol_affy")), downloadButton(ns("downloadvol_affy"))),
                 tabPanel("Top-Table", dataTableOutput(ns("top_res")), downloadButton(ns("downloadtop_res")))
               )
             )
           )) 
} 

affyServer <- function(id) {
  moduleServer(id, function(input, output, session) {
observeEvent(input$analyzeBtn, {
  # Check if CEL files are provided
  req(input$celDir)
  req(input$groups)
  #req(input$groups)
  # Read CEL files
  affyRaw <- read.celfiles(input$celDir$datapath)
  eset <- oligo::rma(affyRaw)
  # Fetch phenotype data
  phenotype_data <- pData(eset)
  # Perform differential expression analysis
  # Split user input into individual group labels
  groups <- unlist(strsplit(input$groups, ","))
  #Groups <- c("Tumor","Tumor","Tumor","Tumor","Tumor","Normal","Normal","Normal","Normal","Normal")
  # Create a design matrix based on user-provided groups
  design <- model.matrix(~factor(groups))
  #colnames(design) <- c("Tumor","TumorvsNormal")
  colnames(design) <- unique(groups)
  # Fit linear model and perform differential expression analysis
  fit <- lmFit(eset, design)
  fit <- eBayes(fit)
  summa.fit <- decideTests(fit)
  res <- topTable(fit, number = Inf, adjust.method = "none", coef = 1)
  
  # Output analysis results
  output$top_res <- DT::renderDataTable({
    DT::datatable(res, options = list(orderClasses = TRUE))
  }) 
  
  output$downloadtop_res <- downloadHandler(
    filename = function() {
      "top_table.csv"
    },
    content = function(file) {
      write.csv(res, file)
    }
  ) 
  
  plotmaPlot_ma= function(){ 
    plot(res$AveExpr, res$logFC, 
         col = ifelse(abs(res$logFC) > 1 & res$P.Value < 0.05, "red", "black"), 
         pch = 20, 
         cex = 0.5,
         main = "MA Plot",
         xlab = "Average Expression",
         ylab = "Log2 Fold Change")
    abline(h = 0, col = "red", lty = 2)
    abline(v = 0, col = "blue", lty = 2)
  }
  
  
  output$maPlot_ma<- renderPlot({
    plotmaPlot_ma()
  })
  
  output$downloadmaPlot_ma <- downloadHandler(
    filename = "ma.png",
    content = function(file) {
      png(file)
      plotmaPlot_ma()
      dev.off()
    }
  )
  
  
  plotboxPlot_affy <- function(groups, eset) {
    # Get unique groups
    unique_groups <- unique(groups)
    
    # Generate a sequence of colors based on the number of unique groups
    colors <- rainbow(length(unique_groups))
    
    # Create a color vector corresponding to each sample's group
    sample_colors <- colors[match(groups, unique_groups)]
    
    # Plot boxplot
    boxplot(exprs(eset),
            col = sample_colors,
            main = "Boxplot of Expression Data",
            xlab = "Groups",
            ylab = "Expression")
  }
  
  
  
  output$boxPlot_affy<- renderPlot({ 
    plotboxPlot_affy(unlist(strsplit(input$groups, ",")), eset)
  }) 
  
  output$downloadboxPlot_affy <- downloadHandler(
    filename = "boxplot.png",
    content = function(file) {
      png(file)
      plotboxPlot_affy()
      dev.off()
    }
  )
  
  
  plotpcaPlot_affy= function(){ 
    pca_data <- prcomp(exprs(eset))
    # Plot PCA
    plot(pca_data$x[,1], pca_data$x[,2], 
         xlab = "Principal Component 1", 
         ylab = "Principal Component 2", 
         main = "PCA Plot")
    
  }
  
  output$pcaPlot_affy<- renderPlot({ 
    plotpcaPlot_affy()
  }) 
  
  output$downloadpcaPlot_affy <- downloadHandler(
    filename = "boxplot.png",
    content = function(file) {
      png(file)
      plotpcaPlot_affy()
      dev.off()
    }
  )
  
  
  plotvol_affy= function(){ 
    group2 <- groups
    #levels(group2) <- c("Tumor","TumorvsNormal")
    levels(group2) <- unique(groups)
    main_title <- paste(unique(groups), collapse = " vs ")
    glXYPlot(x=fit$coefficients[,1], y=fit$lods[,1],
             xlab="logFC", ylab="-log10(p-value)", main=main_title,
             groups=group2, status=summa.fit[,1],
             anno=fit$genes, side.main="ID", folder="Volcano")
    
  }
  
  
  # Volcano Plot using glXYPlot from Glimma
  output$vol_affy <- renderPlot({
    plotvol_affy()
  })
  
  
  output$downloadvol_affy <- downloadHandler(
    filename = "boxplot.png",
    content = function(file) {
      png(file)
      plotvol_affy()
      dev.off()
    }
  )
  
}) 
  })
}

