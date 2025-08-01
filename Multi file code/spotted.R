spottedUI <- function(id4) {
  ns <- NS(id4)
  
  tabPanel("Spotted Microarray Analysis",
           titlePanel("Spotted Microarray Analysis"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("file"), label = "Upload the Sample Information File"),
               fileInput(ns("gal_file"), label = "Upload the GAL File"),
               textInput(ns("ref_level"), label = "Enter the Reference Level", placeholder = "wild type"),
               actionButton(ns("analyze_button"), label = "Perform Analysis")
             ),
             mainPanel(
               tabsetPanel(
                 navbarMenu("Image Plot",
                            tabPanel("Image Plot [RED]", plotOutput(ns("image1b")), downloadButton(ns("downloadimage1b"))),
                            tabPanel("Image Plot [RED] Background", plotOutput(ns("image1")), downloadButton(ns("downloadimage1"))),
                            tabPanel("Image Plot [GREEN]", plotOutput(ns("image2b")), downloadButton(ns("downloadimage2b"))),
                            tabPanel("Image Plot [GREEN] Background", plotOutput(ns("image2")), downloadButton(ns("downloadimage2")))),
                 navbarMenu("Scatter Plot",
                            tabPanel("Raw Scatter Plot", plotOutput(ns("rawsp")), downloadButton(ns("downloadrawsp"))),
                            tabPanel("Log2 Transformed Scatter Plot", plotOutput(ns("logsp")), downloadButton(ns("downloadlogsp")))),
                 tabPanel("MA Plot", plotOutput(ns("ma_plot")), downloadButton(ns("downloadma_plot"))),
                 navbarMenu("Density Plot",
                            tabPanel("Density Plot (BEFORE Within-array Normalization)", plotOutput(ns("wdbefore")), downloadButton(ns("downloadwdbefore"))),
                            tabPanel("Density Plot (AFTER Within-array Normalization)", plotOutput(ns("wdafter")), downloadButton(ns("downloadwdafter")))),
                 navbarMenu("Tiploess Plot",
                            tabPanel("Tiploess Plot (BEFORE Within-array Normalization)", plotOutput(ns("tpbefore")), downloadButton(ns("downloadtpbefore"))),
                            tabPanel("Tiploess Plot (AFTER Within-array Normalization)", plotOutput(ns("tpafter")), downloadButton(ns("downloadtpafter")))),
                 navbarMenu("Box Plot",
                            tabPanel("Box Plot (BEFORE Between-array Normalization)", plotOutput(ns("wbox")), downloadButton(ns("downloadwbox"))),
                            tabPanel("Box Plot (AFTER Between-array Normalization)", plotOutput(ns("bbox")), downloadButton(ns("downloadbbox")))),
                 tabPanel("Top-Table", dataTableOutput(ns("top_data_spot")), downloadButton(ns("downloadtopspot"))),
                 tabPanel("Volcano Plot", plotOutput(ns("volspot")), downloadButton(ns("downloadvolspot")))
               )
             )
           ))
} 


spottedServer <- function(id4) {
  moduleServer(id4, function(input, output, session) {
    observeEvent(input$analyze_button, {
      
      if (is.null(input$file) || is.null(input$gal_file)) {
        return()
      }
      
      targets <- readTargets(input$file$datapath)
      rg <- read.maimages(targets, source = "spot")
      rg$genes <- readGAL(input$gal_file$datapath)
      rg$printer <- getLayout(rg$genes)
      red <- (rg$R[, 1] - rg$Rb[, 1])
      green <- (rg$G[, 1] - rg$Gb[, 1])
      MA <- normalizeWithinArrays(rg, method = "none")
      MA1 <- normalizeWithinArrays(rg)
      MA2 <- normalizeBetweenArrays(MA1, method = "scale")
      #design <- modelMatrix(targets, ref = "wild type")
      # Get reference level from user input
      ref_level <- input$ref_level
      
      # Use reference level in modelMatrix function
      design <- modelMatrix(targets, ref = ref_level)
      fit <- lmFit(MA2, design)
      fit2 <- eBayes(fit)
      summa.fit <- decideTests(fit2)
      topspot <- topTable(fit2,adjust='BH',sort.by="p",n = Inf) 
      
      plotimage11 = function(){
        imageplot(rg$R[, 1], rg$printer, low = "white", high = "red",main = "Image Plot [RED] with Background")
      } 
      
      
      # Plot image
      output$image1b <- renderPlot({
        plotimage11()
      })
      
      output$downloadimage1b <- downloadHandler(
        filename = "imageplot1b.png",
        content = function(file) {
          png(file)
          plotimage11()
          dev.off()
        }
      )
      
      plotimage22 = function(){
        imageplot(rg$Rb[, 1], rg$printer, low = "white", high = "red",main = "Image Plot [RED]")
      } 
      
      output$image1 <- renderPlot({
        plotimage22()
      })
      
      output$downloadimage1 <- downloadHandler(
        filename = "imageplot1.png",
        content = function(file) {
          png(file)
          plotimage22()
          dev.off()
        }
      )
      
      
      plotimage33 = function(){
        imageplot(rg$G[, 1], rg$printer, low = "white", high = "green", main = "Image Plot [GREEN] with Background")
      } 
      
      output$image2b <- renderPlot({
        plotimage33()
      })
      
      output$downloadimage2b <- downloadHandler(
        filename = "imageplot2.png",
        content = function(file) {
          png(file)
          plotimage33()
          dev.off()
        }
      )
      
      plotimage44 = function(){
        imageplot(rg$Gb[, 1], rg$printer, low = "white", high = "green" , main = "Image Plot [GREEN]")
      } 
      
      output$image2 <- renderPlot({
        plotimage44()
      })
      
      output$downloadimage2 <- downloadHandler(
        filename = "imageplot2b.png",
        content = function(file) {
          png(file)
          plotimage44()
          dev.off()
        }
      )
      #scatter plot 
      plotrawsp = function(){
        plot(green,red,main="Raw scatter plot")
      } 
      
      output$rawsp <- renderPlot({
        plotrawsp()
      }) 
      
      output$downloadrawsp <- downloadHandler(
        filename = "rawscatter.png",
        content = function(file) {
          png(file)
          plotrawsp()
          dev.off()
        }
      )
      
      
      plotlogsp = function(){
        plot(log2(rg$R),log2(rg$G),main="Log Transform scatter plot")
      } 
      
      output$logsp <- renderPlot({
        plotlogsp()
      })
      
      output$downloadlogsp <- downloadHandler(
        filename = "LOGScatter.png",
        content = function(file) {
          png(file)
          plotlogsp()
          dev.off()
        }
      ) 
      
      # Plot MA plot
      
      plotma_plot = function(){
        plot((green + red) / 2, red - green, main = "MA Plot")
      } 
      output$ma_plot <- renderPlot({
        plotma_plot()
      })
      
      output$downloadma_plot <- downloadHandler(
        filename = "MA.png",
        content = function(file) {
          png(file)
          plotma_plot()
          dev.off()
        }
      ) 
      
      # Plot density plot
      # before
      plotwdbefore= function(){
        plotDensities(MA , main = "Within Array Density plot [BEFORE]")
      }
      
      output$wdbefore <- renderPlot({
        plotwdbefore()
      })
      
      output$downloadwdbefore <- downloadHandler(
        filename = "density plot.png",
        content = function(file) {
          png(file)
          plotwdbefore()
          dev.off()
        }
      ) 
      
      output$tpbefore <- renderPlot({
        plotPrintTipLoess(MA)
      }) 
      
      
      output$downloadtpbefore <- downloadHandler(
        filename = "tiploess1.png",
        content = function(file) {
          png(file)
          plotPrintTipLoess(MA)
          dev.off()
        }
      ) 
      
      # after
      
      output$wdafter <- renderPlot({
        plotDensities(MA1 , main = "Within Array Density plot [AFTER]")
      }) 
      
      output$downloadwdafter <- downloadHandler(
        filename = "Within Array Density plot.png",
        content = function(file) {
          png(file)
          plotDensities(MA1 , main = "Within Array Density plot [AFTER]")
          dev.off()
        }
      ) 
      
      output$tpafter <- renderPlot({
        plotPrintTipLoess(MA1)
      }) 
      
      output$downloadtpafter <- downloadHandler(
        filename = "after plot2.png",
        content = function(file) {
          png(file)
          plotPrintTipLoess(MA1)
          dev.off()
        }
      ) 
      
      # Plot boxplot
      output$wbox <- renderPlot({
        boxplot(MA1$M , main = "Within Array Box plot")
      })
      
      output$downloadwbox <- downloadHandler(
        filename = "boxplot.png",
        content = function(file) {
          png(file)
          boxplot(MA1$M , main = "Within Array Box plot")
          dev.off()
        }
      ) 
      
      
      output$bbox <- renderPlot({
        boxplot(MA2$M~col(MA2$M),names=colnames(MA2$M) , main = "Between Array  Box plot")
      })
      
      output$downloadbbox <- downloadHandler(
        filename = "boxplot2.png",
        content = function(file) {
          png(file)
          boxplot(MA2$M~col(MA2$M),names=colnames(MA2$M) , main = "Between Array  Box plot")
          dev.off()
        }
      ) 
      
      output$top_data_spot <- DT::renderDataTable({
        DT::datatable(topspot, options = list(orderClasses = TRUE))
      })
      
      output$downloadtopspot <- downloadHandler(
        filename = function() {
          "top_table_spot.csv"
        },
        content = function(file) {
          write.csv(topspot, file)
        }
      ) 
      
      # Plot volcano plot
      output$volspot <- renderPlot({
        volcanoplot(fit2, highlight = 20, names = fit2$genes$Name , main = "Volcano Plot")
        # })
        
        #glXYPlot(x=fit2$coefficients[,1], y=fit2$lods[,1],
        # xlab="logFC", ylab="-log10(p-value)", main="B.PregVsLac",
        #status=summa.fit[,1],folder="volcano")
      }) 
      
      output$downloadvolspot <- downloadHandler(
        filename = "volcano.png",
        content = function(file) {
          png(file)
          volcanoplot(fit2, highlight = 20, names = fit2$genes$Name , main = "Volcano Plot")
          dev.off()
        }
      ) 
      
    }) 
  })
}
