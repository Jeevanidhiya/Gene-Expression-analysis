# rna_seq_module.R
options(shiny.maxRequestSize = 100*1024^2)

#BiocManager::install(c("org.Mxanthus.db",force = TRUE))
#BiocManager::install(c("org.Dm.eg.db", force = TRUE))
#BiocManager::install(c("org.Dr.eg.db", force = TRUE))
#BiocManager::install(c("org.Sc.sgd.db", force = TRUE))
#BiocManager::install(c("org.Ce.eg.db", force = TRUE))
#BiocManager::install(c("org.Bt.eg.db", force = TRUE))
#BiocManager::install(c("org.Gg.eg.db",force = TRUE))
#BiocManager::install(c("org.Rn.eg.db", force = TRUE))
#BiocManager::install(c("org.Hs.eg.db",force = TRUE))
#BiocManager::install(c("org.Mm.eg.db",force = TRUE))
#BiocManager::install(c("org.At.tair.db",force = TRUE))
#BiocManager::install(c("org.Ss.eg.db",force = TRUE))
#BiocManager::install(c("org.Mmu.eg.db",force = TRUE))
#BiocManager::install(c("org.Cf.eg.db",force = TRUE))
#BiocManager::install(c("org.Xl.eg.db",force = TRUE))
#BiocManager::install(c("org.EcK12.eg.db",force = TRUE))
#BiocManager::install(c("org.Ag.eg.db",force = TRUE))
#BiocManager::install(c("org.Pt.eg.db",force = TRUE))
#BiocManager::install(c("org.EcSakai.eg.db",force = TRUE))

#library(org.Hs.eg.db)
#library(org.Mm.eg.db)
#library(org.Rn.eg.db)
#library(org.Dm.eg.db)
#library(org.Dr.eg.db)
#library(org.At.tair.db)
#library(org.Sc.sgd.db)
#library(org.Ce.eg.db)
#library(org.Bt.eg.db)
#library(org.Gg.eg.db)
#library(org.Ss.eg.db)
#library(org.Cf.eg.db)
#library(org.Mmu.eg.db)
#library(org.Xl.eg.db)
#library(org.EcK12.eg.db)
#library(org.Pt.eg.db)
#library(org.Ag.eg.db)
#library(org.EcSakai.eg.db)
#library(org.Mxanthus.db)

# Function to install the package if not already installed
install_annotation_package <- function(org_name) {
  package_name <- switch(org_name,
                         "Homo sapiens" = "org.Hs.eg.db",
                         "Mus musculus" = "org.Mm.eg.db",
                         "Rattus norvegicus" = "org.Rn.eg.db",
                         "Drosophila melanogaster" = "org.Dm.eg.db",
                         "Danio rerio" = "org.Dr.eg.db",
                         "Arabidopsis thaliana" = "org.At.tair.db",
                         "Saccharomyces cerevisiae" = "org.Sc.sgd.db",
                         "Caenorhabditis elegans" = "org.Ce.eg.db",
                         "Bos taurus" = "org.Bt.eg.db",
                         "Gallus gallus" = "org.Gg.eg.db",
                         "Sus scrofa" = "org.Ss.eg.db",
                         "Canis lupus familiaris" = "org.Cf.eg.db",
                         "Macaca mulatta" = "org.Mmu.eg.db",
                         "Xenopus tropicalis" = "org.Xl.eg.db",
                         "Escherichia coli K-12" = "org.EcK12.eg.db",
                         "Pan troglodytes" = "org.Pt.eg.db",
                         "Anopheles gambiae" = "org.Ag.eg.db",
                         "Escherichia coli Sakai" = "org.EcSakai.eg.db",
                         "Myxococcus xanthus DK 1622" = "org.Mxanthus.db",
                         stop("Annotation database not available for the specified organism.")
  )
  
  if (!package_name %in% rownames(installed.packages())) {
    install.packages(package_name, repos = "https://bioconductor.org/packages/3.14/bioc")
  }
  
  # Load the library
  library(package_name, character.only = TRUE)
  
}  

library(AnnotationDbi) #Rna
library(DT) #rna , affy ,go , kegg ,
library(edgeR) # rna
library(limma) # rna
library(Glimma)# rna
library(gplots) # rna
library(RColorBrewer) # rna
library(dplyr) #rna

library(AnnotationDbi)


library(data.table) #
library(shiny) #
library(AnnotationDbi) #Rna
library(DT) #rna , affy ,go , kegg ,
library(limma) # rna, af
library(pd.hg.u133.plus.2)# 

library(edgeR) # rna
library(dplyr) #rna 
library(gplots) # rna
library(RColorBrewer) # rna 

library(GenomeInfoDbData) #
library(NMF) #
library(GO.db) #
library(caTools)  #
library(randomForest) #
library(cluster) #
library(ggplot2) #


library(affy) # af
library(oligo) # af 
library(limma) # rna, af
library(DT) #rna , affy ,go , kegg ,
library(Glimma)# rna ,af


library(topGO)  # go 

library(tidyr) #
library(neuralnet) #
library(caret) #
library(tidyverse) #
library(factoextra) #
library(glmnet)  #
library(e1071) #
library(pROC)#
library(GGally) #
library(Amelia) #
library(mice) #
library(KEGGREST)# kmean
library(png) #


rnaSeqUI <- function(id2) {
  ns <- NS(id2)
  tabPanel("RNA-Seq Analysis",
           titlePanel("RNA-Seq Analysis "),
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("countFile"), "Upload the Count Data File", accept = c(".txt")),
               fileInput(ns("sampleInfoFile"), "Upload the Sample Information File", accept = c(".txt")),
               selectInput(ns("organismInput"), "Select the Organism",
                           choices = c("Human" = "Homo sapiens",
                                       "Mouse" = "Mus musculus",
                                       "Rat" = "Rattus norvegicus",
                                       "Fly" = "Drosophila melanogaster",
                                       "Zebrafish" = "Danio rerio",
                                       "Arabidopsis" = "Arabidopsis thaliana",
                                       "Yeast" = "Saccharomyces cerevisiae",
                                       "Worm" = "Caenorhabditis elegans",
                                       "Bovine" = "Bos taurus",
                                       "Chicken" = "Gallus gallus",
                                       "Pig" = "Sus scrofa",
                                       "Canine" = "Canis lupus familiaris",
                                       "Rhesus" = "Macaca mulatta",
                                       "Xenopus" = "Xenopus tropicalis",
                                       "E. coli strain K12" = "Escherichia coli K-12",
                                       "Chimp" = "Pan troglodytes",
                                       "Anopheles" = "Anopheles gambiae",
                                       "E. coli strain Sakai" = "Escherichia coli Sakai",
                                       "Myxococcus xanthus DK 1622" = "Myxococcus xanthus DK 1622"
                           ),
                           selected = "Homo sapiens"),
               actionButton(ns("runAnalysisBtn"), "Perform Analysis"),
               uiOutput(ns("contrastDropdown1")),
               uiOutput(ns("contrastDropdown2")),
               actionButton(ns("runContrastBtn"), "Run Contrast")
             ),
             mainPanel(
               tabsetPanel(
                 tabPanel("Design Matrix", tableOutput(ns("orig_data")), downloadButton(ns("downloaddesign"), "Download",style="position: absolute; right:0; top:0; ")),
                 tabPanel("Top-Table", dataTableOutput(ns("top_data")), downloadButton(ns("downloadtop1"), "Download",style="position: absolute; right:0; top:0; ")),
                 navbarMenu("Visualization",
                            tabPanel("MDS Plot", plotOutput(ns("mds_map"))),
                            tabPanel("HeatMap", plotOutput(ns("heat_map")),downloadButton(ns("downloadHeatmap"), label = "Download ",style="position: absolute; right:0; top:0; ")),
                            tabPanel("Voom Plot", plotOutput(ns("voom")),downloadButton(ns("downloadVoom"), label = "Download ",style="position: absolute; right:0; top:0; ")),
                            tabPanel("Box Plot", plotOutput(ns("box")),downloadButton(ns("downloadBoxplot"), label = "Download ",style="position: absolute; right:0; top:0; ")),
                            tabPanel("Volcano Plot", plotOutput(ns("vol")))
                 )
               )
             )
           )
  )

}

rnaSeqServer <- function(id2) {
  moduleServer(id2, function(input, output, session) {
    observeEvent(input$runAnalysisBtn, {
      # Check if both files are uploaded
      if (is.null(input$countFile) || is.null(input$sampleInfoFile)) {
        return()
      }
      organism <- input$organismInput
      install_annotation_package(organism)
      
      org_db <- switch(organism,
                       "Homo sapiens" = org.Hs.eg.db,
                       "Mus musculus" = org.Mm.eg.db,
                       "Rattus norvegicus" = org.Rn.eg.db,
                       "Drosophila melanogaster" = org.Dm.eg.db,
                       "Danio rerio" = org.Dr.eg.db,
                       "Arabidopsis thaliana" = org.At.tair.db,
                       "Saccharomyces cerevisiae" = org.Sc.sgd.db,
                       "Caenorhabditis elegans" = org.Ce.eg.db,
                       "Bos taurus" = org.Bt.eg.db,
                       "Gallus gallus" = org.Gg.eg.db,
                       "Sus scrofa" = org.Ss.eg.db,
                       "Canis lupus familiaris" = org.Cf.eg.db,
                       "Macaca mulatta" = org.Mmu.eg.db,
                       "Xenopus tropicalis" = org.Xl.eg.db,
                       "Escherichia coli K-12" = org.EcK12.eg.db,
                       "Pan troglodytes" = org.Pt.eg.db,
                       "Anopheles gambiae" = org.Ag.eg.db,
                       "Escherichia coli Sakai" = org.EcSakai.eg.db,
                       "Myxococcus xanthus DK 1622" = org.Mxanthus.db,
                       stop("Annotation database not available for the specified organism.")
      )
      
      # Read count data
      seqdata <- read.delim(input$countFile$datapath, stringsAsFactors = FALSE)
      processed_sampleinfo <- read.delim(input$sampleInfoFile$datapath, stringsAsFactors = TRUE)
      
      # Process the sampleinfo data
      processed_sampleinfo <- processed_sampleinfo[!duplicated(processed_sampleinfo$FileName), ]
      
      processed_sampleinfo <- processed_sampleinfo %>%
        setNames(c("NewNameOfFile", "NewNameOfSample", "NewGroup1", "NewGroup2"))
      
      # Process the sampleinfo data
      #processed_sampleinfo <- sampleinfo[-1, ] %>%
      #  setNames(c("NewNameOfFile", "NewNameOfSample", "NewGroup1", "NewGroup2"))
      
      countdata <- seqdata[,-1]
      rownames(countdata) <- seqdata[,1]
      colnames(countdata) <- substr(colnames(countdata), start = 1, stop = 7)
      y <- DGEList(countdata) 
      
      #group <- paste(sampleinfo$CellType, sampleinfo$Status, sep = ".")
      group <- paste(processed_sampleinfo$NewGroup1, processed_sampleinfo$NewGroup2, sep = ".")
      group <- factor(group)
      y$samples$group <- group
      
      # Annotation
      keys <- rownames(y$counts)
      columns <- c("ENTREZID", "GENENAME")
      ann <- AnnotationDbi::select(org_db, keys = keys, columns = columns, keytype = "ENTREZID")
      y$genes <- ann
      
      myCPM <- cpm(countdata)
      thresh <- myCPM > 0.5
      keep <- rowSums(thresh) >= 2
      y <- y[keep, keep.lib.sizes=FALSE]
      logcounts <- cpm(y,log=TRUE)
      var_genes <- apply(logcounts, 1, var)
      select_var <- names(sort(var_genes, decreasing=TRUE))[1:500]
      highly_variable_lcpm <- logcounts[select_var,]
      y <- calcNormFactors(y)
      design <- model.matrix(~ 0 + group)
      colnames(design) <- levels(group)
      
      v <- voom(y,design)
      fit <- lmFit(v)
      print(fit) 
      
      output$contrastDropdown1 <- renderUI({
        selectInput(session$ns("contrastColumn1"), "Select First Group for Contrast", choices = colnames(design))
      })
      
      output$contrastDropdown2 <- renderUI({
        selectInput(session$ns("contrastColumn2"), "Select Second Group for Contrast", choices = colnames(design))
      })

      # Define a reactive expression to handle contrast calculation
      observeEvent(input$runContrastBtn, { 
        req(input$contrastColumn1)
        req(input$contrastColumn2)
         
        
        print(input$contrastColumn1)
        print(input$contrastColumn2)
        astr <- paste(input$contrastColumn1 ,"-", input$contrastColumn2)
        
        prestr = "makeContrasts("
        poststr = ",levels=design)" 
        commandstr = paste(prestr,astr,poststr,sep="") 
        
        cont.matrix=eval(parse(text=commandstr))
        
        print(cont.matrix) 
        fit.cont <- contrasts.fit(fit, contrast = cont.matrix)
        #print(fit.cont) 
        fit.cont <- eBayes(fit.cont)
        summa.fit <- decideTests(fit.cont)
        top <- topTable(fit.cont, coef = 1, sort.by = "p", n = Inf)   
        #print(top) 
        
        
        #HEATMAP 
        plotheat = function(){
          var_genes <- apply(logcounts, 1, var)
          select_var <- names(sort(var_genes, decreasing = TRUE))[1:500]
          highly_variable_lcpm <- logcounts[select_var,]
          mypalette <- brewer.pal(11, "RdYlBu")
          morecols <- colorRampPalette(mypalette)
          #col.cell <- c("purple", "orange")[sampleinfo$CellType]
          #group_labels <- paste(sampleinfo$CellType, sampleinfo$Status, sep = ".")
          col.cell <- c("purple", "orange")[processed_sampleinfo$NewGroup1]
          group_labels <- paste(processed_sampleinfo$NewGroup1, processed_sampleinfo$NewGroup2, sep = ".")
          heatmap.2(highly_variable_lcpm,col=rev(morecols(50)),trace="none", main="Top 500 most variable genes across samples",ColSideColors=col.cell,scale="row")
          #heatmap.2(highly_variable_lcpm, col = rev(morecols(50)), trace = "none", main = "Top 500 most variable genes across samples", ColSideColors = col.cell, labCol = group_labels, scale = "row")
        }
        
        #BOX PLOT 
        
        plotboxrna= function(){ 
          par(mfrow=c(1,2))
          boxplot(logcounts, xlab="", ylab="Log2 counts per million",las=2,main="Unnormalised logCPM")
          abline(h=median(logcounts),col="blue")
          boxplot(v$E, xlab="", ylab="Log2 counts per million",las=2,main="Voom transformed logCPM")
          abline(h=median(v$E),col="blue")
        }
        
        output$box <- renderPlot({ 
          plotboxrna()
        }, height = 600)
        
        
        #VOLCANO PLOT
        #status=summa.fit[,1],
        output$vol <- renderPlot({
          group2 <- group
          #levels(group2) <- c("basal.lactate","basal.preg","basal.virgin","lum.lactate", "lum.preg", "lum.virgin")
          # Concatenate column names with commas
          levels_string <- paste(colnames(design), collapse = ",") 
          # Split the concatenated string into separate elements
          levels_vector <- unlist(strsplit(levels_string, ","))
          # Assign the vector of separate elements as levels to group2
          levels(group2) <- levels_vector
          glXYPlot(x=fit.cont$coefficients[,1], y=fit.cont$lods[,1],
                   xlab="logFC", ylab="-log10(p-value)", main="Volcano Plot",
                   counts=v$E, groups=group2, status=summa.fit[,1],
                   anno=fit.cont$genes, side.main="ENTREZID", folder="volcano")
        })
        
        
        output$cont_data <- renderTable({
          cont.matrix
        })
        output$top_data <- DT::renderDataTable({
          DT::datatable(top, options = list(orderClasses = TRUE))
        })
        
        output$voom <- renderPlot({
          v <- voom(y,design, plot = T)
        }, height = 600)
        
        output$heat_map <- renderPlot({
          plotheat()
        }, height = 600)
        
        output$mds_map <- renderPlot({
          #labels <- paste(sampleinfo$SampleName, sampleinfo$CellType, sampleinfo$Status)
          labels <- paste(processed_sampleinfo$NewNameOfSample, processed_sampleinfo$NewGroup1, processed_sampleinfo$NewGroup2)
          glMDSPlot(y, labels=labels, groups=group, folder="mds")
          
        })
        
        
        output$downloadHeatmap <- downloadHandler(
          filename = "heatmap.png",
          content = function(file) {
            png(file)
            plotheat()
            dev.off()
          })   
        
        
        output$downloadVoom <- downloadHandler(
          filename = "voomplot.png",
          content = function(file) {
            png(file)
            v <- voom(y,design, plot = T)
            dev.off()
          }
        )
        
        output$downloadBoxplot <- downloadHandler(
          filename = "boxplot.png",
          content = function(file) {
            png(file)
            plotboxrna()
            dev.off()
          }
        )
        
        
        output$downloadtop1 <- downloadHandler(
          filename = function() {
            "top_table.csv"
          },
          content = function(file) {
            write.csv(top, file)
          }
        ) 
        
        
        
        output$top_data <- DT::renderDataTable({
          DT::datatable(top, options = list(orderClasses = TRUE)) 
        })
        
      })
      
      output$orig_data <- renderTable({
        design
      })
      
      output$downloaddesign <- downloadHandler(
        filename = function() {
          paste(design, Sys.Date(), ".csv", sep='')
        },
        content = function(file) {
          write.csv(design, file)
        }
      )
      
      
      
    }) 
    
  })
}
