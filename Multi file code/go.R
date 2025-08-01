library(AnnotationDbi) #Rna
library(DT)
library(topGO)  # go 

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
goUI <- function(id5) {
  ns <- NS(id5)
  tabPanel("Gene Ontology (GO)",
           titlePanel("GO Pathway Enrichment Analysis"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("gofile"), "Upload the Data File"),
               selectInput(ns("ontology"), "Select the Ontology:",
                           choices = c("Biological Process" = "BP", "Molecular Function" = "MF", "Cellular Component" = "CC")),
               selectInput(ns("organismInputgo"), "Select the Organism",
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
                                       "Myxococcus xanthus DK 1622" = "Myxococcus xanthus DK 1622"),
                           selected = "Homo sapiens"),
               actionButton(ns("goButtongo"), "Perform Enrichment Analysis")
             ),
             
             mainPanel(
               tabPanel("Go Table", dataTableOutput(ns("goTable")), downloadButton(ns("downloadgoTable", label = "Download")))
             )
           ))
}


goUI <- function(id5) {
  ns <- NS(id5)
  tabPanel("Gene Ontology (GO)",
           titlePanel("GO Pathway Enrichment Analysis"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("gofile"), "Upload the Data File"),
               selectInput(ns("ontology"), "Select the Ontology:",
                           choices = c("Biological Process" = "BP", "Molecular Function" = "MF", "Cellular Component" = "CC")),
               selectInput(ns("organismInputgo"), "Select the Organism",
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
                                       "Myxococcus xanthus DK 1622" = "Myxococcus xanthus DK 1622"),
                           selected = "Homo sapiens"),
               actionButton(ns("goButtongo"), "Perform Enrichment Analysis")
             ),
             
             mainPanel(
               tabPanel("Go Table", dataTableOutput(ns("goTable")), downloadButton(ns("downloadgoTable")))
             )
           ))
}



goServer <- function(id5) {
  moduleServer(id5, function(input, output, session) { 
    
    
    org_packages <- list(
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
      "Myxococcus xanthus DK 1622" = "org.Mxanthus.db"
    )
    
    observeEvent(input$goButtongo, {
      req(input$gofile) 
      req(input$organismInputgo)  
      
      organismgo <- input$organismInputgo
      
      # Retrieve annotation package name based on selected organism
      org_dbgo <- org_packages[[organismgo]]
      print(org_dbgo)  # Print the selected annotation package name to the console for debugging
      
      # Read the data file
      data <- read.delim(input$gofile$datapath)
      
      # Extract P.Values and Gene names
      geneList <- data$P.Value
      names(geneList) <- data$Gene
      
      # Create topGOdata object
      GOdata <- new("topGOdata",
                    ontology = input$ontology,
                    allGenes = geneList,
                    geneSelectionFun = function(x) x,
                    annot = annFUN.org,
                    mapping = org_dbgo)  # Use get() to retrieve the package by name
      
      # Run Kolmogorov-Smirnov testing
      resultKS <- runTest(GOdata, algorithm = "weight01", statistic = "ks")
      
      # Generate a table of significant GO terms
      tab <- GenTable(GOdata, raw.p.value = resultKS, topNodes = length(resultKS@score), numChar = 120)
      
      # Display the table
      output$goTable <- DT::renderDataTable({
        DT::datatable(tab, options = list(orderClasses = TRUE))
      }) 
      
      
      output$downloadgoTable <- downloadHandler(
        filename = function() {
          "go_table.csv"
        },
        content = function(file) {
          write.csv(tab, file)
        }
      ) 
      
      
    }) 
    
  })
}