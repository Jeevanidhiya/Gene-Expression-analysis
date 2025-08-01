library(KEGGREST)
library(DT)
KEGGUI <- function(id6) {
  ns <- NS(id6)
  tabPanel("Kyoto Encyclopedia of Genes and Genomes (KEGG)",
           titlePanel("KEGG Pathway Enrichment Analysis"),
           
           sidebarLayout(
             sidebarPanel(
               fileInput(ns("keggfile"), label = "Upload the Data File:", accept = c(".txt", ".csv")),
               textInput(ns("organism_code"), label = "Enter the Organism Code (e.g., hsa, mmu, ath):", placeholder = "ath"),
               actionButton(ns("goButton"), label = "Perform Enrichment Analysis")
             ),
             
             mainPanel(
               tabPanel("KEGG Table", dataTableOutput(ns("enrichmentTable")), downloadButton(ns("downloadenrichmentTable"), label = "Download"))
             )
           ))
}


KEGGServer <- function(id6) {
  moduleServer(id6, function(input, output, session) {
    observeEvent(input$goButton, {
      req(input$keggfile)
      req(input$organism_code)
      # Read the DE data file
      print("Reading DE data file...")
      DEtable <- read.delim(input$keggfile$datapath)
      
      
      geneList <- DEtable$P.Value
      names(geneList) <- DEtable$Gene
      # Pull all pathways for Arabidopsis thaliana
      print("Pulling pathways...")
      pathways.list <- keggList("pathway", input$organism_code)
      
      pathway.codes <- sub("path:", "", names(pathways.list)) 
      genes.by.pathway <- sapply(pathway.codes,
                                 function(pwid){
                                   pw <- keggGet(pwid)
                                   if (is.null(pw[[1]]$GENE)) return(NA)
                                   pw2 <- pw[[1]]$GENE[c(TRUE,FALSE)] # may need to modify this to c(FALSE, TRUE) for other organisms
                                   pw2 <- unlist(lapply(strsplit(pw2, split = ";", fixed = T), function(x)x[1]))
                                   return(pw2)
                                 }
      )
      pVals.by.pathway <- t(sapply(names(genes.by.pathway),
                                   function(pathway) {
                                     pathway.genes <- genes.by.pathway[[pathway]]
                                     list.genes.in.pathway <- intersect(names(geneList), pathway.genes)
                                     list.genes.not.in.pathway <- setdiff(names(geneList), list.genes.in.pathway)
                                     scores.in.pathway <- geneList[list.genes.in.pathway]
                                     scores.not.in.pathway <- geneList[list.genes.not.in.pathway]
                                     if (length(scores.in.pathway) > 0){
                                       p.value <- wilcox.test(scores.in.pathway, scores.not.in.pathway, alternative = "less")$p.value
                                     } else{
                                       p.value <- NA
                                     }
                                     return(c(p.value = p.value, Annotated = length(list.genes.in.pathway)))
                                   }))
      
      # Assemble output table
      print("Assembling output table...")
      outdat <- data.frame(pathway.code = rownames(pVals.by.pathway))
      
      outdat$pathway.name <- pathways.list[outdat$pathway.code]
      outdat$p.value <- pVals.by.pathway[,"p.value"]
      outdat$Annotated <- pVals.by.pathway[,"Annotated"]
      outdat <- outdat[order(outdat$p.value),]
      #print(outdat)
      # Display the enrichment table
      output$enrichmentTable <-DT::renderDataTable({ 
        
        DT::datatable(outdat, options = list(orderClasses = TRUE))
      }) 
      
      output$downloadenrichmentTable <- downloadHandler(
        filename = function() {
          "KEGG_table.csv"
        },
        content = function(file) {
          write.csv(outdat, file)
        }
      ) 
      
      
    })
  })
}