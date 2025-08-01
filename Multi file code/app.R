library(shiny)
library(future)
options(shiny.maxRequestSize = 100*1024^2)

# Source the module files
source("home.R")
source("rnaseq.R")
source("affy.R") 
source("spotted.R")
source("go.R")
source("kegg.R")
source("hie.R")
source("kmean.R")
source("ann.R")
source("naive.R")
source("pca.R")
source("reg.R")


plan(sequential)

ui <- fluidPage(
  tags$head(
    tags$title("IGEDA"),
    tags$style(HTML("
      .large-font {
        font-size: 18px;  
      }
      ul.centered {
        font-size: 18px;  
        list-style: none;
        padding: 0;
      }
      ul.centered li {
        display: inline-block;
        font-size: 18px;  
        text-align: center;
        margin: 0 10px;
      }
    "))
  ),
  tabsetPanel(
    homeUI("home"),
    rnaSeqUI("rna_seq"),
    navbarMenu("Microarray Analysis",
               affyUI("affy"),
               spottedUI("spotted") ),
    navbarMenu("Enrichment Analysis",
               goUI("go"),
               KEGGUI("kegg")
    ),
    navbarMenu("Clustering",
               hieUI("hie"),
               KmeansUI("kmean")
    ),
    navbarMenu("Machine Learning",
               annUI("ann"),
               naiveUI("naive"),
               pcaUI("pca"),
               regUI("reg")
    )
    )
)

server <- function(input, output, session) {
  homeServer("home")
  rnaSeqServer("rna_seq")
  affyServer("affy") 
  spottedServer("spotted")
  goServer("go") 
  KEGGServer("kegg")
  hieServer("hie") 
  KmeansServer("kmean")
  annServer("ann")
  naiveServer("naive")
  pcaServer("pca")
  regServer("reg") 
}

shinyApp(ui, server)
