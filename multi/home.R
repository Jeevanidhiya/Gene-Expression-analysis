# home_module.R
homeUI <- function(id1) {
  ns <- NS(id1)
  tabPanel("Home", 
           div(style = "text-align: center;",
               tags$img(src = "https://i.ibb.co/WHypgKG/logo-no-background.png",
                        width = 600,
                        height = 600,
                        style = "display: block; margin: 50px auto;"),
               tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(),
               tags$h1("Welcome to I-GEDA (Interactive Web Application for Gene Expression Data Analysis)!!!"),
               tags$p(class = "large-font", "I-GEDA is a web application built using the R Shiny platform."),
               tags$p(class = "large-font", "I-GEDA provides a hassle-free and interactive user experience for gene expression data analysis and exploration."),
               tags$p(class = "large-font", "I-GEDA accepts various input datasets, including user-provided datasets, for comprehensive analysis."),
               tags$h2("With I-GEDA, you can easily:"),
               tags$ul(
                 class = "centered",
                 tags$li("Perform differential gene expression prediction"),tags$br(),
                 tags$li("Generate various plots and tables for visualization"),tags$br(),
                 tags$li("Conduct enrichment analysis (GO and KEGG)"),tags$br(),
                 tags$li("Perform clustering and machine learning")
               ),
               tags$p(class = "large-font",
                      "For a detailed guide on using I-GEDA, please refer to the tutorial at this link:  ",
                      tags$a(href = "https://drive.google.com/file/d/1myVO05Z0waScvdY5HhWYWu8Rh5Eup0Vn/view?usp=sharing", "https://drive.google.com/file/d/1myVO05Z0waScvdY5HhWYWu8Rh5Eup0Vn/view?usp=sharing")
               ), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br(), tags$br()
           )
  )
}

homeServer <- function(id1) {
  moduleServer(id1, function(input, output, session) {
    # Any server-side logic for the home tab can go here
  })
}
