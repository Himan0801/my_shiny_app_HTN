library(shiny)
library(ggplot2)
library(rmarkdown)
library(shinyjs)

# Corrected Molecule data with updated links
molecules <- list(
  "Nitric Oxide" = list(
    norm_range = c(0.60, 1.50), 
    norm = 1.05,  # Midpoint of 0.60–1.50
    unit = "µg/mL", 
    type = "vasodilator", 
    weight = -0.25,
    link = "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3163851/"
  ),
  "Prostacyclin" = list(
    norm_range = c(1, 10), 
    norm = 5.5,    # Midpoint of 1–10
    unit = "pg/mL", 
    type = "vasodilator", 
    weight = -0.2,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK538327/"
  ),
  "Bradykinin" = list(
    norm_range = c(0.1, 1.0), 
    norm = 0.55,   # Midpoint of 0.1–1.0
    unit = "ng/mL", 
    type = "vasodilator", 
    weight = -0.15,
    link = "https://pubmed.ncbi.nlm.nih.gov/21670361/"
  ),
  "Adenosine" = list(
    norm_range = c(26.7, 267.2), 
    norm = 146.95, # Midpoint of 26.7–267.2
    unit = "µg/mL", 
    type = "vasodilator", 
    weight = -0.1,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK548518/"
  ),
  "Histamine" = list(
    norm_range = c(0.3, 1.0), 
    norm = 0.65,   # Midpoint of 0.3–1.0
    unit = "ng/mL", 
    type = "vasodilator", 
    weight = -0.05,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK538297/"
  ),
  "Endothelin-1" = list(
    norm_range = c(0.3, 3.0), 
    norm = 1.65,   # Midpoint of 0.3–3.0
    unit = "pg/mL", 
    type = "vasoconstrictor", 
    weight = 0.25,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK541118/"
  ),
  "Angiotensin II" = list(
    norm_range = c(10, 50), 
    norm = 30,      # Midpoint of 10–50
    unit = "pg/mL", 
    type = "vasoconstrictor", 
    weight = 0.2,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK470415/"
  ),
  "Thromboxane A2" = list(
    norm_range = c(0.05, 0.5), 
    norm = 0.275,  # Midpoint of 0.05–0.5
    unit = "ng/mL", 
    type = "vasoconstrictor", 
    weight = 0.15,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK554612/"
  ),
  "Norepinephrine" = list(
    norm_range = c(0.07, 0.30), 
    norm = 0.185,  # Midpoint of 0.07–0.30
    unit = "ng/mL", 
    type = "vasoconstrictor", 
    weight = 0.075,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK539906/"
  ),
  "Epinephrine" = list(
    norm_range = c(0.02, 0.20), 
    norm = 0.11,   # Midpoint of 0.02–0.20
    unit = "ng/mL", 
    type = "vasoconstrictor", 
    weight = 0.075,
    link = "https://www.ncbi.nlm.nih.gov/books/NBK482134/"
  )
)

drug_recommendations <- list(
  "Nitric Oxide" = "Tadalafil (PDE5 inhibitor)",
  "Prostacyclin" = "Epoprostenol, Treprostinil",
  "Bradykinin" = "ARB or CCB (e.g., Lisinopril)",
  "Adenosine" = "Methylxanthines",
  "Histamine" = "H1-antihistamines",
  "Endothelin-1" = "Bosentan, Ambrisentan",
  "Angiotensin II" = "Losartan, Enalapril",
  "Thromboxane A2" = "Aspirin (low dose)",
  "Norepinephrine" = "Propranolol, Prazosin",
  "Epinephrine" = "Propranolol, Prazosin"
)

ui <- fluidPage(
  useShinyjs(),
  titlePanel("SKM Tool: Systemic Knowledge-based Vascular Tone and Blood Pressure Modeling"),
  sidebarLayout(
    sidebarPanel(
      textInput("name", "Patient Name"),
      selectInput("gender", "Gender", choices = c("Male", "Female", "Other")),
      numericInput("age", "Age", value = 30, min = 1, max = 120),
      hr(),
      lapply(names(molecules), function(name) {
        norm <- molecules[[name]]$norm
        sliderInput(
          inputId = tolower(gsub(" ", "_", name)),
          label = paste(name, "(", molecules[[name]]$unit, ")"),
          min = norm / 20, max = norm * 20, value = norm, step = norm / 50
        )
      }),
      actionButton("reset", "Reset to Normal Values", icon = icon("redo")),
      downloadButton("download_report", "Download PDF Report")
    ),
    mainPanel(
      textOutput("bp_output"),
      plotOutput("contribution_plot"),
      conditionalPanel(
        condition = "output.showDrugTable == true",
        h4("Recommended Drug of Choice"),
        tableOutput("drug_table")
      )
    )
  )
)

server <- function(input, output, session) {
  observeEvent(input$reset, {
    lapply(names(molecules), function(name) {
      updateSliderInput(session,
                        inputId = tolower(gsub(" ", "_", name)),
                        value = molecules[[name]]$norm)
    })
  })
  
  compute_delta_bp <- reactive({
    sum(sapply(names(molecules), function(name) {
      val <- input[[tolower(gsub(" ", "_", name))]]
      norm <- molecules[[name]]$norm
      weight <- molecules[[name]]$weight
      weight * ((val - norm) / norm) * 10  # Reduced from 20 to 10 to decrease impact
    }))
  })
  
  compute_bp <- reactive({
    # Corrected BP calculation formulas
    map <- 93 + compute_delta_bp()  # Adjusted baseline MAP from 100 to 93 (normal ~93)
    sbp <- round(map + 0.33 * map)  # SBP = MAP + 1/3 of MAP
    dbp <- round(map - 0.33 * map)  # DBP = MAP - 1/3 of MAP
    list(map = map, sbp = sbp, dbp = dbp)
  })
  
  contribution_data <- reactive({
    deltas <- sapply(names(molecules), function(name) {
      val <- input[[tolower(gsub(" ", "_", name))]]
      norm <- molecules[[name]]$norm
      weight <- molecules[[name]]$weight
      weight * ((val - norm) / norm) * 10  # Consistent with compute_delta_bp()
    })
    
    data.frame(
      Molecule = names(molecules),
      Type = sapply(molecules, function(x) x$type),
      Value = sapply(names(molecules), function(name) input[[tolower(gsub(" ", "_", name))]]),
      Normal_Value = sapply(molecules, function(x) x$norm),
      Unit = sapply(molecules, function(x) x$unit),
      Contribution = deltas,
      stringsAsFactors = FALSE
    )
  })
  
  major_molecule <- reactive({
    df <- contribution_data()
    df$Molecule[which.max(abs(df$Contribution))]
  })
  
  output$bp_output <- renderText({
    bp <- compute_bp()
    paste("Predicted BP:", bp$sbp, "/", bp$dbp, "mmHg (MAP:", round(bp$map, 1), ")")
  })
  
  output$contribution_plot <- renderPlot({
    df <- contribution_data()
    
    ggplot(df, aes(x = reorder(Molecule, -abs(Contribution)), y = Contribution, fill = Type)) +
      geom_col() +
      geom_hline(yintercept = 0, linetype = "dashed") +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20, alpha = 0.05, fill = "green") +
      labs(y = "Delta MAP (mmHg)", title = "Molecular Contributions to BP") +
      scale_fill_manual(values = c("vasodilator" = "blue", "vasoconstrictor" = "red")) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  
  output$showDrugTable <- reactive({
    compute_bp()$map > 109
  })
  outputOptions(output, "showDrugTable", suspendWhenHidden = FALSE)
  
  output$drug_table <- renderTable({
    df <- contribution_data()
    major <- df$Molecule[which.max(abs(df$Contribution))]
    data.frame(
      Molecule = major,
      Effect = molecules[[major]]$type,
      Drug = paste0("<a href=\"", molecules[[major]]$link, "\" target=\"_blank\">", drug_recommendations[[major]], "</a>"),
      stringsAsFactors = FALSE
    )
  }, sanitize.text.function = function(x) x)
  
  output$download_report <- downloadHandler(
    filename = function() {
      paste("SKM_BP_Report_", input$name, ".html", sep = "")
    },
    content = function(file) {
      bp <- compute_bp()
      df <- contribution_data()
      major <- major_molecule()
      
      plot_path <- tempfile(fileext = ".png")
      p <- ggplot(df, aes(x = reorder(Molecule, -abs(Contribution)), y = Contribution, fill = Type)) +
        geom_col() +
        geom_hline(yintercept = 0, linetype = "dashed") +
        annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20, alpha = 0.05, fill = "green") +
        labs(y = "Delta MAP (mmHg)", title = "Molecular Contributions to BP") +
        scale_fill_manual(values = c("vasodilator" = "skyblue", "vasoconstrictor" = "salmon")) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      
      ggsave(plot_path, plot = p, width = 10, height = 6, dpi = 300)
      
      temp_rmd <- tempfile(fileext = ".Rmd")
      writeLines(c(
        "---",
        "title: \"SKM BP Report\"",
        "output: html_document",
        "params:",
        "  name: \"\"",
        "  age: \"\"",
        "  gender: \"\"",
        "  bp_map: \"\"",
        "  bp_sys: \"\"",
        "  bp_dia: \"\"",
        "  top_molecule: \"\"",
        "  top_effect: \"\"",
        "  drug: \"\"",
        "  molecule_contribs: \"\"",
        "  plot_path: \"\"",
        "---",
        "",
        "```{r setup, include=FALSE}",
        "knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)",
        "```",
        "",
        "# Blood Pressure Report for `r params$name`",
        "",
        "**Demographics**  ",
        "Age: `r params$age`  ",
        "Gender: `r params$gender`",
        "",
        "**Blood Pressure Results**  ",
        "Predicted BP: `r params$bp_sys`/`r params$bp_dia` mmHg (MAP: `r round(params$bp_map, 1)`)",
        "",
        "**Primary Molecular Influence**  ",
        "Molecule: `r params$top_molecule`  ",
        "Effect: `r params$top_effect`  ",
        "Recommended Drug: `r params$drug`",
        "",
        "```{r, echo=FALSE}",
        "knitr::include_graphics(params$plot_path)",
        "```",
        "",
        "**Molecular Contributions**",
        "```{r, echo=FALSE}",
        "knitr::kable(params$molecule_contribs[,c('Molecule', 'Value', 'Normal_Value', 'Unit', 'Contribution')], ",
        "             col.names = c('Molecule', 'Current Value', 'Normal Value', 'Unit', 'MAP Contribution'),",
        "             digits = 2)",
        "```"
      ), temp_rmd)
      
      rmarkdown::render(temp_rmd,
                        output_file = file,
                        params = list(
                          name = input$name,
                          age = input$age,
                          gender = input$gender,
                          bp_map = bp$map,
                          bp_sys = bp$sbp,
                          bp_dia = bp$dbp,
                          top_molecule = major,
                          top_effect = molecules[[major]]$type,
                          drug = drug_recommendations[[major]],
                          molecule_contribs = df,
                          plot_path = plot_path
                        ),
                        envir = new.env(parent = globalenv()))
    }
  )
}

shinyApp(ui = ui, server = server)





