library(shiny)
library(ggplot2)
library(rmarkdown)
library(shinyjs)
library(fmsb)
library(knitr)
library(dplyr)

# ======================================
# MOLECULE DATABASE
# ======================================

molecules <- list(
  "Nitric Oxide" = list(norm = 1.05, weight = -0.80),
  "Prostacyclin" = list(norm = 5.5, weight = -0.50),
  "Bradykinin" = list(norm = 0.55, weight = -0.40),
  "Adenosine" = list(norm = 146.95, weight = -0.35),
  "Histamine" = list(norm = 0.65, weight = -0.20),
  "Endothelin-1" = list(norm = 1.65, weight = 0.80),
  "Angiotensin II" = list(norm = 30, weight = 0.60),
  "Thromboxane A2" = list(norm = 0.275, weight = 0.50),
  "Norepinephrine" = list(norm = 0.185, weight = 0.40),
  "Epinephrine" = list(norm = 0.11, weight = 0.40)
)

# ======================================
# AXIS MAPPING
# ======================================

axis_map <- list(
  RAAS        = c("Angiotensin II"),
  Endothelial = c("Endothelin-1", "Nitric Oxide"),
  Vascular    = c("Thromboxane A2", "Prostacyclin"),
  Sympathetic = c("Norepinephrine", "Epinephrine"),
  Inflammatory = c("Histamine", "Bradykinin"),
  Volume      = c("Adenosine")
)

axis_drug_map <- list(
  RAAS        = "ACE inhibitor / ARB",
  Endothelial = "PDE5 inhibitor / NO donor (e.g. Nitrates, Sildenafil)",
  Vascular    = "Aspirin / Thromboxane Receptor Antagonist (e.g. Terutroban)",
  Sympathetic = "Beta-blocker",
  Inflammatory = "ACE inhibitor (preserves Bradykinin) / Antihistamine",
  Volume      = "Adenosine receptor modulator / Thiazide diuretic"
)

molecule_drug_map <- list(
  "Endothelin-1"   = "Endothelin Receptor Antagonist (e.g. Bosentan, Ambrisentan)",
  "Nitric Oxide"   = "PDE5 inhibitor / NO donor (e.g. Sildenafil, Nitrates)",
  "Angiotensin II" = "ACE inhibitor / ARB (e.g. Ramipril, Losartan)",
  "Thromboxane A2" = "Aspirin / TXA2 Receptor Antagonist (e.g. Terutroban)",
  "Prostacyclin"   = "Prostacyclin analogue (e.g. Epoprostenol, Treprostinil)",
  "Norepinephrine" = "Alpha-blocker / Beta-blocker (e.g. Carvedilol)",
  "Epinephrine"    = "Beta-blocker (e.g. Propranolol, Metoprolol)",
  "Histamine"      = "Antihistamine (e.g. Cetirizine) / H2 blocker",
  "Bradykinin"     = "ACE inhibitor (preserves Bradykinin) / Icatibant",
  "Adenosine"      = "Adenosine receptor modulator / Thiazide diuretic"
)

# ======================================
# UI
# ======================================

ui <- fluidPage(
  useShinyjs(),
  titlePanel("Precision Hypertension ML Endotyping Platform"),
  
  sidebarLayout(
    sidebarPanel(
      textInput("name", "Patient Name"),
      numericInput("age", "Age", 45),
      hr(),
      
      lapply(names(molecules), function(name) {
        norm <- molecules[[name]]$norm
        sliderInput(
          inputId = tolower(gsub(" ", "_", name)),
          label = name,
          min = norm/20,
          max = norm*20,
          value = norm,
          step = norm/50
        )
      }),
      
      actionButton("reset", "Reset"),
      hr(),
      downloadButton("download_report", "Download HTML Report")
    ),
    
    mainPanel(
      h3("Predicted Blood Pressure"),
      textOutput("bp_output"),
      plotOutput("bp_plot"),
      
      hr(),
      h3("Axis Endotype Radar"),
      plotOutput("axis_radar"),
      
      hr(),
      h3("Therapy Response Probability"),
      textOutput("therapy_prob"),
      
      hr(),
      h3("SHAP-Style Interpretability"),
      plotOutput("shap_plot"),
      
      hr(),
      tableOutput("drug_table")
    )
  )
)

# ======================================
# SERVER
# ======================================

server <- function(input, output, session) {
  
  observeEvent(input$reset, {
    lapply(names(molecules), function(name) {
      updateSliderInput(session,
                        inputId = tolower(gsub(" ", "_", name)),
                        value = molecules[[name]]$norm)
    })
  })
  
  # -------------------------------
  # MOLECULE CONTRIBUTIONS
  # -------------------------------
  
  contribution_data <- reactive({
    deltas <- sapply(names(molecules), function(name) {
      val <- input[[tolower(gsub(" ", "_", name))]]
      norm <- molecules[[name]]$norm
      weight <- molecules[[name]]$weight
      weight * ((val - norm)/norm) * 10
    })
    
    data.frame(
      Molecule = names(molecules),
      Contribution = deltas,
      stringsAsFactors = FALSE
    )
  })
  
  # -------------------------------
  # ML-WEIGHTED AXIS SCORING
  # (Simulated regression coefficients)
  # -------------------------------
  
  axis_scores <- reactive({
    df <- contribution_data()
    
    scores <- sapply(names(axis_map), function(axis) {
      mols <- axis_map[[axis]]
      contribs <- df$Contribution[df$Molecule %in% mols]
      # Use sum of absolute contributions, preserving net direction
      if (length(contribs) == 0) return(0)
      sum(contribs)
    })
    
    # ML weights (replace with trained coefficients later)
    ml_weights <- c(RAAS=1.2, Endothelial=1.4, Volume=1.0, Vascular=1.3,
                    Sympathetic=1.1, Inflammatory=0.9)
    
    scores * ml_weights[names(scores)]
  })
  
  dominant_axis <- reactive({
    scores <- axis_scores()
    # Pick axis with largest absolute deviation (handles both deficiency and excess)
    names(which.max(abs(scores)))
  })
  
  # -------------------------------
  # THERAPY RESPONSE PROBABILITY
  # Logistic model
  # -------------------------------
  
  therapy_probability <- reactive({
    axis <- dominant_axis()
    score <- axis_scores()[axis]
    
    # logistic function
    prob <- 1/(1+exp(-0.8*abs(score)))
    round(prob*100,1)
  })
  
  output$therapy_prob <- renderText({
    bp <- compute_bp()
    if (bp$sbp < 90 || bp$dbp < 60) {
      "BP below normal range — antihypertensive therapy not indicated."
    } else {
      paste("Predicted Response Probability:", therapy_probability(), "%")
    }
  })
  
  # -------------------------------
  # BP MODEL
  # -------------------------------
  
  compute_bp <- reactive({
    map <- 93 + sum(contribution_data()$Contribution)
    sbp <- round(map + 0.33*map)
    dbp <- round(map - 0.33*map)
    list(map=map, sbp=sbp, dbp=dbp)
  })
  
  output$bp_output <- renderText({
    bp <- compute_bp()
    paste("Predicted BP:", bp$sbp, "/", bp$dbp, "mmHg")
  })
  
  output$bp_plot <- renderPlot({
    bp <- compute_bp()
    
    df <- data.frame(Type=c("SBP","DBP"),
                     Value=c(bp$sbp,bp$dbp))
    
    ggplot(df,aes(Type,Value))+
      geom_col(fill="steelblue")+
      geom_hline(yintercept=130,color="green",linetype="dashed")+
      geom_hline(yintercept=80,color="darkgreen",linetype="dashed")+
      ylim(0,200)+
      theme_minimal()
  })
  
  # -------------------------------
  # RADAR
  # -------------------------------
  
  output$axis_radar <- renderPlot({
    scores <- axis_scores()
    max_val <- max(abs(scores)) + 1
    
    df <- as.data.frame(rbind(
      rep(max_val, length(scores)),
      rep(-max_val, length(scores)),
      scores
    ))
    
    colnames(df) <- names(scores)
    rownames(df) <- NULL
    
    radarchart(df,
               pcol="darkblue",
               pfcol=rgb(0.2,0.5,0.8,0.4),
               plwd=3)
  })
  
  # -------------------------------
  # SHAP-STYLE PLOT
  # -------------------------------
  
  output$shap_plot <- renderPlot({
    df <- contribution_data()
    
    ggplot(df,
           aes(x=reorder(Molecule,Contribution),
               y=Contribution,
               fill=Contribution>0))+
      geom_col()+
      coord_flip()+
      scale_fill_manual(values=c("TRUE"="red",
                                 "FALSE"="blue"))+
      theme_minimal()+
      labs(title="Molecule-Level Contribution to BP",
           y="SHAP-like Impact",
           x="")
  })
  
  # -------------------------------
  # DRUG TABLE
  # -------------------------------
  
  output$drug_table <- renderTable({
    bp <- compute_bp()
    
    # No drug recommendation if BP is below normal (SBP < 90 or DBP < 60)
    if (bp$sbp < 90 || bp$dbp < 60) {
      return(data.frame(
        Status = "Blood pressure is below normal range (Hypotension). No antihypertensive therapy recommended. Consider clinical evaluation.",
        stringsAsFactors = FALSE
      ))
    }
    
    axis  <- dominant_axis()
    score <- axis_scores()[axis]
    direction <- ifelse(score > 0, "Excess / Overactivation", "Deficiency / Underactivation")
    
    # Find the top contributing molecule within the dominant axis
    df <- contribution_data()
    axis_mols <- axis_map[[axis]]
    axis_df <- df[df$Molecule %in% axis_mols, ]
    top_mol <- axis_df$Molecule[which.max(abs(axis_df$Contribution))]
    
    drug <- molecule_drug_map[[top_mol]]
    
    data.frame(
      Dominant_Axis       = axis,
      Key_Molecule        = top_mol,
      Mechanism           = direction,
      Recommended_Therapy = drug,
      Confidence          = paste0(therapy_probability(), "%"),
      stringsAsFactors    = FALSE
    )
  })
  
}

shinyApp(ui, server)