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
# CELLULAR SOURCE OF ORIGIN DATABASE
# Primary = main producing cell/organ
# Secondary = contributing sources
# Pathology = what goes wrong in HTN
# ======================================

cellular_source_map <- list(

  "Endothelin-1" = list(
    primary    = "Vascular Endothelial Cell",
    secondary  = c("Vascular Smooth Muscle Cell", "Cardiomyocyte", "Renal Tubular Cell"),
    organ      = "Blood Vessel Wall",
    icon       = "🩸",
    pathology  = "Endothelial activation/dysfunction → sustained ET-1 overproduction → vasoconstriction + vascular remodeling",
    confidence = "High"
  ),

  "Nitric Oxide" = list(
    primary    = "Vascular Endothelial Cell (eNOS)",
    secondary  = c("Neuronal Cell (nNOS)", "Macrophage (iNOS)", "Platelet"),
    organ      = "Blood Vessel Endothelium",
    icon       = "🩸",
    pathology  = "Endothelial NOS uncoupling → reduced NO bioavailability → impaired vasodilation",
    confidence = "High"
  ),

  "Angiotensin II" = list(
    primary    = "Kidney (Juxtaglomerular cells → Renin → Liver Angiotensinogen → Lung ACE)",
    secondary  = c("Adrenal Cortex", "Vascular Wall (local RAAS)", "Brain"),
    organ      = "Kidney / Lung (systemic RAAS)",
    icon       = "🫘",
    pathology  = "Renal hypoperfusion / volume depletion activates renin → AngII excess → vasoconstriction + aldosterone release",
    confidence = "High"
  ),

  "Thromboxane A2" = list(
    primary    = "Platelet (COX-1 pathway)",
    secondary  = c("Vascular Smooth Muscle Cell", "Macrophage", "Endothelial Cell"),
    organ      = "Blood / Vasculature",
    icon       = "🩸",
    pathology  = "Platelet activation / COX-1 upregulation → TXA2 excess → platelet aggregation + vasoconstriction",
    confidence = "High"
  ),

  "Prostacyclin" = list(
    primary    = "Vascular Endothelial Cell (COX-2 / PGI2 synthase)",
    secondary  = c("Vascular Smooth Muscle Cell", "Platelet"),
    organ      = "Blood Vessel Endothelium",
    icon       = "🩸",
    pathology  = "Endothelial injury → PGI2 synthase downregulation → loss of prostacyclin-mediated vasodilation",
    confidence = "High"
  ),

  "Norepinephrine" = list(
    primary    = "Sympathetic Nerve Terminal (postganglionic)",
    secondary  = c("Adrenal Medulla (chromaffin cells)", "Brain Locus Coeruleus"),
    organ      = "Sympathetic Nervous System / Adrenal Medulla",
    icon       = "🧠",
    pathology  = "Sympathetic overdrive → NE spillover → α1-receptor activation → vasoconstriction + cardiac stimulation",
    confidence = "High"
  ),

  "Epinephrine" = list(
    primary    = "Adrenal Medulla (Chromaffin Cell)",
    secondary  = c("Sympathetic Nerve Terminal (minor)", "Brain"),
    organ      = "Adrenal Medulla",
    icon       = "🫁",
    pathology  = "Adrenal hyperactivation (stress/pheo) → epinephrine excess → β1 cardiac + α1 vascular stimulation",
    confidence = "High"
  ),

  "Histamine" = list(
    primary    = "Mast Cell / Basophil",
    secondary  = c("Enterochromaffin-like Cell (gastric)", "Dendritic Cell", "Platelet"),
    organ      = "Immune System / Connective Tissue",
    icon       = "🛡️",
    pathology  = "Immune/mast cell activation → histamine release → vascular inflammation + H1-mediated vasodilation or H2 effects",
    confidence = "Moderate"
  ),

  "Bradykinin" = list(
    primary    = "Plasma (Kallikrein-Kinin System — Liver produces kininogen)",
    secondary  = c("Endothelial Cell", "Kidney", "Neutrophil"),
    organ      = "Liver / Plasma / Kidney",
    icon       = "🫘",
    pathology  = "ACE overactivity degrades bradykinin → loss of B2-receptor vasodilation + NO/PGI2 release",
    confidence = "High"
  ),

  "Adenosine" = list(
    primary    = "Renal Tubular Cell / Glomerulus",
    secondary  = c("Vascular Endothelial Cell", "Cardiac Myocyte", "Red Blood Cell"),
    organ      = "Kidney",
    icon       = "🫘",
    pathology  = "Renal tubular dysfunction / volume overload → adenosine signaling dysregulation → tubuloglomerular feedback impairment",
    confidence = "Moderate"
  )
)

# All molecules ranked by contribution → aggregate cellular source scores
get_cellular_origin <- function(contribs_df) {
  # Score each cell/organ source based on how disturbed its molecules are
  source_scores <- list()

  for (i in seq_len(nrow(contribs_df))) {
    mol    <- contribs_df$Molecule[i]
    contrib <- abs(contribs_df$Contribution[i])
    if (contrib < 0.15) next   # skip if not significantly deranged

    info <- cellular_source_map[[mol]]
    if (is.null(info)) next

    # Primary source gets full weight
    src <- info$primary
    source_scores[[src]] <- (source_scores[[src]] %||% 0) + contrib * 1.0

    # Secondary sources get half weight
    for (sec in info$secondary) {
      source_scores[[sec]] <- (source_scores[[sec]] %||% 0) + contrib * 0.4
    }
  }

  if (length(source_scores) == 0) return(NULL)

  # Sort by score
  sorted <- sort(unlist(source_scores), decreasing = TRUE)
  data.frame(
    Rank            = seq_along(sorted),
    Cellular_Source = names(sorted),
    Score           = round(as.numeric(sorted), 2),
    stringsAsFactors = FALSE
  )
}

# Null coalescing operator
`%||%` <- function(a, b) if (!is.null(a)) a else b

# ======================================
# PRAKRITI DEFINITIONS
# Each Prakriti has expected disturbed molecules with direction
# direction: +1 = expected elevated, -1 = expected reduced
# weight = strength of Prakriti prediction for that molecule
# ======================================

prakriti_expectations <- list(
  Vata = list(
    "Norepinephrine" = list(direction =  1, weight = 1.0, reason = "Sympathetic overdrive (Vata = movement/nervous energy)"),
    "Epinephrine"    = list(direction =  1, weight = 0.9, reason = "Adrenal activation (Vata stress response)"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.7, reason = "Vascular dryness/constriction (Vata = dry, cold)"),
    "Bradykinin"     = list(direction = -1, weight = 0.5, reason = "Reduced vasodilatory tone in Vata constitution")
  ),
  Pitta = list(
    "Endothelin-1"   = list(direction =  1, weight = 1.0, reason = "Endothelial inflammation/heat (Pitta = fire, intensity)"),
    "Histamine"      = list(direction =  1, weight = 0.9, reason = "Inflammatory mediator release (Pitta = heat, reactivity)"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.8, reason = "Oxidative stress quenches NO (Pitta = excess fire)"),
    "Thromboxane A2" = list(direction =  1, weight = 0.7, reason = "Platelet activation in inflammatory state (Pitta)"),
    "Bradykinin"     = list(direction = -1, weight = 0.6, reason = "Kinin degradation in inflamed Pitta state"),
    "Prostacyclin"   = list(direction = -1, weight = 0.5, reason = "Overwhelmed by TXA2 in Pitta imbalance")
  ),
  Kapha = list(
    "Angiotensin II" = list(direction =  1, weight = 1.0, reason = "RAAS activation in volume excess (Kapha = heavy, fluid)"),
    "Adenosine"      = list(direction = -1, weight = 0.9, reason = "Renal volume retention reduces adenosine signaling (Kapha)"),
    "Norepinephrine" = list(direction =  1, weight = 0.5, reason = "Mild sympathetic compensation for low CO (Kapha sluggishness)"),
    "Prostacyclin"   = list(direction = -1, weight = 0.4, reason = "Endothelial blunting in volume overload (Kapha)")
  )
)

# Post-Prakriti recommendation function
post_prakriti_recommendation <- function(prakriti, contribs_df, top_mol, app_drug) {
  MOL_THRESHOLD <- 0.15
  expectations  <- prakriti_expectations[[prakriti]]

  if (is.null(expectations)) {
    return(list(
      drug        = app_drug,
      reason      = "No Prakriti expectations defined",
      concordance = "Unknown"
    ))
  }

  # Check which expected molecules are confirmed by measurements
  confirmed <- list()
  for (mol in names(expectations)) {
    exp     <- expectations[[mol]]
    contrib <- contribs_df$Contribution[contribs_df$Molecule == mol]
    if (length(contrib) == 0) next
    actual_dir <- ifelse(contrib > 0, 1, -1)
    if (actual_dir == exp$direction && abs(contrib) > MOL_THRESHOLD) {
      confirmed[[mol]] <- list(
        score     = exp$weight * abs(contrib),
        reason    = exp$reason,
        drug      = molecule_drug_map[[mol]],
        contrib   = round(contrib, 3),
        direction = ifelse(contrib > 0, "elevated", "reduced")
      )
    }
  }

  if (length(confirmed) == 0) {
    return(list(
      drug        = app_drug,
      reason      = paste0("DISCORDANT — ", prakriti, " Prakriti expected ",
                           paste(names(expectations), collapse=", "),
                           " to be disturbed, but measurements show ", top_mol,
                           " as dominant instead. Following molecule data: ", app_drug),
      concordance = "Discordant"
    ))
  }

  # Best confirmed molecule by score
  best_mol  <- names(which.max(sapply(confirmed, function(x) x$score)))
  best      <- confirmed[[best_mol]]
  best_drug <- best$drug

  # Build confirmed list string
  confirmed_str <- paste(
    sapply(names(confirmed), function(m) {
      sprintf("%s (%s, contrib=%.2f — %s)", m, confirmed[[m]]$direction,
              confirmed[[m]]$contrib, confirmed[[m]]$reason)
    }),
    collapse = "; "
  )

  if (best_mol == top_mol) {
    return(list(
      drug        = best_drug,
      reason      = paste0("CONCORDANT — ", prakriti, " Prakriti correctly predicts ",
                           best_mol, " dominance (", best$reason, "). ",
                           "All confirmed molecules: [", confirmed_str, "]. ",
                           "Drug reinforced: ", best_drug),
      concordance = "Concordant"
    ))
  } else {
    return(list(
      drug        = paste0(best_drug, " + ", app_drug),
      reason      = paste0("PARTIAL — ", prakriti, " Prakriti predicts ", best_mol,
                           " (", best$reason, ") as primary Prakriti target [confirmed], ",
                           "but dominant molecule by measurement is ", top_mol, ". ",
                           "Confirmed Prakriti molecules: [", confirmed_str, "]. ",
                           "Recommended: ", best_drug, " (Prakriti-guided) + ",
                           app_drug, " (molecule-guided)"),
      concordance = "Partial"
    ))
  }
}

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
      selectInput("sex", "Sex", choices = c("Male", "Female")),
      selectInput("ethnicity", "Ethnicity", choices = c("Other", "Black / African American")),
      hr(),
      h4("🌿 Ayurvedic Prakriti"),
      selectInput("prakriti", 
                  label = HTML("Prakriti (Constitution) <a href='https://www.easyayurveda.com/prakriti-test/' target='_blank' style='font-size:0.8em;'>[Take Test]</a>"),
                  choices = c("Not assessed" = "None",
                              "Vata (Nervous/Sympathetic)"  = "Vata",
                              "Pitta (Inflammatory/Heat)"   = "Pitta",
                              "Kapha (Volume/Sluggish)"     = "Kapha")),
      hr(),
      h4("Comorbidities"),
      checkboxInput("ckd",       "Chronic Kidney Disease (CKD)",     FALSE),
      checkboxInput("diabetes",  "Diabetes Mellitus",                 FALSE),
      checkboxInput("hf",        "Heart Failure (HFrEF)",             FALSE),
      checkboxInput("mi",        "Post Myocardial Infarction",        FALSE),
      checkboxInput("afib",      "Atrial Fibrillation",               FALSE),
      checkboxInput("proteinuria","Proteinuria",                      FALSE),
      checkboxInput("angina",    "Angina / Coronary Artery Disease",  FALSE),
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
      h4("🫀 Echocardiography (Volume Axis)"),
      numericInput("ivc_diameter",   "IVC Diameter (cm) [Normal: ≤2.1]",    value = 1.7, min = 0.5, max = 4.0, step = 0.1),
      selectInput("ivc_collapse",    "IVC Collapsibility",
                  choices = c(">50% (Normal)" = "normal",
                              "21–50% (Borderline)" = "borderline",
                              "≤20% (Volume Overload)" = "overload")),
      numericInput("e_e_ratio",      "E/e' Ratio [Normal: ≤8, Elevated: >14]", value = 8,  min = 1,   max = 30,  step = 0.5),
      numericInput("lavi",           "LA Volume Index - LAVI (mL/m²) [Normal: ≤34]", value = 28, min = 10, max = 80, step = 1),
      numericInput("lvef",           "LVEF (%) [Normal: ≥55]",               value = 60, min = 10,  max = 80,  step = 1),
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
      h3("Guideline-Adjusted Recommendation"),
      tableOutput("guideline_table"),
      hr(),
      tableOutput("drug_table"),
      hr(),
      h3("🌿 Post-Prakriti Drug Consideration"),
      tableOutput("prakriti_table"),
      uiOutput("prakriti_reason_box"),
      hr(),
      h3("🔬 Predicted Cellular & Organ Source of Disease"),
      uiOutput("cellular_origin_box"),
      plotOutput("cellular_origin_plot")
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
  # ECHO-BASED VOLUME SCORE
  # -------------------------------

  echo_volume_score <- reactive({
    score <- 0

    # IVC diameter: >2.1 cm = volume overload
    if (!is.na(input$ivc_diameter)) {
      if (input$ivc_diameter > 2.1) score <- score + 3
      else if (input$ivc_diameter > 1.7) score <- score + 1
    }

    # IVC collapsibility
    if (input$ivc_collapse == "overload")    score <- score + 3
    else if (input$ivc_collapse == "borderline") score <- score + 1.5

    # E/e' ratio: >14 = elevated filling pressure
    if (!is.na(input$e_e_ratio)) {
      if (input$e_e_ratio > 14)      score <- score + 3
      else if (input$e_e_ratio > 8)  score <- score + 1.5
    }

    # LAVI: >34 mL/m² = volume/pressure overload
    if (!is.na(input$lavi)) {
      if (input$lavi > 34)      score <- score + 2
      else if (input$lavi > 28) score <- score + 1
    }

    # LVEF: reduced (<50%) suggests volume-mediated remodeling
    if (!is.na(input$lvef)) {
      if (input$lvef < 40)      score <- score + 2
      else if (input$lvef < 50) score <- score + 1
    }

    score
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
      if (length(contribs) == 0) return(0)
      sum(contribs)
    })

    # Integrate echo volume score into Volume axis
    scores["Volume"] <- scores["Volume"] + echo_volume_score()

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

    df <- data.frame(
      Type  = c("SBP", "DBP"),
      Value = c(bp$sbp, bp$dbp),
      Status = c(
        ifelse(bp$sbp >= 130, "High", ifelse(bp$sbp < 90, "Low", "Normal")),
        ifelse(bp$dbp >= 80,  "High", ifelse(bp$dbp < 60, "Low", "Normal"))
      )
    )

    y_max <- max(bp$sbp, bp$dbp, 200) * 1.15

    ggplot(df, aes(Type, Value, fill = Status)) +
      geom_col() +
      geom_text(aes(label = paste0(Value, " mmHg")),
                vjust = -0.5, fontface = "bold", size = 5) +
      scale_fill_manual(values = c("High" = "#e74c3c",
                                   "Normal" = "#27ae60",
                                   "Low" = "#2980b9")) +
      geom_hline(yintercept = 130, color = "red",       linetype = "dashed", linewidth = 0.8) +
      geom_hline(yintercept = 80,  color = "darkorange", linetype = "dashed", linewidth = 0.8) +
      geom_hline(yintercept = 90,  color = "steelblue", linetype = "dotted", linewidth = 0.6) +
      annotate("text", x = 0.55, y = 132, label = "SBP threshold (130)", color = "red",       size = 3, hjust = 0) +
      annotate("text", x = 0.55, y = 82,  label = "DBP threshold (80)",  color = "darkorange", size = 3, hjust = 0) +
      ylim(0, y_max) +
      theme_minimal() +
      labs(title = "Predicted Blood Pressure", x = "", y = "mmHg", fill = "Status")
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

    # If Volume axis is dominant, refine drug based on echo + LVEF
    if (axis == "Volume") {
      echo_score <- echo_volume_score()
      lvef_val   <- input$lvef

      if (!is.na(lvef_val) && lvef_val < 40) {
        drug <- "Loop diuretic (e.g. Furosemide) + ACE inhibitor / ARB [HFrEF pattern]"
      } else if (echo_score >= 6) {
        drug <- "Loop diuretic (e.g. Furosemide) — significant volume overload on echo"
      } else if (echo_score >= 3) {
        drug <- "Thiazide diuretic (e.g. Chlorthalidone) — mild-moderate volume overload on echo"
      } else {
        drug <- "Thiazide diuretic (e.g. Chlorthalidone) — volume axis driven by Adenosine"
      }
    }

    data.frame(
      Dominant_Axis       = axis,
      Key_Molecule        = top_mol,
      Mechanism           = direction,
      Recommended_Therapy = drug,
      Confidence          = paste0(therapy_probability(), "%"),
      stringsAsFactors    = FALSE
    )
  })
  
  # -------------------------------
  # POST-PRAKRITI RECOMMENDATION
  # -------------------------------

  prakriti_result <- reactive({
    bp <- compute_bp()
    if (input$prakriti == "None") return(NULL)
    if (bp$sbp < 90 || bp$dbp < 60) return(NULL)
    if (bp$sbp < 130 && bp$dbp < 80) return(NULL)

    axis      <- dominant_axis()
    df        <- contribution_data()
    axis_mols <- axis_map[[axis]]
    axis_df   <- df[df$Molecule %in% axis_mols, ]
    top_mol   <- axis_df$Molecule[which.max(abs(axis_df$Contribution))]
    app_drug  <- molecule_drug_map[[top_mol]]

    post_prakriti_recommendation(input$prakriti, df, top_mol, app_drug)
  })

  output$prakriti_table <- renderTable({
    res <- prakriti_result()
    bp  <- compute_bp()

    if (input$prakriti == "None") {
      return(data.frame(
        Status = "Prakriti not assessed. Take the questionnaire: https://www.easyayurveda.com/prakriti-test/",
        stringsAsFactors = FALSE
      ))
    }
    if (bp$sbp < 130 && bp$dbp < 80) {
      return(data.frame(
        Status = "BP within normal range — no drug recommendation needed.",
        stringsAsFactors = FALSE
      ))
    }
    if (is.null(res)) return(NULL)

    axis    <- dominant_axis()
    df      <- contribution_data()
    axis_df <- df[df$Molecule %in% axis_map[[axis]], ]
    top_mol <- axis_df$Molecule[which.max(abs(axis_df$Contribution))]
    app_drug <- molecule_drug_map[[top_mol]]

    data.frame(
      Prakriti             = input$prakriti,
      Concordance          = res$concordance,
      Molecule_Drug        = app_drug,
      Post_Prakriti_Drug   = res$drug,
      stringsAsFactors     = FALSE
    )
  })

  output$prakriti_reason_box <- renderUI({
    res <- prakriti_result()
    if (is.null(res)) return(NULL)

    color <- switch(res$concordance,
      "Concordant" = "#eafaf1",
      "Partial"    = "#fef9e7",
      "Discordant" = "#fdf2f8",
      "#f0f0f0"
    )
    border <- switch(res$concordance,
      "Concordant" = "#27ae60",
      "Partial"    = "#f39c12",
      "Discordant" = "#8e44ad",
      "#999"
    )
    icon <- switch(res$concordance,
      "Concordant" = "✅",
      "Partial"    = "⚡",
      "Discordant" = "⚠️",
      "ℹ️"
    )

    div(
      style = paste0("background:", color, "; border-left: 5px solid ", border,
                     "; padding: 15px; margin: 10px 0; border-radius: 4px;"),
      HTML(paste0("<b>", icon, " Prakriti Reasoning:</b><br><br>",
                  gsub("; ", ";<br>", res$reason)))
    )
  })

  # -------------------------------
  # CELLULAR SOURCE OF ORIGIN
  # -------------------------------

  cellular_origin_data <- reactive({
    get_cellular_origin(contribution_data())
  })

  output$cellular_origin_box <- renderUI({
    bp  <- compute_bp()
    df  <- cellular_origin_data()

    if (is.null(df) || nrow(df) == 0) {
      return(div(style="background:#f0f0f0;padding:15px;border-radius:4px;",
                 "All molecules within normal range — no cellular source implicated."))
    }

    # Top molecule info
    axis      <- dominant_axis()
    cdf       <- contribution_data()
    axis_df   <- cdf[cdf$Molecule %in% axis_map[[axis]], ]
    top_mol   <- axis_df$Molecule[which.max(abs(axis_df$Contribution))]
    info      <- cellular_source_map[[top_mol]]

    # Build ranked source badges
    top3 <- head(df, 3)
    badges <- paste(
      sapply(seq_len(nrow(top3)), function(i) {
        bg <- c("#e74c3c", "#e67e22", "#f39c12")[i]
        sprintf("<span style='background:%s;color:white;padding:4px 10px;
                 border-radius:12px;margin:3px;display:inline-block;font-size:0.9em;'>
                 #%d %s (%.1f)</span>",
                bg, i, top3$Cellular_Source[i], top3$Score[i])
      }),
      collapse = " "
    )

    div(
      style = "background:#eaf4fb; border-left:5px solid #2980b9; padding:15px; border-radius:4px; margin:10px 0;",
      HTML(paste0(
        "<b>", info$icon, " Primary Source:</b> ", info$primary, "<br>",
        "<b>🏥 Organ:</b> ", info$organ, "<br>",
        "<b>🔗 Secondary Sources:</b> ", paste(info$secondary, collapse = ", "), "<br>",
        "<b>⚠️ Disease Mechanism:</b> ", info$pathology, "<br>",
        "<b>📊 Evidence Confidence:</b> ", info$confidence, "<br><br>",
        "<b>🏆 Top Implicated Sources (all disturbed molecules combined):</b><br>",
        badges
      ))
    )
  })

  output$cellular_origin_plot <- renderPlot({
    df  <- cellular_origin_data()
    bp  <- compute_bp()
    if (is.null(df) || nrow(df) == 0) return(NULL)

    # Take top 8 sources
    plot_df <- head(df, 8)
    plot_df$Cellular_Source <- factor(plot_df$Cellular_Source,
                                      levels = rev(plot_df$Cellular_Source))

    # Color by organ category
    organ_colors <- c(
      "Vascular Endothelial Cell"          = "#e74c3c",
      "Vascular Endothelial Cell (eNOS)"   = "#e74c3c",
      "Vascular Smooth Muscle Cell"        = "#c0392b",
      "Platelet"                           = "#e67e22",
      "Sympathetic Nerve Terminal (postganglionic)" = "#8e44ad",
      "Adrenal Medulla (Chromaffin Cell)"  = "#9b59b6",
      "Brain Locus Coeruleus"              = "#6c3483",
      "Kidney (Juxtaglomerular cells → Renin → Liver Angiotensinogen → Lung ACE)" = "#27ae60",
      "Renal Tubular Cell / Glomerulus"    = "#1e8449",
      "Mast Cell / Basophil"               = "#2980b9",
      "Plasma (Kallikrein-Kinin System — Liver produces kininogen)" = "#16a085",
      "Cardiomyocyte"                      = "#d35400",
      "Macrophage"                         = "#2471a3",
      "Neuronal Cell (nNOS)"               = "#7d3c98"
    )

    fill_vals <- sapply(as.character(plot_df$Cellular_Source), function(s) {
      if (!is.null(organ_colors[[s]])) organ_colors[[s]] else "#95a5a6"
    })

    ggplot(plot_df, aes(x = Cellular_Source, y = Score)) +
      geom_col(fill = fill_vals) +
      geom_text(aes(label = round(Score, 1)), hjust = -0.2, size = 3.5) +
      coord_flip() +
      theme_minimal(base_size = 12) +
      labs(
        title = "Cellular / Organ Source Contribution Score",
        subtitle = "Based on magnitude of molecular disturbance × source weight",
        x = "", y = "Composite Source Score"
      ) +
      expand_limits(y = max(plot_df$Score) * 1.2)
  })

  # -------------------------------
  # DOWNLOAD HTML REPORT
  # -------------------------------

  output$download_report <- downloadHandler(
    filename = function() {
      paste0("hypertension_report_", gsub(" ", "_", input$name), "_", Sys.Date(), ".html")
    },
    content = function(file) {
      bp       <- compute_bp()
      axis     <- dominant_axis()
      score    <- axis_scores()[axis]
      direction <- ifelse(score > 0, "Excess / Overactivation", "Deficiency / Underactivation")
      prob     <- therapy_probability()
      df       <- contribution_data()
      echo_score <- echo_volume_score()

      # Top molecule
      axis_mols <- axis_map[[axis]]
      axis_df   <- df[df$Molecule %in% axis_mols, ]
      top_mol   <- axis_df$Molecule[which.max(abs(axis_df$Contribution))]
      drug      <- molecule_drug_map[[top_mol]]

      if (axis == "Volume") {
        if (!is.na(input$lvef) && input$lvef < 40) {
          drug <- "Loop diuretic (e.g. Furosemide) + ACE inhibitor / ARB [HFrEF pattern]"
        } else if (echo_score >= 6) {
          drug <- "Loop diuretic (e.g. Furosemide) — significant volume overload on echo"
        } else if (echo_score >= 3) {
          drug <- "Thiazide diuretic (e.g. Chlorthalidone) — mild-moderate volume overload on echo"
        } else {
          drug <- "Thiazide diuretic (e.g. Chlorthalidone) — volume axis driven by Adenosine"
        }
      }

      bp_status <- if (bp$sbp < 90 || bp$dbp < 60) {
        "<span style='color:blue;'>Hypotension — No antihypertensive therapy recommended</span>"
      } else if (bp$sbp >= 130 || bp$dbp >= 80) {
        "<span style='color:red;'>Hypertension</span>"
      } else {
        "<span style='color:green;'>Normal</span>"
      }

      # SHAP table rows
      df_sorted  <- df[order(df$Contribution), ]
      shap_rows  <- paste0(
        sapply(seq_len(nrow(df_sorted)), function(i) {
          color <- if (df_sorted$Contribution[i] > 0) "#e74c3c" else "#2980b9"
          paste0("<tr><td>", df_sorted$Molecule[i], "</td><td style='color:", color, ";font-weight:bold;'>",
                 round(df_sorted$Contribution[i], 3), "</td></tr>")
        }),
        collapse = ""
      )

      # Molecule slider values table rows
      mol_rows <- paste0(
        sapply(names(molecules), function(name) {
          id   <- tolower(gsub(" ", "_", name))
          val  <- input[[id]]
          norm <- molecules[[name]]$norm
          flag <- if (abs((val - norm) / norm) > 0.1) " ⚠️" else ""
          paste0("<tr><td>", name, "</td><td>", round(norm, 4), "</td><td><b>", round(val, 4), "</b>", flag, "</td></tr>")
        }),
        collapse = ""
      )

      html <- paste0('<!DOCTYPE html>
<html>
<head>
  <meta charset="UTF-8">
  <title>Hypertension Report - ', input$name, '</title>
  <style>
    body { font-family: Arial, sans-serif; max-width: 900px; margin: 40px auto; padding: 20px; color: #333; }
    h1 { color: #2c3e50; border-bottom: 3px solid #2980b9; padding-bottom: 10px; }
    h2 { color: #2980b9; margin-top: 30px; }
    table { width: 100%; border-collapse: collapse; margin: 15px 0; }
    th { background: #2980b9; color: white; padding: 10px; text-align: left; }
    td { padding: 8px 10px; border-bottom: 1px solid #ddd; }
    tr:hover { background: #f5f5f5; }
    .box { background: #ecf0f1; border-left: 5px solid #2980b9; padding: 15px; margin: 15px 0; border-radius: 4px; }
    .drug-box { background: #eafaf1; border-left: 5px solid #27ae60; padding: 15px; margin: 15px 0; border-radius: 4px; font-size: 1.1em; }
    .bp-box { background: #fdfefe; border: 2px solid #2980b9; padding: 15px; border-radius: 8px; text-align:center; font-size: 2em; font-weight: bold; }
    .footer { margin-top: 50px; font-size: 0.8em; color: #999; border-top: 1px solid #ddd; padding-top: 10px; }
  </style>
</head>
<body>

<h1>🫀 Precision Hypertension Endotyping Report</h1>

<div class="box">
  <b>Patient:</b> ', input$name, ' &nbsp;|&nbsp;
  <b>Age:</b> ', input$age, ' &nbsp;|&nbsp;
  <b>Date:</b> ', format(Sys.Date(), "%B %d, %Y"), '
</div>

<h2>📊 Predicted Blood Pressure</h2>
<div class="bp-box">', bp$sbp, ' / ', bp$dbp, ' mmHg &nbsp; — &nbsp; ', bp_status, '</div>

<h2>🧬 Molecule Levels vs Normal</h2>
<table>
  <tr><th>Molecule</th><th>Normal Value</th><th>Patient Value</th></tr>
  ', mol_rows, '
</table>

<h2>📈 SHAP-Style Molecule Contributions to BP</h2>
<table>
  <tr><th>Molecule</th><th>Contribution (SHAP-like Impact)</th></tr>
  ', shap_rows, '
</table>

<h2>🎯 Dominant Axis & Endotype</h2>
<div class="box">
  <b>Dominant Axis:</b> ', axis, '<br>
  <b>Key Molecule:</b> ', top_mol, '<br>
  <b>Mechanism:</b> ', direction, '<br>
  <b>Therapy Response Probability:</b> ', prob, '%
</div>

<h2>🫀 Echocardiography (Volume Axis)</h2>
<table>
  <tr><th>Parameter</th><th>Value</th></tr>
  <tr><td>IVC Diameter</td><td>', input$ivc_diameter, ' cm</td></tr>
  <tr><td>IVC Collapsibility</td><td>', input$ivc_collapse, '</td></tr>
  <tr><td>E/e\' Ratio</td><td>', input$e_e_ratio, '</td></tr>
  <tr><td>LAVI</td><td>', input$lavi, ' mL/m²</td></tr>
  <tr><td>LVEF</td><td>', input$lvef, '%</td></tr>
  <tr><td>Echo Volume Score</td><td>', echo_score, ' / 13</td></tr>
</table>

<h2>💊 Recommended Therapy</h2>
<div class="drug-box">
  ', drug, '
</div>

<h2>🌿 Post-Prakriti Drug Consideration</h2>
',
if (input$prakriti == "None") {
  "<div class=\"box\">Prakriti not assessed. <a href='https://www.easyayurveda.com/prakriti-test/' target='_blank'>Take the Prakriti questionnaire</a></div>"
} else {
  pp <- post_prakriti_recommendation(input$prakriti, df, top_mol, drug)
  border_color <- switch(pp$concordance, Concordant="#27ae60", Partial="#f39c12", Discordant="#8e44ad", "#999")
  bg_color     <- switch(pp$concordance, Concordant="#eafaf1", Partial="#fef9e7", Discordant="#fdf2f8", "#f0f0f0")
  paste0(
    "<div style='background:", bg_color, "; border-left:5px solid ", border_color,
    "; padding:15px; border-radius:4px; margin:10px 0;'>",
    "<b>Prakriti:</b> ", input$prakriti, " &nbsp;|&nbsp; <b>Concordance:</b> ", pp$concordance, "<br><br>",
    "<b>Post-Prakriti Drug:</b> ", pp$drug, "<br><br>",
    "<b>Reasoning:</b> ", gsub("; ", "<br>", pp$reason),
    "</div>"
  )
},
'

<h2>🔬 Predicted Cellular & Organ Source of Disease</h2>
',
{
  info      <- cellular_source_map[[top_mol]]
  cell_df   <- get_cellular_origin(df)
  top3_rows <- if (!is.null(cell_df)) {
    paste0(
      sapply(seq_len(min(5, nrow(cell_df))), function(i) {
        paste0("<tr><td>", i, "</td><td>", cell_df$Cellular_Source[i],
               "</td><td><b>", cell_df$Score[i], "</b></td></tr>")
      }),
      collapse = ""
    )
  } else ""

  paste0(
    "<div style='background:#eaf4fb;border-left:5px solid #2980b9;padding:15px;border-radius:4px;margin:10px 0;'>",
    "<b>", info$icon, " Primary Source:</b> ", info$primary, "<br>",
    "<b>🏥 Organ:</b> ", info$organ, "<br>",
    "<b>🔗 Secondary Sources:</b> ", paste(info$secondary, collapse=", "), "<br>",
    "<b>⚠️ Disease Mechanism:</b> ", info$pathology, "<br>",
    "<b>📊 Evidence:</b> ", info$confidence,
    "</div>",
    "<table><tr><th>Rank</th><th>Cellular / Organ Source</th><th>Score</th></tr>",
    top3_rows, "</table>"
  )
},
'

<div class="footer">
  Generated by Precision Hypertension ML Endotyping Platform &nbsp;|&nbsp;
  For research/educational use only. Not for clinical decision-making without validation.
</div>

</body>
</html>')

      writeLines(html, file)
    }
  )

}

shinyApp(ui, server)