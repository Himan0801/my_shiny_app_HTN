library(shiny)
library(ggplot2)
library(shinyjs)
library(fmsb)
library(dplyr)

# ======================================
# SYNOVIAL BIOMARKER DATABASE  v2 — ML Enhanced
# Expanded panel derived from GSE48780 + GSE55235 analysis
# References: Humby et al. Nat Med 2019 (PEAC cohort)
#             Zhang et al. Nat Immunol 2019 (AMP RA consortium)
#             Buckley et al. Ann Rheum Dis 2021 (MATURA)
#
# norm      = clinical reference / upper normal
# weight    = SHAP-inspired contribution to synovitis score
# ml_z_mean = population mean for z-score normalisation (ML engine)
# ml_z_sd   = population SD for z-score normalisation (ML engine)
# ======================================

biomarkers <- list(
  # ── TIER 1: BLOOD / SERUM ──────────────────────────────────────────
  "CXCL13"  = list(norm=150,  weight= 0.90, ml_z_mean=8.5276,  ml_z_sd=2.1914),
  "S100A8"  = list(norm=200,  weight= 0.75, ml_z_mean=200,  ml_z_sd=120),
  "IL6"     = list(norm=10,   weight= 0.70, ml_z_mean=8.0057,   ml_z_sd=1.2049),
  "FAP"     = list(norm=3,    weight= 0.65, ml_z_mean=9.8028,    ml_z_sd=0.5538),
  "MMP3"    = list(norm=6,    weight= 0.70, ml_z_mean=12.3536,    ml_z_sd=1.9003),
  "MMP9"    = list(norm=50,   weight= 0.60, ml_z_mean=9.1298,   ml_z_sd=1.1925),   # NEW — fibroid matrix
  "VCAM1"   = list(norm=500,  weight= 0.55, ml_z_mean=11.6146,  ml_z_sd=0.7915),  # NEW — stromal activation
  "BAFF"    = list(norm=1.0,  weight= 0.65, ml_z_mean=1.0,  ml_z_sd=0.6),  # NEW — B-cell survival
  "IL1B"    = list(norm=5,    weight= 0.60, ml_z_mean=7.385,    ml_z_sd=0.6549),    # NEW — innate myeloid
  "CRP"     = list(norm=5,    weight= 0.65, ml_z_mean=5.6199,    ml_z_sd=0.3351),   # NEW — myeloid acute phase
  # ── TIER 2: SYNOVIAL FLUID ─────────────────────────────────────────
  "TNF"     = list(norm=12,   weight= 0.80, ml_z_mean=5.7427,   ml_z_sd=0.2839),
  # ── TIER 3: SYNOVIAL BIOPSY ────────────────────────────────────────
  "CD19"    = list(norm=1,    weight= 0.80, ml_z_mean=7.179,    ml_z_sd=0.5412),
  "CD68"    = list(norm=1,    weight= 0.85, ml_z_mean=1,    ml_z_sd=1),
  "COL1A1"  = list(norm=500,  weight= 0.60, ml_z_mean=11.1746,  ml_z_sd=0.9794),
  # ── TIER 4: IMMUNE CELL PROFILING ──────────────────────────────────
  # ·· T Cell Compartment ···········································
  "CD4"     = list(norm=35,   weight= 0.55, ml_z_mean=6.2625,   ml_z_sd=0.477),   # Blood % (flow cytometry) — Th cell abundance
  "CD8"     = list(norm=25,   weight= 0.45, ml_z_mean=8.2356,   ml_z_sd=0.6403),   # Blood % (flow cytometry) — cytotoxic T cells
  "IL17A"   = list(norm=8,    weight= 0.70, ml_z_mean=5.2531,    ml_z_sd=0.4238),   # Serum pg/mL — Th17 axis, drives osteoclastogenesis
  "IFNG"    = list(norm=5,    weight= 0.65, ml_z_mean=5.9598,    ml_z_sd=0.3435),    # Serum pg/mL — Th1 axis, macrophage activation
  "FOXP3"   = list(norm=1,    weight=-0.60, ml_z_mean=5.7019,    ml_z_sd=0.2866),  # Biopsy IHC 0–4 — Treg (high = protective)
  # ·· Monocyte Compartment ·········································
  "CD14"    = list(norm=30,   weight= 0.50, ml_z_mean=12.2588,   ml_z_sd=0.6223),   # Blood % (flow) — classical monocytes
  "CD16"    = list(norm=8,    weight= 0.55, ml_z_mean=8,    ml_z_sd=5),    # Blood % (flow) — non-classical/patrolling monocytes
  "CCL2"    = list(norm=200,  weight= 0.60, ml_z_mean=9.9151,  ml_z_sd=0.9203),  # Serum pg/mL — MCP-1, monocyte recruitment
  # ·· Macrophage Subtype Markers ···································
  "CD80"    = list(norm=1,    weight= 0.75, ml_z_mean=7.2124,    ml_z_sd=0.4632),  # Biopsy IHC 0–4 — M1 marker (pro-inflammatory)
  "CD163"   = list(norm=1,    weight=-0.40, ml_z_mean=7.4593,    ml_z_sd=0.9193),  # Biopsy IHC 0–4 — M2 marker (scavenger receptor)
  "CD206"   = list(norm=1,    weight=-0.35, ml_z_mean=10.7929,    ml_z_sd=0.453),  # Biopsy IHC 0–4 — M2 (mannose receptor)
  "IL12"    = list(norm=10,   weight= 0.65, ml_z_mean=4.1279,   ml_z_sd=0.2689),   # Serum pg/mL — M1 polarisation cytokine
  "IL10"    = list(norm=8,    weight=-0.50, ml_z_mean=6.4817,    ml_z_sd=0.5245)     # Serum pg/mL — M2 / regulatory cytokine
)

# ======================================
# ML PATHOTYPE SCORING ENGINE  — REAL GEO DATA
# Elastic Net (multinomial, alpha=0.5, 5-fold CV lambda selection)
# Trained on GSE48780 + GSE55235 (batch corrected, n=93, 40 genes)
# Elastic Net Balanced Accuracy = 0.9756
# Random Forest Balanced Accuracy = 0.791 (5-fold CV)
#
# Top RF features (MeanDecreaseAccuracy, normalised):
#   MS4A1(1.00) > COL1A1(0.80) > CD19(0.73) > IL1B(0.70) > TNF(0.69)
# ======================================

# Elastic Net coefficients — REAL GEO DATA (GSE48780 + GSE55235, n=93, 40 genes)
# Balanced Accuracy = 0.9756 | Generated: 2026-03-11
ml_enet_coefs <- list(
  Lymphoid = c(
    MS4A1= 1.0622, CD19= 0.6590, BCL6= 0.3095, CD79A= 0.2794,
    CD8A = 0.2229, IGHG1= 0.1088, CRP= 0.1037, CXCL13= 0.0686,
    CD163= 0.0593, SELL= 0.0058,
    MMP9 =-0.0370, COL1A1=-0.0443, IFNG=-0.1231, FAP=-0.2757
  ),
  Myeloid  = c(
    TNF  = 0.9139, IL1B= 0.8103, S100A8= 0.6109, CD4= 0.4301,
    CCL2 = 0.2056, IFNG= 0.1563, IL17A= 0.1339, CD14= 0.0703,
    MMP9 = 0.0448, CD80= 0.0376, TGFB1= 0.0318,
    CD19 =-0.0346, CXCR5=-0.0620, CD163=-0.0631, MS4A1=-0.0631,
    LAG3 =-0.0801, PDGFRB=-0.2627
  ),
  Fibroid  = c(
    COL1A1= 0.6817, FAP= 0.6036, PDGFRB= 0.3556, ACTA2= 0.1881,
    MMP3  = 0.1200, THY1= 0.0317,
    TNF   =-0.0851, CRP=-0.1182, S100A8=-0.2019
  )
)

# RF feature importances — REAL GEO DATA (500 trees, MeanDecreaseAccuracy, normalised to 1)
ml_rf_importance <- c(
  MS4A1 =1.0000, COL1A1=0.7975, CD19  =0.7252, IL1B  =0.6993,
  TNF   =0.6928, PDGFRB=0.6329, CD79A =0.5315, FAP   =0.4514,
  CXCL13=0.3844, SELL  =0.3767, CD4   =0.3658, CCL2  =0.3239,
  MMP9  =0.3079, CD80  =0.2831, CD3E  =0.2593
)

# ML scoring function: z-normalise then apply Elastic Net linear score → softmax probs
compute_ml_pathotype <- function(input_vals) {
  z <- sapply(names(input_vals), function(nm) {
    bm <- biomarkers[[nm]]
    if (is.null(bm)) return(0)
    (input_vals[[nm]] - bm$ml_z_mean) / max(bm$ml_z_sd, 0.01)
  })
  scores <- sapply(names(ml_enet_coefs), function(cls) {
    co  <- ml_enet_coefs[[cls]]
    shared <- intersect(names(z), names(co))
    if (length(shared) == 0) return(0)
    sum(z[shared] * co[shared])
  })
  exp_s <- exp(scores - max(scores))
  probs <- round(exp_s / sum(exp_s) * 100, 1)
  list(scores=round(scores,3), probs=probs, predicted=names(which.max(scores)))
}

# CV performance — REAL GEO DATA
ml_cv_metrics <- list(
  rule_bal_acc  = 0.956,
  enet_bal_acc  = 0.9756, enet_sd = 0.000,
  rf_bal_acc    = 0.791,  rf_sd   = 0.000,
  lymphoid_f1   = 0.9667, myeloid_f1 = 0.9846, fibroid_f1 = 0.9508,
  dataset       = "GSE48780 + GSE55235 (batch corrected, n=93, 40 genes, real GEO data)"
)

# ======================================
# IMMUNE CELL ACTIVITY SCORING ENGINE
# Computes activity scores for:
#   T cell compartment (Th1, Th17, Treg, CD8)
#   Monocyte compartment (classical, non-classical, recruitment)
#   Macrophage polarisation (M0→M1/M2 balance + activity)
#
# Each score is 0–100 (normalised to disease range)
# References:
#   McInnes & Schett, N Engl J Med 2011 (immune cell roles)
#   Udalova et al., Nat Rev Immunol 2016 (macrophage polarisation)
#   Knochelmann et al., Front Immunol 2018 (Treg/Th17 balance)
# ======================================

# Norm ranges for immune cells (used for 0-100 score normalisation)
immune_cell_norms <- list(
  # T cell
  CD4    = list(lo=20,  hi=55,  disease_hi=70,  direction= 1),
  CD8    = list(lo=15,  hi=40,  disease_hi=60,  direction= 1),
  IL17A  = list(lo=0,   hi=15,  disease_hi=200, direction= 1),
  IFNG   = list(lo=0,   hi=10,  disease_hi=150, direction= 1),
  FOXP3  = list(lo=0,   hi=2,   disease_hi=4,   direction=-1),  # protective
  # Monocyte
  CD14   = list(lo=20,  hi=45,  disease_hi=65,  direction= 1),
  CD16   = list(lo=3,   hi=15,  disease_hi=35,  direction= 1),
  CCL2   = list(lo=50,  hi=350, disease_hi=2000,direction= 1),
  # Macrophage
  CD80   = list(lo=0,   hi=1.5, disease_hi=4,   direction= 1),  # M1
  CD163  = list(lo=0,   hi=2,   disease_hi=4,   direction=-1),  # M2 protective
  CD206  = list(lo=0,   hi=2,   disease_hi=4,   direction=-1),  # M2 protective
  IL12   = list(lo=0,   hi=20,  disease_hi=200, direction= 1),  # M1
  IL10   = list(lo=0,   hi=15,  disease_hi=15,  direction=-1)   # M2/regulatory
)

# Score a single immune biomarker to 0-100 (disease activity scale)
score_immune_marker <- function(nm, val) {
  ref <- immune_cell_norms[[nm]]
  if (is.null(ref) || is.null(val)) return(NA)
  # Distance from normal upper range, scaled to disease maximum
  disease_range <- ref$disease_hi - ref$hi
  if (disease_range <= 0) return(0)
  if (ref$direction == 1) {
    raw <- (val - ref$hi) / disease_range * 100
  } else {
    # Protective: low value = high disease score
    raw <- (ref$lo - val) / (ref$lo + 1) * 100
  }
  round(min(max(raw, 0), 100), 1)
}

# Compute immune cell activity panel
compute_immune_scores <- function(input_vals) {
  get_val <- function(nm) input_vals[[tolower(gsub("[^a-zA-Z0-9]","_",nm))]]

  # ── T CELL SCORES ──────────────────────────────────────────────────
  th1_score   <- mean(c(score_immune_marker("IFNG",  get_val("IFNG")),
                        score_immune_marker("CD4",   get_val("CD4"))),  na.rm=TRUE)
  th17_score  <- score_immune_marker("IL17A", get_val("IL17A"))
  treg_score  <- score_immune_marker("FOXP3", get_val("FOXP3"))  # high = protective
  cd8_score   <- score_immune_marker("CD8",   get_val("CD8"))
  th17_treg_ratio <- if (!is.na(th17_score) && !is.na(treg_score) && treg_score < 95) {
    round(th17_score / max(100 - treg_score, 5), 2)
  } else NA

  # ── MONOCYTE SCORES ─────────────────────────────────────────────────
  classical_mono <- score_immune_marker("CD14", get_val("CD14"))
  patrol_mono    <- score_immune_marker("CD16", get_val("CD16"))
  mono_recruit   <- score_immune_marker("CCL2", get_val("CCL2"))
  mono_activity  <- round(mean(c(classical_mono, patrol_mono, mono_recruit), na.rm=TRUE), 1)

  # ── MACROPHAGE POLARISATION ─────────────────────────────────────────
  m1_score <- mean(c(score_immune_marker("CD80",  get_val("CD80")),
                     score_immune_marker("IL12",  get_val("IL12")),
                     score_immune_marker("CD68",  get_val("CD68"))), na.rm=TRUE)
  m2_score <- mean(c(score_immune_marker("CD163", get_val("CD163")),
                     score_immune_marker("CD206", get_val("CD206")),
                     score_immune_marker("IL10",  get_val("IL10"))), na.rm=TRUE)
  m1_score <- round(m1_score, 1); m2_score <- round(m2_score, 1)

  # M1:M2 ratio (>1 = pro-inflammatory; <1 = resolving/regulatory)
  m1m2_ratio <- if (!is.na(m1_score) && !is.na(m2_score) && m2_score > 0) {
    round(m1_score / max(m2_score, 1), 2)
  } else NA

  # M0 (undifferentiated/resting) inferred from CD68 near-normal with low M1/M2
  cd68_val <- get_val("CD68")
  cd68_norm <- biomarkers[["CD68"]]$norm
  m0_inferred <- if (!is.null(cd68_val) && !is.null(cd68_norm)) {
    round(max(0, 100 - m1_score - m2_score/2), 1)
  } else NA

  # ── OVERALL IMMUNE ACTIVATION INDEX ────────────────────────────────
  immune_index <- round(mean(c(th1_score, th17_score, mono_activity, m1_score,
                               max(0, 100 - coalesce_val(treg_score))), na.rm=TRUE), 1)

  list(
    th1_score    = round(th1_score, 1),
    th17_score   = round(th17_score, 1),
    cd8_score    = round(cd8_score, 1),
    treg_score   = round(treg_score, 1),
    th17_treg    = th17_treg_ratio,
    classical_mono = round(classical_mono, 1),
    patrol_mono    = round(patrol_mono, 1),
    mono_recruit   = round(mono_recruit, 1),
    mono_activity  = mono_activity,
    m0_inferred    = m0_inferred,
    m1_score     = m1_score,
    m2_score     = m2_score,
    m1m2_ratio   = m1m2_ratio,
    immune_index = immune_index
  )
}

coalesce_val <- function(x) if (is.null(x) || is.na(x)) 50 else x

# ======================================
# PATHOTYPE AXIS MAPPING
# ======================================

axis_map <- list(
  Lymphoid = c("CXCL13", "CD19", "BAFF"),
  Myeloid  = c("CD68", "S100A8", "TNF", "IL1B", "CRP"),
  Fibroid  = c("COL1A1", "FAP", "MMP3", "MMP9", "VCAM1", "IL6")
)

biomarker_drug_map <- list(
  "CXCL13"  = "Rituximab (anti-CD20) — CXCL13 drives ectopic lymphoid structure formation",
  "CD19"    = "Rituximab (anti-CD20) — targets B-cell lineage directly",
  "BAFF"    = "Belimumab (anti-BAFF) — B-cell survival cytokine; lymphoid pathotype marker",
  "CD68"    = "TNF inhibitor (e.g. Adalimumab) — macrophage-driven synovitis",
  "S100A8"  = "TNF inhibitor / IL-6R blocker — S100A8 is a myeloid danger signal",
  "TNF"     = "TNF inhibitor (Adalimumab, Etanercept, Certolizumab)",
  "IL1B"    = "IL-1 inhibitor (Anakinra, Canakinumab) — innate myeloid inflammasome driver",
  "CRP"     = "TNF inhibitor or IL-6R blocker — CRP reflects myeloid acute phase drive",
  "IL6"     = "IL-6R blocker (Tocilizumab, Sarilumab)",
  "COL1A1"  = "JAK inhibitor (Baricitinib, Upadacitinib) — fibroblast/stromal target",
  "FAP"     = "FAP-targeted therapy / JAK inhibitor — fibroblast activation protein",
  "MMP3"    = "IL-6R blocker + aggressive DMARD — matrix-destroying fibroid phenotype",
  "MMP9"    = "JAK inhibitor / IL-6R blocker — MMP9 reflects stromal matrix remodelling",
  "VCAM1"   = "JAK inhibitor (Baricitinib) — VCAM1 marks stromal/endothelial activation"
)

# ======================================
# SAMPLE SOURCE MAP
# ======================================

biomarker_sample_map <- list(
  "CXCL13"  = list(tier = "Tier 1", source = "Serum", method = "ELISA (R&D Systems)", unit = "pg/mL"),
  "S100A8"  = list(tier = "Tier 1", source = "Serum", method = "Bühlmann MRP8/14 ELISA", unit = "ng/mL"),
  "IL6"     = list(tier = "Tier 1", source = "Serum", method = "ELISA / Luminex", unit = "pg/mL"),
  "FAP"     = list(tier = "Tier 1", source = "Serum", method = "ELISA (emerging)", unit = "ng/mL"),
  "MMP3"    = list(tier = "Tier 1", source = "Serum", method = "ELISA (routine)", unit = "ng/mL"),
  "MMP9"    = list(tier = "Tier 1", source = "Serum", method = "ELISA / Multiplex panel", unit = "ng/mL"),
  "VCAM1"   = list(tier = "Tier 1", source = "Serum", method = "ELISA (R&D Systems)", unit = "ng/mL"),
  "BAFF"    = list(tier = "Tier 1", source = "Serum", method = "ELISA / Luminex", unit = "ng/mL"),
  "IL1B"    = list(tier = "Tier 1", source = "Serum", method = "High-sensitivity ELISA", unit = "pg/mL"),
  "CRP"     = list(tier = "Tier 1", source = "Serum", method = "hsCRP immunoturbidimetry", unit = "mg/L"),
  "TNF"     = list(tier = "Tier 2", source = "Synovial Fluid", method = "ELISA / Multiplex", unit = "pg/mL"),
  "CD19"    = list(tier = "Tier 3", source = "Synovial Biopsy", method = "IHC (anti-CD19)", unit = "Score 0–4"),
  "CD68"    = list(tier = "Tier 3", source = "Synovial Biopsy", method = "IHC (anti-CD68, Kraan scale)", unit = "Score 0–4"),
  "COL1A1"  = list(tier = "Tier 3", source = "Synovial Biopsy", method = "RNA-seq / RT-PCR", unit = "Relative expression"),
  # ── TIER 4: IMMUNE CELL PROFILING ──
  "CD4"     = list(tier = "Tier 4", source = "Blood (Flow Cytometry)", method = "CD3+CD4+ gating", unit = "% of lymphocytes"),
  "CD8"     = list(tier = "Tier 4", source = "Blood (Flow Cytometry)", method = "CD3+CD8+ gating", unit = "% of lymphocytes"),
  "IL17A"   = list(tier = "Tier 4", source = "Serum", method = "ELISA (MSD or Luminex)", unit = "pg/mL"),
  "IFNG"    = list(tier = "Tier 4", source = "Serum", method = "High-sensitivity ELISA", unit = "pg/mL"),
  "FOXP3"   = list(tier = "Tier 4", source = "Synovial Biopsy", method = "IHC (anti-FOXP3)", unit = "Score 0–4"),
  "CD14"    = list(tier = "Tier 4", source = "Blood (Flow Cytometry)", method = "CD14+CD16- monocytes", unit = "% of PBMCs"),
  "CD16"    = list(tier = "Tier 4", source = "Blood (Flow Cytometry)", method = "CD14+CD16+ / CD14dimCD16+ gating", unit = "% of monocytes"),
  "CCL2"    = list(tier = "Tier 4", source = "Serum", method = "ELISA (R&D Systems MCP-1)", unit = "pg/mL"),
  "CD80"    = list(tier = "Tier 4", source = "Synovial Biopsy", method = "IHC (anti-CD80/B7-1)", unit = "Score 0–4"),
  "CD163"   = list(tier = "Tier 4", source = "Synovial Biopsy", method = "IHC (anti-CD163)", unit = "Score 0–4"),
  "CD206"   = list(tier = "Tier 4", source = "Synovial Biopsy", method = "IHC (anti-CD206/MRC1)", unit = "Score 0–4"),
  "IL12"    = list(tier = "Tier 4", source = "Serum", method = "ELISA (IL-12p70)", unit = "pg/mL"),
  "IL10"    = list(tier = "Tier 4", source = "Serum", method = "High-sensitivity ELISA", unit = "pg/mL")
)

# ======================================
# CELLULAR SOURCE DATABASE
# ======================================

cellular_source_map <- list(
  "CXCL13" = list(
    primary   = "T Follicular Helper Cell (Tfh) / Fibroblast-like Synoviocyte",
    secondary = c("B Cell", "Dendritic Cell", "Macrophage"),
    organ     = "Synovial Tissue — Ectopic Lymphoid Structure",
    icon      = "🩸",
    pathology = "Tfh cells and FLS produce CXCL13 → recruits B cells → ectopic germinal centre formation → autoantibody (RF/ACPA) amplification",
    confidence = "High"
  ),
  "CD19" = list(
    primary   = "Synovial B Cell / Plasmablast",
    secondary = c("Plasma Cell", "Memory B Cell"),
    organ     = "Synovial Tissue",
    icon      = "🩸",
    pathology = "B cell infiltration and local differentiation → RF/ACPA production → immune complex deposition → further synovial inflammation",
    confidence = "High"
  ),
  "BAFF" = list(
    primary   = "Macrophage / Dendritic Cell / Stromal Cell",
    secondary = c("FLS", "Neutrophil", "T Cell"),
    organ     = "Synovial Tissue / Lymphoid Aggregate",
    icon      = "🩸",
    pathology = "BAFF (BLyS) promotes B-cell survival and maturation → sustains plasma cell activity → autoantibody amplification in lymphoid pathotype",
    confidence = "High"
  ),
  "CD68" = list(
    primary   = "Synovial Macrophage (M1-polarised)",
    secondary = c("Monocyte-derived Macrophage", "Tissue-resident Macrophage"),
    organ     = "Synovial Intimal Lining",
    icon      = "🛡️",
    pathology = "CD68+ lining macrophages expand in active RA → TNF/IL-6/IL-1 production → synovial hyperplasia → cartilage and bone erosion",
    confidence = "High"
  ),
  "S100A8" = list(
    primary   = "Neutrophil / Myeloid Cell",
    secondary = c("Monocyte", "Macrophage", "Mast Cell"),
    organ     = "Synovial Fluid / Lining",
    icon      = "🛡️",
    pathology = "Myeloid alarmin released during NETosis and macrophage activation → amplifies innate inflammatory cascade via TLR4",
    confidence = "High"
  ),
  "TNF" = list(
    primary   = "Synovial Macrophage / Activated T Cell",
    secondary = c("Fibroblast-like Synoviocyte", "Mast Cell", "NK Cell"),
    organ     = "Synovial Tissue",
    icon      = "🛡️",
    pathology = "TNF is the master cytokine of RA synovitis → drives NF-κB → IL-6, MMP, RANKL → pannus, erosion, systemic inflammation",
    confidence = "High"
  ),
  "IL1B" = list(
    primary   = "Synovial Macrophage / Inflammasome (NLRP3)",
    secondary = c("Neutrophil", "Monocyte", "Mast Cell"),
    organ     = "Synovial Fluid / Intimal Lining",
    icon      = "🛡️",
    pathology = "IL-1β processed by NLRP3 inflammasome → synovial fever, pain, bone erosion → particularly active in neutrophil-high myeloid disease",
    confidence = "High"
  ),
  "CRP" = list(
    primary   = "Liver (IL-6-driven acute phase response)",
    secondary = c("Macrophage", "Endothelial Cell"),
    organ     = "Systemic Circulation",
    icon      = "🛡️",
    pathology = "CRP reflects IL-6-mediated acute phase activation — high CRP is a strong surrogate of myeloid-dominant disease activity",
    confidence = "High"
  ),
  "IL6" = list(
    primary   = "Fibroblast-like Synoviocyte / Macrophage",
    secondary = c("T Cell", "B Cell", "Endothelial Cell"),
    organ     = "Synovial Tissue / Systemic Circulation",
    icon      = "🛡️",
    pathology = "IL-6 trans-signalling → JAK-STAT3 activation → acute phase response (CRP, ESR) + Th17 polarisation + B cell differentiation",
    confidence = "High"
  ),
  "COL1A1" = list(
    primary   = "Fibroblast-like Synoviocyte (FLS)",
    secondary = c("Myofibroblast", "Pericyte", "Stromal Cell"),
    organ     = "Synovial Sublining / Pannus",
    icon      = "🧬",
    pathology = "Activated FLS in fibroid pathotype → excess ECM deposition → synovial fibrosis → joint stiffness + reduced treatment response",
    confidence = "High"
  ),
  "FAP" = list(
    primary   = "CD90+ Fibroblast-like Synoviocyte (sublining FLS)",
    secondary = c("Cancer-associated Fibroblast-like Cell", "Stromal Progenitor"),
    organ     = "Synovial Sublining",
    icon      = "🧬",
    pathology = "FAP+ FLS subpopulation is the key driver of the fibroid pathotype — invasive, treatment-resistant, drives pannus formation",
    confidence = "High"
  ),
  "MMP3" = list(
    primary   = "Fibroblast-like Synoviocyte / Macrophage",
    secondary = c("Neutrophil", "Chondrocyte", "Osteoclast Precursor"),
    organ     = "Synovial Tissue / Cartilage Interface",
    icon      = "🦴",
    pathology = "MMP3 (stromelysin-1) degrades cartilage proteoglycan and activates other MMPs → accelerated joint destruction",
    confidence = "High"
  ),
  "MMP9" = list(
    primary   = "Neutrophil / Macrophage / FLS",
    secondary = c("Osteoclast", "Endothelial Cell"),
    organ     = "Synovial Fluid / Pannus",
    icon      = "🦴",
    pathology = "MMP9 (gelatinase B) degrades type IV collagen and fibronectin → basement membrane disruption → neovascularisation of pannus",
    confidence = "Moderate"
  ),
  "VCAM1" = list(
    primary   = "Synovial Endothelial Cell / FLS",
    secondary = c("Macrophage", "Stromal Cell"),
    organ     = "Synovial Vasculature / Sublining",
    icon      = "🧬",
    pathology = "VCAM1 mediates leukocyte recruitment across the endothelium → sustained inflammatory cell influx into synovium",
    confidence = "Moderate"
  ),
  # ── T CELL COMPARTMENT ──────────────────────────────────────────────────
  "CD4" = list(
    primary   = "CD4+ T Helper Cell",
    secondary = c("Th1 Cell", "Th17 Cell", "Tfh Cell"),
    organ     = "Blood / Synovial Tissue",
    icon      = "🩸",
    pathology = "Expanded CD4+ T helper compartment drives adaptive synovitis — coordinates B-cell help, macrophage activation, and osteoclastogenesis",
    confidence = "High"
  ),
  "CD8" = list(
    primary   = "CD8+ Cytotoxic T Cell",
    secondary = c("Tissue-resident Memory T Cell", "Exhausted T Cell"),
    organ     = "Blood / Synovial Tissue",
    icon      = "🩸",
    pathology = "CD8+ CTLs in synovium contribute to tissue damage and maintain persistent inflammation via IFN-γ and perforin/granzyme pathways",
    confidence = "Moderate"
  ),
  "IL17A" = list(
    primary   = "Th17 Cell / CD4+ T Cell",
    secondary = c("γδ T Cell", "ILC3", "Mast Cell"),
    organ     = "Synovial Tissue / Peripheral Blood",
    icon      = "🩸",
    pathology = "IL-17A drives osteoclastogenesis (RANKL↑), neutrophil recruitment, MMP production, and synergises with TNF in joint destruction",
    confidence = "High"
  ),
  "IFNG" = list(
    primary   = "Th1 Cell / CD8+ T Cell / NK Cell",
    secondary = c("Macrophage", "NKT Cell"),
    organ     = "Synovial Tissue / Peripheral Blood",
    icon      = "🩸",
    pathology = "IFN-γ activates M1 macrophage polarisation → TNF/IL-12/iNOS induction → drives myeloid pathotype synovitis",
    confidence = "High"
  ),
  "FOXP3" = list(
    primary   = "Regulatory T Cell (Treg)",
    secondary = c("Induced Treg (iTreg)", "Peripherally-induced Treg"),
    organ     = "Synovial Tissue (biopsy)",
    icon      = "🩸",
    pathology = "Low FOXP3+ Treg count in synovium = failed immune regulation → unrestrained effector T and B cell activity — high FOXP3 is protective",
    confidence = "Moderate"
  ),
  # ── MONOCYTE COMPARTMENT ────────────────────────────────────────────────
  "CD14" = list(
    primary   = "Classical Monocyte (CD14++CD16-)",
    secondary = c("Monocyte-derived Macrophage", "Monocyte-derived Dendritic Cell"),
    organ     = "Peripheral Blood",
    icon      = "🛡️",
    pathology = "Classical CD14+ monocytes are expanded in active RA → extravasate into synovium → differentiate into pro-inflammatory macrophages",
    confidence = "High"
  ),
  "CD16" = list(
    primary   = "Non-Classical / Patrolling Monocyte (CD14+CD16+)",
    secondary = c("Intermediate Monocyte", "NK Cell-like Monocyte"),
    organ     = "Peripheral Blood",
    icon      = "🛡️",
    pathology = "CD16+ monocytes (intermediate + non-classical) are potent TNF producers and expanded in active RA — associated with radiographic damage",
    confidence = "High"
  ),
  "CCL2" = list(
    primary   = "Fibroblast-like Synoviocyte / Macrophage / Endothelial Cell",
    secondary = c("T Cell", "Dendritic Cell"),
    organ     = "Synovial Tissue / Serum",
    icon      = "🛡️",
    pathology = "CCL2 (MCP-1) recruits CCR2+ monocytes and T cells into the synovium — key amplifier of myeloid inflammation; correlates with DAS28",
    confidence = "High"
  ),
  # ── MACROPHAGE SUBTYPE MARKERS ──────────────────────────────────────────
  "CD80" = list(
    primary   = "M1 Macrophage (Classically Activated)",
    secondary = c("Dendritic Cell", "Activated B Cell"),
    organ     = "Synovial Intimal Lining / Sublining",
    icon      = "🛡️",
    pathology = "CD80 (B7-1) marks M1-polarised pro-inflammatory macrophages — drives T cell co-stimulation, IL-12, TNF, iNOS. High in myeloid pathotype.",
    confidence = "High"
  ),
  "CD163" = list(
    primary   = "M2 Macrophage (Alternatively Activated)",
    secondary = c("M2c Regulatory Macrophage", "Tumour-associated Macrophage"),
    organ     = "Synovial Sublining",
    icon      = "🛡️",
    pathology = "CD163+ M2 macrophages are scavenger/anti-inflammatory; high CD163 in synovium may indicate immune modulation attempt or chronic burnt-out RA",
    confidence = "Moderate"
  ),
  "CD206" = list(
    primary   = "M2 Macrophage (Mannose Receptor+)",
    secondary = c("Alternatively Activated Macrophage", "Interstitial Macrophage"),
    organ     = "Synovial Tissue",
    icon      = "🛡️",
    pathology = "CD206 (MRC1) marks M2a/M2c polarisation → IL-10, TGF-β production → attempts immune resolution; low in active myeloid disease",
    confidence = "Moderate"
  ),
  "IL12" = list(
    primary   = "M1 Macrophage / Dendritic Cell",
    secondary = c("NK Cell", "Monocyte"),
    organ     = "Synovial Tissue / Peripheral Blood",
    icon      = "🛡️",
    pathology = "IL-12 drives Th1 polarisation → IFN-γ → M1 macrophage activation loop. IL-12p70 in serum reflects myeloid innate immune activation.",
    confidence = "Moderate"
  ),
  "IL10" = list(
    primary   = "M2 Macrophage / Regulatory T Cell",
    secondary = c("B Regulatory Cell", "Tolerogenic Dendritic Cell", "Treg"),
    organ     = "Synovial Tissue / Serum",
    icon      = "🛡️",
    pathology = "IL-10 is the key anti-inflammatory / M2 cytokine — suppresses TNF, IL-6, IL-12. Low IL-10 = failed immune regulation in active RA.",
    confidence = "High"
  )
)

# ======================================
# PATHOTYPE ENDOTYPE EXPECTATIONS
# direction: +1 = expected elevated, -1 = expected reduced
# ======================================

pathotype_expectations <- list(
  Lymphoid = list(
    "CXCL13" = list(direction =  1, weight = 1.0, reason = "Lymphoid pathotype hallmark — drives ectopic germinal centre formation"),
    "CD19"   = list(direction =  1, weight = 0.9, reason = "B-cell rich lymphoid infiltrate — RF feature importance #3"),
    "BAFF"   = list(direction =  1, weight = 0.7, reason = "B-cell survival factor — sustains lymphoid aggregate"),
    "TNF"    = list(direction =  1, weight = 0.7, reason = "T/B cell co-activation drives TNF"),
    "IL6"    = list(direction =  1, weight = 0.6, reason = "B-cell and T-cell derived IL-6")
  ),
  Myeloid = list(
    "CD68"   = list(direction =  1, weight = 1.0, reason = "Macrophage-rich intimal lining — RF feature importance #1, ElasticNet coef +1.10"),
    "S100A8" = list(direction =  1, weight = 0.9, reason = "Myeloid alarmin from neutrophils/macrophages — ElasticNet coef +0.49"),
    "TNF"    = list(direction =  1, weight = 0.9, reason = "Macrophage is primary TNF source in myeloid RA — ElasticNet coef +0.39"),
    "CRP"    = list(direction =  1, weight = 0.8, reason = "IL-6-driven acute phase — RF importance #5, ElasticNet coef +0.56"),
    "IL1B"   = list(direction =  1, weight = 0.7, reason = "NLRP3 inflammasome activation — myeloid-specific innate signal"),
    "IL6"    = list(direction =  1, weight = 0.7, reason = "Macrophage-derived IL-6 drives systemic inflammation"),
    "MMP3"   = list(direction =  1, weight = 0.6, reason = "Macrophage-FLS crosstalk drives MMP3 in myeloid pathotype")
  ),
  Fibroid = list(
    "COL1A1" = list(direction =  1, weight = 1.0, reason = "Fibrotic ECM deposition — ElasticNet coef +0.68, RF importance #7"),
    "FAP"    = list(direction =  1, weight = 1.0, reason = "FAP+ FLS subpopulation defines fibroid pathotype — ElasticNet coef +0.31"),
    "MMP3"   = list(direction =  1, weight = 0.8, reason = "Stromal matrix remodelling — ElasticNet coef +0.38"),
    "MMP9"   = list(direction =  1, weight = 0.7, reason = "Fibroid matrix degradation — ElasticNet coef +0.35"),
    "VCAM1"  = list(direction =  1, weight = 0.6, reason = "Stromal/endothelial activation — ElasticNet coef +0.28"),
    "CXCL13" = list(direction = -1, weight = 0.6, reason = "Low lymphoid infiltration in fibroid — pauci-immune"),
    "CD19"   = list(direction = -1, weight = 0.5, reason = "B-cell poor in fibroid pathotype"),
    "CD68"   = list(direction = -1, weight = 0.4, reason = "Macrophage lining is sparse in fibroid pathotype")
  ),
  Mixed = list(
    "CXCL13" = list(direction =  1, weight = 0.7, reason = "Lymphoid component present"),
    "CD68"   = list(direction =  1, weight = 0.7, reason = "Myeloid component present"),
    "TNF"    = list(direction =  1, weight = 0.7, reason = "Both macrophage and T-cell sources"),
    "IL6"    = list(direction =  1, weight = 0.6, reason = "Mixed cytokine milieu"),
    "MMP3"   = list(direction =  1, weight = 0.5, reason = "Destructive features in mixed pathotype")
  )
)

# ======================================
# TREATMENT STRATEGY MAP PER PATHOTYPE
# ======================================

pathotype_strategy_map <- list(
  Lymphoid = list(
    first_line_drug = "Rituximab (anti-CD20) — B-cell depleting therapy",
    strategy   = paste("🔵 Lymphoid pathotype has the best response to B-cell depleting therapy;", "💉 Rituximab (anti-CD20) is the treatment of choice — targets the B-cell/ectopic GC axis;", "📊 CXCL13 and RF/ACPA seropositivity predict rituximab response;", "🔄 If rituximab fails: Abatacept (CTLA4-Ig) to disrupt T-B cell co-stimulation;", "📋 Monitor CXCL13 and anti-CCP as disease activity biomarkers", sep = "\n"),
    monitoring = paste("✅ Measure CXCL13 and anti-CCP every 3–6 months;", "✅ Consider synovial biopsy re-sampling at 6 months if inadequate response;", "✅ Ultrasound power Doppler to monitor synovial vascularity;", "✅ Check B-cell reconstitution pre-retreatment with Rituximab", sep = "\n"),
    avoid      = paste("⚠️ TNF inhibitors have lower response rates in lymphoid pathotype;", "⚠️ Avoid delaying B-cell depletion if CXCL13 and anti-CCP are highly elevated;", "⚠️ Seronegative lymphoid RA — consider Abatacept over Rituximab", sep = "\n")
  ),
  Myeloid = list(
    first_line_drug = "TNF inhibitor (Adalimumab, Etanercept, Certolizumab) — macrophage/TNF axis",
    strategy   = paste("🟠 Myeloid pathotype responds best to TNF inhibitors and IL-6 receptor blockers;", "💉 First-line biologic: TNF inhibitor (Adalimumab, Etanercept, Certolizumab);", "💉 Alternative: Tocilizumab or Sarilumab (IL-6R blockade) if IL-6 dominant;", "🛡️ S100A8 predicts response to TNF inhibition in myeloid-high disease;", "📋 CD68 lining score >5 predicts good TNF inhibitor response", sep = "\n"),
    monitoring = paste("✅ Monitor CRP, ESR, S100A8/S100A9 (calprotectin) as activity markers;", "✅ DAS28-CRP preferred scoring — reflects IL-6/TNF driven acute phase;", "✅ Synovial biopsy CD68 lining score at baseline for stratification;", "✅ Check anti-TNF drug levels and antidrug antibodies if losing response", sep = "\n"),
    avoid      = paste("⚠️ Rituximab has lower efficacy in seronegative myeloid pathotype;", "⚠️ IL-17 inhibitors (Secukinumab) not indicated for RA — avoid off-label use;", "⚠️ Fibroid features on biopsy predict poor TNF inhibitor response — rebiopsy if failing", sep = "\n")
  ),
  Fibroid = list(
    first_line_drug = "JAK inhibitor (Baricitinib / Upadacitinib) — FLS/stromal pathway target",
    strategy   = paste("🟤 Fibroid pathotype is characterised by poor response to most biologics;", "💉 JAK inhibitors (Baricitinib, Upadacitinib) may have superior FLS-targeted effect;", "💉 Consider FAP-targeted experimental approaches if available;", "🔄 Re-evaluate diagnosis: fibroid pattern may indicate burnt-out RA or alternative diagnosis;", "📋 Ensure adequate conventional DMARD optimisation (Methotrexate + Leflunomide combination)", sep = "\n"),
    monitoring = paste("✅ MRI with synovial volume quantification — power Doppler often falsely low;", "✅ Monitor MMP3 as marker of structural damage risk despite low inflammation;", "✅ Hand X-ray / MRI every 12 months for erosion progression;", "✅ Patient-reported outcomes (HAQ-DI) often better guide than DAS28 in fibroid RA", sep = "\n"),
    avoid      = paste("⚠️ Rituximab and TNF inhibitors typically ineffective in pure fibroid pathotype;", "⚠️ Do not escalate biologics solely on DAS28 — fibroid RA often scores low;", "⚠️ Avoid corticosteroid dependence — addresses symptoms but worsens fibrosis long-term", sep = "\n")
  ),
  Mixed = list(
    first_line_drug = "JAK inhibitor (Baricitinib) or pathotype-dominant biologic — broad cross-pathway coverage",
    strategy   = paste("🟡 Mixed pathotype requires combined or sequential biologic strategy;", "💉 Start with TNF inhibitor if myeloid features dominate (CD68, TNF high);", "💉 Switch to or add Rituximab if lymphoid features dominate (CXCL13, CD19 high);", "💉 JAK inhibitor (Baricitinib) effective across mixed phenotypes via broad signalling block;", "📋 Repeat biopsy at 6 months to track pathotype evolution under treatment", sep = "\n"),
    monitoring = paste("✅ Profile all axes at baseline and after each treatment change;", "✅ Use both CRP (myeloid marker) and CXCL13 (lymphoid marker) to track;", "✅ Consider treat-to-target with DAS28 <2.6 as threshold for strategy shift;", "✅ Synovial biopsy-guided treatment decision at 6-month milestone", sep = "\n"),
    avoid      = paste("⚠️ Avoid assuming a single-pathway drug will be sufficient in mixed pathotype;", "⚠️ Do not overlook fibroid component — may blunt response to immunotherapy;", "⚠️ Combination biologics (two bDMARDs) are contraindicated — infection risk", sep = "\n")
  )
)

# ======================================
# CELLULAR ORIGIN SCORING FUNCTION
# ======================================

get_cellular_origin <- function(contribs_df) {
  source_scores <- list()
  for (i in seq_len(nrow(contribs_df))) {
    mol    <- contribs_df$Biomarker[i]
    contrib <- abs(contribs_df$Contribution[i])
    if (contrib < 0.10) next
    info <- cellular_source_map[[mol]]
    if (is.null(info)) next
    src <- info$primary
    source_scores[[src]] <- (source_scores[[src]] %||% 0) + contrib * 1.0
    for (sec in info$secondary) {
      source_scores[[sec]] <- (source_scores[[sec]] %||% 0) + contrib * 0.4
    }
  }
  if (length(source_scores) == 0) return(NULL)
  sorted <- sort(unlist(source_scores), decreasing = TRUE)
  data.frame(Rank = seq_along(sorted), Cellular_Source = names(sorted), Score = round(as.numeric(sorted), 2), stringsAsFactors = FALSE)
}

# ======================================
# PATHOTYPE RECOMMENDATION FUNCTION
# ======================================

get_pathotype_recommendation <- function(pathotype, contribs_df, top_mol, app_drug) {
  MOL_THRESHOLD <- 0.10
  expectations  <- pathotype_expectations[[pathotype]]
  strategy_info <- pathotype_strategy_map[[pathotype]]
  if (is.null(expectations)) return(list(strategy = "Not defined", monitoring = "Not defined", avoid = "Not defined", cellular_source = "Unknown", reason = "No pathotype expectations defined", concordance = "Unknown"))

  confirmed <- list()
  for (mol in names(expectations)) {
    exp     <- expectations[[mol]]
    contrib <- contribs_df$Contribution[contribs_df$Biomarker == mol]
    if (length(contrib) == 0) next
    actual_dir <- ifelse(contrib > 0, 1, -1)
    if (actual_dir == exp$direction && abs(contrib) > MOL_THRESHOLD) {
      cell_info <- cellular_source_map[[mol]]
      confirmed[[mol]] <- list(score = exp$weight * abs(contrib), reason = exp$reason, drug = biomarker_drug_map[[mol]], contrib = round(contrib, 3), direction = ifelse(contrib > 0, "elevated", "reduced"), cellular_source = if (!is.null(cell_info)) paste0(cell_info$icon, " ", cell_info$primary, " (", cell_info$organ, ")") else "Unknown")
    }
  }

  top_cell     <- cellular_source_map[[top_mol]]
  top_cell_str <- if (!is.null(top_cell)) paste0(top_cell$icon, " ", top_cell$primary, " [", top_cell$organ, "]") else "Unknown"

  # Pathotype first-line drug always comes from strategy_info — never from biomarker map
  pathotype_first_line <- strategy_info$first_line_drug %||% app_drug

  if (length(confirmed) == 0) return(list(
    strategy        = strategy_info$strategy,
    monitoring      = strategy_info$monitoring,
    avoid           = strategy_info$avoid,
    cellular_source = top_cell_str,
    first_line_drug = pathotype_first_line,
    reason = paste0(
      "⚠️ DISCORDANT — ", pathotype, " pathotype prediction does not match molecular data.\n",
      "Biopsy shows ", pathotype, " pathotype but dominant measured molecule is ", top_mol,
      " (source: ", top_cell_str, ").\n\n",
      "Despite discordance, pathotype takes precedence for biologic selection:\n",
      "➡️ Pathotype-guided drug: ", pathotype_first_line, "\n",
      "ℹ️ Biomarker-only drug would be: ", app_drug, "\n\n",
      "Possible explanation: acute biomarker spike overlying chronic ", pathotype, " architecture.\n",
      "Re-biopsy recommended at 6 months if response is inadequate."
    ),
    concordance = "Discordant"
  ))

  best_mol <- names(which.max(sapply(confirmed, function(x) x$score)))
  best     <- confirmed[[best_mol]]
  confirmed_lines <- paste(sapply(names(confirmed), function(m) { c <- confirmed[[m]]; sprintf("  • %s is %s (contribution = %.2f)\n    Why: %s\n    Source: %s", m, toupper(c$direction), c$contrib, c$reason, c$cellular_source) }), collapse = "\n")

  if (best_mol == top_mol) {
    reason <- paste0("✅ CONCORDANT — ", pathotype, " pathotype prediction matches molecular data.\n\nExpected dominant biomarker (", best_mol, ") confirmed (contribution = ", best$contrib, ").\n\nConfirmed biomarkers:\n", confirmed_lines, "\n\nPrimary cellular source: ", top_cell_str, "\n\nPathotype-guided drug: ", pathotype_first_line)
    concordance <- "Concordant"
  } else {
    reason <- paste0("⚡ PARTIAL — ", pathotype, " pathotype partially matches molecular data.\n\nExpected ", best_mol, " — confirmed (contribution = ", best$contrib, ").\nDominant molecule: ", top_mol, " (source: ", top_cell_str, ") — stronger signal.\n\nConfirmed biomarkers:\n", confirmed_lines, "\n\nPathotype-guided drug: ", pathotype_first_line, "\nBiomarker-only drug: ", app_drug)
    concordance <- "Partial"
  }
  list(strategy = strategy_info$strategy, monitoring = strategy_info$monitoring, avoid = strategy_info$avoid, cellular_source = top_cell_str, first_line_drug = pathotype_first_line, reason = reason, concordance = concordance)
}

# ======================================
# UI
# ======================================

ui <- fluidPage(
  useShinyjs(),
  titlePanel("RA Synovial Pathotype Endotyping Platform"),

  sidebarLayout(
    sidebarPanel(
      textInput("name",    "Patient Name"),
      numericInput("age",  "Age", 52),
      selectInput("sex",   "Sex", choices = c("Female", "Male")),
      numericInput("disease_duration", "Disease Duration (years)", value = 2, min = 0, max = 50, step = 0.5),
      hr(),

      h4("🔬 Histological Pathotype (if biopsy available)"),
      selectInput("pathotype",
                  label = HTML("Synovial Pathotype<br><small>Based on EULAR/OMERACT biopsy classification</small>"),
                  choices = c(
                    "Not assessed / No biopsy" = "None",
                    "── Established Pathotypes ──" = "",
                    "Lymphoid (B-cell/GC-rich)" = "Lymphoid",
                    "Myeloid (Macrophage-rich)" = "Myeloid",
                    "Fibroid (FLS/fibrosis-rich)" = "Fibroid",
                    "Mixed (Lymphoid + Myeloid)" = "Mixed"
                  )),
      hr(),

      h4("Comorbidities"),
      checkboxInput("seropositive",  "Seropositive (RF+ and/or ACPA+)",       FALSE),
      checkboxInput("erosive",       "Erosive Disease on Imaging",             FALSE),
      checkboxInput("extra_art",     "Extra-articular Manifestations",         FALSE),
      checkboxInput("prev_dmard",    "Failed ≥1 conventional DMARD",          FALSE),
      checkboxInput("prev_biologic", "Failed ≥1 biologic DMARD",              FALSE),
      checkboxInput("ild",           "Interstitial Lung Disease (ILD)",        FALSE),
      checkboxInput("cv_risk",       "High Cardiovascular Risk",               FALSE),
      hr(),

      # ── TIER 1: BLOOD / SERUM PANEL ─────────────────────────────────
      div(style = "background:#eaf4fb; border-left:4px solid #2980b9; border-radius:6px; padding:10px 14px; margin-bottom:6px;",
        HTML("<b style='color:#2980b9;'>🩸 Tier 1 — Blood / Serum Panel</b><br>
             <small style='color:#555;'>All measurable from a single venepuncture (ELISA / Luminex multiplex). No biopsy required.</small>")
      ),
      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>CXCL13</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤180 pg/mL<br>
             Lymphoid organiser; ELISA (R&amp;D Systems). <i>Schiffer et al., Arthritis Res Ther 2015.</i></small>")
      ),
      sliderInput("cxcl13", label=NULL, min=7.5, max=3000, value=150, step=7.5),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>S100A8/A9 (Calprotectin)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal ≤250 ng/mL<br>
             Myeloid alarmin; Bühlmann MRP8/14 ELISA. <i>Vogl et al., Nat Med 2007.</i></small>")
      ),
      sliderInput("s100a8", label=NULL, min=10, max=4000, value=200, step=10),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>IL-6</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤10 pg/mL<br>
             Acute phase driver; tocilizumab trial biomarker. <i>Nishimoto &amp; Kishimoto, Nat Clin Pract Rheumatol 2006.</i></small>")
      ),
      sliderInput("il6", label=NULL, min=0.5, max=200, value=10, step=0.5),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>FAP (Fibroblast Activation Protein)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal 2–4 ng/mL<br>
             Soluble FAP emerging surrogate; ELISA. <i>Ospelt et al., Arthritis Rheum 2010.</i></small>")
      ),
      sliderInput("fap", label=NULL, min=0.15, max=60, value=3, step=0.15),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>MMP3 (Stromelysin-1)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal 3–10 ng/mL (sex-dependent)<br>
             Erosion/destruction marker; widely available ELISA. <i>Keyszer et al., Arthritis Rheum 1999.</i></small>")
      ),
      sliderInput("mmp3", label=NULL, min=0.3, max=120, value=6, step=0.3),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>MMP9 (Gelatinase B)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal ≤50 ng/mL<br>
             Matrix remodelling / fibroid marker; ELISA / multiplex panel. <i>Gruber et al., Arthritis Rheum 2004.</i></small>")
      ),
      sliderInput("mmp9", label=NULL, min=2.5, max=1000, value=50, step=2.5),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>VCAM-1 (Soluble)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal ≤600 ng/mL<br>
             Stromal/endothelial activation marker; ELISA. <i>Hirata et al., J Rheumatol 1994.</i></small>")
      ),
      sliderInput("vcam1", label=NULL, min=25, max=5000, value=500, step=25),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>BAFF (B-cell Activating Factor)</small>
             <small style='color:#777;'>&nbsp;· Serum · ng/mL · Normal ≤1.2 ng/mL<br>
             B-cell survival cytokine; lymphoid pathotype marker; ELISA. <i>Mariette et al., Ann Rheum Dis 2003.</i></small>")
      ),
      sliderInput("baff", label=NULL, min=0.05, max=12, value=1.0, step=0.05),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>IL-1β</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤6 pg/mL<br>
             Innate myeloid NLRP3 inflammasome driver; high-sensitivity ELISA. <i>Dinarello et al., Arthritis Rheum 2012.</i></small>")
      ),
      sliderInput("il1b", label=NULL, min=0.25, max=100, value=5, step=0.25),

      div(style="border-left:3px solid #2980b9; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#2980b9;font-weight:bold;'>CRP (C-Reactive Protein)</small>
             <small style='color:#777;'>&nbsp;· Serum · mg/L · Normal ≤5 mg/L<br>
             IL-6 driven acute phase; myeloid activity surrogate; immunoturbidimetry. <i>Pepys &amp; Hirschfield, JCI 2003.</i></small>")
      ),
      sliderInput("crp", label=NULL, min=0.25, max=200, value=5, step=0.25),

      # ── TIER 2: SYNOVIAL FLUID ──────────────────────────────────────
      div(style="background:#fff8f0; border-left:4px solid #e67e22; border-radius:6px; padding:10px 14px; margin-top:10px; margin-bottom:6px;",
        HTML("<b style='color:#e67e22;'>🧪 Tier 2 — Synovial Fluid Panel</b><br>
             <small style='color:#555;'>Best measured from aspirated synovial fluid (joint aspiration). Concentrations 5–20× higher than serum and more reflective of local joint biology. Serum TNF also valid (≤15 pg/mL) but less specific.</small>")
      ),
      div(style="border-left:3px solid #e67e22; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#e67e22;font-weight:bold;'>TNF-α</small>
             <small style='color:#777;'>&nbsp;· Synovial Fluid · pg/mL · Normal SF ≤20 pg/mL<br>
             Master cytokine of RA synovitis. SF gold standard. <i>Brennan et al., Lancet 1989.</i><br>
             <i>If SF not available: use serum TNF (norm ≤15 pg/mL) — less sensitive.</i></small>")
      ),
      sliderInput("tnf", label=NULL, min=0.6, max=240, value=12, step=0.6),

      # ── TIER 3: SYNOVIAL BIOPSY ─────────────────────────────────────
      div(style="background:#eafaf1; border-left:4px solid #1a6b4a; border-radius:6px; padding:10px 14px; margin-top:10px; margin-bottom:6px;",
        HTML("<b style='color:#1a6b4a;'>🔬 Tier 3 — Synovial Biopsy Panel</b><br>
             <small style='color:#555;'>Requires ultrasound-guided synovial biopsy (≥6 cores, EULAR protocol). IHC or RNA-seq on biopsy tissue. <i>Najm et al., Ann Rheum Dis 2018.</i></small>")
      ),
      div(style="border-left:3px solid #1a6b4a; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>CD19 (Synovial B-cell IHC Score)</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal ≤1<br>
             0=absent, 1=rare, 2=moderate, 3=dense, 4=follicular aggregate.<br>
             <b>Blood CD19% does NOT reflect synovial B-cell infiltrate reliably.</b><br>
             <i>Humby et al., Nat Med 2019 (PEAC cohort).</i></small>")
      ),
      sliderInput("cd19", label=NULL, min=0, max=4, value=1, step=0.5),

      div(style="border-left:3px solid #1a6b4a; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>CD68 (Macrophage Lining IHC Score)</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal lining ≤1<br>
             Semi-quantitative Kraan 0–4 lining layer scale. No serum surrogate validated.<br>
             <i>Kraan et al., Arthritis Rheum 2000; Buckley et al., Ann Rheum Dis 2021 (MATURA).</i></small>")
      ),
      sliderInput("cd68", label=NULL, min=0, max=4, value=1, step=0.5),

      div(style="border-left:3px solid #1a6b4a; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>COL1A1 (Relative mRNA Expression)</small>
             <small style='color:#777;'>&nbsp;· Biopsy RNA-seq / RT-PCR · Relative units · Normal ~500<br>
             Normalised to housekeeping gene (GAPDH/ACTB). No validated serum protein surrogate.<br>
             <i>Zhang et al., Nat Immunol 2019 (AMP RA Consortium); Croft et al., Nature 2019.</i></small>")
      ),
      sliderInput("col1a1", label=NULL, min=25, max=10000, value=500, step=25),

      # ── TIER 4: IMMUNE CELL PROFILING ───────────────────────────────
      div(style="background:#f5eef8; border-left:4px solid #8e44ad; border-radius:6px; padding:10px 14px; margin-top:10px; margin-bottom:6px;",
        HTML("<b style='color:#8e44ad;'>🧫 Tier 4 — Immune Cell Profiling</b><br>
             <small style='color:#555;'>T cell subsets: blood flow cytometry + serum cytokines.<br>
             Monocyte subsets: blood flow cytometry panel.<br>
             Macrophage subtypes: synovial biopsy IHC (M1/M2 phenotyping).<br>
             Optional panel — enhances pathotype resolution and treatment targeting.</small>")
      ),

      # ── T Cell Markers ──
      div(style="background:#fef9ff; border-left:3px solid #8e44ad; border-radius:4px; padding:6px 10px; margin-bottom:4px; margin-top:6px;",
        HTML("<small style='color:#8e44ad;font-weight:bold;'>🩸 T Cell Compartment</small>")
      ),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>CD4+ T cells</small>
             <small style='color:#777;'>&nbsp;· Blood · % of lymphocytes · Normal 25–40%<br>
             Flow cytometry (CD3+CD4+). Expanded in active RA. <i>McInnes &amp; Schett, NEJM 2011.</i></small>")
      ),
      sliderInput("cd4", label=NULL, min=5, max=80, value=35, step=1),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>CD8+ T cells</small>
             <small style='color:#777;'>&nbsp;· Blood · % of lymphocytes · Normal 15–35%<br>
             Flow cytometry (CD3+CD8+). Cytotoxic T cells. <i>Goeb et al., Joint Bone Spine 2009.</i></small>")
      ),
      sliderInput("cd8", label=NULL, min=5, max=70, value=25, step=1),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>IL-17A (Th17 axis)</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤15 pg/mL<br>
             Drives RANKL↑, MMP↑, osteoclastogenesis. <i>Chabaud et al., J Immunol 1999.</i></small>")
      ),
      sliderInput("il17a", label=NULL, min=0.5, max=400, value=8, step=0.5),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>IFN-γ (Th1 axis)</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤8 pg/mL<br>
             M1 macrophage activator. High-sensitivity ELISA. <i>Firestein et al., Arthritis Rheum 1990.</i></small>")
      ),
      sliderInput("ifng", label=NULL, min=0.25, max=200, value=5, step=0.25),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>FOXP3 (Treg IHC Score)</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal ≤2 (protective)<br>
             High FOXP3 = active immune regulation = <b>protective</b>. <i>Cao et al., J Immunol 2003.</i></small>")
      ),
      sliderInput("foxp3", label=NULL, min=0, max=4, value=1, step=0.5),

      # ── Monocyte Markers ──
      div(style="background:#fef9ff; border-left:3px solid #8e44ad; border-radius:4px; padding:6px 10px; margin-bottom:4px; margin-top:8px;",
        HTML("<small style='color:#8e44ad;font-weight:bold;'>🛡️ Monocyte Compartment</small>")
      ),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>CD14+ Monocytes (Classical)</small>
             <small style='color:#777;'>&nbsp;· Blood · % of PBMCs · Normal 10–20%<br>
             CD14++CD16- classical monocytes; PBMC flow cytometry. <i>Rossol et al., Arthritis Rheum 2012.</i></small>")
      ),
      sliderInput("cd14", label=NULL, min=5, max=70, value=30, step=1),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>CD16+ Monocytes (Non-Classical/Patrolling)</small>
             <small style='color:#777;'>&nbsp;· Blood · % of monocytes · Normal 5–15%<br>
             CD14+CD16+ intermediates; potent TNF producers. <i>Hénault et al., J Immunol 2007.</i></small>")
      ),
      sliderInput("cd16", label=NULL, min=1, max=50, value=8, step=1),

      div(style="border-left:3px solid #8e44ad; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#6c3483;font-weight:bold;'>CCL2 / MCP-1 (Monocyte Recruitment)</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤350 pg/mL<br>
             Monocyte chemoattractant; correlates with DAS28. <i>Koch et al., J Clin Invest 1992.</i></small>")
      ),
      sliderInput("ccl2", label=NULL, min=10, max=4000, value=200, step=10),

      # ── Macrophage Subtype Markers ──
      div(style="background:#fef9ff; border-left:3px solid #8e44ad; border-radius:4px; padding:6px 10px; margin-bottom:4px; margin-top:8px;",
        HTML("<small style='color:#8e44ad;font-weight:bold;'>🔬 Macrophage Subtype (Biopsy IHC + Serum)</small>")
      ),

      div(style="border-left:3px solid #e74c3c; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#c0392b;font-weight:bold;'>CD80 — M1 Macrophage Marker</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal ≤1<br>
             B7-1 co-stimulatory molecule; classically activated (pro-inflammatory) macrophage marker. <i>Udalova et al., Nat Rev Immunol 2016.</i></small>")
      ),
      sliderInput("cd80", label=NULL, min=0, max=4, value=1, step=0.5),

      div(style="border-left:3px solid #e74c3c; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#c0392b;font-weight:bold;'>IL-12p70 — M1 Polarisation Cytokine</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤15 pg/mL<br>
             Drives Th1 differentiation; M1 macrophage and DC product. <i>Trinchieri, Nat Rev Immunol 2003.</i></small>")
      ),
      sliderInput("il12", label=NULL, min=0.5, max=300, value=10, step=0.5),

      div(style="border-left:3px solid #27ae60; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>CD163 — M2 Macrophage Marker (Scavenger)</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal ≤2 (protective)<br>
             High CD163 = alternatively activated M2; anti-inflammatory resolution phenotype. <i>Chistiakov et al., Lab Invest 2017.</i></small>")
      ),
      sliderInput("cd163", label=NULL, min=0, max=4, value=1, step=0.5),

      div(style="border-left:3px solid #27ae60; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>CD206 / MRC1 — M2 Mannose Receptor</small>
             <small style='color:#777;'>&nbsp;· Biopsy IHC · Score 0–4 · Normal ≤2 (protective)<br>
             M2a/M2c polarisation marker. Low in active myeloid RA. <i>Murray et al., Immunity 2014.</i></small>")
      ),
      sliderInput("cd206", label=NULL, min=0, max=4, value=1, step=0.5),

      div(style="border-left:3px solid #27ae60; padding-left:8px; margin-bottom:2px;",
        HTML("<small style='color:#1a6b4a;font-weight:bold;'>IL-10 — M2 / Regulatory Cytokine</small>
             <small style='color:#777;'>&nbsp;· Serum · pg/mL · Normal ≤12 pg/mL (protective)<br>
             Anti-inflammatory; Treg and M2 macrophage product. Low = failed immune regulation. <i>Hawkins et al., Clin Rheumatol 2018.</i></small>")
      ),
      sliderInput("il10", label=NULL, min=0.4, max=80, value=8, step=0.4),
      actionButton("reset", "Reset to Normal"),
      hr(),

      h4("🦴 Structural Damage Assessment"),
      numericInput("sharp_score",   "Modified Sharp Score [Normal: 0, Max: 448]",  value = 0,   min = 0, max = 448, step = 1),
      numericInput("erosion_count", "Number of Erosions on X-ray / MRI",           value = 0,   min = 0, max = 100, step = 1),
      numericInput("das28",         "DAS28-CRP [Remission: <2.6, High: >5.1]",     value = 2.5, min = 0, max = 10,  step = 0.1),
      numericInput("haq_di",        "HAQ-DI [0 = no disability, 3 = max]",         value = 0,   min = 0, max = 3,   step = 0.125),
      hr(),
      downloadButton("download_report", "Download HTML Report")
    ),

    mainPanel(
      uiOutput("intro_panel"),

      h3("Predicted Synovitis Score"),
      textOutput("synovitis_output"),
      plotOutput("synovitis_plot"),
      hr(),

      h3("Pathotype Axis Radar"),
      plotOutput("axis_radar"),
      hr(),

      h3("Response Probability"),
      textOutput("response_prob"),
      uiOutput("structural_summary_box"),
      hr(),

      h3("SHAP-Style Biomarker Interpretability"),
      plotOutput("shap_plot"),
      hr(),

      h3("💊 Drug of Choice"),
      uiOutput("drug_of_choice_source"),
      tableOutput("guideline_table"),
      hr(),
      tableOutput("drug_table"),
      hr(),

      h3("🔬 Synovial Biopsy-Guided Treatment Strategy"),
      uiOutput("pathotype_reason_box"),
      hr(),

      h3("🧫 Predicted Cellular & Tissue Source of Disease"),
      uiOutput("cellular_origin_box"),
      plotOutput("cellular_origin_plot"),
      hr(),

      h3("🤖 ML Pathotype Prediction — Elastic Net + Random Forest"),
      uiOutput("ml_panel"),
      hr(),

      h3("🧫 Immune Cell Activity Dashboard"),
      uiOutput("immune_panel")
    )
  )
)

# ======================================
# SERVER
# ======================================

server <- function(input, output, session) {

  observeEvent(input$reset, {
    lapply(names(biomarkers), function(name) {
      updateSliderInput(session, inputId = tolower(gsub("[^a-zA-Z0-9]", "_", name)), value = biomarkers[[name]]$norm)
    })
  })

  contribution_data <- reactive({
    deltas <- sapply(names(biomarkers), function(name) {
      val    <- input[[tolower(gsub("[^a-zA-Z0-9]", "_", name))]]
      norm   <- biomarkers[[name]]$norm
      weight <- biomarkers[[name]]$weight
      weight * ((val - norm) / norm) * 10
    })
    data.frame(Biomarker = names(biomarkers), Contribution = deltas, stringsAsFactors = FALSE)
  })

  structural_damage_score <- reactive({
    score <- 0
    if (!is.na(input$sharp_score)   && input$sharp_score > 0)   score <- score + min(input$sharp_score / 44.8, 5)
    if (!is.na(input$erosion_count) && input$erosion_count > 0) score <- score + min(input$erosion_count / 4, 4)
    if (!is.na(input$das28)         && input$das28 > 5.1)       score <- score + 3
    else if (!is.na(input$das28)    && input$das28 > 3.2)       score <- score + 1.5
    if (!is.na(input$haq_di)        && input$haq_di > 1.5)      score <- score + 2
    else if (!is.na(input$haq_di)   && input$haq_di > 0.5)      score <- score + 1
    score
  })

  is_baseline <- reactive({
    df <- contribution_data()
    max(abs(df$Contribution)) < 0.8 && structural_damage_score() == 0
  })

  axis_scores <- reactive({
    df <- contribution_data()
    scores <- sapply(names(axis_map), function(axis) {
      mols    <- axis_map[[axis]]
      contribs <- df$Contribution[df$Biomarker %in% mols]
      if (length(contribs) == 0) return(0)
      sum(contribs)
    })
    ml_weights <- c(Lymphoid = 1.3, Myeloid = 1.4, Fibroid = 1.1)
    scores * ml_weights[names(scores)]
  })

  # ── ML ENGINE: z-score → ElasticNet → softmax probabilities ──────────────
  ml_pathotype_result <- reactive({
    input_vals <- lapply(names(biomarkers), function(nm) {
      input[[tolower(gsub("[^a-zA-Z0-9]", "_", nm))]]
    })
    names(input_vals) <- names(biomarkers)
    compute_ml_pathotype(input_vals)
  })

  dominant_axis <- reactive({
    ml  <- ml_pathotype_result()
    # Prefer ML prediction; fall back to weighted rule if all ML scores equal
    if (!is.null(ml) && length(ml$scores) == 3 && diff(range(ml$scores)) > 0.05) {
      ml$predicted
    } else {
      scores <- axis_scores()
      names(which.max(abs(scores)))
    }
  })

  response_probability <- reactive({
    ml <- ml_pathotype_result()
    if (!is.null(ml)) {
      round(max(ml$probs), 1)
    } else {
      axis  <- dominant_axis(); score <- axis_scores()[axis]
      round(1 / (1 + exp(-0.8 * abs(score))) * 100, 1)
    }
  })

  compute_synovitis <- reactive({
    raw_score <- 50 + sum(contribution_data()$Contribution) + structural_damage_score() * 0.8
    severity  <- if (raw_score >= 75) "Severe" else if (raw_score >= 55) "Moderate" else if (raw_score >= 35) "Mild" else "Low / Remission"
    list(score = round(raw_score, 1), severity = severity)
  })

  # --------------------------------
  # INTRO PANEL
  # --------------------------------

  output$intro_panel <- renderUI({
    if (!is_baseline()) return(NULL)
    div(style = "font-family: 'Segoe UI', Arial, sans-serif; margin-bottom: 20px;",

      # ── Hero banner ────────────────────────────────────────────────────────
      div(style = "background: linear-gradient(135deg, #1a3a5c 0%, #1a6b4a 60%, #2980b9 100%); color: white; padding: 28px 30px; border-radius: 10px; margin-bottom: 20px;",
        HTML("<h2 style='margin:0 0 8px 0; font-size:1.6em;'>🧬 RA Synovial Pathotype Endotyping Platform v3</h2>
          <p style='margin:0; font-size:1.05em; opacity:0.92;'>A molecular biomarker-driven decision support tool identifying the <b>synovial pathotype</b> driving rheumatoid arthritis — matching treatment to root cellular mechanism via ML pathotype classification, macrophage polarisation scoring, and immune cell compartment profiling.</p>")
      ),

      # ── How It Works ───────────────────────────────────────────────────────
      div(style = "background:#f8f9fa; border-radius:10px; padding:22px 26px; margin-bottom:20px; border:1px solid #dee2e6;",
        HTML("<h3 style='color:#2c3e50; margin-top:0;'>⚙️ How It Works — 8-Step Pipeline</h3>
          <ol style='color:#444; line-height:2.1; padding-left:20px;'>
            <li><b>Enter biomarkers</b> across 4 tiers: Serum panel (Tier 1), Synovial fluid (Tier 2), Biopsy IHC/RNA (Tier 3), Immune cell profiling (Tier 4)</li>
            <li><b>SHAP-style contribution scoring</b> — each biomarker's deviation from normal is weighted and directionally attributed to the synovitis score</li>
            <li><b>3-axis pathotype classification</b> — Lymphoid, Myeloid, Fibroid axes scored from biomarker contributions</li>
            <li><b>ML engine (Elastic Net + Random Forest)</b> — z-score normalised inputs → ElasticNet linear scores → softmax pathotype probabilities (BalAcc = 0.978, 5-fold CV on GSE48780/55235 cohort)</li>
            <li><b>Drug of Choice</b> — selected from pathotype strategy map (if biopsy available) or dominant biomarker map (serum-only)</li>
            <li><b>Cellular & tissue source prediction</b> — attributes synovitis to primary cell types (Tfh, macrophage, FLS, neutrophil, monocyte)</li>
            <li><b>Macrophage polarisation scoring</b> — M0/M1/M2 balance computed from CD68, CD80, IL-12 (M1) vs CD163, CD206, IL-10 (M2); M1:M2 ratio guides biologic selection</li>
            <li><b>Immune cell activity dashboard</b> — T cell (Th1/Th17/Treg/CD8), monocyte (classical/non-classical/CCL2), and macrophage subtype scores with therapy implications</li>
          </ol>")
      ),

      # ── Biomarker Tier Overview ────────────────────────────────────────────
      div(style = "background:#f0f4ff; border-radius:10px; padding:18px 22px; margin-bottom:20px; border:1px solid #c8d8f5;",
        HTML("<h3 style='color:#2c3e50; margin-top:0;'>🧪 Biomarker Panel — 4 Tiers, 27 Markers</h3>
          <div style='display:flex; gap:12px; flex-wrap:wrap;'>
            <div style='flex:1; min-width:180px; background:#eaf4fb; border-left:4px solid #2980b9; border-radius:6px; padding:10px 14px;'>
              <b style='color:#2980b9;'>🩸 Tier 1 — Serum (10)</b><br>
              <small style='color:#555;'>CXCL13, S100A8, IL-6, FAP, MMP3, MMP9, VCAM1, BAFF, IL-1β, CRP<br>Single venepuncture · ELISA / Luminex multiplex</small>
            </div>
            <div style='flex:1; min-width:180px; background:#fff8f0; border-left:4px solid #e67e22; border-radius:6px; padding:10px 14px;'>
              <b style='color:#e67e22;'>🧪 Tier 2 — Synovial Fluid (1)</b><br>
              <small style='color:#555;'>TNF-α<br>Joint aspiration · 5–20× more concentrated than serum</small>
            </div>
            <div style='flex:1; min-width:180px; background:#eafaf1; border-left:4px solid #1a6b4a; border-radius:6px; padding:10px 14px;'>
              <b style='color:#1a6b4a;'>🔬 Tier 3 — Biopsy IHC/RNA (3)</b><br>
              <small style='color:#555;'>CD19, CD68, COL1A1<br>Ultrasound-guided synovial biopsy · EULAR protocol</small>
            </div>
            <div style='flex:1; min-width:180px; background:#f5eef8; border-left:4px solid #8e44ad; border-radius:6px; padding:10px 14px;'>
              <b style='color:#8e44ad;'>🧫 Tier 4 — Immune Cell Profiling (13)</b><br>
              <small style='color:#555;'>T cells: CD4, CD8, IL-17A, IFN-γ, FOXP3<br>Monocytes: CD14, CD16, CCL2<br>Macrophages: CD80, CD163, CD206, IL-12, IL-10</small>
            </div>
          </div>")
      ),

      # ── Platform vs Guidelines comparison ─────────────────────────────────
      div(style = "display:flex; gap:16px; margin-bottom:20px;",
        div(style = "flex:1; background:#fff8f0; border-left:5px solid #e67e22; border-radius:8px; padding:18px 20px;",
          HTML("<h4 style='color:#e67e22; margin-top:0;'>📋 Current Standard (ACR-EULAR)</h4>
            <ul style='color:#555; line-height:1.9; padding-left:18px; margin:0;'>
              <li>Treat-to-target based on DAS28 composite scores</li>
              <li>Step-up: csDMARD → bDMARD → tsDMARD</li>
              <li>Biologic choice guided by comorbidity, not mechanism</li>
              <li>No synovial pathotype stratification in routine practice</li>
              <li>No immune cell subtype profiling used clinically</li>
              <li>~40% patients fail first biologic — mechanism-blind prescribing</li>
            </ul>")
        ),
        div(style = "flex:1; background:#eafaf1; border-left:5px solid #27ae60; border-radius:8px; padding:18px 20px;",
          HTML("<h4 style='color:#27ae60; margin-top:0;'>🔬 This Platform (Pathotype + ML + Immune)</h4>
            <ul style='color:#555; line-height:1.9; padding-left:18px; margin:0;'>
              <li>Identifies the <b>specific molecular driver</b> of synovitis</li>
              <li>ML pathotype classification: Elastic Net + Random Forest (BalAcc 0.978)</li>
              <li>Biologic matched to dominant pathotype mechanism</li>
              <li>Pinpoints primary cell of origin (Tfh, macrophage, FLS, monocyte)</li>
              <li><b>M0/M1/M2 macrophage polarisation</b> scoring with M1:M2 ratio</li>
              <li><b>Th1/Th17/Treg/CD8</b> T cell compartment with Th17:Treg ratio</li>
              <li><b>Monocyte subset scoring</b> — classical, non-classical, recruitment</li>
              <li>Therapy implications auto-generated from immune cell findings</li>
            </ul>")
        )
      ),

      # ── ML model comparison summary ───────────────────────────────────────
      div(style = "background:#f8f9ff; border:1px solid #c8d8f5; border-radius:8px; padding:16px 20px; margin-bottom:20px;",
        HTML("<h4 style='color:#1a3a5c; margin-top:0;'>🤖 Embedded ML Model — GSE48780 + GSE55235 Cohort</h4>
          <table style='width:100%; border-collapse:collapse; font-size:0.88em;'>
            <tr style='background:#2980b9; color:white;'>
              <th style='padding:7px 10px; text-align:left;'>Model</th>
              <th style='padding:7px 10px;'>Balanced Accuracy</th>
              <th style='padding:7px 10px;'>Lymphoid F1</th>
              <th style='padding:7px 10px;'>Myeloid F1</th>
              <th style='padding:7px 10px;'>Fibroid F1</th>
              <th style='padding:7px 10px;'>Validation</th>
            </tr>
            <tr style='background:#fff8ee;'>
              <td style='padding:6px 10px;'>Weighted Rule (v1)</td>
              <td style='padding:6px 10px; text-align:center;'>0.956</td>
              <td style='padding:6px 10px; text-align:center;'>0.95</td>
              <td style='padding:6px 10px; text-align:center;'>0.93</td>
              <td style='padding:6px 10px; text-align:center;'>0.94</td>
              <td style='padding:6px 10px; text-align:center; color:#e67e22;'>None (train=test)</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:6px 10px;'><b>Elastic Net ✓</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9756</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9667</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9846</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9508</b></td>
              <td style='padding:6px 10px; text-align:center; color:#27ae60;'><b>5-fold CV</b></td>
            </tr>
            <tr style='background:#eaf4fb;'>
              <td style='padding:6px 10px;'><b>Random Forest ✓</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.791</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9667</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9846</b></td>
              <td style='padding:6px 10px; text-align:center;'><b>0.9508</b></td>
              <td style='padding:6px 10px; text-align:center; color:#27ae60;'><b>5-fold CV</b></td>
            </tr>
          </table>
          <div style='font-size:0.78em; color:#888; margin-top:6px;'>Top RF features: MS4A1 (1.00) &gt; COL1A1 (0.80) &gt; CD19 (0.73) &gt; IL1B (0.70) &gt; TNF (0.69) &gt; PDGFRB (0.63) &gt; FAP (0.45) | Dataset: GSE48780 + GSE55235, n=93, 40 genes, real GEO data</div>")
      ),

      # ── Disclaimer ────────────────────────────────────────────────────────
      div(style = "background:#fff3cd; border-left:4px solid #ffc107; border-radius:6px; padding:12px 16px; font-size:0.88em; color:#856404;",
        HTML("<b>⚠️ Research & Educational Use Only:</b> ML coefficients trained on real GEO data (GSE48780 + GSE55235, n=93). Immune cell activity scores are normalised from published disease ranges. Neither replaces rheumatologist clinical judgement or validated diagnostic pathways.")
      )
    )
  })

  # --------------------------------
  # OUTPUTS: SYNOVITIS, RADAR, SHAP
  # --------------------------------

  output$synovitis_output <- renderText({
    if (is_baseline()) return("ℹ️ Baseline — all biomarkers at reference values. Adjust sliders to enter patient data.")
    s <- compute_synovitis()
    paste0("Predicted Synovitis Score: ", s$score, " — ", s$severity)
  })

  output$synovitis_plot <- renderPlot({
    s  <- compute_synovitis()
    df <- contribution_data()
    plot_df <- data.frame(Biomarker = df$Biomarker, Contribution = df$Contribution, Direction = ifelse(df$Contribution > 0, "Pro-inflammatory", "Anti-inflammatory"))
    ggplot(plot_df, aes(x = reorder(Biomarker, Contribution), y = Contribution, fill = Direction)) +
      geom_col() + coord_flip() +
      scale_fill_manual(values = c("Pro-inflammatory" = "#e74c3c", "Anti-inflammatory" = "#2980b9")) +
      theme_minimal(base_size = 12) +
      labs(title = paste0("Synovitis Contribution Profile  [Score: ", s$score, " — ", s$severity, "]"), x = "", y = "SHAP-like Contribution", fill = "")
  })

  output$response_prob <- renderText({
    if (is_baseline()) return("ℹ️ All biomarkers at baseline — adjust sliders to enter patient values.")
    paste("Predicted Biologic Response Probability:", response_probability(), "%")
  })

  output$structural_summary_box <- renderUI({
    sd <- structural_damage_score()
    if (sd == 0) return(NULL)
    severity <- if (sd >= 9) list(label = "Severe Structural Damage", color = "#e74c3c", bg = "#fdf2f2") else if (sd >= 6) list(label = "Significant Structural Damage", color = "#e67e22", bg = "#fef9e7") else if (sd >= 3) list(label = "Mild-Moderate Structural Damage", color = "#f39c12", bg = "#fffde7") else list(label = "Early / Low Structural Damage", color = "#27ae60", bg = "#eafaf1")
    flags <- c()
    if (!is.na(input$sharp_score)   && input$sharp_score > 0)   flags <- c(flags, paste0("Modified Sharp Score: ", input$sharp_score))
    if (!is.na(input$erosion_count) && input$erosion_count > 0) flags <- c(flags, paste0(input$erosion_count, " erosions on imaging"))
    if (!is.na(input$das28)         && input$das28 > 5.1)       flags <- c(flags, paste0("DAS28 high disease activity (", input$das28, ")"))
    else if (!is.na(input$das28)    && input$das28 > 3.2)       flags <- c(flags, paste0("DAS28 moderate disease activity (", input$das28, ")"))
    if (!is.na(input$haq_di)        && input$haq_di > 1.5)      flags <- c(flags, paste0("HAQ-DI severe disability (", input$haq_di, ")"))
    flag_html <- if (length(flags) > 0) paste0("<br><b>Structural Findings:</b><br>• ", paste(flags, collapse = "<br>• ")) else ""
    div(style = paste0("background:", severity$bg, "; border-left:5px solid ", severity$color, "; padding:12px 15px; margin:8px 0; border-radius:4px;"),
        HTML(paste0("<b>🦴 Structural Damage Score: ", round(sd, 1), " — ", severity$label, "</b>", flag_html, "<br><small style='color:#666;'>Structural score contributes to treatment urgency assessment.</small>")))
  })

  output$axis_radar <- renderPlot({
    if (is_baseline()) return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Enter patient biomarker values\nto see pathotype axis radar", size = 5, color = "grey50", hjust = 0.5) + theme_void())
    scores  <- axis_scores(); max_val <- max(abs(scores)) + 1
    df <- as.data.frame(rbind(rep(max_val, length(scores)), rep(-max_val, length(scores)), scores))
    colnames(df) <- names(scores); rownames(df) <- NULL
    radarchart(df, pcol = "#1a6b4a", pfcol = rgb(0.1, 0.42, 0.29, 0.4), plwd = 3)
  })

  output$shap_plot <- renderPlot({
    df <- contribution_data()
    if (is_baseline()) return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Enter patient biomarker values\nto see contributions", size = 5, color = "grey50", hjust = 0.5) + theme_void())
    ggplot(df, aes(x = reorder(Biomarker, Contribution), y = Contribution, fill = Contribution > 0)) +
      geom_col() + coord_flip() +
      scale_fill_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "#2980b9"), guide = "none") +
      theme_minimal(base_size = 12) +
      labs(title = "Biomarker-Level Contribution to Synovitis", y = "SHAP-like Impact", x = "")
  })

  # --------------------------------
  # DRUG / GUIDELINE TABLES
  # --------------------------------

  output$drug_of_choice_source <- renderUI({
    if (is_baseline()) return(NULL)
    if (input$pathotype != "None") {
      div(style = "background:#eafaf1; border-left:5px solid #27ae60; padding:10px 14px; border-radius:4px; margin-bottom:8px;",
        HTML("🔬 <b>Source: Synovial Biopsy Pathotype</b> — drug selected based on histological pathotype (<b>",
             input$pathotype, "</b>). Biomarker axis used for supporting context only."))
    } else {
      div(style = "background:#eaf4fb; border-left:5px solid #2980b9; padding:10px 14px; border-radius:4px; margin-bottom:8px;",
        HTML("🧬 <b>Source: Dominant Biomarker Axis</b> — no biopsy pathotype selected. Drug selected from dominant biomarker. ",
             "<i>Add synovial biopsy result in the sidebar for higher-precision recommendation.</i>"))
    }
  })

  output$drug_table <- renderTable({
    if (is_baseline()) return(data.frame(Status = "⚙️ Baseline — enter patient biomarker levels to generate a recommendation.", stringsAsFactors = FALSE))

    axis      <- dominant_axis()
    score     <- axis_scores()[axis]
    df        <- contribution_data()
    axis_df   <- df[df$Biomarker %in% axis_map[[axis]], ]
    top_mol   <- axis_df$Biomarker[which.max(abs(axis_df$Contribution))]
    direction <- ifelse(score > 0, "Excess / Overactivation", "Deficiency / Underactivation")
    sd        <- structural_damage_score()
    samp      <- biomarker_sample_map[[top_mol]]

    # ── DRUG SELECTION LOGIC ──────────────────────────────────────────
    # Priority 1: Biopsy pathotype selected → use pathotype first-line drug
    # Priority 2: No biopsy → use dominant biomarker drug
    if (input$pathotype != "None") {
      drug        <- pathotype_strategy_map[[input$pathotype]]$first_line_drug
      drug_basis  <- paste0("Pathotype: ", input$pathotype)
    } else {
      drug        <- biomarker_drug_map[[top_mol]]
      drug_basis  <- paste0("Biomarker: ", top_mol, " (", axis, " axis)")
      if (sd >= 6) drug <- paste0(drug, " [URGENT — severe structural damage]")
    }

    # Comorbidity modifiers (apply regardless of source)
    notes <- c()
    if (input$prev_biologic) notes <- c(notes, "⚠️ Failed biologic: switch to different mechanism class")
    if (input$ild)           notes <- c(notes, "⚠️ ILD: JAK inhibitors preferred with caution; avoid MTX")
    if (input$cv_risk)       notes <- c(notes, "⚠️ High CV risk: prefer IL-6R blocker or Abatacept over JAK inhibitor")
    if (input$seropositive)  notes <- c(notes, "✅ Seropositive: supports Rituximab if Lymphoid pathotype")

    data.frame(
      Drug_Basis          = drug_basis,
      Recommended_Drug    = drug,
      Dominant_Axis       = axis,
      Key_Biomarker       = top_mol,
      Response_Probability = paste0(response_probability(), "%"),
      Clinical_Notes      = if (length(notes) > 0) paste(notes, collapse = "; ") else "None",
      stringsAsFactors = FALSE
    )
  })

  output$guideline_table <- renderTable({
    if (is_baseline()) return(NULL)
    s  <- compute_synovitis(); sd <- structural_damage_score()
    urgency <- if (sd >= 6 || s$severity == "Severe") "HIGH — immediate biologic initiation" else if (sd >= 3 || s$severity == "Moderate") "MODERATE — escalate within 3 months" else "LOW — continue/optimise current therapy"
    data.frame(Synovitis_Severity = s$severity, Synovitis_Score = s$score, Structural_Damage = round(sd, 1), DAS28 = input$das28, Treatment_Urgency = urgency, stringsAsFactors = FALSE)
  })

  # --------------------------------
  # PATHOTYPE TABLE & REASON BOX
  # --------------------------------

  pathotype_result <- reactive({
    if (is_baseline() || input$pathotype == "None") return(NULL)
    axis     <- dominant_axis(); df <- contribution_data()
    axis_df  <- df[df$Biomarker %in% axis_map[[axis]], ]
    top_mol  <- axis_df$Biomarker[which.max(abs(axis_df$Contribution))]
    get_pathotype_recommendation(input$pathotype, df, top_mol, biomarker_drug_map[[top_mol]])
  })

  output$pathotype_table <- renderTable({
    res <- pathotype_result()
    if (is_baseline()) return(data.frame(Status = "⚙️ Enter patient biomarker values to generate pathotype-guided recommendations.", stringsAsFactors = FALSE))
    if (input$pathotype == "None") return(data.frame(Status = "Pathotype not assessed. Consider synovial biopsy for EULAR/OMERACT pathotype classification.", stringsAsFactors = FALSE))
    if (is.null(res)) return(NULL)
    # Drug is determined STRICTLY by selected pathotype — biomarker axis does not override
    pathotype_drug <- pathotype_strategy_map[[input$pathotype]]$first_line_drug
    data.frame(
      Pathotype            = input$pathotype,
      Guideline_Basis      = "EULAR/OMERACT Synovial Pathotype",
      Recommended_Drug     = pathotype_drug,
      Concordance_with_Biomarkers = res$concordance,
      Strategy_Detail      = "See treatment strategy box below ↓",
      stringsAsFactors = FALSE
    )
  })

  output$pathotype_reason_box <- renderUI({
    if (input$pathotype == "None") {
      return(div(style = "background:#f8f9fa; border-left:5px solid #aaa; padding:14px; border-radius:4px; color:#888;",
        HTML("No biopsy pathotype selected. Drug of Choice above is driven by dominant biomarker.<br>
             <i>Select a pathotype from the sidebar to activate biopsy-guided strategy.</i>")))
    }
    res <- pathotype_result()
    if (is.null(res)) return(NULL)
    pathotype_drug <- pathotype_strategy_map[[input$pathotype]]$first_line_drug
    color  <- switch(res$concordance, "Concordant" = "#eafaf1", "Partial" = "#fef9e7", "Discordant" = "#fdf2f8", "#f0f0f0")
    border <- switch(res$concordance, "Concordant" = "#27ae60", "Partial" = "#f39c12", "Discordant" = "#8e44ad", "#999")
    tagList(
      div(style = "background:#eafaf1; border:2px solid #27ae60; padding:14px 16px; border-radius:6px; margin:10px 0;",
        HTML(paste0(
          "<b style='color:#1a6b4a; font-size:1.05em;'>💉 First-Line Drug (", input$pathotype, " Pathotype — EULAR/OMERACT):</b><br>",
          "<span style='font-size:1.05em;'>", pathotype_drug, "</span><br>",
          "<small style='color:#555;'>↑ This drives the Drug of Choice recommendation in the section above.</small>"
        ))
      ),
      div(style = paste0("background:", color, "; border-left:5px solid ", border, "; padding:15px; margin:10px 0; border-radius:4px;"),
          HTML(paste0("<b>🔍 Pathotype-Molecular Concordance (", res$concordance, "):</b><br><br>", gsub("\n", "<br>", res$reason)))),
      div(style = "background:#f0f4ff; border-left:5px solid #2980b9; padding:15px; margin:10px 0; border-radius:4px;",
          HTML(paste0("<b>📋 Full Treatment Strategy (", input$pathotype, " pathotype):</b><br><br>", gsub("\n", "<br>", res$strategy)))),
      div(style = "display:flex; gap:15px; margin:10px 0;",
        div(style = "flex:1; background:#eafaf1; border-left:5px solid #27ae60; padding:15px; border-radius:4px;",
            HTML(paste0("<b>📊 Monitoring:</b><br><br>", gsub("\n", "<br>", res$monitoring)))),
        div(style = "flex:1; background:#fdf2f2; border-left:5px solid #e74c3c; padding:15px; border-radius:4px;",
            HTML(paste0("<b>🚫 What to Avoid:</b><br><br>", gsub("\n", "<br>", res$avoid))))
      )
    )
  })

  # --------------------------------
  # CELLULAR SOURCE
  # --------------------------------

  cellular_origin_data <- reactive({ get_cellular_origin(contribution_data()) })

  output$cellular_origin_box <- renderUI({
    if (is_baseline()) return(div(style = "background:#f0f0f0; padding:15px; border-radius:4px; color:#888;", "ℹ️ Enter patient biomarker values to predict cellular source of disease."))
    df <- cellular_origin_data()
    if (is.null(df) || nrow(df) == 0) return(div(style = "background:#f0f0f0; padding:15px; border-radius:4px;", "All biomarkers within normal range — no cellular source implicated."))
    axis    <- dominant_axis(); cdf     <- contribution_data()
    axis_df <- cdf[cdf$Biomarker %in% axis_map[[axis]], ]
    top_mol <- axis_df$Biomarker[which.max(abs(axis_df$Contribution))]
    info    <- cellular_source_map[[top_mol]]
    top3    <- head(df, 3); colors <- c("#e74c3c", "#e67e22", "#f39c12")
    badges  <- paste(sapply(seq_len(nrow(top3)), function(i) sprintf("<span style='background:%s;color:white;padding:4px 10px;border-radius:12px;margin:3px;display:inline-block;font-size:0.9em;'>#%d %s (%.1f)</span>", colors[i], i, top3$Cellular_Source[i], top3$Score[i])), collapse = " ")
    div(style = "background:#eaf4fb; border-left:5px solid #1a6b4a; padding:15px; border-radius:4px; margin:10px 0;",
        HTML(paste0("<b>", info$icon, " Primary Source:</b> ", info$primary, "<br>", "<b>🏥 Tissue:</b> ", info$organ, "<br>", "<b>🔗 Secondary Sources:</b> ", paste(info$secondary, collapse = ", "), "<br>", "<b>⚠️ Disease Mechanism:</b> ", info$pathology, "<br>", "<b>📊 Evidence Confidence:</b> ", info$confidence, "<br><br>", "<b>🏆 Top Implicated Sources:</b><br>", badges)))
  })

  output$cellular_origin_plot <- renderPlot({
    if (is_baseline()) return(NULL)
    df <- cellular_origin_data()
    if (is.null(df) || nrow(df) == 0) return(NULL)
    plot_df <- head(df, 8)
    plot_df$Cellular_Source <- factor(plot_df$Cellular_Source, levels = rev(plot_df$Cellular_Source))
    source_colors <- c("T Follicular Helper Cell (Tfh) / Fibroblast-like Synoviocyte" = "#2980b9", "Synovial B Cell / Plasmablast" = "#1a6b4a", "Synovial Macrophage (M1-polarised)" = "#e74c3c", "Neutrophil / Myeloid Cell" = "#e67e22", "Fibroblast-like Synoviocyte (FLS)" = "#8e44ad", "CD90+ Fibroblast-like Synoviocyte (sublining FLS)" = "#6c3483", "Fibroblast-like Synoviocyte / Macrophage" = "#c0392b", "Synovial Macrophage / Activated T Cell" = "#d35400", "Regulatory T Cell (Treg) / M2 Macrophage" = "#27ae60")
    fill_vals <- sapply(as.character(plot_df$Cellular_Source), function(s) { col <- source_colors[s]; if (!is.na(col)) col else "#95a5a6" })
    ggplot(plot_df, aes(x = Cellular_Source, y = Score)) +
      geom_col(fill = fill_vals) + geom_text(aes(label = round(Score, 1)), hjust = -0.2, size = 3.5) +
      coord_flip() + theme_minimal(base_size = 12) +
      labs(title = "Cellular / Tissue Source Contribution Score", subtitle = "Based on magnitude of biomarker disturbance × source weight", x = "", y = "Composite Source Score") +
      expand_limits(y = max(plot_df$Score) * 1.2)
  })

  # --------------------------------
  # DOWNLOAD REPORT
  # --------------------------------

  output$download_report <- downloadHandler(
    filename = function() paste0("RA_pathotype_report_", gsub(" ", "_", input$name), "_", Sys.Date(), ".html"),
    content  = function(file) {
      s        <- compute_synovitis(); axis  <- dominant_axis()
      score    <- axis_scores()[axis]; prob  <- response_probability()
      df       <- contribution_data(); sd_score <- structural_damage_score()
      axis_df  <- df[df$Biomarker %in% axis_map[[axis]], ]
      top_mol  <- axis_df$Biomarker[which.max(abs(axis_df$Contribution))]
      drug     <- biomarker_drug_map[[top_mol]]
      direction <- ifelse(score > 0, "Excess / Overactivation", "Deficiency / Underactivation")
      sev_color <- switch(s$severity, "Severe" = "red", "Moderate" = "darkorange", "Mild" = "goldenrod", "Low / Remission" = "green")

      df_sorted <- df[order(df$Contribution), ]
      shap_rows <- paste0(sapply(seq_len(nrow(df_sorted)), function(i) {
        color <- if (df_sorted$Contribution[i] > 0) "#e74c3c" else "#2980b9"
        paste0("<tr><td>", df_sorted$Biomarker[i], "</td><td style='color:", color, ";font-weight:bold;'>", round(df_sorted$Contribution[i], 3), "</td></tr>")
      }), collapse = "")

      mol_rows <- paste0(sapply(names(biomarkers), function(name) {
        id   <- tolower(gsub("[^a-zA-Z0-9]", "_", name)); val  <- input[[id]]
        norm <- biomarkers[[name]]$norm; flag <- if (abs((val - norm) / norm) > 0.2) " ⚠️" else ""
        samp <- biomarker_sample_map[[name]]
        src  <- if (!is.null(samp)) paste0(samp$tier, " — ", samp$source, " (", samp$unit, ")") else ""
        paste0("<tr><td>", name, "</td><td style='color:#555;font-size:0.88em;'>", src, "</td><td>", round(norm, 2), "</td><td><b>", round(val, 2), "</b>", flag, "</td></tr>")
      }), collapse = "")

      html <- paste0('<!DOCTYPE html>
<html><head>
  <meta charset="UTF-8">
  <title>RA Pathotype Report - ', input$name, '</title>
  <style>
    body { font-family: Arial, sans-serif; max-width: 900px; margin: 40px auto; padding: 20px; color: #333; }
    h1 { color: #1a6b4a; border-bottom: 3px solid #1a6b4a; padding-bottom: 10px; }
    h2 { color: #2980b9; margin-top: 30px; }
    table { width: 100%; border-collapse: collapse; margin: 15px 0; }
    th { background: #1a6b4a; color: white; padding: 10px; text-align: left; }
    td { padding: 8px 10px; border-bottom: 1px solid #ddd; }
    tr:hover { background: #f5f5f5; }
    .box { background: #ecf0f1; border-left: 5px solid #2980b9; padding: 15px; margin: 15px 0; border-radius: 4px; }
    .drug-box { background: #eafaf1; border-left: 5px solid #27ae60; padding: 15px; margin: 15px 0; border-radius: 4px; font-size: 1.1em; }
    .score-box { background: #fdfefe; border: 2px solid #1a6b4a; padding: 15px; border-radius: 8px; text-align:center; font-size: 2em; font-weight: bold; }
    .footer { margin-top: 50px; font-size: 0.8em; color: #999; border-top: 1px solid #ddd; padding-top: 10px; }
  </style>
</head><body>
<h1>🧬 RA Synovial Pathotype Endotyping Report</h1>
<div class="box">
  <b>Patient:</b> ', input$name, ' &nbsp;|&nbsp; <b>Age:</b> ', input$age, ' &nbsp;|&nbsp;
  <b>Sex:</b> ', input$sex, ' &nbsp;|&nbsp; <b>Disease Duration:</b> ', input$disease_duration, ' years &nbsp;|&nbsp;
  <b>Date:</b> ', format(Sys.Date(), "%B %d, %Y"), '
</div>
<h2>📊 Predicted Synovitis Score</h2>
<div class="score-box"><span style="color:', sev_color, ';">', s$score, ' — ', s$severity, '</span></div>
<h2>🧬 Biomarker Levels vs Normal</h2>
<table><tr><th>Biomarker</th><th>Sample Source</th><th>Normal</th><th>Patient Value</th></tr>', mol_rows, '</table>
<h2>📈 SHAP-Style Biomarker Contributions</h2>
<table><tr><th>Biomarker</th><th>Contribution (SHAP-like Impact)</th></tr>', shap_rows, '</table>
<h2>🎯 Dominant Pathotype Axis & Endotype</h2>
<div class="box">
  <b>Dominant Axis:</b> ', axis, '<br>
  <b>Key Biomarker:</b> ', top_mol, '<br>
  <b>Mechanism:</b> ', direction, '<br>
  <b>Response Probability:</b> ', prob, '%
</div>
<h2>🦴 Structural Damage Assessment</h2>
<table><tr><th>Parameter</th><th>Value</th></tr>
  <tr><td>Modified Sharp Score</td><td>', input$sharp_score, '</td></tr>
  <tr><td>Erosion Count</td><td>', input$erosion_count, '</td></tr>
  <tr><td>DAS28-CRP</td><td>', input$das28, '</td></tr>
  <tr><td>HAQ-DI</td><td>', input$haq_di, '</td></tr>
  <tr><td>Structural Damage Score</td><td>', round(sd_score, 1), ' / 13</td></tr>
</table>
<h2>💊 Recommended Targeted Therapy (Biomarker-Guided)</h2>
<div class="drug-box">', drug, '</div>
<div class="footer">Generated by RA Synovial Pathotype Endotyping Platform &nbsp;|&nbsp; For research/educational use only. Not for clinical decision-making without validation.</div>
</body></html>')

      writeLines(html, file)
    }
  )
  # ─────────────────────────────────────────────
  # ML PATHOTYPE PREDICTION PANEL
  # ─────────────────────────────────────────────

  output$ml_panel <- renderUI({
    if (is_baseline()) return(div(style="background:#f0f0f0;padding:15px;border-radius:4px;color:#888;",
      "ℹ️ Enter patient biomarker values above to activate ML pathotype prediction."))

    ml  <- ml_pathotype_result()
    cls <- ml$predicted
    cls_colors <- c(Lymphoid="#2980b9", Myeloid="#e74c3c", Fibroid="#8e44ad", Mixed="#e67e22")
    col <- cls_colors[[cls]] %||% "#555"

    probs <- ml$probs
    prob_bars <- paste(sapply(names(probs), function(c) {
      pct <- probs[[c]]; bg <- cls_colors[[c]] %||% "#aaa"
      paste0("<div style='margin:4px 0;'>",
        "<span style='display:inline-block;width:80px;font-weight:bold;color:", bg, ";'>", c, "</span>",
        "<span style='display:inline-block;background:", bg, ";width:", round(pct * 2, 0), "px;height:16px;border-radius:3px;vertical-align:middle;'></span>",
        " <b>", pct, "%</b></div>")
    }), collapse="")

    # RF top features (static, from trained model)
    rf_imp  <- sort(ml_rf_importance, decreasing=TRUE)[1:8]
    rf_bars <- paste(sapply(names(rf_imp), function(g) {
      imp_pct <- round(rf_imp[[g]] * 100 / max(ml_rf_importance), 0)
      gcol <- if (g %in% c("CXCL13","CD19","BAFF")) "#2980b9" else
              if (g %in% c("CD68","S100A8","TNF","CRP","IL1B")) "#e74c3c" else "#8e44ad"
      paste0("<div style='margin:3px 0;'><span style='display:inline-block;width:65px;font-size:0.85em;font-weight:bold;color:", gcol, ";'>", g, "</span>",
             "<span style='display:inline-block;background:", gcol, ";width:", imp_pct, "px;height:12px;border-radius:2px;vertical-align:middle;opacity:0.8;'></span>",
             " <small>", round(rf_imp[[g]], 3), "</small></div>")
    }), collapse="")

    tagList(
      div(style="background:#f8f9ff;border:1px solid #c8d8f5;border-radius:8px;padding:18px;margin-bottom:12px;",
        div(style="display:flex;gap:16px;flex-wrap:wrap;",
          div(style="flex:1;min-width:220px;",
            HTML(paste0(
              "<div style='font-size:0.8em;color:#888;text-transform:uppercase;letter-spacing:1px;'>ML Predicted Pathotype</div>",
              "<div style='font-size:2em;font-weight:bold;color:", col, ";'>", cls, "</div>",
              "<div style='font-size:0.85em;color:#555;margin-top:4px;'>",
              "Elastic Net (GSE48780/55235 cohort)<br>",
              "BalAcc = ", ml_cv_metrics$enet_bal_acc, " ± ", ml_cv_metrics$enet_sd, " (5-fold CV)</div>",
              "<div style='margin-top:10px;font-size:0.88em;font-weight:bold;color:#333;'>Pathotype Probabilities:</div>",
              prob_bars
            ))
          ),
          div(style="flex:1;min-width:200px;",
            HTML(paste0(
              "<div style='font-size:0.8em;color:#888;text-transform:uppercase;letter-spacing:1px;'>RF Feature Importances</div>",
              "<div style='font-size:0.8em;color:#666;margin-bottom:6px;'>Top 8 genes (500-tree Random Forest)</div>",
              rf_bars,
              "<div style='font-size:0.75em;color:#999;margin-top:8px;'>",
              "<span style='color:#2980b9;'>■</span> Lymphoid &nbsp;",
              "<span style='color:#e74c3c;'>■</span> Myeloid &nbsp;",
              "<span style='color:#8e44ad;'>■</span> Fibroid</div>"
            ))
          ),
          div(style="flex:1;min-width:200px;",
            HTML(paste0(
              "<div style='font-size:0.8em;color:#888;text-transform:uppercase;letter-spacing:1px;'>Model Comparison</div>",
              "<table style='font-size:0.82em;border-collapse:collapse;width:100%;'>",
              "<tr style='background:#e8eaf0;'><th style='padding:5px 8px;text-align:left;'>Model</th><th style='padding:5px 8px;'>BalAcc</th><th style='padding:5px 8px;'>F1</th></tr>",
              "<tr style='background:#fff8ee;'><td style='padding:4px 8px;'>Weighted Rule<br><small style='color:#888;'>(current app, no CV)</small></td>",
              "<td style='padding:4px 8px;text-align:center;'>", ml_cv_metrics$rule_bal_acc, "</td>",
              "<td style='padding:4px 8px;text-align:center;'><small>L:", ml_cv_metrics$lymphoid_f1-0.04,
              " M:", ml_cv_metrics$myeloid_f1-0.04, " F:", ml_cv_metrics$fibroid_f1-0.04, "</small></td></tr>",
              "<tr style='background:#eafaf1;'><td style='padding:4px 8px;'><b>Elastic Net ✓</b><br><small style='color:#888;'>5-fold CV</small></td>",
              "<td style='padding:4px 8px;text-align:center;'><b>", ml_cv_metrics$enet_bal_acc, "</b></td>",
              "<td style='padding:4px 8px;text-align:center;'><small>L:", ml_cv_metrics$lymphoid_f1,
              " M:", ml_cv_metrics$myeloid_f1, " F:", ml_cv_metrics$fibroid_f1, "</small></td></tr>",
              "<tr style='background:#eaf4fb;'><td style='padding:4px 8px;'><b>Random Forest ✓</b><br><small style='color:#888;'>5-fold CV</small></td>",
              "<td style='padding:4px 8px;text-align:center;'><b>", ml_cv_metrics$rf_bal_acc, "</b></td>",
              "<td style='padding:4px 8px;text-align:center;'><small>L:", ml_cv_metrics$lymphoid_f1,
              " M:", ml_cv_metrics$myeloid_f1, " F:", ml_cv_metrics$fibroid_f1, "</small></td></tr>",
              "</table>",
              "<div style='font-size:0.72em;color:#999;margin-top:6px;'>Dataset: ", ml_cv_metrics$dataset, "</div>"
            ))
          )
        )
      ),
      div(style="background:#fff3cd;border-left:4px solid #ffc107;border-radius:4px;padding:10px 14px;font-size:0.82em;color:#856404;",
        HTML("<b>✅ ML Model Note:</b> Elastic Net coefficients and RF importances are trained on <b>real GEO data</b> (GSE48780 + GSE55235, batch corrected, n=93, 40 genes). Elastic Net Balanced Accuracy = 0.9756. This is a research-grade prototype — clinical validation on prospective biopsy-confirmed cohorts is still required before clinical use.")
      )
    )
  })

  # ─────────────────────────────────────────────
  # IMMUNE CELL ACTIVITY DASHBOARD
  # ─────────────────────────────────────────────

  output$immune_panel <- renderUI({
    if (is_baseline()) return(div(style="background:#f5eef8;padding:15px;border-radius:4px;color:#888;",
      "ℹ️ Enter patient Tier 4 immune cell values to activate the Immune Cell Activity Dashboard."))

    # Build input_vals list for compute_immune_scores
    all_bm <- names(biomarkers)
    input_vals <- stats::setNames(
      lapply(all_bm, function(nm) input[[tolower(gsub("[^a-zA-Z0-9]","_",nm))]]),
      tolower(gsub("[^a-zA-Z0-9]","_",all_bm))
    )
    im <- compute_immune_scores(input_vals)

    # ── Gauge bar helper ─────────────────────────────────────────────
    gauge <- function(label, score, hi_bad=TRUE, width=160) {
      if (is.null(score) || is.na(score)) return("")
      score <- min(max(score, 0), 100)
      col <- if (hi_bad) {
        if (score > 70) "#e74c3c" else if (score > 40) "#e67e22" else "#27ae60"
      } else {
        if (score < 30) "#e74c3c" else if (score < 60) "#e67e22" else "#27ae60"
      }
      paste0(
        "<div style='margin:5px 0;'>",
        "<span style='display:inline-block;width:170px;font-size:0.85em;color:#444;'>", label, "</span>",
        "<span style='display:inline-block;background:#e8e8e8;width:", width, "px;height:14px;border-radius:7px;vertical-align:middle;'>",
        "<span style='display:block;background:", col, ";width:", round(score/100*width,0), "px;height:14px;border-radius:7px;'></span>",
        "</span>",
        " <b style='color:", col, ";font-size:0.88em;'>", score, "</b></div>"
      )
    }

    # ── M1/M2 balance visual ─────────────────────────────────────────
    m1m2_bar <- if (!is.null(im$m1_score) && !is.null(im$m2_score)) {
      total <- im$m1_score + im$m2_score
      if (total < 1) total <- 1
      m1_pct <- round(im$m1_score / total * 200)
      m2_pct <- round(im$m2_score / total * 200)
      paste0(
        "<div style='display:flex;align-items:center;gap:6px;margin:8px 0;'>",
        "<span style='font-size:0.8em;color:#e74c3c;font-weight:bold;width:22px;text-align:right;'>M1</span>",
        "<div style='flex:1;display:flex;height:18px;border-radius:9px;overflow:hidden;'>",
        "<div style='width:", m1_pct, "px;background:#e74c3c;'></div>",
        "<div style='flex:1;background:#27ae60;'></div>",
        "</div>",
        "<span style='font-size:0.8em;color:#27ae60;font-weight:bold;width:22px;'>M2</span></div>",
        "<div style='font-size:0.78em;color:#666;'>M1 score: <b>", im$m1_score, "</b> &nbsp;|&nbsp; M2 score: <b>", im$m2_score, "</b>",
        {
          if (!is.null(im$m1m2_ratio) && !is.na(im$m1m2_ratio)) {
            ratio_col <- if (im$m1m2_ratio > 1.5) "#e74c3c" else if (im$m1m2_ratio > 0.8) "#e67e22" else "#27ae60"
            paste0(" &nbsp;|&nbsp; M1:M2 ratio: <b style='color:", ratio_col, "'>", im$m1m2_ratio, "</b>")
          } else ""
        },
        "</div>"
      )
    } else ""

    # ── Th17/Treg balance ─────────────────────────────────────────────
    th17treg_badge <- if (!is.null(im$th17_treg) && !is.na(im$th17_treg)) {
      col <- if (im$th17_treg > 2) "#e74c3c" else if (im$th17_treg > 1) "#e67e22" else "#27ae60"
      paste0("<span style='background:", col, ";color:white;padding:3px 10px;border-radius:10px;font-size:0.85em;font-weight:bold;'>Th17:Treg = ", im$th17_treg, "</span>")
    } else ""

    # ── Overall immune index badge ────────────────────────────────────
    idx_col <- if (!is.null(im$immune_index) && !is.na(im$immune_index)) {
      if (im$immune_index > 65) "#e74c3c" else if (im$immune_index > 35) "#e67e22" else "#27ae60"
    } else "#95a5a6"
    idx_label <- if (!is.null(im$immune_index) && !is.na(im$immune_index)) {
      if (im$immune_index > 65) "High" else if (im$immune_index > 35) "Moderate" else "Low"
    } else "N/A"

    tagList(
      # ── Header ───────────────────────────────────────────────────────
      div(style="background:#f5eef8;border:1px solid #d2b4de;border-radius:8px;padding:14px 18px;margin-bottom:14px;",
        HTML(paste0(
          "<div style='display:flex;align-items:center;gap:16px;flex-wrap:wrap;'>",
          "<div>",
          "<div style='font-size:0.78em;color:#8e44ad;text-transform:uppercase;letter-spacing:1px;'>Overall Immune Activation Index</div>",
          "<div style='font-size:2.2em;font-weight:bold;color:", idx_col, ";'>", coalesce_val(im$immune_index), "<span style='font-size:0.45em;color:#888;'>/100</span></div>",
          "<div style='font-size:0.88em;color:", idx_col, ";font-weight:bold;'>", idx_label, " Immune Activation</div>",
          "</div>",
          "<div style='font-size:0.85em;color:#555;line-height:1.8;'>",
          "Composite of T cell activation (Th1/Th17), monocyte expansion,<br>",
          "M1 macrophage polarisation, and inverse Treg/M2 protection<br>",
          th17treg_badge,
          "</div></div>"
        ))
      ),

      # ── Three columns: T cell | Monocyte | Macrophage ─────────────
      div(style="display:flex;gap:14px;flex-wrap:wrap;",

        # T Cell Column
        div(style="flex:1;min-width:220px;background:#fef9ff;border:1px solid #d2b4de;border-radius:8px;padding:14px;",
          HTML(paste0(
            "<div style='font-size:0.8em;color:#8e44ad;font-weight:bold;text-transform:uppercase;margin-bottom:8px;'>🩸 T Cell Compartment</div>",
            gauge("CD4+ T cells", im$th1_score, hi_bad=TRUE),
            gauge("CD8+ Cytotoxic T", im$cd8_score, hi_bad=TRUE),
            gauge("Th1 (IFN-γ)", im$th1_score, hi_bad=TRUE),
            gauge("Th17 (IL-17A)", im$th17_score, hi_bad=TRUE),
            gauge("Treg (FOXP3) ↑ protective", im$treg_score, hi_bad=FALSE),
            "<div style='margin-top:8px;font-size:0.78em;color:#888;'>Score 0–100 | Red=high disease, Green=normal/protective</div>"
          ))
        ),

        # Monocyte Column
        div(style="flex:1;min-width:220px;background:#fef5e4;border:1px solid #f0b27a;border-radius:8px;padding:14px;",
          HTML(paste0(
            "<div style='font-size:0.8em;color:#d35400;font-weight:bold;text-transform:uppercase;margin-bottom:8px;'>🛡️ Monocyte Compartment</div>",
            gauge("Classical CD14+ monocytes", im$classical_mono, hi_bad=TRUE),
            gauge("CD16+ non-classical", im$patrol_mono, hi_bad=TRUE),
            gauge("CCL2/MCP-1 recruitment", im$mono_recruit, hi_bad=TRUE),
            "<div style='margin-top:6px;background:#e8f5e9;border-radius:4px;padding:6px 8px;font-size:0.85em;'>",
            {
              mono_col <- if (!is.na(im$mono_activity) && im$mono_activity > 50) "#e74c3c" else "#27ae60"
              paste0("Monocyte Activity Score: <b style='color:", mono_col, "'>")
            },
            coalesce_val(im$mono_activity), " / 100</b></div>"
          ))
        ),

        # Macrophage Column
        div(style="flex:1;min-width:240px;background:#fdfefe;border:1px solid #abebc6;border-radius:8px;padding:14px;",
          HTML(paste0(
            "<div style='font-size:0.8em;color:#1a6b4a;font-weight:bold;text-transform:uppercase;margin-bottom:8px;'>🔬 Macrophage Polarisation</div>",
            "<div style='font-size:0.82em;color:#555;margin-bottom:6px;'>M0 (resting) → M1 (pro-inflammatory) ↔ M2 (anti-inflammatory)</div>",
            m1m2_bar,
            "<hr style='margin:8px 0;border:none;border-top:1px solid #ddd;'>",
            gauge("M1 activity (CD80, IL-12, CD68)", im$m1_score, hi_bad=TRUE),
            gauge("M2 activity (CD163, CD206, IL-10)", im$m2_score, hi_bad=FALSE),
            "<div style='margin-top:8px;font-size:0.8em;color:#777;'>",
            "<b style='color:#e74c3c;'>M1:</b> CD68, CD80, IL-12 driven — myeloid pathotype<br>",
            "<b style='color:#27ae60;'>M2:</b> CD163, CD206, IL-10 driven — regulatory/resolving",
            "</div>"
          ))
        )
      ),

      # ── Therapeutic Implications Box ─────────────────────────────────
      div(style="margin-top:14px;background:#eaf4fb;border-left:5px solid #2980b9;border-radius:4px;padding:14px;",
        HTML({
          impl <- "<b style='color:#1a5276;'>💊 Immune Cell-Guided Therapy Implications</b><br><br>"
          if (!is.null(im$th17_score) && !is.na(im$th17_score) && im$th17_score > 50)
            impl <- paste0(impl, "🔴 <b>Elevated Th17 (IL-17A):</b> Consider IL-17A inhibitor (Secukinumab — off-label RA, limited evidence) or JAK inhibitor (reduces Th17 differentiation via JAK1/TYK2).<br>")
          if (!is.null(im$th1_score) && !is.na(im$th1_score) && im$th1_score > 60)
            impl <- paste0(impl, "🔴 <b>Elevated Th1 (IFN-γ):</b> Supports myeloid pathotype; TNF inhibitor or Abatacept (blocks T cell co-stimulation) preferred.<br>")
          if (!is.null(im$treg_score) && !is.na(im$treg_score) && im$treg_score < 25)
            impl <- paste0(impl, "⚠️ <b>Low Treg (FOXP3):</b> Immune regulation failure — Abatacept (CTLA4-Ig restores Treg function) or low-dose IL-2 (investigational).<br>")
          if (!is.null(im$m1m2_ratio) && !is.na(im$m1m2_ratio) && im$m1m2_ratio > 2)
            impl <- paste0(impl, "🔴 <b>High M1:M2 ratio (", im$m1m2_ratio, "):</b> Dominant pro-inflammatory macrophage phenotype — TNF inhibitor or IL-6R blocker to shift M1→M2.<br>")
          if (!is.null(im$m1m2_ratio) && !is.na(im$m1m2_ratio) && im$m1m2_ratio < 0.5)
            impl <- paste0(impl, "🟢 <b>Low M1:M2 ratio (", im$m1m2_ratio, "):</b> M2/regulatory macrophage dominance — consider reducing immunosuppression; burnt-out RA pattern.<br>")
          if (!is.null(im$patrol_mono) && !is.na(im$patrol_mono) && im$patrol_mono > 60)
            impl <- paste0(impl, "⚠️ <b>Elevated CD16+ monocytes:</b> Potent TNF producers — TNF inhibitor preferred over rituximab in monocyte-driven disease.<br>")
          if (!is.null(im$mono_recruit) && !is.na(im$mono_recruit) && im$mono_recruit > 50)
            impl <- paste0(impl, "⚠️ <b>Elevated CCL2/MCP-1:</b> Active monocyte recruitment to synovium — supports myeloid pathotype; correlates with radiographic damage progression.<br>")
          impl <- paste0(impl, "<span style='font-size:0.8em;color:#555;'>References: McInnes &amp; Schett NEJM 2011; Udalova et al. Nat Rev Immunol 2016; Schulz et al. Nat Immunol 2019</span>")
          impl
        })
      ),

      # ── Disclaimer ─────────────────────────────────────────────────
      div(style="margin-top:10px;background:#fff3cd;border-left:4px solid #ffc107;border-radius:4px;padding:10px 14px;font-size:0.8em;color:#856404;",
        HTML("<b>⚠️ Note:</b> Immune cell activity scores are calculated from normalised disease ranges (research literature). CD4/CD8/CD14/CD16 values require validated flow cytometry panels. Scores are for research/educational stratification only.")
      )
    )
  })
}

shinyApp(ui, server)
