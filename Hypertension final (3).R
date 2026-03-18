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
  ),

  # ── DUAL TYPES ─────────────────────────────────────────────
  "Vata-Pitta" = list(
    "Norepinephrine" = list(direction =  1, weight = 1.0, reason = "Vata: sympathetic overdrive"),
    "Epinephrine"    = list(direction =  1, weight = 0.9, reason = "Vata: adrenal activation"),
    "Endothelin-1"   = list(direction =  1, weight = 0.9, reason = "Pitta: endothelial inflammation/heat"),
    "Histamine"      = list(direction =  1, weight = 0.8, reason = "Pitta: inflammatory mediator release"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.8, reason = "Both Vata (dryness) and Pitta (oxidative stress) reduce NO"),
    "Thromboxane A2" = list(direction =  1, weight = 0.6, reason = "Pitta: platelet activation in inflammation"),
    "Bradykinin"     = list(direction = -1, weight = 0.5, reason = "Pitta: kinin degradation in inflamed state")
  ),

  "Pitta-Kapha" = list(
    "Endothelin-1"   = list(direction =  1, weight = 1.0, reason = "Pitta: endothelial inflammation/heat"),
    "Angiotensin II" = list(direction =  1, weight = 1.0, reason = "Kapha: RAAS activation in volume excess"),
    "Histamine"      = list(direction =  1, weight = 0.8, reason = "Pitta: inflammatory mediator release"),
    "Adenosine"      = list(direction = -1, weight = 0.7, reason = "Kapha: renal volume retention"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.7, reason = "Pitta oxidative stress quenches NO"),
    "Thromboxane A2" = list(direction =  1, weight = 0.6, reason = "Pitta: platelet activation"),
    "Prostacyclin"   = list(direction = -1, weight = 0.5, reason = "Kapha: endothelial blunting in volume overload")
  ),

  "Vata-Kapha" = list(
    "Norepinephrine" = list(direction =  1, weight = 1.0, reason = "Vata: sympathetic overdrive"),
    "Epinephrine"    = list(direction =  1, weight = 0.8, reason = "Vata: adrenal activation"),
    "Angiotensin II" = list(direction =  1, weight = 0.9, reason = "Kapha: RAAS activation in volume excess"),
    "Adenosine"      = list(direction = -1, weight = 0.8, reason = "Kapha: renal volume retention"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.6, reason = "Vata: vascular dryness/constriction"),
    "Prostacyclin"   = list(direction = -1, weight = 0.4, reason = "Kapha: endothelial blunting")
  ),

  Tridosha = list(
    "Norepinephrine" = list(direction =  1, weight = 0.7, reason = "Vata component: sympathetic overdrive"),
    "Endothelin-1"   = list(direction =  1, weight = 0.7, reason = "Pitta component: endothelial inflammation"),
    "Angiotensin II" = list(direction =  1, weight = 0.7, reason = "Kapha component: RAAS activation"),
    "Nitric Oxide"   = list(direction = -1, weight = 0.6, reason = "Combined Vata+Pitta: reduces NO"),
    "Histamine"      = list(direction =  1, weight = 0.5, reason = "Pitta component: inflammation"),
    "Adenosine"      = list(direction = -1, weight = 0.5, reason = "Kapha component: volume retention")
  )
)

# ======================================
# AYURVEDIC LIFESTYLE & FOOD MAP
# Per Prakriti — to balance the disturbed dosha
# ======================================

prakriti_lifestyle_map <- list(

  Vata = list(
    lifestyle = paste(
      "🧘 Practice grounding yoga (Hatha, restorative) — avoid vigorous/erratic exercise;",
      "🌙 Maintain regular sleep schedule (10pm–6am) — Vata imbalance worsens with irregular rhythms;",
      "🛁 Daily warm oil self-massage (Abhyanga) with sesame oil — calms sympathetic overdrive;",
      "🌬️ Pranayama: Nadi Shodhana (alternate nostril) and Bhramari (humming bee) — lowers NE;",
      "🌡️ Keep warm, avoid cold/windy environments — cold aggravates Vata vasoconstriction",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Warm, oily, well-cooked foods: soups, stews, khichdi (rice+lentils);",
      "✅ Sweet/sour/salty tastes: warm milk with ghee + cardamom (lowers cortisol/NE);",
      "✅ Root vegetables: sweet potato, carrot, beet (grounding);",
      "✅ Nuts: almonds (soaked), walnuts — supports adrenal balance;",
      "✅ Healthy fats: ghee, sesame oil, avocado — promotes vasodilation;",
      "✅ Warm herbal teas: ashwagandha, licorice, cinnamon",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Cold, dry, raw foods: salads, crackers, cold beverages;",
      "❌ Caffeine and stimulants — directly raises NE/Epi;",
      "❌ Excessive bitter/astringent/pungent foods;",
      "❌ Skipping meals — irregular eating aggravates Vata",
      sep = "\n"
    )
  ),

  Pitta = list(
    lifestyle = paste(
      "🌊 Cooling, calming activities: swimming, moonlit walks, gentle yoga (Sitali pranayama);",
      "🌿 Meditation daily — reduces inflammatory cytokine cascade and ET-1 production;",
      "🏖️ Avoid midday sun/heat — Pitta peaks noon–2pm, direct sun raises vascular inflammation;",
      "😴 Sleep before 11pm — Pitta peaks 10pm–2am, late nights worsen endothelial inflammation;",
      "💧 Stay well hydrated with cool (not cold) water — reduces blood viscosity and TXA2;",
      "🌸 Rose water, coconut oil massage — cooling, anti-inflammatory for Pitta constitution",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Cooling foods: cucumber, coconut water, pomegranate (powerful NO booster), watermelon;",
      "✅ Bitter greens: kale, arugula, dandelion — reduces hepatic inflammation, lowers ET-1;",
      "✅ Sweet/bitter/astringent tastes: reduce Pitta fire;",
      "✅ Coriander, fennel, turmeric (anti-inflammatory, reduces TXA2/Histamine);",
      "✅ Pomegranate juice — proven to reduce ET-1 and oxidative stress;",
      "✅ Dark leafy greens: spinach (L-arginine → boosts NO via eNOS);",
      "✅ Flaxseed/Omega-3 rich foods — reduces TXA2:PGI2 ratio;",
      "✅ Amla (Indian gooseberry) — potent antioxidant, reduces endothelial NOS uncoupling",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Spicy, hot, oily, fermented foods: chili, garlic excess, vinegar — raises Histamine;",
      "❌ Red meat — promotes TXA2 and platelet aggregation;",
      "❌ Alcohol — directly increases ET-1 and reduces NO;",
      "❌ Tomatoes, citrus in excess — acidic, aggravates Pitta inflammation;",
      "❌ Processed/refined foods — pro-inflammatory, raises oxidative stress → quenches NO",
      sep = "\n"
    )
  ),

  Kapha = list(
    lifestyle = paste(
      "🏃 Vigorous daily exercise (brisk walk, cardio ≥45 min) — stimulates RAAS suppression;",
      "🌅 Wake early (before 6am) — Kapha peaks 6am–10am, sleeping late worsens fluid retention;",
      "🔥 Dry body brushing (Garshana) — stimulates lymphatics, reduces Kapha fluid buildup;",
      "🌬️ Bhastrika pranayama (bellows breath) — metabolic stimulant, reduces RAAS activation;",
      "🧂 Strict sodium restriction (<1.5g/day) — directly reduces AngII-driven fluid retention;",
      "🌤️ Intermittent fasting (16:8) — reduces insulin resistance, lowers RAAS tone",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Light, dry, warm foods: barley, millet, rye — reduces Kapha heaviness/fluid;",
      "✅ Pungent/bitter/astringent tastes: ginger, black pepper, turmeric (metabolic stimulants);",
      "✅ Garlic — potent ACE-inhibitor like activity, reduces AngII;",
      "✅ Hibiscus tea — clinically shown to reduce SBP via RAAS inhibition;",
      "✅ Flaxseed — reduces aldosterone and AngII levels;",
      "✅ Low-sodium diet with potassium-rich foods: banana, spinach, sweet potato;",
      "✅ Green tea — enhances adenosine signaling and diuresis naturally",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Heavy, oily, sweet, cold foods: dairy excess, ice cream, fried foods;",
      "❌ Salt excess — directly activates juxtaglomerular RAAS cascade;",
      "❌ Red meat and processed meats — promote AngII-driven inflammation;",
      "❌ Wheat/refined carbs in excess — promotes insulin resistance → RAAS activation;",
      "❌ Cold beverages — slow digestion, aggravate Kapha fluid retention",
      sep = "\n"
    )
  ),

  # ── DUAL TYPES ──────────────────────────────────────────────
  "Vata-Pitta" = list(
    lifestyle = paste(
      "🧘 Grounding AND cooling practices: Hatha yoga + Sitali pranayama (alternate cooling breath);",
      "🌙 Regular sleep schedule (10pm–6am) — critical for both Vata irregularity and Pitta heat cycle;",
      "🛁 Warm sesame oil massage on joints (Vata) + rose water cooling spray on face/chest (Pitta);",
      "🌬️ Nadi Shodhana pranayama — balances both nervous system (Vata) and heat (Pitta);",
      "💧 Stay hydrated with room-temperature water (not cold) — soothes Vata without aggravating Pitta;",
      "☀️ Avoid extreme temperatures: cold aggravates Vata, heat aggravates Pitta — stay temperate",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Warm but not hot foods: room-temperature soups, lightly cooked vegetables;",
      "✅ Sweet/slightly sour taste: dates, figs, sweet potato (grounds Vata, cools Pitta);",
      "✅ Coconut water — cools Pitta and hydrates Vata;",
      "✅ Pomegranate — reduces ET-1 (Pitta) and supports NE balance (Vata);",
      "✅ Coriander, fennel, cardamom — anti-inflammatory (Pitta) and calming (Vata);",
      "✅ Soaked almonds and ghee — nourishes Vata, not aggravating for Pitta in small amounts;",
      "✅ Amla (Indian gooseberry) — antioxidant, reduces NOS uncoupling (Pitta) and supports adrenals (Vata)",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Cold, dry, raw foods — aggravate Vata (irregular BP, NE surges);",
      "❌ Hot, spicy, fermented foods — aggravate Pitta (ET-1↑, Histamine↑);",
      "❌ Caffeine — raises NE/Epi (Vata) and worsens inflammation (Pitta);",
      "❌ Alcohol — raises ET-1 (Pitta) and disrupts sympathetic tone (Vata);",
      "❌ Red meat — raises TXA2 (Pitta) and increases adrenal load (Vata)",
      sep = "\n"
    )
  ),

  "Pitta-Kapha" = list(
    lifestyle = paste(
      "🏊 Swimming or water-based exercise — cools Pitta and mobilises Kapha fluid simultaneously;",
      "🌅 Wake before 6am and do vigorous exercise — counters Kapha sluggishness before it peaks;",
      "🌿 Meditation + cold water face wash — reduces Pitta heat and Kapha congestion;",
      "🌬️ Bhastrika (bellows, for Kapha) + Sitali (cooling, for Pitta) pranayama alternated;",
      "🧂 Sodium restriction (<1.5g/day) — critical for Kapha volume overload + Pitta inflammation;",
      "🌤️ Avoid midday heat and oversleeping — both aggravate Pitta and Kapha respectively",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Light, cooling, bitter foods: cucumber, celery, bitter melon (drains Kapha + cools Pitta);",
      "✅ Hibiscus tea — reduces RAAS (Kapha) and cools inflammation (Pitta);",
      "✅ Turmeric + black pepper — anti-inflammatory (Pitta) and metabolic (Kapha);",
      "✅ Pomegranate and dark leafy greens — reduces ET-1 and AngII;",
      "✅ Barley and millet — light grains that reduce Kapha without heating Pitta;",
      "✅ Flaxseed (omega-3) — reduces TXA2 (Pitta) and AngII (Kapha);",
      "✅ Garlic (moderate) — ACE-inhibitor-like activity (Kapha) and anti-inflammatory (Pitta)",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Heavy, oily, fried foods — aggravate both Kapha (volume) and Pitta (inflammation);",
      "❌ Salt excess — directly raises AngII + Aldosterone (Kapha);",
      "❌ Spicy, hot foods — inflame Pitta (ET-1↑, Histamine↑);",
      "❌ Red meat and dairy excess — promotes RAAS (Kapha) and TXA2 (Pitta);",
      "❌ Alcohol — worsens both ET-1 (Pitta) and volume retention (Kapha)",
      sep = "\n"
    )
  ),

  "Vata-Kapha" = list(
    lifestyle = paste(
      "🏃 Warm, moderate daily exercise (brisk walking, tai chi) — stimulates both sympathetic reset (Vata) and RAAS suppression (Kapha);",
      "🛁 Warm sesame oil massage (Abhyanga) — grounds Vata and stimulates lymphatic drainage for Kapha;",
      "🌬️ Nadi Shodhana pranayama — calms Vata nervous system; Bhastrika in small doses for Kapha;",
      "🌡️ Keep warm — both Vata and Kapha are cold doshas, avoid cold environments;",
      "🌅 Regular schedule (sleep, meals, wake) — critical for Vata irregularity and Kapha sluggishness;",
      "🧂 Moderate sodium restriction — targets Kapha RAAS without depleting Vata electrolytes",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Warm, lightly spiced, light foods: khichdi, soups, lentils (balances both doshas);",
      "✅ Ginger + cardamom tea — warms both doshas, stimulates metabolism and NE balance;",
      "✅ Garlic (cooked) — ACE-inhibitor-like (Kapha) and warming (Vata);",
      "✅ Potassium-rich foods: banana, spinach, sweet potato — counters RAAS (Kapha) and supports adrenals (Vata);",
      "✅ Flaxseed — reduces AngII (Kapha) and supports NE balance;",
      "✅ Soaked almonds and walnuts — nourishes Vata, stimulates Kapha metabolism",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Cold, raw, heavy foods — aggravate both Vata (dryness) and Kapha (congestion);",
      "❌ Excess salt — raises AngII (Kapha RAAS);",
      "❌ Caffeine — raises NE/Epi (Vata sympathetic);",
      "❌ Cold dairy (ice cream, cold milk) — aggravates both Vata and Kapha;",
      "❌ Processed and refined foods — pro-inflammatory and RAAS-activating",
      sep = "\n"
    )
  ),

  Tridosha = list(
    lifestyle = paste(
      "⚖️ Balanced, moderate approach — no extreme of any practice; rotate between calming (Vata), cooling (Pitta), and stimulating (Kapha) practices seasonally;",
      "🧘 Morning: grounding yoga + Nadi Shodhana (balances all three doshas);",
      "🏃 Moderate exercise 30–45 min daily — neither too vigorous (Pitta/Vata aggravating) nor too gentle (Kapha-aggravating);",
      "🌙 Regular sleep 10pm–6am — important for all three dosha cycles;",
      "🥗 Seasonal eating — follow Pitta diet in summer, Vata diet in autumn/winter, Kapha diet in spring;",
      "🌬️ Pranayama: Nadi Shodhana 10 min daily — considered ideal for Tridoshic constitutions",
      sep = "\n"
    ),
    foods_favor = paste(
      "✅ Freshly cooked, seasonal, whole foods — the most balanced approach for Tridosha;",
      "✅ Moderate amounts of all six tastes (sweet, sour, salty, bitter, pungent, astringent);",
      "✅ Pomegranate, amla, turmeric — broadly beneficial across all three dosha-driven molecular disturbances;",
      "✅ Moderate ghee — universally balancing in Ayurveda, supports all three doshas;",
      "✅ Tridoshic herbs: Ashwagandha + Triphala combination — balances Vata (NE), Pitta (ET-1), Kapha (AngII);",
      "✅ Warm water with lemon and ginger — stimulates digestion without aggravating any dosha",
      sep = "\n"
    ),
    foods_avoid = paste(
      "❌ Processed, packaged, leftover foods — disrupt balance across all doshas;",
      "❌ Excess of any one taste — e.g. very salty, very sweet, very spicy;",
      "❌ Eating irregularly or skipping meals — aggravates Vata and weakens Kapha and Pitta balance;",
      "❌ Alcohol and caffeine excess — disrupt NE (Vata), ET-1 (Pitta), RAAS (Kapha) simultaneously;",
      "❌ Cold, heavy meals at night — aggravates all doshas due to low overnight digestive fire",
      sep = "\n"
    )
  )
)

# Post-Prakriti recommendation function — now returns lifestyle, food, cellular source
post_prakriti_recommendation <- function(prakriti, contribs_df, top_mol, app_drug) {
  MOL_THRESHOLD <- 0.15
  expectations  <- prakriti_expectations[[prakriti]]
  lifestyle_info <- prakriti_lifestyle_map[[prakriti]]

  if (is.null(expectations)) {
    return(list(
      lifestyle   = "Not defined",
      foods_favor = "Not defined",
      foods_avoid = "Not defined",
      cellular_source = "Unknown",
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
      cell_info <- cellular_source_map[[mol]]
      confirmed[[mol]] <- list(
        score           = exp$weight * abs(contrib),
        reason          = exp$reason,
        drug            = molecule_drug_map[[mol]],
        contrib         = round(contrib, 3),
        direction       = ifelse(contrib > 0, "elevated", "reduced"),
        cellular_source = if (!is.null(cell_info)) paste0(cell_info$icon, " ", cell_info$primary, " (", cell_info$organ, ")") else "Unknown"
      )
    }
  }

  # Cellular source of top disturbed molecule
  top_cell <- cellular_source_map[[top_mol]]
  top_cell_str <- if (!is.null(top_cell)) {
    paste0(top_cell$icon, " ", top_cell$primary, " [", top_cell$organ, "]")
  } else "Unknown"

  if (length(confirmed) == 0) {
    return(list(
      lifestyle       = lifestyle_info$lifestyle,
      foods_favor     = lifestyle_info$foods_favor,
      foods_avoid     = lifestyle_info$foods_avoid,
      cellular_source = top_cell_str,
      reason = paste0(
        "⚠️ DISCORDANT\n",
        prakriti, " Prakriti expected disturbance in: ", paste(names(expectations), collapse=", "), ".\n",
        "However, your measurements show ", top_mol, " as dominant (", top_cell_str, ").\n",
        "The molecular data does not match the constitutional prediction — ",
        "this may indicate an acute trigger overriding your baseline constitution.\n",
        "Following molecule-based drug: ", app_drug, ".\n",
        "Lifestyle modification still applies based on Prakriti."
      ),
      concordance = "Discordant"
    ))
  }

  # Best confirmed molecule
  best_mol  <- names(which.max(sapply(confirmed, function(x) x$score)))
  best      <- confirmed[[best_mol]]

  # Build clear confirmed molecule reasoning
  confirmed_lines <- paste(
    sapply(names(confirmed), function(m) {
      c <- confirmed[[m]]
      sprintf("  • %s is %s (contribution = %.2f)\n    Why: %s\n    Source: %s",
              m, toupper(c$direction), c$contrib, c$reason, c$cellular_source)
    }),
    collapse = "\n"
  )

  if (best_mol == top_mol) {
    reason <- paste0(
      "✅ CONCORDANT — ", prakriti, " Prakriti prediction matches your molecular data.\n\n",
      "Your ", prakriti, " constitution predisposes you to ", best_mol, " imbalance.\n",
      "This is confirmed by your lab values (contribution = ", best$contrib, ").\n\n",
      "Confirmed disturbed molecules and their cellular sources:\n", confirmed_lines, "\n\n",
      "The dominant cellular source of your hypertension is: ", top_cell_str, "\n\n",
      "Drug recommendation is reinforced: ", best$drug
    )
    concordance <- "Concordant"
  } else {
    reason <- paste0(
      "⚡ PARTIAL — ", prakriti, " Prakriti prediction partially matches your data.\n\n",
      "Your ", prakriti, " constitution was expected to show ", best_mol, " as primary driver,\n",
      "and this IS confirmed in your measurements (contribution = ", best$contrib, ").\n",
      "However, your dominant molecule by measurement is ", top_mol,
      " (source: ", top_cell_str, ") — which is stronger.\n\n",
      "Confirmed Prakriti-expected molecules and their cellular sources:\n", confirmed_lines, "\n\n",
      "This suggests a mixed pathology: address both the constitutional Prakriti imbalance\n",
      "AND the dominant molecular driver simultaneously.\n\n",
      "Prakriti-guided drug: ", best$drug, "\n",
      "Molecule-guided drug: ", app_drug
    )
    concordance <- "Partial"
  }

  list(
    lifestyle       = lifestyle_info$lifestyle,
    foods_favor     = lifestyle_info$foods_favor,
    foods_avoid     = lifestyle_info$foods_avoid,
    cellular_source = top_cell_str,
    reason          = reason,
    concordance     = concordance
  )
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
                  label = HTML("Prakriti (Constitution)<br><small>Take a validated test: <a href='https://sdlindia.com/prakriti-quiz/' target='_blank'>🔬 SDL India (recommended)</a> &nbsp;|&nbsp; <a href='https://prakriti.ayush.gov.in/' target='_blank'>🏛️ AYUSH Gov India (clinical)</a> &nbsp;|&nbsp; <a href='https://www.banyanbotanicals.com/pages/dosha-quiz' target='_blank'>🌿 Banyan Botanicals (simple)</a></small>"),
                  choices = c(
                    "Not assessed"                        = "None",
                    "── Pure Types ──"                    = "",
                    "Vata (Nervous/Sympathetic)"          = "Vata",
                    "Pitta (Inflammatory/Heat)"           = "Pitta",
                    "Kapha (Volume/Sluggish)"             = "Kapha",
                    "── Dual Types ──"                    = "",
                    "Vata-Pitta (Sympathetic+Inflammatory)" = "Vata-Pitta",
                    "Pitta-Kapha (Inflammatory+Volume)"   = "Pitta-Kapha",
                    "Vata-Kapha (Sympathetic+Volume)"     = "Vata-Kapha",
                    "── Tridoshic ──"                     = "",
                    "Tridosha (Vata+Pitta+Kapha balanced)" = "Tridosha"
                  )),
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

      # ── INTRODUCTION PANEL (shown only at baseline) ──
      uiOutput("intro_panel"),

      h3("Predicted Blood Pressure"),
      textOutput("bp_output"),
      plotOutput("bp_plot"),
      
      hr(),
      h3("Axis Endotype Radar"),
      plotOutput("axis_radar"),
      
      hr(),
      h3("Therapy Response Probability"),
      textOutput("therapy_prob"),
      uiOutput("echo_summary_box"),
      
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
  # INTRODUCTION PANEL
  # Shown at baseline, collapses when data entered
  # -------------------------------

  output$intro_panel <- renderUI({
    if (!is_baseline()) return(NULL)

    div(style = "font-family: 'Segoe UI', Arial, sans-serif; margin-bottom: 20px;",

      # Hero banner
      div(style = "background: linear-gradient(135deg, #1a3a5c 0%, #2980b9 60%, #16a085 100%);
                   color: white; padding: 28px 30px; border-radius: 10px; margin-bottom: 20px;",
        HTML("
          <h2 style='margin:0 0 8px 0; font-size:1.6em;'>🫀 Precision Hypertension Endotyping Platform</h2>
          <p style='margin:0; font-size:1.05em; opacity:0.92;'>
            A molecular biomarker-driven decision support tool that identifies the <b>underlying biological
            mechanism</b> driving a patient's hypertension — and matches treatment to the root cause,
            not just the blood pressure number.
          </p>
        ")
      ),

      # How it works
      div(style = "background:#f8f9fa; border-radius:10px; padding:22px 26px; margin-bottom:20px;
                   border: 1px solid #dee2e6;",
        HTML("
          <h3 style='color:#2c3e50; margin-top:0;'>⚙️ How It Works</h3>
          <p style='color:#444; line-height:1.7;'>
            Enter a patient's plasma biomarker levels using the sliders on the left. The platform:
          </p>
          <ol style='color:#444; line-height:2.0; padding-left:20px;'>
            <li><b>Computes molecular contributions</b> to blood pressure using weighted SHAP-style scoring across
                10 vasoactive molecules (NO, ET-1, AngII, TXA2, Prostacyclin, Bradykinin, Adenosine,
                Histamine, Norepinephrine, Epinephrine)</li>
            <li><b>Groups molecules into 6 physiological axes</b> — RAAS, Endothelial, Vascular,
                Sympathetic, Inflammatory, and Volume — and identifies the dominant axis</li>
            <li><b>Predicts the cellular and organ source</b> of hypertension (e.g. endothelial cell,
                juxtaglomerular cell, adrenal medulla, mast cell) based on which molecule is most disturbed</li>
            <li><b>Recommends a targeted drug</b> matched to the key molecule and axis
                (e.g. ERA for ET-1↑, ACE-i/ARB for AngII↑, beta-blocker for NE↑)</li>
            <li><b>Integrates Ayurvedic Prakriti</b> — if the patient's constitution is known, lifestyle
                and dietary modifications are layered alongside the modern drug recommendation</li>
            <li><b>Incorporates echocardiography</b> (IVC, E/e', LAVI, LVEF) to refine Volume axis
                classification and select between thiazide vs loop diuretic</li>
          </ol>
        ")
      ),

      # Side by side comparison
      div(style = "display:flex; gap:16px; margin-bottom:20px;",

        # Current guidelines
        div(style = "flex:1; background:#fff8f0; border-left:5px solid #e67e22;
                     border-radius:8px; padding:18px 20px;",
          HTML("
            <h4 style='color:#e67e22; margin-top:0;'>📋 Current Guidelines (JNC8 / ACC-AHA 2017)</h4>
            <ul style='color:#555; line-height:1.9; padding-left:18px; margin:0;'>
              <li>Classify by BP number alone (Stage 1 ≥130/80, Stage 2 ≥140/90)</li>
              <li>First-line: Thiazide, CCB, ACE-i, or ARB — chosen by demographics</li>
              <li>Race-based adjustments (e.g. CCB/Thiazide preferred in Black patients)</li>
              <li>No molecular or endotype stratification</li>
              <li>Does not identify <i>why</i> BP is elevated</li>
              <li>~50% patients require ≥2 drugs due to trial-and-error prescribing</li>
              <li>No integration of constitutional or lifestyle phenotype</li>
            </ul>
          ")
        ),

        # This platform
        div(style = "flex:1; background:#eafaf1; border-left:5px solid #27ae60;
                     border-radius:8px; padding:18px 20px;",
          HTML("
            <h4 style='color:#27ae60; margin-top:0;'>🔬 This Platform (Molecular Endotyping)</h4>
            <ul style='color:#555; line-height:1.9; padding-left:18px; margin:0;'>
              <li>Identifies the <b>specific molecular driver</b> of hypertension</li>
              <li>Drug matched to the dominant molecule, not demographics</li>
              <li>Pinpoints the <b>cell/organ of origin</b> (endothelium, kidney, SNS, immune)</li>
              <li>Integrates Ayurvedic Prakriti for lifestyle personalisation</li>
              <li>Echocardiography refines Volume axis classification</li>
              <li>Explains <i>why</i> each drug is recommended with SHAP-style evidence</li>
              <li>Aligns with emerging precision medicine and endotype-based phenotyping research</li>
            </ul>
          ")
        )
      ),

      # Molecule reference table
      div(style = "background:#f0f4ff; border-radius:10px; padding:20px 24px; margin-bottom:20px;
                   border:1px solid #c5cae9;",
        HTML("
          <h3 style='color:#2c3e50; margin-top:0;'>🧬 Molecule Reference Values & Axes</h3>
          <table style='width:100%; border-collapse:collapse; font-size:0.92em;'>
            <tr style='background:#2980b9; color:white;'>
              <th style='padding:8px 10px; text-align:left;'>Molecule</th>
              <th style='padding:8px 10px;'>Normal Value</th>
              <th style='padding:8px 10px;'>Unit</th>
              <th style='padding:8px 10px;'>Axis</th>
              <th style='padding:8px 10px;'>Effect on BP</th>
              <th style='padding:8px 10px;'>Primary Source</th>
            </tr>
            <tr style='background:#fdf2f2;'>
              <td style='padding:7px 10px;'><b>Endothelin-1</b></td>
              <td style='padding:7px 10px; text-align:center;'>1.65</td>
              <td style='padding:7px 10px; text-align:center;'>pg/mL</td>
              <td style='padding:7px 10px; text-align:center;'>Endothelial</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Vasoconstrictor</td>
              <td style='padding:7px 10px;'>Vascular Endothelial Cell</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:7px 10px;'><b>Nitric Oxide</b></td>
              <td style='padding:7px 10px; text-align:center;'>35.0</td>
              <td style='padding:7px 10px; text-align:center;'>µM</td>
              <td style='padding:7px 10px; text-align:center;'>Endothelial</td>
              <td style='padding:7px 10px; text-align:center;'>⬇️ Vasodilator</td>
              <td style='padding:7px 10px;'>Endothelial Cell (eNOS)</td>
            </tr>
            <tr style='background:#fdf2f2;'>
              <td style='padding:7px 10px;'><b>Angiotensin II</b></td>
              <td style='padding:7px 10px; text-align:center;'>27.0</td>
              <td style='padding:7px 10px; text-align:center;'>pg/mL</td>
              <td style='padding:7px 10px; text-align:center;'>RAAS</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Vasoconstrictor</td>
              <td style='padding:7px 10px;'>Kidney / Lung (ACE)</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:7px 10px;'><b>Thromboxane A2</b></td>
              <td style='padding:7px 10px; text-align:center;'>0.275</td>
              <td style='padding:7px 10px; text-align:center;'>ng/mL</td>
              <td style='padding:7px 10px; text-align:center;'>Vascular</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Vasoconstrictor</td>
              <td style='padding:7px 10px;'>Platelet (COX-1)</td>
            </tr>
            <tr style='background:#fdf2f2;'>
              <td style='padding:7px 10px;'><b>Prostacyclin</b></td>
              <td style='padding:7px 10px; text-align:center;'>5.5</td>
              <td style='padding:7px 10px; text-align:center;'>pg/mL</td>
              <td style='padding:7px 10px; text-align:center;'>Vascular</td>
              <td style='padding:7px 10px; text-align:center;'>⬇️ Vasodilator</td>
              <td style='padding:7px 10px;'>Endothelial Cell (COX-2)</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:7px 10px;'><b>Norepinephrine</b></td>
              <td style='padding:7px 10px; text-align:center;'>0.185</td>
              <td style='padding:7px 10px; text-align:center;'>µg/L</td>
              <td style='padding:7px 10px; text-align:center;'>Sympathetic</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Vasoconstrictor</td>
              <td style='padding:7px 10px;'>Sympathetic Nerve Terminal</td>
            </tr>
            <tr style='background:#fdf2f2;'>
              <td style='padding:7px 10px;'><b>Epinephrine</b></td>
              <td style='padding:7px 10px; text-align:center;'>0.06</td>
              <td style='padding:7px 10px; text-align:center;'>µg/L</td>
              <td style='padding:7px 10px; text-align:center;'>Sympathetic</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Vasoconstrictor</td>
              <td style='padding:7px 10px;'>Adrenal Medulla</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:7px 10px;'><b>Histamine</b></td>
              <td style='padding:7px 10px; text-align:center;'>0.65</td>
              <td style='padding:7px 10px; text-align:center;'>ng/mL</td>
              <td style='padding:7px 10px; text-align:center;'>Inflammatory</td>
              <td style='padding:7px 10px; text-align:center;'>⬆️ Pro-inflammatory</td>
              <td style='padding:7px 10px;'>Mast Cell / Basophil</td>
            </tr>
            <tr style='background:#fdf2f2;'>
              <td style='padding:7px 10px;'><b>Bradykinin</b></td>
              <td style='padding:7px 10px; text-align:center;'>0.55</td>
              <td style='padding:7px 10px; text-align:center;'>ng/L</td>
              <td style='padding:7px 10px; text-align:center;'>Inflammatory</td>
              <td style='padding:7px 10px; text-align:center;'>⬇️ Vasodilator</td>
              <td style='padding:7px 10px;'>Plasma / Liver (KKS)</td>
            </tr>
            <tr style='background:#eafaf1;'>
              <td style='padding:7px 10px;'><b>Adenosine</b></td>
              <td style='padding:7px 10px; text-align:center;'>147.0</td>
              <td style='padding:7px 10px; text-align:center;'>nmol/L</td>
              <td style='padding:7px 10px; text-align:center;'>Volume</td>
              <td style='padding:7px 10px; text-align:center;'>⬇️ Renal modulator</td>
              <td style='padding:7px 10px;'>Renal Tubular Cell</td>
            </tr>
          </table>
        ")
      ),

      # Disclaimer
      div(style = "background:#fff3cd; border-left:4px solid #ffc107; border-radius:6px;
                   padding:12px 16px; font-size:0.88em; color:#856404;",
        HTML("
          <b>⚠️ Research & Educational Use Only:</b> This platform uses simulated ML weights as
          placeholders pending training on real clinical outcome data. Biomarker thresholds may vary
          by laboratory, age, and sex. Drug recommendations should not replace clinical judgment.
          Validated for research and hypothesis generation only.
        ")
      )
    )
  })

  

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

  # TRUE when all molecules are near normal and echo is not abnormal
  is_baseline <- reactive({
    df     <- contribution_data()
    echo_s <- echo_volume_score()
    max(abs(df$Contribution)) < 1.0 && echo_s == 0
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
    if (is_baseline()) return("ℹ️ All molecules at baseline — adjust sliders to enter patient values.")
    bp <- compute_bp()
    if (bp$sbp < 90 || bp$dbp < 60) {
      "BP below normal range — antihypertensive therapy not indicated."
    } else {
      paste("Predicted Response Probability:", therapy_probability(), "%")
    }
  })
  
  output$echo_summary_box <- renderUI({
    es <- echo_volume_score()
    if (es == 0) return(NULL)

    severity <- if (es >= 9)      list(label="Severe Volume Overload",   color="#e74c3c", bg="#fdf2f2")
                else if (es >= 6) list(label="Significant Volume Overload", color="#e67e22", bg="#fef9e7")
                else if (es >= 3) list(label="Mild-Moderate Volume Overload", color="#f39c12", bg="#fffde7")
                else              list(label="Borderline",                color="#27ae60", bg="#eafaf1")

    # Individual parameter flags
    flags <- c()
    if (!is.na(input$ivc_diameter) && input$ivc_diameter > 2.1)
      flags <- c(flags, paste0("IVC dilated (", input$ivc_diameter, " cm)"))
    if (input$ivc_collapse == "overload")
      flags <- c(flags, "IVC non-collapsible (≤20%) — elevated RAP")
    else if (input$ivc_collapse == "borderline")
      flags <- c(flags, "IVC borderline collapsibility (21-50%)")
    if (!is.na(input$e_e_ratio) && input$e_e_ratio > 14)
      flags <- c(flags, paste0("E/e' elevated (", input$e_e_ratio, ") — elevated LV filling pressure"))
    else if (!is.na(input$e_e_ratio) && input$e_e_ratio > 8)
      flags <- c(flags, paste0("E/e' borderline (", input$e_e_ratio, ")"))
    if (!is.na(input$lavi) && input$lavi > 34)
      flags <- c(flags, paste0("LAVI elevated (", input$lavi, " mL/m²) — chronic pressure overload"))
    if (!is.na(input$lvef) && input$lvef < 40)
      flags <- c(flags, paste0("LVEF reduced (", input$lvef, "%) — HFrEF pattern"))
    else if (!is.na(input$lvef) && input$lvef < 50)
      flags <- c(flags, paste0("LVEF mildly reduced (", input$lvef, "%) — HFmrEF"))

    flag_html <- if (length(flags) > 0)
      paste0("<br><b>Abnormal Echo Findings:</b><br>• ", paste(flags, collapse="<br>• "))
    else ""

    div(
      style = paste0("background:", severity$bg, "; border-left:5px solid ", severity$color,
                     "; padding:12px 15px; margin:8px 0; border-radius:4px;"),
      HTML(paste0(
        "<b>🫀 Echo Volume Score: ", es, " / 13 — ", severity$label, "</b>",
        flag_html,
        "<br><small style='color:#666;'>Echo score contributes ~", round(es * 0.8, 1),
        " mmHg to MAP. Volume axis boosted in axis scoring.</small>"
      ))
    )
  })

  
  
  compute_bp <- reactive({
    # Echo volume score contributes to MAP — each point ~ 0.8 mmHg MAP increase
    echo_bp_contribution <- echo_volume_score() * 0.8
    map <- 93 + sum(contribution_data()$Contribution) + echo_bp_contribution
    sbp <- round(map + 0.33*map)
    dbp <- round(map - 0.33*map)
    list(map=map, sbp=sbp, dbp=dbp)
  })
  
  output$bp_output <- renderText({
    if (is_baseline()) return("ℹ️ Baseline — all molecules at normal reference values. BP shown is resting baseline (123/62 mmHg).")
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
    if (is_baseline()) {
      return(ggplot() +
        annotate("text", x=0.5, y=0.5,
                 label="Enter patient biomarker values\nto see axis endotype radar",
                 size=5, color="grey50", hjust=0.5) +
        theme_void())
    }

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

    if (is_baseline()) {
      return(ggplot() +
        annotate("text", x=0.5, y=0.5,
                 label="Enter patient biomarker values\nto see molecule contributions",
                 size=5, color="grey50", hjust=0.5) +
        theme_void())
    }

    ggplot(df,
           aes(x=reorder(Molecule,Contribution),
               y=Contribution,
               fill=Contribution>0))+
      geom_col()+
      coord_flip()+
      scale_fill_manual(values=c("TRUE"="red","FALSE"="blue"))+
      theme_minimal()+
      labs(title="Molecule-Level Contribution to BP", y="SHAP-like Impact", x="")
  })
  
  # -------------------------------
  # DRUG TABLE
  # -------------------------------

  output$drug_table <- renderTable({
    bp <- compute_bp()

    if (is_baseline()) {
      return(data.frame(
        Status = "⚙️ Baseline state — all molecules at normal values. Please enter patient-specific biomarker levels to generate a recommendation.",
        stringsAsFactors = FALSE
      ))
    }

    # No drug recommendation if BP is below normal (SBP < 90 or DBP < 60)
    if (bp$sbp < 90 || bp$dbp < 60) {
      return(data.frame(
        Status = "Blood pressure is below normal range (Hypotension). No antihypertensive therapy recommended. Consider clinical evaluation.",
        stringsAsFactors = FALSE
      ))
    }

    axis  <- dominant_axis()
    score <- axis_scores()[axis]

    # For Volume axis, direction depends on whether echo confirms overload
    if (axis == "Volume") {
      echo_score <- echo_volume_score()
      direction <- if (echo_score >= 3) {
        paste0("Volume Overload confirmed by Echo (score=", echo_score, "/13)")
      } else if (score > 0) {
        "Excess / Overactivation (Adenosine-driven)"
      } else {
        "Deficiency / Underactivation"
      }
    } else {
      direction <- ifelse(score > 0, "Excess / Overactivation", "Deficiency / Underactivation")
    }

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
        drug    <- "Loop diuretic (e.g. Furosemide) + ACE inhibitor / ARB [HFrEF pattern]"
        top_mol <- "Echo: Reduced LVEF (<40%) + Volume Overload"
      } else if (echo_score >= 6) {
        drug    <- "Loop diuretic (e.g. Furosemide)"
        top_mol <- paste0("Echo: Severe volume overload (score=", echo_score, "/13)")
      } else if (echo_score >= 3) {
        drug    <- "Thiazide diuretic (e.g. Chlorthalidone)"
        top_mol <- paste0("Echo: Mild-moderate volume overload (score=", echo_score, "/13)")
      }
      # else: Adenosine-driven, keep original top_mol and drug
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
    if (is_baseline()) return(NULL)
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

    if (is_baseline()) {
      return(data.frame(
        Status = "⚙️ Enter patient biomarker values to generate Prakriti-guided recommendations.",
        stringsAsFactors = FALSE
      ))
    }

    if (input$prakriti == "None") {
      return(data.frame(
        Status = "Prakriti not assessed. Take a test: SDL India: https://sdlindia.com/prakriti-quiz/ | AYUSH Gov India: https://prakriti.ayush.gov.in/ | Banyan Botanicals: https://www.banyanbotanicals.com/pages/dosha-quiz",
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
      Prakriti                 = input$prakriti,
      Concordance              = res$concordance,
      Dominant_Molecule        = top_mol,
      Cellular_Source          = res$cellular_source,
      Modern_Drug              = app_drug,
      Ayurvedic_Lifestyle      = "See reasoning box below ↓",
      stringsAsFactors         = FALSE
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

    # Format reason with line breaks
    formatted_reason <- gsub("\n", "<br>", res$reason)

    # Format lifestyle and food
    fmt_lifestyle <- gsub("\n", "<br>", res$lifestyle)
    fmt_favor     <- gsub("\n", "<br>", res$foods_favor)
    fmt_avoid     <- gsub("\n", "<br>", res$foods_avoid)

    tagList(
      # Reasoning box
      div(
        style = paste0("background:", color, "; border-left:5px solid ", border,
                       "; padding:15px; margin:10px 0; border-radius:4px; white-space:pre-wrap;"),
        HTML(paste0("<b>🔍 Prakriti-Molecular Reasoning:</b><br><br>", formatted_reason))
      ),
      # Lifestyle box
      div(
        style = "background:#f0f4ff; border-left:5px solid #5b6abf; padding:15px; margin:10px 0; border-radius:4px;",
        HTML(paste0("<b>🧘 Ayurvedic Lifestyle Modifications (", input$prakriti, "):</b><br><br>", fmt_lifestyle))
      ),
      # Food boxes side by side
      div(
        style = "display:flex; gap:15px; margin:10px 0;",
        div(
          style = "flex:1; background:#eafaf1; border-left:5px solid #27ae60; padding:15px; border-radius:4px;",
          HTML(paste0("<b>🥗 Foods to Favor:</b><br><br>", fmt_favor))
        ),
        div(
          style = "flex:1; background:#fdf2f2; border-left:5px solid #e74c3c; padding:15px; border-radius:4px;",
          HTML(paste0("<b>🚫 Foods to Avoid:</b><br><br>", fmt_avoid))
        )
      )
    )
  })

  # -------------------------------
  # CELLULAR SOURCE OF ORIGIN
  # -------------------------------

  cellular_origin_data <- reactive({
    get_cellular_origin(contribution_data())
  })

  output$cellular_origin_box <- renderUI({
    if (is_baseline()) {
      return(div(style="background:#f0f0f0;padding:15px;border-radius:4px;color:#888;",
                 "ℹ️ Enter patient biomarker values to predict cellular source of disease."))
    }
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
    if (is_baseline()) return(NULL)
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
      col <- organ_colors[s]   # single bracket — returns NA safely if key missing
      if (!is.na(col)) col else "#95a5a6"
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
  "<div class=\"box\">Prakriti not assessed. <a href='https://sdlindia.com/prakriti-quiz/' target='_blank'>🔬 SDL India (recommended)</a> or <a href='https://prakriti.ayush.gov.in/' target='_blank'>🏛️ AYUSH (clinical)</a> or <a href='https://www.banyanbotanicals.com/pages/dosha-quiz' target='_blank'>🌿 Banyan Botanicals (simple)</a></div>"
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