# ==============================================================================
# COLORADO 2025 (NIWOT RIDGE) – COMPLETE ANALYSIS PIPELINE (STEPS 0–3)
# ==============================================================================
# Fully documented, reproducible R script for colleagues and GitHub repository.
# Accompanying manuscript:
#   "Floral abundance, relatedness, and phenological compression in alpine
#    plant–visitor interactions"
#
# ------------------------------------------------------------------------------
# 1. EXPECTED FOLDER STRUCTURE
# ------------------------------------------------------------------------------
# Place this script in the root folder of your project and put the input files
# into a `data/` subfolder (or directly next to this script):
#
#   .
#   ├── run_all_analyses.R
#   ├── data/
#   │   ├── 01_H1_data_pro_lmer.csv      (or 01_H1_data_pro_lmer_sjednoceno.csv)
#   │   ├── Colorado_celedi1.xlsx        (sheet 'Plant_Family': Plant, Family, color human)
#   │   └── Colorado_pollinators.xlsx    (optional: used to flag/filter non-pollinators)
#   └── outputs/                         (created automatically!)
#       ├── 01_glmmTMB/                  (Step 0 & Step 1: H1 & H2 results)
#       ├── 02_pgls/                     (Step 2: Phylogeny & PGLS results)
#       ├── 03_schoener/                 (Step 3: Schoener's overlap & null models)
#       └── session_info.txt             (R & package versions for reproducibility)
#
# ------------------------------------------------------------------------------
# 2. HOW TO RUN
# ------------------------------------------------------------------------------
#   1) Open R / RStudio with the project root as your working directory.
#   2) Run: source("run_all_analyses.R")
#   3) Missing CRAN packages and V.PhyloMaker2 (GitHub) are installed automatically.
#
# ------------------------------------------------------------------------------
# 3. ANALYTICAL OVERVIEW
# ------------------------------------------------------------------------------
#   STEP 0 – Data cleaning & neighbourhood decomposition
#     - Unifies synonymous plant field names & typos so they match GBOTB phylogeny.
#     - Removes wind-pollinated Artemisia and placeholder labels.
#     - Optionally filters out non-pollinating groups (Formicidae, Orthoptera,
#       Heteroptera) from Colorado_pollinators.xlsx.
#     - Aggregates data to Site × year × week × Plant blocks (n = 782 obs).
#     - Computes local heterospecific abundance (other_flowers), seasonal
#       flowering phase (relative_peak = current / seasonal max at site), and
#       decomposes neighbours by botanical family and human-perceived flower colour.
#
#   STEP 1 – Negative Binomial GLMMs (glmmTMB) for H1 & H2
#     - Uses raw visitation counts with family = nbinom2 and offset(log(n_runs))
#       instead of ln(y + 1), avoiding downward slope bias on low counts.
#     - Crossed random intercepts: (1 | week_f) + (1 | Site) + (1 | Plant).
#     - H1: M1 (log_own), M1_peak (+ relative_peak), M2 (+ pooled log_other).
#           Wald z-tests evaluate deviations from isometry (H0: b = 1).
#     - H2: M3 (family interaction), M4 (colour interaction), M5 (both competing),
#           M6 (4 mutually exclusive family × colour categories).
#
#   STEP 2 – Phylogeny, Phylogenetic Signal & PGLS (H3)
#     - Builds a pruned phylogeny using V.PhyloMaker2 (scenario S3).
#     - Computes species-level traits: weighted mean flowering week, duration,
#       log mean floral abundance, log mean visitation rate, mean prop_same_fam.
#     - Tests phylogenetic signal with Pagel's lambda & Blomberg's K (phytools).
#     - Fits cross-species PGLS models (caper::pgls, ML lambda) as a complement
#       to the weekly mixed-effects models in Step 1.
#
#   STEP 3 – Schoener's Phenological Overlap & Habitat Null Models (H3)
#     - Purely plant-based analysis: normalizes each species' weekly flowering
#       curve within each site so that its seasonal sum = 1.0.
#     - Computes pairwise Schoener's overlap D = sum(min(p_i, p_j)) in [0, 1].
#     - Permutation test (999 perms): same-family vs. same-colour overlap.
#     - Null model (999 random within-season curve shifts): compares all 7 alpine
#       habitats via Standardized Effect Size (SES > 1.96 = aggregated/compressed;
#       SES < -1.96 = segregated).
#
# IMPORTANT NOTE ON NON-POLLINATOR FILTERING:
#   If Colorado_pollinators.xlsx is present, Step 0 writes a cleaned visitor file
#   (`outputs/01_glmmTMB/00_pollinators_filtered.csv`). Before final publication
#   submission, verify that the `visits` column in the H1 input matrix is
#   re-aggregated from this filtered visitor table so all counts match 100%.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)  # Fixed seed for reproducible permutations and null models

# ------------------------------------------------------------------------------
# 0. PATHS & PACKAGE LOADING
# ------------------------------------------------------------------------------
BASE     <- getwd()
DATA_DIR <- file.path(BASE, "data")
OUT_BASE <- file.path(BASE, "outputs")
OUT_H1H2 <- file.path(OUT_BASE, "01_glmmTMB")
OUT_PGLS <- file.path(OUT_BASE, "02_pgls")
OUT_SCH  <- file.path(OUT_BASE, "03_schoener")

for (d in c(OUT_H1H2, OUT_PGLS, OUT_SCH)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Install missing CRAN packages
needed_pkgs <- c("readxl", "dplyr", "tidyr", "tibble", "glmmTMB",
                 "ape", "caper", "phytools")
missing_pkgs <- needed_pkgs[!sapply(needed_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

# Install V.PhyloMaker2 from GitHub if missing
if (!requireNamespace("V.PhyloMaker2", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools", repos = "https://cloud.r-project.org")
  }
  devtools::install_github("jinyizju/V.PhyloMaker2")
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(glmmTMB)
  library(ape)
  library(caper)
  library(phytools)
  library(V.PhyloMaker2)
})

# Helper: locate input file in data/ or project root
find_data_file <- function(filename, required = TRUE) {
  candidates <- c(
    file.path(DATA_DIR, filename),
    file.path(BASE, filename),
    file.path(BASE, "VYSLEDKY_LMER_BASE_R", filename)
  )
  for (p in candidates) {
    if (file.exists(p)) return(p)
  }
  if (required) {
    stop("Required input file '", filename, "' not found in data/ or project root.")
  }
  return("")
}

# Helper: two-tailed Wald z-test against H0: slope = b0
# (Used in H1 to test b = 1 for isometry, and in H2 for b = 0)
test_slope_tmb <- function(model, term, b0 = 1) {
  cf <- summary(model)$coefficients$cond
  if (!(term %in% rownames(cf))) stop("Term '", term, "' not found in model.")
  est   <- cf[term, "Estimate"]
  se    <- cf[term, "Std. Error"]
  z_val <- (est - b0) / se
  p_val <- 2 * pnorm(abs(z_val), lower.tail = FALSE)
  data.frame(
    term = term, H0 = b0,
    est = round(est, 4), SE = round(se, 4),
    z = round(z_val, 3), p = signif(p_val, 4),
    stringsAsFactors = FALSE
  )
}

# Helper: extract conditional fixed-effect table from a glmmTMB model
extract_coefs_tmb <- function(model, model_name) {
  cf <- as.data.frame(summary(model)$coefficients$cond)
  cf$term  <- rownames(cf)
  cf$model <- model_name
  cf$AIC   <- round(AIC(model), 2)
  rownames(cf) <- NULL
  names(cf)[names(cf) == "Pr(>|z|)"] <- "p_value"
  cf[, c("model", "term", "Estimate", "Std. Error", "z value", "p_value", "AIC")]
}

# Helper: standardize Czech/field synonyms and minor spelling errors
clean_plant_names <- function(x) {
  x <- trimws(as.character(x))
  x[x == "Pelyněk"]                   <- "Artemisia"
  x[x == "Rdesno"]                    <- "Bistorta bistortoides"
  x[x %in% c("red sedum", "Rodiola")] <- "Rhodiola integrifolia"
  x[x == "Achillea milleifolium"]     <- "Achillea millefolium"
  x[x == "Alium"]                     <- "Allium"
  x[x == "Androsace septemtrionale"]  <- "Androsace septentrionalis"
  x[x == "Campanulla nanum"]          <- "Campanula uniflora"
  x[x == "Campanulla rotundifolia"]   <- "Campanula rotundifolia"
  x[x == "Castillja occidentalis"]    <- "Castilleja occidentalis"
  x[x == "Erigeron pinacetus"]        <- "Erigeron pinnatisectus"
  x[x == "Eritrichum nanum"]          <- "Eritrichium nanum"
  x[x == "Gentiana pari"]             <- "Gentiana parryi"
  x[x == "Geum rosi"]                 <- "Geum rossii"
  x[x == "Hieraceum"]                 <- "Hieracium"
  x[x == "Polemonia"]                 <- "Polemonium"
  x[x == "Pottentila"]                <- "Potentilla"
  x[x == "Pottentila fruticosa"]      <- "Potentilla fruticosa"
  x[x == "Sedum lancuolatum"]         <- "Sedum lanceolatum"
  x[x == "Stelaria"]                  <- "Stellaria"
  x[x == "Tonestus pygmaeus?"]        <- "Tonestus pygmaeus"
  x[x == "Trifolium dasyphilum"]      <- "Trifolium dasyphyllum"
  x[x == "Trifolium parii"]           <- "Trifolium parryi"
  x[x == "Trolius"]                   <- "Trollius"
  x[x == "pedicularis parryi"]        <- "Pedicularis parryi"
  x
}

# ==============================================================================
# STEP 0: DATA CLEANING & NEIGHBOURHOOD DECOMPOSITION
# ==============================================================================
cat("\n[STEP 0] Loading and cleaning raw data...\n")

h1_path <- find_data_file("01_H1_data_pro_lmer.csv", required = FALSE)
if (!nzchar(h1_path)) {
  h1_path <- find_data_file("01_H1_data_pro_lmer_sjednoceno.csv", required = TRUE)
}
raw_H1 <- read.csv(h1_path)
raw_H1$Plant <- clean_plant_names(raw_H1$Plant)

# Optional: flag and exclude non-pollinating crawling/incidental insect groups
poll_path <- find_data_file("Colorado_pollinators.xlsx", required = FALSE)
if (nzchar(poll_path)) {
  cat("  Found Colorado_pollinators.xlsx – filtering non-pollinating groups...\n")
  sh_names <- excel_sheets(poll_path)
  poll_raw <- as.data.frame(read_excel(poll_path, sheet = sh_names[1]))
  names(poll_raw) <- trimws(names(poll_raw))
  tax_cols <- grep("order|family|group|visitor|pollinator|insect|taxon",
                   names(poll_raw), ignore.case = TRUE, value = TRUE)
  if (length(tax_cols) > 0) {
    excl_pattern <- "Formicidae|Orthoptera|Heteroptera|mravenec|mravenci|saranče|ploštic"
    is_non_poll <- apply(poll_raw[, tax_cols, drop = FALSE], 1, function(r) {
      any(grepl(excl_pattern, as.character(r), ignore.case = TRUE), na.rm = TRUE)
    })
    cat("  Excluded non-pollinating records:", sum(is_non_poll), "\n")
    poll_clean <- poll_raw[!is_non_poll, , drop = FALSE]
    write.csv(poll_clean, file.path(OUT_H1H2, "00_pollinators_filtered.csv"), row.names = FALSE)
  }
}

# Remove wind-pollinated Artemisia and unresolved placeholder labels
n_before <- nrow(raw_H1)
raw_H1 <- raw_H1 %>% filter(!(Plant %in% c("Artemisia", "Růžový polštářek")))
cat("  Removed rows (Artemisia / placeholders):", n_before - nrow(raw_H1), "\n")

# Aggregate counts to unique Site × year × week × Plant blocks
agg_fl  <- aggregate(flowers ~ block + Plant + Site + year + week, data = raw_H1, FUN = sum)
agg_vis <- aggregate(visits  ~ block + Plant + Site + year + week, data = raw_H1, FUN = sum)
agg_run <- aggregate(n_runs  ~ block + Plant + Site + year + week, data = raw_H1, FUN = function(x) x[1])

H1_dat <- merge(agg_fl, agg_run, by = c("block", "Plant", "Site", "year", "week"))
H1_dat <- merge(H1_dat, agg_vis, by = c("block", "Plant", "Site", "year", "week"))

# Compute total heterospecific floral abundance in the same site–week block
block_tot <- ave(H1_dat$flowers, H1_dat$block, FUN = sum)
H1_dat$other_flowers <- pmax(0, block_tot - H1_dat$flowers)

# Compute seasonal flowering phase (relative_peak in [0, 1]) per species × site × year
# Separates spatial differences in abundance from temporal flowering waves
sp_site_yr <- paste(H1_dat$Site, H1_dat$year, H1_dat$Plant, sep = "|||")
H1_dat$peak_flowers  <- ave(H1_dat$flowers, sp_site_yr, FUN = max)
H1_dat$relative_peak <- ifelse(H1_dat$peak_flowers > 0,
                               H1_dat$flowers / H1_dat$peak_flowers, NA_real_)

# Keep `visits` as integer counts for Negative Binomial GLMM
H1_dat$visits    <- as.integer(round(H1_dat$visits))
H1_dat$log_own   <- log(H1_dat$flowers)
H1_dat$log_other <- log1p(H1_dat$other_flowers)
H1_dat$Site      <- factor(H1_dat$Site)
H1_dat$week_f    <- factor(H1_dat$week)

# Join plant family and broad human-perceived flower colour category
# (Note: human colour categories do not capture UV reflectance perceived by insects)
celedi_path <- find_data_file("Colorado_celedi1.xlsx", required = TRUE)
celedi <- as.data.frame(read_excel(celedi_path, sheet = "Plant_Family"))
names(celedi) <- trimws(names(celedi))
col_idx <- grep("^color", names(celedi), ignore.case = TRUE)
if (length(col_idx) == 0) stop("Column 'color human' not found in Plant_Family sheet.")
celedi$Plant       <- clean_plant_names(celedi$Plant)
celedi$Family      <- trimws(as.character(celedi$Family))
celedi$color_human <- trimws(as.character(celedi[[col_idx[1]]]))
celedi <- celedi[!duplicated(celedi$Plant), ]

H1_dat <- merge(H1_dat, celedi[, c("Plant", "Family", "color_human")],
                by = "Plant", all.x = TRUE)

if (any(is.na(H1_dat$Family)) || any(is.na(H1_dat$color_human))) {
  missing_sp <- unique(H1_dat$Plant[is.na(H1_dat$Family) | is.na(H1_dat$color_human)])
  warning("Taxa missing Family or color_human: ", paste(missing_sp, collapse = ", "))
}

# Decompose heterospecific neighbourhood by family relatedness × flower colour
tot_fam     <- ave(H1_dat$flowers, paste(H1_dat$block, H1_dat$Family, sep = "__"), FUN = sum)
tot_col     <- ave(H1_dat$flowers, paste(H1_dat$block, H1_dat$color_human, sep = "__"), FUN = sum)
tot_fam_col <- ave(H1_dat$flowers, paste(H1_dat$block, H1_dat$Family, H1_dat$color_human, sep = "__"), FUN = sum)

# 1) Same vs. different family
H1_dat$same_fam_other_flowers <- pmax(0, tot_fam - H1_dat$flowers)
H1_dat$diff_fam_flowers       <- pmax(0, H1_dat$other_flowers - H1_dat$same_fam_other_flowers)
H1_dat$prop_same_fam          <- ifelse(H1_dat$other_flowers > 0,
                                        H1_dat$same_fam_other_flowers / H1_dat$other_flowers, 0)
H1_dat$log_same_fam           <- log1p(H1_dat$same_fam_other_flowers)
H1_dat$log_diff_fam           <- log1p(H1_dat$diff_fam_flowers)

# 2) Same vs. different colour
H1_dat$same_col_other_flowers <- pmax(0, tot_col - H1_dat$flowers)
H1_dat$diff_col_flowers       <- pmax(0, H1_dat$other_flowers - H1_dat$same_col_other_flowers)
H1_dat$prop_same_col          <- ifelse(H1_dat$other_flowers > 0,
                                        H1_dat$same_col_other_flowers / H1_dat$other_flowers, 0)
H1_dat$log_same_col           <- log1p(H1_dat$same_col_other_flowers)
H1_dat$log_diff_col           <- log1p(H1_dat$diff_col_flowers)

# 3) Four mutually exclusive categories (baseline reference: diff_fam_diff_col)
H1_dat$same_fam_same_col <- pmax(0, tot_fam_col - H1_dat$flowers)
H1_dat$same_fam_diff_col <- pmax(0, tot_fam - tot_fam_col)
H1_dat$diff_fam_same_col <- pmax(0, tot_col - tot_fam_col)
H1_dat$diff_fam_diff_col <- pmax(0, H1_dat$other_flowers - H1_dat$same_fam_same_col -
                                    H1_dat$same_fam_diff_col - H1_dat$diff_fam_same_col)

for (v in c("same_fam_same_col", "same_fam_diff_col", "diff_fam_same_col", "diff_fam_diff_col")) {
  H1_dat[[paste0("prop_", v)]] <- ifelse(H1_dat$other_flowers > 0,
                                         H1_dat[[v]] / H1_dat$other_flowers, 0)
  H1_dat[[paste0("log_", v)]]  <- log1p(H1_dat[[v]])
}

H1_dat$Plant <- factor(H1_dat$Plant)
write.csv(H1_dat, file.path(OUT_H1H2, "00_H1_H2_cista_matice_pro_glmmTMB.csv"), row.names = FALSE)
cat("  Cleaned matrix:", nrow(H1_dat), "obs |",
    length(unique(H1_dat$Plant)), "taxa |",
    sum(H1_dat$visits), "total visits\n")

# ==============================================================================
# STEP 1: NEGATIVE BINOMIAL GLMM (glmmTMB) FOR H1 & H2
# ==============================================================================
cat("\n[STEP 1] Fitting Negative Binomial GLMM models (H1 & H2)...\n")

# H1 models: scaling with local floral abundance & flowering phase
m1_nb <- glmmTMB(
  visits ~ log_own + offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)
m1_peak_nb <- glmmTMB(
  visits ~ log_own + relative_peak + offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)
m2_nb <- glmmTMB(
  visits ~ log_own + relative_peak + log_other + offset(log(n_runs)) +
           (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)

tab_alometrie <- rbind(
  cbind(model = "M1_nb_own",      test_slope_tmb(m1_nb,      "log_own",   b0 = 1)),
  cbind(model = "M1_nb_own_peak", test_slope_tmb(m1_peak_nb, "log_own",   b0 = 1)),
  cbind(model = "M2_nb_other",    test_slope_tmb(m2_nb,      "log_own",   b0 = 1)),
  cbind(model = "M2_nb_other",    test_slope_tmb(m2_nb,      "log_other", b0 = 0))
)
write.csv(tab_alometrie, file.path(OUT_H1H2, "01_H1_testy_alometrie_glmmTMB.csv"), row.names = FALSE)

# H2 models: taxonomic relatedness (family) vs. flower colour in neighbourhoods
m3_fam_nb <- glmmTMB(
  visits ~ log_own + relative_peak + log_other * prop_same_fam +
           offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)
m4_col_nb <- glmmTMB(
  visits ~ log_own + relative_peak + log_other * prop_same_col +
           offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)
m5_both_nb <- glmmTMB(
  visits ~ log_own + relative_peak +
           log_other * prop_same_fam + log_other * prop_same_col +
           offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)
m6_4grp_nb <- glmmTMB(
  visits ~ log_own + relative_peak +
           log_other * (prop_same_fam_same_col + prop_same_fam_diff_col + prop_diff_fam_same_col) +
           offset(log(n_runs)) + (1 | week_f) + (1 | Site) + (1 | Plant),
  data = H1_dat, family = nbinom2
)

tab_all_coefs <- rbind(
  extract_coefs_tmb(m1_nb,      "M1_H1_own"),
  extract_coefs_tmb(m1_peak_nb, "M1_H1_own_peak"),
  extract_coefs_tmb(m2_nb,      "M2_H1_own_peak_other"),
  extract_coefs_tmb(m3_fam_nb,  "M3_H2_fam_int"),
  extract_coefs_tmb(m4_col_nb,  "M4_H2_col_int"),
  extract_coefs_tmb(m5_both_nb, "M5_H2_both_fam_vs_col"),
  extract_coefs_tmb(m6_4grp_nb, "M6_H2_4groups")
)
write.csv(tab_all_coefs, file.path(OUT_H1H2, "02_H1_H2_koeficienty_glmmTMB.csv"), row.names = FALSE)

# AIC model comparison table
tab_aic <- data.frame(
  model = c("M1_H1_own", "M1_H1_own_peak", "M2_H1_own_peak_other",
            "M3_H2_fam_int", "M4_H2_col_int", "M5_H2_both_fam_vs_col", "M6_H2_4groups"),
  AIC   = round(c(AIC(m1_nb), AIC(m1_peak_nb), AIC(m2_nb),
                  AIC(m3_fam_nb), AIC(m4_col_nb), AIC(m5_both_nb), AIC(m6_4grp_nb)), 2)
)
tab_aic$dAIC <- round(tab_aic$AIC - min(tab_aic$AIC), 2)
tab_aic <- tab_aic[order(tab_aic$AIC), ]
write.csv(tab_aic, file.path(OUT_H1H2, "03_porovnani_modelu_AIC.csv"), row.names = FALSE)
print(tab_aic)

# ==============================================================================
# STEP 2: PHYLOGENY (V.PhyloMaker2, S3), PHYLOGENETIC SIGNAL & PGLS (H3)
# ==============================================================================
cat("\n[STEP 2] Building phylogeny, testing signal, and fitting PGLS models...\n")

# Map dataset names to accepted names in GBOTB.extended.TPL
name_map <- c(
  "Achillea millefolium"      = "Achillea millefolium",
  "Allium"                    = "Allium",
  "Androsace septentrionalis" = "Androsace septentrionalis",
  "Antennaria"                = "Antennaria rosea",
  "Arenaria fendleri"         = "Arenaria fendleri",
  "Arnica"                    = "Arnica",
  "Bistorta bistortoides"     = "Bistorta bistortoides",
  "Bistorta vivipara"         = "Bistorta vivipara",
  "Caltha leptosepala"        = "Caltha leptosepala",
  "Campanula uniflora"        = "Campanula uniflora",
  "Campanula rotundifolia"    = "Campanula rotundifolia",
  "Castilleja occidentalis"   = "Castilleja occidentalis",
  "Cerastium arvense"         = "Cerastium arvense",
  "Draba"                     = "Draba",
  "Dryas octopetala"          = "Dryas octopetala",
  "Erigeron glacialis"        = "Erigeron glacialis",
  "Erigeron melanocephalus"   = "Erigeron melanocephalus",
  "Erigeron pinnatisectus"    = "Erigeron pinnatisectus",
  "Erigeron simplex"          = "Erigeron simplex",
  "Eritrichium nanum"         = "Eritrichium nanum",
  "Erysimum capitatum"        = "Erysimum capitatum",
  "Gentiana algida"           = "Gentiana algida",
  "Gentiana parryi"           = "Gentiana parryi",
  "Gentianella acuta"         = "Gentianella amarella",
  "Geum rossii"               = "Geum rossii",
  "Hieracium"                 = "Hieracium",
  "Lewisia pygmaea"           = "Lewisia pygmaea",
  "Ligusticum"                = "Ligusticum",
  "Lloydia serotina"          = "Gagea serotina",
  "Mertensia ciliata"         = "Mertensia ciliata",
  "Minuartia obtusiloba"      = "Minuartia obtusiloba",
  "Noccaea fendleri"          = "Noccaea fendleri",
  "Oreoxis alpina"            = "Oreoxis alpina",
  "Packera crocata"           = "Packera crocata",
  "Pedicularis groenlandica"  = "Pedicularis groenlandica",
  "Pedicularis parryi"        = "Pedicularis parryi",
  "Penstemon"                 = "Penstemon",
  "Phlox"                     = "Phlox",
  "Polemonium"                = "Polemonium",
  "Potentilla"                = "Potentilla",
  "Potentilla fruticosa"      = "Dasiphora fruticosa",
  "Ranunculus adoneus"        = "Ranunculus adoneus",
  "Rhodiola integrifolia"     = "Rhodiola integrifolia",
  "Saxifraga rhomboidea"      = "Micranthes rhomboidea",
  "Sedum lanceolatum"         = "Sedum lanceolatum",
  "Senecio"                   = "Senecio",
  "Sibbaldia procumbens"      = "Sibbaldia procumbens",
  "Silene acaulis"            = "Silene acaulis",
  "Solidago"                  = "Solidago",
  "Stellaria"                 = "Stellaria",
  "Swertia perennis"          = "Swertia perennis",
  "Tetraneuris acaulis"       = "Tetraneuris acaulis",
  "Tetraneuris grandiflora"   = "Tetraneuris grandiflora",
  "Tonestus pygmaeus"         = "Tonestus pygmaeus",
  "Trifolium dasyphyllum"     = "Trifolium dasyphyllum",
  "Trifolium nanum"           = "Trifolium nanum",
  "Trifolium parryi"          = "Trifolium parryi",
  "Trollius"                  = "Trollius",
  "Vaccinium cespitosum"      = "Vaccinium cespitosum",
  "Veronica"                  = "Veronica",
  "Viola"                     = "Viola"
)

df_phy <- H1_dat %>%
  mutate(
    Plant_chr     = trimws(as.character(Plant)),
    species_clean = ifelse(Plant_chr %in% names(name_map),
                           unname(name_map[Plant_chr]), Plant_chr),
    genus         = sub(" .*", "", species_clean),
    tip_label     = gsub(" ", "_", species_clean),
    week_num      = as.numeric(as.character(week)),
    rate_run      = visits / n_runs
  )

sp_list <- df_phy %>%
  distinct(species_clean, genus, Family) %>%
  dplyr::rename(species = species_clean, family = Family) %>%
  as.data.frame()

tree_res <- phylo.maker(
  sp.list   = sp_list,
  tree      = GBOTB.extended.TPL,
  nodes     = nodes.info.1.TPL,
  scenarios = "S3"
)
tree <- tree_res$scenario.3
tree$node.label <- NULL
write.tree(tree, file = file.path(OUT_PGLS, "Colorado_phylogeny_S3_clean.tre"))

# Species-level phenological & visitation summary table
sp_pheno <- df_phy %>%
  group_by(tip_label, Plant_chr, Family, color_human) %>%
  summarise(
    n_obs              = n(),
    n_sites            = n_distinct(Site),
    total_flowers      = sum(flowers, na.rm = TRUE),
    total_visits       = sum(visits, na.rm = TRUE),
    mean_flowers       = mean(flowers, na.rm = TRUE),
    log_mean_flowers   = log(mean(flowers, na.rm = TRUE)),
    mean_rate_per_run  = mean(rate_run, na.rm = TRUE),
    log_mean_rate      = log1p(mean(rate_run, na.rm = TRUE)),
    mean_week_fl       = weighted.mean(week_num, w = flowers, na.rm = TRUE),
    duration_weeks     = n_distinct(week_num[flowers > 0]),
    mean_prop_same_fam = mean(prop_same_fam, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::rename(Plant = Plant_chr) %>%
  filter(tip_label %in% tree$tip.label) %>%
  as.data.frame()

tree_sub <- drop.tip(tree, setdiff(tree$tip.label, sp_pheno$tip_label))
tree_sub$node.label <- NULL
write.csv(sp_pheno, file.path(OUT_PGLS, "01_PGLS_species_phenology_table.csv"), row.names = FALSE)

# Phylogenetic signal (Pagel's lambda & Blomberg's K)
traits_to_test <- c("mean_week_fl", "duration_weeks", "log_mean_flowers",
                    "log_mean_rate", "mean_prop_same_fam")
tab_sig <- do.call(rbind, lapply(traits_to_test, function(tr) {
  vec <- setNames(sp_pheno[[tr]], sp_pheno$tip_label)[tree_sub$tip.label]
  lam <- phylosig(tree_sub, vec, method = "lambda", test = TRUE)
  kv  <- phylosig(tree_sub, vec, method = "K", test = TRUE)
  data.frame(
    trait = tr,
    lambda = round(lam$lambda, 3), lambda_p = signif(lam$P, 4),
    K = round(kv$K, 3), K_p = signif(kv$P, 4),
    stringsAsFactors = FALSE
  )
}))
write.csv(tab_sig, file.path(OUT_PGLS, "02_phylogenetic_signal_phenology.csv"), row.names = FALSE)
print(tab_sig)

# Cross-species PGLS models (caper::pgls with ML lambda)
comp_data <- comparative.data(
  phy = tree_sub, data = sp_pheno, names.col = "tip_label",
  vcv = TRUE, warn.dropped = TRUE
)

fit_pgls_safe <- function(fml, label) {
  m <- tryCatch(
    pgls(as.formula(fml), data = comp_data, lambda = "ML"),
    error = function(e) {
      message("  Warning for ", label, " (lambda='ML' failed), using lambda=1e-6: ", e$message)
      pgls(as.formula(fml), data = comp_data, lambda = 1e-6)
    }
  )
  sm <- summary(m)
  cf <- as.data.frame(sm$coefficients)
  cf$term   <- rownames(cf)
  cf$model  <- label
  # as.numeric() prevents 1x1 matrix recycling error in caper summaries
  cf$lambda <- as.numeric(round(m$param["lambda"], 3))
  cf$R2_adj <- as.numeric(round(sm$adj.r.squared, 3))
  rownames(cf) <- NULL
  cf[, c("model", "term", "Estimate", "Std. Error", "t value", "Pr(>|t|)", "lambda", "R2_adj")]
}

pgls_tab <- rbind(
  fit_pgls_safe("mean_week_fl ~ color_human", "P1_phenology_color"),
  fit_pgls_safe("duration_weeks ~ color_human", "P2_duration_color"),
  fit_pgls_safe("log_mean_rate ~ log_mean_flowers + mean_week_fl", "P3_visitation_abund_pheno"),
  fit_pgls_safe("log_mean_rate ~ log_mean_flowers + mean_week_fl + color_human", "P4_visitation_abund_pheno_color")
)
write.csv(pgls_tab, file.path(OUT_PGLS, "03_PGLS_phenology_visitation_models.csv"), row.names = FALSE)

# Continuous trait map of weighted mean flowering week on the phylogeny
png(file.path(OUT_PGLS, "Fig_Phylogeny_mean_week_flowering.png"),
    width = 2400, height = 2800, res = 300)
w_vec <- setNames(sp_pheno$mean_week_fl, sp_pheno$tip_label)[tree_sub$tip.label]
obj <- contMap(tree_sub, w_vec, plot = FALSE)
obj <- setMap(obj, colors = c("#2166AC", "#92C5DE", "#F4A582", "#B2182B"))
plot(obj, fsize = c(0.62, 0.8), lwd = 3.5,
     legend = 0.7 * max(nodeHeights(tree_sub)),
     leg.txt = "Weighted mean flowering week (ISO week)")
dev.off()

# ==============================================================================
# STEP 3: SCHOENER'S PHENOLOGICAL OVERLAP & HABITAT NULL MODEL (H3)
# ==============================================================================
cat("\n[STEP 3] Computing Schoener's overlap, permutation test & null model...\n")

dat_sch <- H1_dat %>%
  mutate(
    Plant       = trimws(as.character(Plant)),
    Site        = trimws(as.character(Site)),
    Family      = trimws(as.character(Family)),
    color_human = trimws(as.character(color_human)),
    week_num    = as.numeric(as.character(week))
  )

sp_traits <- dat_sch %>%
  distinct(Plant, Family, color_human) %>%
  filter(!duplicated(Plant))

all_weeks <- sort(unique(dat_sch$week_num))
n_time    <- length(all_weeks)
sites     <- sort(unique(dat_sch$Site))

# Mean pairwise Schoener's overlap D = sum(min(p_i, p_j)) for a normalized matrix P
mean_schoener_mat <- function(P) {
  k <- nrow(P)
  if (k < 2) return(NA_real_)
  tot <- 0; cnt <- 0
  for (i in 1:(k - 1)) {
    pi <- P[i, ]
    for (j in (i + 1):k) {
      tot <- tot + sum(pmin(pi, P[j, ]))
      cnt <- cnt + 1
    }
  }
  tot / cnt
}

get_pairwise_schoener <- function(P, site_name) {
  spp <- rownames(P)
  k   <- length(spp)
  if (k < 2) return(NULL)
  n_pairs <- k * (k - 1) / 2
  out <- data.frame(
    Site = character(n_pairs), sp1 = character(n_pairs),
    sp2 = character(n_pairs), Schoener = numeric(n_pairs),
    stringsAsFactors = FALSE
  )
  idx <- 1
  for (i in 1:(k - 1)) {
    for (j in (i + 1):k) {
      out$Site[idx]     <- site_name
      out$sp1[idx]      <- spp[i]
      out$sp2[idx]      <- spp[j]
      out$Schoener[idx] <- sum(pmin(P[i, ], P[j, ]))
      idx <- idx + 1
    }
  }
  out
}

site_matrices <- list()
pairs_list    <- list()

for (s in sites) {
  sub <- dat_sch %>%
    filter(Site == s) %>%
    group_by(Plant, week_num) %>%
    summarise(flowers = sum(flowers, na.rm = TRUE), .groups = "drop")

  mat <- matrix(0, nrow = length(unique(sub$Plant)), ncol = n_time,
                dimnames = list(sort(unique(sub$Plant)), as.character(all_weeks)))
  for (r in seq_len(nrow(sub))) {
    mat[sub$Plant[r], as.character(sub$week_num[r])] <- sub$flowers[r]
  }
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  # Normalize rows to sum to 1 (removes abundance differences, keeps pure timing)
  P   <- sweep(mat, 1, rowSums(mat), "/")

  site_matrices[[s]] <- P
  pairs_list[[s]]    <- get_pairwise_schoener(P, s)
}

pairs_df <- do.call(rbind, pairs_list) %>%
  left_join(sp_traits %>% dplyr::rename(sp1 = Plant, fam1 = Family, col1 = color_human), by = "sp1") %>%
  left_join(sp_traits %>% dplyr::rename(sp2 = Plant, fam2 = Family, col2 = color_human), by = "sp2") %>%
  mutate(
    same_fam = as.integer(fam1 == fam2),
    same_col = as.integer(col1 == col2)
  )
write.csv(pairs_df, file.path(OUT_SCH, "01_schoener_vsechny_pary_transekty.csv"), row.names = FALSE)

# Permutation test: do same-family or same-colour pairs overlap more than random?
n_perm <- 999
obs_diff_fam <- mean(pairs_df$Schoener[pairs_df$same_fam == 1]) -
                mean(pairs_df$Schoener[pairs_df$same_fam == 0])
obs_diff_col <- mean(pairs_df$Schoener[pairs_df$same_col == 1]) -
                mean(pairs_df$Schoener[pairs_df$same_col == 0])

perm_fam <- numeric(n_perm)
perm_col <- numeric(n_perm)
all_spp  <- sp_traits$Plant
fam_vec  <- sp_traits$Family
col_vec  <- sp_traits$color_human

for (b in seq_len(n_perm)) {
  sh_fam <- setNames(sample(fam_vec), all_spp)
  sh_col <- setNames(sample(col_vec), all_spp)
  sf <- sh_fam[pairs_df$sp1] == sh_fam[pairs_df$sp2]
  sc <- sh_col[pairs_df$sp1] == sh_col[pairs_df$sp2]
  perm_fam[b] <- mean(pairs_df$Schoener[sf]) - mean(pairs_df$Schoener[!sf])
  perm_col[b] <- mean(pairs_df$Schoener[sc]) - mean(pairs_df$Schoener[!sc])
}

tab_perm <- data.frame(
  comparison   = c("Same family vs. Different family", "Same colour vs. Different colour"),
  n_same       = c(sum(pairs_df$same_fam == 1), sum(pairs_df$same_col == 1)),
  n_diff       = c(sum(pairs_df$same_fam == 0), sum(pairs_df$same_col == 0)),
  mean_same    = round(c(mean(pairs_df$Schoener[pairs_df$same_fam == 1]),
                         mean(pairs_df$Schoener[pairs_df$same_col == 1])), 4),
  mean_diff    = round(c(mean(pairs_df$Schoener[pairs_df$same_fam == 0]),
                         mean(pairs_df$Schoener[pairs_df$same_col == 0])), 4),
  obs_diff     = round(c(obs_diff_fam, obs_diff_col), 4),
  p_perm_2tail = signif(c((sum(abs(perm_fam) >= abs(obs_diff_fam)) + 1) / (n_perm + 1),
                          (sum(abs(perm_col) >= abs(obs_diff_col)) + 1) / (n_perm + 1)), 4),
  stringsAsFactors = FALSE
)
write.csv(tab_perm, file.path(OUT_SCH, "02_permutacni_test_celed_vs_barva.csv"), row.names = FALSE)
print(tab_perm)

# Null model: randomly shift each species' contiguous flowering window inside
# the observed season while keeping its duration and curve shape intact
shift_curve_random <- function(v) {
  nz <- which(v > 0)
  if (length(nz) == 0) return(v)
  start_idx <- min(nz); end_idx <- max(nz)
  win_len   <- end_idx - start_idx + 1
  n_tot     <- length(v)
  max_start <- n_tot - win_len + 1
  if (max_start <= 1) return(v)
  new_start <- sample.int(max_start, 1)
  out <- numeric(n_tot)
  out[new_start:(new_start + win_len - 1)] <- v[start_idx:end_idx]
  out
}

tab_sites <- do.call(rbind, lapply(sites, function(s) {
  P <- site_matrices[[s]]
  obs_mean  <- mean_schoener_mat(P)
  null_vals <- replicate(n_perm, mean_schoener_mat(t(apply(P, 1, shift_curve_random))))
  null_mean <- mean(null_vals)
  null_sd   <- sd(null_vals)
  data.frame(
    Site       = s,
    n_species  = nrow(P),
    n_pairs    = nrow(P) * (nrow(P) - 1) / 2,
    obs_mean_D = round(obs_mean, 4),
    null_mean  = round(null_mean, 4),
    null_sd    = round(null_sd, 4),
    SES        = round(ifelse(null_sd > 0, (obs_mean - null_mean) / null_sd, 0), 3),
    p_2tail    = signif((sum(abs(null_vals - null_mean) >= abs(obs_mean - null_mean)) + 1) / (n_perm + 1), 4),
    stringsAsFactors = FALSE
  )
}))
tab_sites <- tab_sites[order(-tab_sites$SES), ]
write.csv(tab_sites, file.path(OUT_SCH, "03_nulovy_model_biotopy_SES.csv"), row.names = FALSE)
print(tab_sites)

# Publication figure: SES across the 7 alpine habitats
png(file.path(OUT_SCH, "Fig_Schoener_SES_7_biotopu.png"), width = 2200, height = 1400, res = 300)
par(mar = c(5, 8.5, 3, 2), las = 1, family = "sans")
ord   <- tab_sites[order(tab_sites$SES), ]
cols  <- ifelse(ord$SES > 1.96, "#B2182B", ifelse(ord$SES < -1.96, "#2166AC", "grey50"))
y_pos <- seq_len(nrow(ord))
plot(ord$SES, y_pos, pch = 16, cex = 1.6, col = cols,
     xlim = range(c(ord$SES, -2.5, 2.5)), ylim = c(0.5, nrow(ord) + 0.5),
     yaxt = "n", xlab = "Standardized Effect Size (SES) of phenological overlap", ylab = "",
     main = "Phenological overlap vs. null model across 7 alpine habitats")
abline(v = 0, lty = 1, col = "grey40")
abline(v = c(-1.96, 1.96), lty = 2, col = "grey60")
segments(0, y_pos, ord$SES, y_pos, col = cols, lwd = 2.4)
axis(2, at = y_pos, labels = paste0(ord$Site, " (n=", ord$n_species, ")"), cex.axis = 0.9)
legend("bottomright",
       legend = c("Aggregated (SES > 1.96)", "Random", "Segregated (SES < -1.96)"),
       col = c("#B2182B", "grey50", "#2166AC"), pch = 16, lwd = 2, bty = "n", cex = 0.85)
dev.off()

# Save R & package versions for full reproducibility
writeLines(capture.output(sessionInfo()), file.path(OUT_BASE, "session_info.txt"))

cat("\n==============================================================================\n")
cat("DONE! All outputs saved to:\n  ", OUT_BASE, "\n")
cat("==============================================================================\n")