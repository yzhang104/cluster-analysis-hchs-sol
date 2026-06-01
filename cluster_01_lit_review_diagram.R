# This script creates figure 3
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(colorspace)
library(circlize)
library(RColorBrewer)
lit_table<-read.csv("data/literature_method_summary_2025.csv")%>%
  dplyr::filter(Drop!="Yes")

# extract the study popoulation main category
lit_table$study_population_main<-trimws(sub("\\s*\\(.*$", "", lit_table$study_population_category))
# extract AHI threshold if any was used

# Separate table to capture the study population modifiers
lit_table_study_population<-tibble(text = lit_table$study_population_category) %>%
  dplyr::mutate(
    # Grab the raw content inside the first (...) if present
    paren_text = stringr::str_match(text, "\\(([^)]*)\\)")[, 2],
    # Metric (AHI/REI/ODI) if present
    metric = stringr::str_extract(text, "\\b(AHI|REI|ODI)\\b"),
    # Operator: capture >= or > (allow spaces around)
    op = stringr::str_match(text, "\\b(?:AHI|REI|ODI)\\s*(>=|>)\\s*\\d+")[, 2],
    # Threshold number: ignores spaces after operator
    threshold = stringr::str_match(text, "\\b(?:AHI|REI|ODI)\\s*(?:>=|>)\\s*(\\d+)")[, 2] %>%
      as.integer(),
    # Standardized label (removes spacing differences)
    threshold_label = if_else(
      !is.na(metric) & !is.na(op) & !is.na(threshold),
      paste0(metric, op, threshold),
      NA_character_
    ),
    # Remove the metric/op/threshold from the parentheses to isolate modifiers text
    paren_minus_threshold = if_else(
      is.na(paren_text),
      NA_character_,
      str_trim(str_remove(paren_text, "\\b(?:AHI|REI|ODI)\\s*(?:>=|>)\\s*\\d+\\b"))
    ),
    # Normalize separators for easier keyword detection
    paren_minus_threshold = if_else(
      is.na(paren_minus_threshold),
      NA_character_,
      str_squish(str_replace_all(paren_minus_threshold, "[;/]", ","))
    ),
    # binary modifier flags
    mod_pediatric  = if_else(!is.na(paren_minus_threshold) & str_detect(paren_minus_threshold, "\\bpediatric\\b"), TRUE, FALSE),
    mod_treated    = if_else(!is.na(paren_minus_threshold) & str_detect(paren_minus_threshold, "\\btreated\\b"), TRUE, FALSE),
    mod_untreated  = if_else(!is.na(paren_minus_threshold) & str_detect(paren_minus_threshold, "\\buntreated\\b"), TRUE, FALSE),
    # a cleaned "modifiers" string (drops empty/just commas)
    modifiers = na_if(str_trim(str_replace_all(paren_minus_threshold, "^,|,$", "")), "")
  )

write.csv(lit_table_study_population,file="lit_table_study_population_threshold.csv",row.names = F)

# Define standard feature categories
core_features <- c("psg features", "comorbidities", "self-report symptoms",
                   "clinical assessment", "OSA treatment", "sociodemographic",
                   "anatomical features", "anthropometry", "health-related behavior")
# define clustering method grouping
method_group_tbl<-data.frame(methods=c("2step","bayesian profile regression","dpgmm","famd","gmm","hc","kmeans","kmodes","lca","lpa","multiple","network-based","other","pam","unspecified"),
                             groups=c("two-step","model-based and advanced","model-based and advanced","model-based and advanced","model-based and advanced","hierarchical","k-means/k-modes","k-means/k-modes","lca/lpa","lca/lpa","multiple","model-based and advanced","model-based and advanced","model-based and advanced","unspecified/unclear")
)
lit_table<-merge(lit_table,method_group_tbl, by.x="coded_clustering_method",by.y="methods",all.x = T)
# expand rows by individual feature category
df_long <- lit_table %>%
  mutate(coded_feature = str_to_lower(coded_feature)) %>% 
  rowwise() %>%
  mutate(feature_list = list(intersect(core_features, str_trim(unlist(str_split(coded_feature, ",")))))) %>%
  unnest(feature_list) %>%
  rename(feature_category = feature_list)

# circular chord diagram
# Aggregate counts for chords
chord_dat <- df_long %>%
  count(feature_category, coded_clustering_method, name = "value") %>%
  rename(from = feature_category,
         to   = coded_clustering_method)
# Define sectors and colors
features <- sort(unique(chord_dat$from))
methods  <- sort(unique(chord_dat$to))
sectors  <- c(features, methods)

feat_col <- colorspace::qualitative_hcl(length(features), palette = "Set 3")

meth_col <- colorspace::qualitative_hcl(length(methods), palette = "Dark 3")

grid_col <- setNames(c(feat_col, meth_col), sectors)

# Draw chord diagram
jpeg("figure3_clustering_chord_diagram.jpg", width = 2800, height = 2500, res = 300)

circos.clear()

circos.par(gap.after = c(
  rep(2, length(features) - 1), 10,  
  rep(2, length(methods)  - 1), 10
),
canvas.xlim = c(-1.4, 1.3),
canvas.ylim = c(-1.4, 1.3))

chordDiagram(
  x = chord_dat,
  grid.col = grid_col,
  transparency = 0.4,
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.1)
)

# Add sector labels
circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    sector.name <- get.cell.meta.data("sector.index")
    circos.text(
      x = get.cell.meta.data("xcenter"),
      y = get.cell.meta.data("ylim")[2] + 0.1,
      labels = sector.name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0.15, 0.5),
      cex = 1
    )
  },
  bg.border = NA
)
dev.off()