### Spatial GAM to analyze risk distribution across speed and vessel types ###

library(terra)
library(dplyr)
library(stringr)
library(mgcv)
library(emmeans)
library(ggplot2)
library(extrafont)
library(showtext)

### 1. Find raster files anywhere inside HRA folder


hra_dir <- "F:/Thesis/HRA"
outputs <- "F:/Thesis/SFBay_Mn_HRA/figures"

risk_rasters <- list.files(
  hra_dir,
  pattern = "^TOTAL_RISK_whales_.*multi_5-6-26\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

basename(risk_rasters)

# Remove any cumulative rasters for the analysis 
risk_rasters <- risk_rasters[!str_detect(risk_rasters, paste0(.Platform$file.sep, "All", .Platform$file.sep))]


### 2. Function: raster to cell-level data frame

raster_df <- function(raster) {
  
  r <- rast(raster)
  
  df <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  
  value_col <- setdiff(names(df), c("x", "y"))
  
  names(df)[names(df) == value_col] <- "risk"
  
  fname <- tools::file_path_sans_ext(basename(raster))
  
  combo <- str_match(
    fname,
    "^TOTAL_RISK_whales_(.*?)_multi_5-6-26"
  )[, 2]
  
  
  season <- str_extract(
    combo,
    regex("fall|spring|summer", ignore_case = TRUE)
  )
  
  vessel <- str_remove(
    combo,
    regex(season, ignore_case = TRUE)
  )
  
  df <- df %>%
    mutate(
      vessel = vessel,
      season = tolower(season)
    )
  
  return(df)
}

### 3. Build full raster-cell table of risk 

risk_cell_table <- bind_rows(
  lapply(risk_rasters, raster_df)
)

risk_cell_table <- risk_cell_table %>%
  mutate(
    vessel = factor(vessel),
    season = factor(season, levels = c("fall", "spring", "summer"))
  )

risk_cell_table <- risk_cell_table %>% unique()

summary(risk_cell_table)
table(risk_cell_table$vessel, risk_cell_table$season)

### 4. Subsample cells to reduce pseudoreplication/computing load
# samples 5,000 raster cells per vessel-season combination

set.seed(111)

n_per_group <- 5000

raster_selection <- risk_cell_table %>% select(x,y) %>% unique() %>% sample_n(n_per_group)

risk_sample <- merge(raster_selection, risk_cell_table) 

# risk_sample <- risk_cell_table %>% mutate(xy = paste0(x,",",y))

summary(risk_sample)
table(risk_sample$vessel, risk_sample$season)

# risk_sample_2 <- risk_cell_table %>%
# group_by(vessel, season) %>%
# group_modify(~ slice_sample(.x, n = min(n_per_group))) %>%
# ungroup()

risk_sample$cell_id <- factor(
  paste(risk_sample$x, risk_sample$y, sep = "_")
)


### 5. Fit spatial GAM to test vessel type * season
# with smoothing to account for broad spatial distribution

m_risk_re <- bam(
       risk ~ vessel * season +
           s(x, y, k = 400) +
           s(cell_id, bs = "re"),
       data = risk_sample,
       family = gaussian(),
       method = "fREML",
       discrete = TRUE
  )

summary(m_risk_re)
saveRDS(m_risk_re, file = "outputs/m_risk_re.rds")

m_risk_200 <- bam(
  risk ~ vessel * season + s(x, y, k = 200),
  data = risk_sample,
  family = gaussian(),
  method = "fREML",
  discrete = TRUE
)

summary(m_risk_200)
saveRDS(m_risk_200, file = "outputs/m_risk_re.rds")

m_risk_400 <- bam(
  risk ~ vessel * season + s(x, y, k = 400),
  data = risk_sample,
  family = gaussian(),
  method = "fREML",
  discrete = TRUE
)

summary(m_risk)
gam.check(m_risk)

### 6. Estimated marginal means and tukey

# EMMs from original model
emm_original <- emmeans(m_risk_200, ~ vessel * season)

# EMMs from model with cell random effect
emm_re <- emmeans(m_risk_re, ~ vessel * season)

# Compare the estimated means
summary(emm_original)
summary(emm_re)

# Compare pairwise contrasts
pairs(emm_original, adjust = "tukey")
pairs(emm_re, adjust = "tukey")

# Vessel differences within each season
emm_vessel_by_season <- emmeans(
  m_risk,
  pairwise ~ vessel | season,
  adjust = "tukey"
)

emm_vessel_by_season

emm_season_by_vessel <- emmeans(
  m_risk, 
  pairwise ~ season | vessel,
  adjust = "tukey")

# By season 
emm_season <- emmeans(
  m_risk,
  pairwise ~ season,
  adjust = "tukey"
)

emm_season


# Estimated marginal means for vessel x season
emm_interaction_200 <- emmeans(
  m_risk_200,
  ~ vessel * season
)

emm_interaction_400 <- emmeans(
  m_risk_400, 
  ~vessel * season
)

emm_interaction_df_200 <- as.data.frame(emm_interaction_200)
emm_interaction_df_400 <- as.data.frame(emm_interaction_400)


# Compare estimates
comparison <- dplyr::left_join(
  dplyr::select(
    emm_interaction_df_200,
    vessel, season,
    emm_interaction_df_200 = emmean
  ),
  dplyr::select(
    emm_interaction_df_400,
    vessel, season,
    emm_interaction_df_400 = emmean
  ),
  by = c("vessel", "season")
) %>%
  dplyr::mutate(
    difference = emm_interaction_df_400 - emm_interaction_df_200,
    absolute_difference = abs(difference)
  )

print(comparison, n = Inf)

emm_interaction_df <- as.data.frame(emm_interaction)

### 7. Visualizations - Plot model-estimated mean risk
emm_interaction_df$vessel <- gsub("HSF", "High-speed Ferry", emm_interaction_df$vessel)
emm_interaction_df$vessel <- gsub("TugTow", "Tug/Tow", emm_interaction_df$vessel)

emm_interaction_df$vessel <- factor(emm_interaction_df$vessel, levels = c("Pleasure", "Passenger", "Tug/Tow", "High-speed Ferry", "Cargo", "Tanker", "Cruise"))
emm_interaction_df$season <- factor(emm_interaction_df$season, levels = c("spring", "summer", "fall"))

season_colors <- c(
  "fall"   = "#fc8d59",
  "spring" = "#ffffbf",
  "summer" = "#91bfdb"
)

# Enable showtext and add Bahnschrift font
font_add(family = "Bahnschrift", regular = "C:/Windows/Fonts/BAHNSCHRIFT.TTF")
showtext_auto()

emm_interaction_plot <- ggplot(emm_interaction_df, aes(x = vessel, y = emmean, fill = season)) +
  geom_col(position = position_dodge()) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    position = position_dodge(width = 0.9),
    linewidth = 0.3, 
    width = 0.2
  ) +
  scale_fill_manual(values = season_colors) +
  scale_color_manual(values = season_colors)+
  labs(
    x = "Vessel Type",
    y = "Estimated Mean Risk",
    fill = "Season"
  ) +
  theme_bw(base_size = 28) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
        text = element_text(family = "Bahnschrift"), 
        panel.grid.major = element_line(linewidth = 0.33),
        panel.grid.minor = element_line(linewidth = 0.33))
  

ggsave("F:/Thesis/SFBay_Mn_HRA/figures/emm_interaction_plot.png", emm_interaction_plot, width = 6, height = 4, units = "in", dpi=300)

### 8. Visualize raw continuous risk distribution data??? 
# not going to include because it's kind of redundant when compared to figure 8
# though this one is continuous
# also need to worry about the y axis scale

ggplot(
  risk_sample,
  aes(
    x = risk,
    color = season,
    fill = season
  )
) +
  
  geom_density(
    alpha = 0.25,
    linewidth = 1 #smooth more
  ) +
  
  scale_fill_manual(values = season_colors) +
  scale_color_manual(values = season_colors)+
  
  facet_wrap(
    ~ vessel
  ) +
  
  labs(
    x = "Continuous modeled risk",
    y = "Relative Density",
    title = "Distribution of whale-vessel risk by vessel type and season"
  ) +
  
  theme_bw() +
  
  theme(
    panel.grid.minor = element_blank()
  )

### 9. Export csvs

write.csv(
  as.data.frame(emm_vessel_by_season$contrasts),
  "gam_posthoc_vesselbyseason.csv",
  row.names = FALSE
)

write.csv(as.data.frame(emm_season_by_vessel$contrasts), 
          "gam_posthoc_seasonbyvessel.csv", 
          row.names = FALSE)

write.csv(
  emm_interaction_df,
  "gam_emms_interaction.csv",
  row.names = FALSE
)

gam_summary <- summary(m_risk)
sink("gam_summary.txt")
print(gam_summary)
sink()
