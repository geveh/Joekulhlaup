################################################################################
## 11_candidate_lakes.R -- analysed vs. excluded candidate lakes
## Which ice-dammed lakes of the GLOF database were analysed, which were excluded,
## and why? Uses data/candidate_lakes.RDS and data/ice_events_all.RDS from
## 01_prepare_data.R (run 01 first).
##
## IMPORTANT for the interpretation: we mapped all detectable
## jokulhlaups only for the analysed lakes. Excluded lakes were not searched
## systematically, so their number of jokulhlaups and recurrence intervals in the
## database are lower bounds that depend on our search effort, not on the lakes.
## Therefore:
##  - glacier area, latitude and region (independent of search effort) are
##    compared for all groups;
##  - mapped lake area and number of mapped jokulhlaups are compared only between
##    analysed lakes and lakes that we examined but found fewer than MIN_EVENTS
##    jokulhlaups at, and only in Europe and High Mountain Asia, where all
##    reported jokulhlaups were mapped and gaps were filled.
##
## Groups (by what was done, not by list membership):
##  analysed            >= MIN_EVENTS mapped, complete
##  mapping stopped     in LAKES_INCOMPLETE and >= 1 jokulhlaup mapped
##  examined, < 8 found 1 to MIN_EVENTS - 1 mapped, not in LAKES_INCOMPLETE
##  not examined        no jokulhlaup mapped (incl. lakes in LAKES_INCOMPLETE
##                      without any mapping)
##  excluded manually   LAKES_EXCLUDE_MANUAL (reasons in 00_config.R)
##
## Outputs: results/candidate_lakes_table.csv   (Supplementary Table, one row per lake)
##          results/candidate_counts_region.csv (lakes per region and group; Fig. 2)
##          results/candidate_comparison.csv    (medians and IQR per group)
##          figures/candidate_lakes.pdf/.svg    (Extended Data Figure)
################################################################################

if (!exists("SF_TEST")) source("00_config.R")
library(patchwork)

COMPLETE_REGIONS <- c("Iceland", "Scandinavia", "Central Europe",
                      "Asia, Central", "Asia, South West", "Asia, South East")

GROUP_LEVELS <- c("analysed", "mapping stopped", "examined, < 8 found",
                  "not examined", "excluded manually")
# Group names on two lines for the x axes of panels b and c (ggtext markdown)
# Labels shown in the figure (same wording as Supplementary Table 3 and the text;
# the group values in the csv stay unchanged)
GROUP_MD <- setNames(c("analysed", "mapping<br>not<br>completed", "examined,<br>&lt; 8<br>found",
                       "not<br>mapped", "excluded<br>manually"), GROUP_LEVELS)
GROUP_TXT <- setNames(c("analysed", "mapping not completed", "examined, < 8 found",
                        "not mapped", "excluded manually"), GROUP_LEVELS)   # legend of panel a
# readable region names for panel a (database names stay in the tables)
REGION_TXT <- c("Asia, Central" = "Central Asia", "Asia, South West" = "South West Asia",
                "Asia, South East" = "South East Asia", "Caucasus, Middle East" = "Caucasus and Middle East",
                "Western Canada and USA" = "Western Canada and USA")
region_txt <- function(x) ifelse(x %in% names(REGION_TXT), REGION_TXT[x], x)
GROUP_COLS <- setNames(c("navy", "#6baed6", "grey55", "grey85", "darkred"), GROUP_LEVELS)

manual_reason <- c(
  "Lago Argentino" = "fjord closure, not an ice-dammed lake in the classical sense",
  "n622"           = "slow drainage over months, not a sudden outburst")

# ---- Data -----------------------------------------------------------------------

# Greenland entries have no Major_RGI_Region in the database (all of them come
# from sheet RGI60_05_GreenlandPeriphery); entries without RGI ID or lake name
# are merged by 01 into one "lake" per glacier (e.g. "NA: NA") and are flagged.
cand <- readRDS(file.path(DIRS$data, "candidate_lakes.RDS")) %>%
  mutate(Major_RGI_Region = coalesce(Major_RGI_Region, "Greenland Periphery"),
         unidentified = is.na(RGI_Glacier_Id) | is.na(Lake))
message("Candidates without RGI ID or lake name (possibly several lakes merged): ",
        sum(cand$unidentified))

# Glacier area (km2, from the RGI attribute stored in the database): first
# non-missing value per lake
glacier <- readRDS(file.path(DIRS$data, "ice_events_all.RDS")) %>%
  mutate(glacier_area = suppressWarnings(as.numeric(RGI_Glacier_Area))) %>%
  group_by(glacier_and_lake) %>%
  summarise(glacier_area = first(na.omit(glacier_area)),
            n_events_db_all = n(),            # all entries, any year (incl. before 1984)
            .groups = "drop")

cand <- cand %>%
  left_join(glacier, by = "glacier_and_lake") %>%
  mutate(
    group = case_when(
      exclusion_reason == "included"                          ~ "analysed",
      exclusion_reason == "excluded manually"                 ~ "excluded manually",
      n_mapped == 0                                           ~ "not examined",
      exclusion_reason == "jokulhlaups not completely mapped" ~ "mapping stopped",
      TRUE                                                    ~ "examined, < 8 found"),
    group = factor(group, levels = GROUP_LEVELS),
    inventory_complete = Major_RGI_Region %in% COMPLETE_REGIONS,
    reason_text = case_when(
      group == "analysed"          ~ "",
      group == "excluded manually" ~ coalesce(manual_reason[Lake], "excluded manually"),
      group == "mapping stopped"   ~ "mapping stopped for lack of time",
      group == "not examined"      ~ "jokulhlaups not mapped",
      TRUE                         ~ paste0("fewer than ", MIN_EVENTS, " jokulhlaups mapped")))

message("Candidate lakes: ", nrow(cand))
print(count(cand, group))

# ---- Tables ---------------------------------------------------------------------

table_out <- cand %>%
  transmute(Region = Major_RGI_Region, Mountain_range = Mountain_range_Region,
            RGI_Glacier_Id, Lake, Longitude = round(Longitude, 4), Latitude = round(Latitude, 4),
            Glacier_area_km2 = round(glacier_area, 2),
            Jokulhlaups_in_database_1984_2025 = n_events_db,
            Jokulhlaups_mapped = n_mapped,
            Median_mapped_area_before_km2 = round(median_area_before / 1e6, 3),
            Group = group, Reason = reason_text,
            Unidentified = unidentified) %>%
  arrange(Region, Group, RGI_Glacier_Id, Lake)
write_csv(table_out, file.path(DIRS$results, "candidate_lakes_table.csv"))

counts <- cand %>%
  count(Major_RGI_Region, group, .drop = FALSE) %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
  mutate(candidates = rowSums(across(all_of(GROUP_LEVELS)))) %>%
  filter(candidates > 0) %>%
  arrange(desc(candidates))
write_csv(counts, file.path(DIRS$results, "candidate_counts_region.csv"))
print(counts, width = Inf)

med_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  q <- quantile(x, c(0.25, 0.5, 0.75))
  sprintf("%.3g (IQR: %.3g-%.3g)", q[2], q[1], q[3])
}

# Attributes independent of search effort: all groups, all regions
comp_all <- cand %>%
  group_by(group) %>%
  summarise(n_lakes = n(),
            n_with_glacier_area = sum(!is.na(glacier_area)),
            glacier_area_km2 = med_iqr(glacier_area),
            abs_latitude = med_iqr(abs(Latitude)),
            .groups = "drop") %>%
  mutate(subset = "all regions")

# Same within Alaska only (where most of the excluded lakes are)
comp_alaska <- cand %>%
  filter(Major_RGI_Region == "Alaska") %>%
  group_by(group) %>%
  summarise(n_lakes = n(),
            n_with_glacier_area = sum(!is.na(glacier_area)),
            glacier_area_km2 = med_iqr(glacier_area),
            abs_latitude = med_iqr(abs(Latitude)),
            .groups = "drop") %>%
  mutate(subset = "Alaska")

# Attributes that depend on search effort: only examined lakes in regions where
# all reported jokulhlaups were mapped
comp_complete <- cand %>%
  filter(inventory_complete, group %in% c("analysed", "examined, < 8 found")) %>%
  group_by(group) %>%
  summarise(n_lakes = n(),
            n_with_glacier_area = sum(!is.na(glacier_area)),
            glacier_area_km2 = med_iqr(glacier_area),
            abs_latitude = med_iqr(abs(Latitude)),
            jokulhlaups_mapped = med_iqr(n_mapped),
            median_area_before_km2 = med_iqr(median_area_before / 1e6),
            .groups = "drop") %>%
  mutate(subset = "Europe and High Mountain Asia, examined lakes only")

comparison <- bind_rows(comp_all, comp_alaska, comp_complete) %>%
  relocate(subset)
write_csv(comparison, file.path(DIRS$results, "candidate_comparison.csv"))
print(comparison, width = Inf)

# ---- Figure (Extended Data) -----------------------------------------------------

# a) Lakes per region and group
region_order <- counts$Major_RGI_Region
pa <- ggplot(cand %>% mutate(Major_RGI_Region = factor(region_txt(Major_RGI_Region), levels = rev(region_txt(region_order)))),
             aes(y = Major_RGI_Region, fill = group)) +
  geom_bar(width = 0.7, colour = "white", linewidth = 0.1) +
  scale_fill_manual(values = GROUP_COLS, limits = GROUP_LEVELS, labels = GROUP_TXT, name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Candidate lakes", y = NULL) +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.key.size = unit(3, "mm")) +
  guides(fill = guide_legend(nrow = 3))

# b) Glacier area by group (all regions); x labels on two lines with n
nb_lab <- cand %>% filter(!is.na(glacier_area)) %>% count(group) %>%
  mutate(lab = paste0(GROUP_MD[as.character(group)], "<br>(n = ", n, ")"))
pb <- ggplot(cand %>% filter(!is.na(glacier_area)), aes(group, glacier_area)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.25, colour = "grey30") +
  geom_jitter(aes(colour = group), width = 0.15, height = 0, size = 0.5, alpha = 0.6,
              show.legend = FALSE) +
  scale_colour_manual(values = GROUP_COLS, limits = GROUP_LEVELS) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_x_discrete(labels = setNames(nb_lab$lab, nb_lab$group)) +
  labs(x = NULL, y = "Glacier area [km<sup>2</sup>]") +
  md_axes() + theme(axis.text.x = ggtext::element_markdown())

# c) Median mapped pre-jokulhlaup lake area, examined lakes in Europe and HMA
pc_dat <- cand %>%
  filter(inventory_complete, group %in% c("analysed", "examined, < 8 found"),
         !is.na(median_area_before)) %>%
  mutate(group = droplevels(group))
n_lab <- pc_dat %>% count(group) %>%
  mutate(lab = paste0(GROUP_MD[as.character(group)], "<br>(n = ", n, ")"))
pc <- ggplot(pc_dat, aes(group, median_area_before / 1e6)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.25, colour = "grey30") +
  geom_jitter(aes(colour = group), width = 0.15, height = 0, size = 0.5, alpha = 0.6,
              show.legend = FALSE) +
  scale_colour_manual(values = GROUP_COLS, limits = GROUP_LEVELS) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_x_discrete(labels = setNames(n_lab$lab, n_lab$group)) +
  labs(x = NULL, y = "Median pre-j\u00f6kulhlaup lake area [km<sup>2</sup>]",
       subtitle = "Europe and High Mountain Asia") +
  md_axes() + theme(axis.text.x = ggtext::element_markdown())

fig <- (pa | (pb / pc)) + plot_layout(widths = c(1, 1.1)) +
  plot_annotation(tag_levels = "a")
save_fig(fig, "candidate_lakes", width = 180, height = 150)

message("Done. Check results/candidate_comparison.csv and figures/candidate_lakes.pdf")
