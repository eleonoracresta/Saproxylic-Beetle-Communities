################################################################################
## Saproxylic beetle communities in PNALM beech forests
## Family-level data, two seasons (2024 + 2025), 4 localities x 2 management
################################################################################

## 0. Packages & data
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(iNEXT)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(ggplot2)
library(patchwork)

set.seed(1)

raw <- read.csv("PNALM_saproxylic_raw_2024_2025.csv", stringsAsFactors = FALSE)

dat <- raw %>%
  group_by(Year, Site, Mgmt, ID_trap, Code, Family, Saproxylic) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  mutate(Year  = factor(Year),
         Site  = factor(Site),
         Mgmt  = factor(Mgmt, levels = c("managed", "old-growth")),
         Count = as.numeric(Count))

## saproxylic subset
sx <- dat %>% filter(Saproxylic == "yes")

N <- sum(sx$Count)                                              
M <- sx %>% distinct(Year, Site, Mgmt, ID_trap) %>% nrow()
cat("Saproxylic individuals N =", N, " | trap-year units M =", M,
    " | families =", n_distinct(sx$Family), "\n")

################################################################################
## 1. COMMUNITY STRUCTURE: RD%, f%, RII  (Tsagkarakis et al. 2018)
##    RD% = ni/N*100 ; f% = mi/M*100 ; RII = (ni/N)*(mi/M)*100
################################################################################
rii <- sx %>%
  group_by(Family) %>%
  summarise(ni = sum(Count),
            mi = n_distinct(interaction(Year, Site, Mgmt, ID_trap)[Count > 0]),
            .groups = "drop") %>%
  mutate(RD  = ni / N * 100,
         f   = mi / M * 100,
         RII = (ni / N) * (mi / M) * 100,
         Dominance  = case_when(RD > 10 ~ "dominant",
                                RD >= 5 ~ "influent",
                                TRUE    ~ "recedent"),
         Importance = case_when(RII > 10   ~ "very frequent",
                                RII >= 0.1 ~ "frequent",
                                RII >= 0.003 ~ "occasional",
                                TRUE       ~ "rare")) %>%
  arrange(desc(ni))

print(as.data.frame(rii), row.names = FALSE)
cat("\nDominance classes:\n");  print(table(rii$Dominance))
cat("\nImportance classes:\n"); print(table(rii$Importance))


## Rank-abundance plot (Figure 1)
rank_df <- rii %>%
  arrange(desc(ni)) %>%
  mutate(rank = row_number(),
         RD   = ni / N * 100,
         top3 = rank <= 3)

p_rank <- ggplot(rank_df, aes(rank, ni, fill = top3)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = c(`FALSE` = "#83B5D3", `TRUE` = "#005F96"), guide = "none") +
  scale_y_log10(limits = c(0.5, max(rank_df$ni) * 55),
                breaks = scales::trans_breaks("log10", function(x) 10^x),
                labels = scales::trans_format("log10", scales::math_format(10^.x)),
                expand = expansion(mult = c(0, 0))) +
    geom_text(aes(label = sprintf("%s (%s%%)", Family,
                                ifelse(RD >= 1,  formatC(RD, format = "f", digits = 0),
                                       ifelse(RD >= 0.1, formatC(RD, format = "f", digits = 1),
                                              formatC(RD, format = "f", digits = 2))))),
            angle = 90, hjust = 0, nudge_y = 0.05, size = 2.5) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 26),
                     expand = expansion(add = c(0.6, 0.6))) +
  labs(x = "Family rank",
       y = "Number of individuals (log scale)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())
ggsave("fig_rank_abundance.png", p_rank, width = 7, height = 4.6, dpi = 300)

################################################################################
## 2. SAMPLING COMPLETENESS: iNEXT rarefaction / extrapolation (q = 0, family)
##    Two assemblages compared: saproxylic vs non-saproxylic families.
################################################################################

## family abundance vectors for each assemblage
ab_sap  <- dat %>% filter(Saproxylic == "yes") %>%
  group_by(Family) %>% summarise(n = sum(Count), .groups = "drop") %>% pull(n, Family)
ab_nsap <- dat %>% filter(Saproxylic == "no")  %>%
  group_by(Family) %>% summarise(n = sum(Count), .groups = "drop") %>% pull(n, Family)

inext_in <- list(Saproxylic = as.numeric(ab_sap), `Non-saproxylic` = as.numeric(ab_nsap))
raref <- iNEXT(inext_in, q = 0, datatype = "abundance",
               endpoint = 2 * max(sum(ab_sap), sum(ab_nsap)))

print(raref$DataInfo)
print(raref$AsyEst)

est <- raref$iNextEst$size_based

## the observed row goes in both segments so the solid and dashed lines join
rare <- est %>% filter(Method %in% c("Rarefaction", "Observed"))
extr <- est %>% filter(Method %in% c("Observed", "Extrapolation"))
obs  <- est %>% filter(Method == "Observed")

cols_inext <- c("#D55E00", "#0072B2")

p_raref <- ggplot(est, aes(x = m, y = qD, colour = Assemblage, fill = Assemblage)) +
  geom_ribbon(aes(ymin = qD.LCL, ymax = qD.UCL), alpha = 0.2, colour = NA) +
  geom_line(data = rare, linewidth = 0.5, linetype = "solid") +
  geom_line(data = extr, linewidth = 0.5, linetype = "dashed") +
  geom_point(data = obs, aes(shape = Assemblage), size = 2.2) +
  scale_colour_manual(values = cols_inext) +
  scale_fill_manual(values = cols_inext) +
  scale_shape_manual(values = c(16, 16)) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Number of individuals", y = "Family richness") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        legend.title    = element_blank(),
        legend.text     = element_text(size = 10),
        legend.key.size = unit(0.9, "lines"))

ggsave("fig_rarefaction.png", p_raref, width = 6.5, height = 4.3, dpi = 300)

################################################################################
## 3. ALPHA DIVERSITY (classic indices) + mixed models
################################################################################
## trap-year x family matrix
mat <- sx %>%
  select(Year, Site, Mgmt, ID_trap, Code, Count) %>%
  pivot_wider(names_from = Code, values_from = Count, values_fill = 0)
meta <- mat %>% select(Year, Site, Mgmt, ID_trap)
comm <- as.matrix(mat %>% select(-Year, -Site, -Mgmt, -ID_trap))

alpha <- meta %>%
  mutate(Richness = rowSums(comm > 0),
         Abund    = rowSums(comm),
         Shannon  = diversity(comm, "shannon"),
         Simpson  = diversity(comm, "simpson"))   # Gini-Simpson 1 - D

cat("\nAlpha means by management:\n")
print(alpha %>% group_by(Mgmt) %>%
        summarise(across(c(Richness, Abund, Shannon, Simpson), mean)))

m_ri <- glmmTMB(Richness ~ Mgmt + Year + (1 | Site), family = poisson,  data = alpha)
m_ab <- glmmTMB(Abund    ~ Mgmt + Year + (1 | Site), family = nbinom2,  data = alpha)
m_sh <- glmmTMB(Shannon  ~ Mgmt + Year + (1 | Site), data = alpha)
m_si <- glmmTMB(Simpson  ~ Mgmt + Year + (1 | Site), data = alpha)

cat("\n--- Richness Poisson dispersion check (DHARMa) ---\n")
testDispersion(simulateResiduals(m_ri))

cat("\n--- Richness (nbinom2) ---\n");     print(summary(m_ri)); plot(simulateResiduals(m_ri))
cat("\n--- Activity-density (nbinom2) ---\n"); print(summary(m_ab)); plot(simulateResiduals(m_ab))
cat("\n--- Shannon (LMM) ---\n");          print(summary(m_sh))
cat("\n--- Gini-Simpson (LMM) ---\n");     print(summary(m_si))

m_int <- glmmTMB(Richness ~ Mgmt * Year + (1 | Site), family = poisson, data = alpha)
cat("\n--- Richness Mgmt*Year interaction check ---\n"); print(summary(m_int))

cat("\n--- EMMs: management ---\n")
print(emmeans(m_ri, ~ Mgmt, type = "response"))
print(emmeans(m_ab, ~ Mgmt, type = "response"))
print(emmeans(m_sh, ~ Mgmt))
print(emmeans(m_si, ~ Mgmt))

## --- Figure 3: alpha-diversity boxplots, managed vs old-growth -------------
MAN <- "#CC3333"; OG <- "#669933"

alpha_long <- alpha %>%
  select(Mgmt, Year, Richness, Shannon, Simpson, Abund) %>%
  pivot_longer(c(Richness, Shannon, Simpson, Abund),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(recode(Metric,
                                Richness = "Family richness",
                                Shannon  = "Shannon (H')",
                                Simpson  = "Gini-Simpson (1 - D)",
                                Abund    = "Activity-density"),
                         levels = c("Family richness", "Shannon (H')",
                                    "Gini-Simpson (1 - D)", "Activity-density")))

p_lab <- tibble(
  Metric = factor(c("Family richness", "Shannon (H')",
                    "Gini-Simpson (1 - D)", "Activity-density"),
                  levels = levels(alpha_long$Metric)),
  lab = c("p = 0.25", "p = 0.05", "p = 0.58", "p = 0.88"))

YR <- c(`2024` = "grey40", `2025` = "grey40")

p_alpha <- ggplot(alpha_long, aes(Mgmt, Value, fill = Mgmt)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85, colour = "grey25") +
  geom_jitter(aes(shape = factor(Year)), width = 0.12, height = 0,
              size = 1.6, stroke = 0.5, colour = "grey25", fill = "#F2F2F2") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(data = p_lab, aes(x = 1.5, y = Inf, label = lab),
            inherit.aes = FALSE, vjust = 1.4, size = 3, fontface = "italic",
            colour = "grey40") +
  scale_fill_manual(values = c(managed = MAN, `old-growth` = OG), guide = "none") +
  scale_shape_manual(values = c(`2024` = 21, `2025` = 24), name = "Year") +
  scale_colour_manual(values = YR, name = "Year") +
  scale_x_discrete(labels = c(managed = "Managed", `old-growth` = "Old-growth")) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "right",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold", size = 10))
ggsave("fig_alpha_boxplots.png", p_alpha, width = 11, height = 4, dpi = 300)

################################################################################
## 4. BETA DIVERSITY: Bray-Curtis, PERMANOVA, betadisper, NMDS
################################################################################
comm_bc <- comm[, colSums(comm) > 0, drop = FALSE]
d_bc <- vegdist(comm_bc, method = "bray")

cat("\n--- betadisper Management ---\n"); print(anova(betadisper(d_bc, meta$Mgmt)))
cat("\n--- betadisper Site ---\n");       print(anova(betadisper(d_bc, meta$Site)))
cat("\n--- betadisper Year ---\n");       print(anova(betadisper(d_bc, meta$Year)))

## PERMANOVA: Year (control) -> Site -> Management (management tested last)
cat("\n--- PERMANOVA: Year + Site + Management (by terms) ---\n")
print(adonis2(comm_bc ~ Year + Site + Mgmt, data = meta,
              method = "bray", permutations = 9999, by = "terms"))

h <- how(nperm = 9999, blocks = meta$Site)
cat("\n--- PERMANOVA: Management | Site block ---\n")
print(adonis2(comm_bc ~ Mgmt, data = meta, method = "bray",
              permutations = h, by = "terms"))

## NMDS
nmds <- metaMDS(comm_bc, distance = "bray", trymax = 100, autotransform = FALSE)
cat("\nNMDS stress:", round(nmds$stress, 3), "\n")
scr <- as.data.frame(scores(nmds, display = "sites")) %>% bind_cols(meta)

## NMDS plot (Figure 4): management (left) and locality (right)
pal_site <- c(CM = "#6699CC", CP = "darkolivegreen3", CV = "#E69F00", LM = "#CC99CC")
pal_mgmt <- c(managed = "#CC3333", `old-growth` = "#669933")
stress_lab <- paste0("Stress = ", formatC(nmds$stress, format = "f", digits = 3))

## left: coloured by management
p_m <- ggplot(scr, aes(NMDS1, NMDS2, colour = Mgmt)) +
  stat_ellipse(
    aes(group = Mgmt, colour = Mgmt, fill = Mgmt),
    geom = "polygon",
    alpha = 0.12,
    linewidth = 0.4
  ) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_colour_manual(values = pal_mgmt, name = "Management",
                      labels = c(managed = "Managed", `old-growth` = "Old-growth")) +
  scale_fill_manual(values = pal_mgmt, guide = "none") +
  annotate("text", x = Inf, y = -Inf, label = stress_lab,
           hjust = 1.1, vjust = -0.8, size = 3, fontface = "italic", colour = "grey40") +
  labs(subtitle = "By management") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())

## right: coloured by locality
p_s <- ggplot(scr, aes(NMDS1, NMDS2, colour = Site)) +
  stat_ellipse(
    aes(group = Site, colour = Site, fill = Site),
    geom = "polygon",
    alpha = 0.12,
    linewidth = 0.4
  ) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_colour_manual(values = pal_site, name = "Locality") +
  scale_fill_manual(values = pal_site, guide = "none") +
  annotate("text", x = Inf, y = -Inf, label = stress_lab,
           hjust = 1.1, vjust = -0.8, size = 3, fontface = "italic", colour = "grey40") +
  labs(subtitle = "By locality") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave("fig_nmds.png", p_m + p_s, width = 11, height = 5, dpi = 300)

################################################################################
## 5. RELATIVE COMPOSITION by locality x management (stacked bars, top families)
################################################################################
top <- rii %>% slice_max(ni, n = 7) %>% pull(Family)
fam_levels <- c(top, "Other")   # keep abundance order in the stack and legend

comp <- sx %>%
  mutate(Fam2 = factor(ifelse(Family %in% top, Family, "Other"), levels = fam_levels)) %>%
  group_by(Site, Mgmt, Fam2, .drop = FALSE) %>%
  summarise(n = sum(Count), .groups = "drop") %>%
  group_by(Site, Mgmt) %>% mutate(prop = n / sum(n)) %>% ungroup() %>%
  mutate(Mgmt = factor(Mgmt, levels = c("managed", "old-growth")))


pal_fam <- c("#6699CC", "#E69F00", "#669933", "#CC99CC",
             "skyblue1", "tomato3", "gold1", "gray85")
names(pal_fam) <- fam_levels

p_comp <- ggplot(comp, aes(Mgmt, prop, fill = Fam2)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  facet_grid(~ Site, switch = "x") +           # localities side by side, two bars each
  scale_fill_manual(values = pal_fam, name = "Family") +
  scale_x_discrete(labels = c(managed = "Managed", `old-growth` = "Old-growth")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Relative composition") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"),
        legend.text = element_text(face = "italic"),
        panel.spacing = unit(0.4, "lines"), axis.text.x = element_text(size = 9))
ggsave("figS1_composition.png", p_comp, width = 9, height = 4.8, dpi = 300)
