rm(list=ls())
library(geosphere)
library(dplyr)
library(tidyr)
library(ggplot2)
library(circular)
library(emmeans)
#remotes::install_github("jvparidon/lmerMultiMember")
library(lmerMultiMember)
library(lmerTest)
library(forcats)
library(car)
library(jtools)
library(glmmTMB)
library(rptR)
library(Hotelling)
library(cowplot)
library(grid)
library(gridExtra)

plot_path <- ""

results_df1 <- read.csv("Partner_familiarity_stats_df_2026_upload.csv")


results_df1$experimental_release <- as.factor(results_df1$experimental_release)
results_df1$paired_release_n <- as.factor(results_df1$paired_release_n)
results_df_analysis <- results_df1[results_df1$release!=1,]

##########

all_pair_data <- results_df_analysis %>%
  filter(release %in% c(2, 4, 5))

pair_data <- all_pair_data%>%
  group_by(Pair_ID, experimental_release) %>%
  dplyr::summarise(
    across(c("bird", "partner", "Partner_old_new", "release_cond", "site", "paired_release_n",
             "time_homing_secs_together", "FB_swaps", "lead_entAB", "lead_entBA", "TE_sample_length", 
             "lead_diff", "abs_lead_diff", 
             "Mean_partner_distance", "Mean_partner_distance_leaving", "split_any","birdAB"), first),
    across(c("HEI", "HEI_leaving", "VVT"), mean),
    .groups = 'drop'
  )

#############

solo_data <- results_df_analysis %>%
  filter(release_cond == "solo") %>%
  left_join(
    results_df_analysis %>%
      mutate(release = release + 1) %>%   # shift forward
      select(bird, site, release, lead_entAB_prev = lead_entAB,
             lead_entBA_prev = lead_entBA, mean_dist_ahead_prev=mean_dist_ahead,
             lead_diff_prev=lead_diff, split_prev = split_any),
    by = c("bird", "site", "release")
  )
solo_data$solo_release_n <- as.factor(ifelse(solo_data$experimental_release==2, 1, 
                                             ifelse(solo_data$experimental_release==5, 2, NA)))


pair_summary_data <- bind_rows(
  results_df_analysis %>% 
    filter(release_cond == "solo" & experimental_release==2
    ) %>% 
    group_by(Pair_ID, bird) %>% 
    dplyr::summarise(h_speed = first(homing_speed), 
                     .groups = "drop") %>% 
    group_by(Pair_ID) %>% 
    mutate(bird_num = row_number()) %>% 
    pivot_wider(
      names_from = bird_num,
      values_from = c(bird, h_speed),
      names_glue = "bird{bird_num}_{.value}"
    ) %>%
    transmute(
      Pair_ID, bird = bird1_bird, partner = bird2_bird, 
      bird_speed = bird1_h_speed, partner_speed = bird2_h_speed
    ),
  results_df_analysis %>% 
    filter(release_cond == "solo" & experimental_release==2
    ) %>% 
    group_by(Pair_ID, bird) %>% 
    dplyr::summarise(h_speed = first(homing_speed), 
                     .groups = "drop") %>% 
    group_by(Pair_ID) %>% 
    mutate(bird_num = row_number()) %>% 
    pivot_wider(
      names_from = bird_num,
      values_from = c(bird, h_speed),
      names_glue = "bird{bird_num}_{.value}"
    ) %>%
    transmute(
      Pair_ID, bird = bird2_bird, partner = bird1_bird,
      bird_speed = bird2_h_speed, partner_speed = bird1_h_speed
    )
)%>% 
  left_join(
    results_df_analysis %>% 
      filter(release_cond != "solo" &
               !is.na(lead_entAB) &
               paired_release_n %in% c(2,3)) %>%
      select(bird, site, Pair_ID, partner, Partner_old_new, lead_entAB,
             lead_entBA, mean_dist_ahead
      ) %>%
      group_by(bird, site) %>% 
      dplyr::summarise(bird = first(bird),
                       site=first(site),
                       Pair_ID=first(Pair_ID),
                       partner=first(partner),
                       Partner_old_new = first(Partner_old_new),
                       mean_lead_entAB = mean(lead_entAB),
                       mean_lead_entBA = mean(lead_entBA),
                       mean_mean_dist_ahead=mean(mean_dist_ahead, na.rm=T))
    , by=c("Pair_ID", "bird", "partner"))
pair_summary_data <- pair_summary_data[!is.na(pair_summary_data$mean_lead_entAB),]

pair_summary_data$partner
pair_summary_data$bird_speed
pair_summary_data$site <- as.factor(pair_summary_data$site)
pair_summary_data$site
pair_summary_data$mean_lead_entAB
pair_summary_data$mean_lead_entBA

############# SPLITS


W_pair_split <- weights_from_vector(c(paste(pair_data$bird, 
                                            pair_data$partner, sep = ",")))
mod_split <- lmerMultiMember::glmer(split_any~site+Partner_old_new*
                                      paired_release_n
                                    + (1 | birds) + (1|Pair_ID), 
                                    memberships = list(birds = W_pair_split), 
                                    data = pair_data, 
                                    family = binomial)
summary(mod_split)

null_split <- lmerMultiMember::glmer(split_any~site+Partner_old_new + experimental_release 
                                     + (1 | birds) + (1|Pair_ID), 
                                     memberships = list(birds = W_pair_split), 
                                     data = pair_data, 
                                     family = binomial)
anova(mod_split, null_split)

null_split2 <- lmerMultiMember::glmer(split_any~site+experimental_release 
                                      + (1 | birds) + (1|Pair_ID), 
                                      memberships = list(birds = W_pair_split), 
                                      data = pair_data, 
                                      family = binomial)
anova(null_split, null_split2)
summary(null_split2)

emm_split <- emmeans(mod_split, ~ Partner_old_new*paired_release_n, by="paired_release_n")

split_summary <- results_df_analysis %>%
  filter(!is.na(partner_list_n)) %>%
  filter(!is.na(split_any)) %>%
  group_by(paired_release_n, Partner_old_new, split_any) %>%
  dplyr::summarise(count = n()/2, .groups = 'drop')

split_p <- ggplot(split_summary, aes(x = Partner_old_new, 
                                     y = count, 
                                     fill = as.character(split_any))) +
  geom_bar(stat = "identity", 
           position = "stack",  # Dodge for color separation
           color = "black") +  # Optionally add a border color
  scale_fill_manual(values = c("TRUE" = "red3", "FALSE" = "black"),
                    name = "", 
                    breaks = c("FALSE", "TRUE"),
                    labels=c( "No split", "Split")) +
  scale_x_discrete(
    labels = c(
      "Familiar" = "High-\nfamiliarity",
      "Unfamiliar" = "Low-\nfamiliarity"
    )
  )+
  facet_wrap(~ paired_release_n, 
             strip.position = "top") +  # Separate panels for Partner_old_new
  labs(
    x = "Paired release",
    y = "Number of pairs") +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(
    axis.title = element_text(size = 10, face = "plain"),
    axis.text = element_text(size=8), legend.text = element_text(size=9),
    axis.text.x = element_text(angle = 90, size = 8),
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
    legend.box.spacing = unit(0, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1))
split_p


############## HOMING EFFICIENCY BY SPLIT

HEI_split_p <- ggplot(all_pair_data, 
                      aes(x = as.character(split_any), 
                          y = HEI_incl_splitters, 
                          color = as.character(split_any))) +
  geom_boxplot() +
  #geom_point()+
  scale_color_manual(values = c("TRUE" = "red3", "FALSE" = "black"),
                     name = "", 
                     breaks = c("FALSE", "TRUE"),
                     labels=c( "No split", "Split")) +
  facet_wrap(~ paired_release_n, 
             strip.position = "bottom") +  # Separate panels for Partner_old_new
  labs(
    x = "Paired release",
    y = "Homing Efficiency\nIndex") +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x  = element_blank(),
             legend.position = "bottom",
             legend.key.size = unit(0.3, "cm"),
             legend.box.spacing = unit(0, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1))+
  ylim(0, 1)
HEI_split_p

mod_hei_split <- glmmTMB(HEI_incl_splitters~site+
                           split_any*paired_release_n
                         + (1 | bird) + (1|Pair_ID), 
                         family = beta_family(link = "logit"),
                         data = all_pair_data)
summary(mod_hei_split)

null_hei_split <- glmmTMB(HEI_incl_splitters~site+
                            split_any+paired_release_n
                          + (1 | bird) + (1|Pair_ID), 
                          family = beta_family(link = "logit"),
                          data = all_pair_data)
anova(mod_hei_split, null_hei_split)
null_hei_split2 <- glmmTMB(HEI_incl_splitters~site+
                             paired_release_n
                           + (1 | bird) + (1|Pair_ID), 
                           family = beta_family(link = "logit"),
                           data = all_pair_data)
anova(null_hei_split, null_hei_split2)

plot_grid(split_p, HEI_split_p,labels = c("A", "B"), ncol = 2)


########### MEAN PARTNER DISTANCE


pair_data$log_Mean_partner_distance <- log(pair_data$Mean_partner_distance)
pair_data$log_Mean_partner_distance_leaving <- log(pair_data$Mean_partner_distance_leaving)


W_pair_mpd <- weights_from_vector(c(paste(pair_data$bird, 
                                          pair_data$partner, sep = ",")))

mod_mpd <- lmerMultiMember::lmer(log_Mean_partner_distance~site+
                                   Partner_old_new*paired_release_n + split_any 
                                 + (1 | birds) + (1|Pair_ID), 
                                 memberships = list(birds = W_pair_mpd), 
                                 data = pair_data)

summary(mod_mpd)

null_mpd <- lmerMultiMember::lmer(log_Mean_partner_distance~site+
                                    Partner_old_new+paired_release_n + split_any 
                                  + (1 | birds) + (1|Pair_ID), 
                                  memberships = list(birds = W_pair_mpd), 
                                  data = pair_data)
anova(mod_mpd, null_mpd)

null_mpd2 <- lmerMultiMember::lmer(log_Mean_partner_distance~site+
                                     paired_release_n + split_any 
                                   + (1 | birds) + (1|Pair_ID), 
                                   memberships = list(birds = W_pair_mpd), 
                                   data = pair_data)
anova(null_mpd, null_mpd2)

emms_mpd <- emmeans(mod_mpd, ~ Partner_old_new*paired_release_n)
emm_pair_mpd <- pairs(emms_mpd, interaction = F,by = "paired_release_n")

emms_pair_mpd_df <- as.data.frame(emms_mpd)

p_mpd <- ggplot(emms_pair_mpd_df, 
                aes(x = as.numeric(as.character(paired_release_n)), 
                    y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(5), log(10), log(15), log(20), log(25), log(30)),  # Specify the y-axis breaks you want
    limits = c(log(4), log(34)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1,2,3),
    limits = c(0.8,3.2)
  )+
  geom_line(aes(group=Partner_old_new),lty=2, linewidth=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  labs(
    x = "Paired release",
    
    y = "Mean partner distance (m)",
    color = NULL      # Title for color legend
  )+
  guides(color="none")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))
p_mpd


W_pair_mpdleaving <- weights_from_vector(c(paste(pair_data$bird, 
                                                 pair_data$partner, sep = ",")))

mod_mpdleaving <- lmerMultiMember::lmer(log_Mean_partner_distance_leaving~site+
                                          Partner_old_new*paired_release_n + split_any
                                        + (1 | birds) + (1|Pair_ID), 
                                        memberships = list(birds = W_pair_mpdleaving), 
                                        data = pair_data)
summary(mod_mpdleaving)

mod_mpdleaving_add <- lmerMultiMember::lmer(log_Mean_partner_distance_leaving~site+
                                              Partner_old_new+paired_release_n + split_any
                                            + (1 | birds) + (1|Pair_ID), 
                                            memberships = list(birds = W_pair_mpdleaving), 
                                            data = pair_data)
anova(mod_mpdleaving, mod_mpdleaving_add)

null_mpdleaving <- lmerMultiMember::lmer(log_Mean_partner_distance_leaving~site+
                                           paired_release_n  + split_any
                                         + (1 | birds) + (1|Pair_ID), 
                                         memberships = list(birds = W_pair_mpdleaving), 
                                         data = pair_data)

anova(mod_mpdleaving_add, null_mpdleaving)
summary(mod_mpdleaving_add)

emms_mpdleaving <- emmeans(mod_mpdleaving, ~ Partner_old_new*paired_release_n)

emms_pair_mpdleaving_df <- as.data.frame(emms_mpdleaving)

p_mpdleaving <- ggplot(emms_pair_mpdleaving_df, aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(5), log(10), log(15), log(20), log(25), log(30)),  # Specify the y-axis breaks you want
    limits = c(log(4), log(34)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                     labels = c("High-familiarity", "Low-familiarity")) + 
  labs(
    x = "Paired release",
    y = "Initial decision-making:\nMean partner distance (m)",
    color = NULL      # Title for color legend
  )+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             legend.position = c(0.98, 0.98),  # top-right inside plot
             legend.justification = c("right", "top"),
             legend.background = element_rect(fill = 'white', color="transparent")
             
  )
p_mpdleaving

mpd_bxplt1 <- ggplot(pair_data, aes(x = Partner_old_new, 
                                    y = Mean_partner_distance, 
                                    color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  facet_wrap(~ paired_release_n,
             strip.position = "bottom") +  # Separate panels for Partner_old_new
  labs(y = "Mean partner distance (m)",
       x = "Paired release", color="Partner") +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_y_log10()+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x = element_text(angle = 90, size=8))

mpd_bxplt2 <- ggplot(pair_data, aes(x = Partner_old_new, 
                                    y = Mean_partner_distance_leaving, 
                                    color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  facet_wrap(~ paired_release_n,
             strip.position = "bottom") +  # Separate panels for Partner_old_new
  labs(y = "Initial decision-making:\nMean partner distance (m)",
       x = "Paired release", color="Partner") +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_y_log10()+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x = element_text(angle = 90, size=8))

plot_grid(mpd_bxplt1, mpd_bxplt2,labels = c("A", "B"), ncol = 2)

plot_grid(p_mpd, p_mpdleaving,labels = c("A", "B"), ncol = 2)


plot_grid(split_p, HEI_split_p, p_mpd, p_mpdleaving, ncol=2)
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))


fig1 <- plot_grid(split_p, HEI_split_p, p_mpd, p_mpdleaving, ncol=2)

#pdf(file = paste0(plot_path, "Figure1_revised.pdf"), width = 6.9, height = 5, family = "Helvetica") 
fig1
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
dev.off()
################## FRONT-BACK SWAPPING

pair_data$Rate_FB_swaps <- pair_data$FB_swaps/(pair_data$time_homing_secs_together/60)


ggplot(pair_data, aes(x = Partner_old_new, 
                      y = Rate_FB_swaps, 
                      color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  facet_wrap(~ paired_release_n,
             strip.position = "bottom") +  # Separate panels for Partner_old_new
  labs(y = "Front-Back Swaps per minute",
       x = "Paired release", color=NULL) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_y_log10()+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x = element_text(angle = 90, size=8))


W_pair_FB_swaps <- weights_from_vector(c(paste(pair_data$bird, 
                                               pair_data$partner, sep = ",")))

mod_FB_swaps <- lmerMultiMember::lmer(log(Rate_FB_swaps)~site+
                                        Partner_old_new*paired_release_n + split_any
                                      + (1 | birds) + (1|Pair_ID), 
                                      memberships = list(birds = W_pair_mpdleaving), 
                                      data = pair_data)
summary(mod_FB_swaps)

null_FB_swaps <- lmerMultiMember::lmer(log(Rate_FB_swaps)~site+
                                         Partner_old_new+paired_release_n + split_any
                                       + (1 | birds) + (1|Pair_ID), 
                                       memberships = list(birds = W_pair_mpdleaving), 
                                       data = pair_data)
anova(mod_FB_swaps, null_FB_swaps)
null_FB_swaps2 <- lmerMultiMember::lmer(log(Rate_FB_swaps)~site+
                                          paired_release_n + split_any
                                        + (1 | birds) + (1|Pair_ID), 
                                        memberships = list(birds = W_pair_mpdleaving), 
                                        data = pair_data)
anova(null_FB_swaps, null_FB_swaps2)

emms_fb <- emmeans(mod_FB_swaps, ~ Partner_old_new*paired_release_n)

################# TRANSFER ENTROPIES


ggplot(data=all_pair_data, 
       aes(x=Partner_old_new,y=lead_entAB, color=Partner_old_new))+
  geom_violin()+
  geom_point()+
  facet_grid(~paired_release_n)+
  scale_y_log10()+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Transfer entropy (bits)", x = NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank())



TE_AB_mod <- lmer(log(lead_entAB)~Partner_old_new*paired_release_n+site+split_any 
                  + (1 | bird) + (1 | partner), 
                  data=all_pair_data)
summary(TE_AB_mod)

TE_AB_null <- lmer(log(lead_entAB)~Partner_old_new+paired_release_n+site+split_any 
                   + (1 | bird) + (1 | partner), 
                   data=all_pair_data)
anova(TE_AB_mod, TE_AB_null)
summary(TE_AB_null)

TE_AB_mod_null2 <- lmer(log(lead_entAB)~paired_release_n+site +split_any 
                        + (1 | bird) + (1 | partner), 
                        data=all_pair_data)
anova(TE_AB_null, TE_AB_mod_null2)
summary(TE_AB_mod_null2)

emms_lead_TE <- emmeans(TE_AB_mod, ~Partner_old_new*paired_release_n)


TE_AB_null_split <- lmer(log(lead_entAB)~Partner_old_new*paired_release_n+site 
                         + (1 | bird) + (1 | partner), 
                         data=all_pair_data)
anova(TE_AB_mod, TE_AB_null_split)




p_TE <- ggplot(as.data.frame(emms_lead_TE), 
               aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(0.03), log(0.05), log(0.08)),  # Specify the y-axis breaks you want
    limits = c(log(0.02), log(0.1)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  labs(
    x = "Paired release",
    y = "Information transfer (bits)",
    color = NULL
  )+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  guides(
    color = "none")
p_TE



# Keep birds with ≥min_obs observations
min_obs <- 4
filtered <- all_pair_data %>% filter(!is.na(lead_entAB))
repeat {
  n_before <- nrow(filtered)
  filtered <- filtered %>%
    group_by(bird) %>% filter(n() >= min_obs) %>% ungroup() %>%
    group_by(partner) %>% filter(n() >= min_obs) %>% ungroup()
  
  # Stop if nothing was removed
  if(nrow(filtered) == n_before) break
}

all_pair_data_filtered <- filtered

set.seed(123)

rpt_lead_entAB <- rpt(
  log(lead_entAB) ~ paired_release_n+site +
    (1 | bird) + (1  | partner),
  grname = c("bird", "partner"),
  data = all_pair_data_filtered,
  datatype = "Gaussian",
  nboot = 1000,  
  npermut = 0   
)
summary(rpt_lead_entAB)

R_vals <- rpt_lead_entAB$R
CI_vals <- rpt_lead_entAB$CI_emp
rpt_df <- data.frame(
  group = names(R_vals),R = as.numeric(R_vals),
  CI_low = CI_vals[, 1],CI_high = CI_vals[, 2]
)

R_CIs_plot <- ggplot(rpt_df, aes(x = group, y = R)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.1) +
  ylim(0, 1)+
  labs(
    x = "Individual identity",
    y = "Information transfer:\nRepeatability",
  ) +
  scale_x_discrete(labels = c(
    bird = "Bird transmitting\ninformation",
    partner = "Bird receving\ninformation"
  )) +
  theme_nice(base_family="Helvetica", base_size=6) +
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=9)
  )
R_CIs_plot

TE_AB_mod_simple_filtered <- lmer(log(lead_entAB) ~ paired_release_n+site +
                                    (1 | bird) + (1 | partner),
                                  data = all_pair_data_filtered)

set.seed(123)
n_sim <- 1000
deltaR <- numeric(n_sim)
all_pair_data_filtered_sim <- all_pair_data_filtered

for(i in 1:n_sim){
  print(i)
  all_pair_data_filtered_sim$y_sim <- unlist(simulate(TE_AB_mod_simple_filtered))
  
  mod_sim <- rpt(
    y_sim ~ paired_release_n+site +
      (1 | bird) + (1  | partner),
    grname = c("bird", "partner"),
    data = all_pair_data_filtered_sim,
    datatype = "Gaussian",
    nboot = 0,  
    npermut = 0   
  )
  R_vals_sim <- mod_sim$R
  
  R_bird <- R_vals_sim["bird"]
  R_partner <- R_vals_sim["partner"]
  
  deltaR[i] <- unlist(R_partner - R_bird)
}
hist(deltaR)
quantile(deltaR, c(0.025, 0.975))




birdA_TE_p <- ggplot(
  data = all_pair_data_filtered %>%
    mutate(partner = fct_reorder(bird, lead_entAB, .fun = mean)),
  aes(x = partner, y = lead_entAB)
) +
  geom_boxplot(color = "grey", aes(fill = bird), alpha = 0.5) +
  geom_point(aes(shape = Partner_old_new, color = bird)) +
  scale_fill_manual(values = rep(RColorBrewer::brewer.pal(8, "Dark2"), length.out = 30))+
  scale_color_manual(values = rep(RColorBrewer::brewer.pal(8, "Dark2"), length.out = 30))+
  theme_nice(base_family="Helvetica", base_size=6) +
  labs(shape = NULL, y = "Information transfer from\nbird (bits)", x = "Bird") +
  guides(fill = "none", color = "none") +
  scale_y_log10() +
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x = element_blank(),
             legend.position = c(0.95, 0.01),
             legend.justification = c("right", "bottom"),
             legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )
birdA_TE_p

birdB_TE_p <- ggplot(
  data = all_pair_data_filtered %>%
    mutate(partner = fct_reorder(partner, lead_entAB, .fun = mean)),
  aes(x = partner, y = lead_entAB)
) +
  geom_boxplot(color = "grey", aes(fill = partner), alpha = 0.5) +
  geom_point(aes(shape = Partner_old_new, color = partner)) +
  scale_fill_manual(values = rep(RColorBrewer::brewer.pal(8, "Dark2")[8:1], length.out = 30)) +
  scale_color_manual(values = rep(RColorBrewer::brewer.pal(8, "Dark2")[8:1], length.out = 30)) +
  scale_shape_manual(values=c(16,17),labels=c("High-familiarity", "Low-familiarity"))+
  theme_nice(base_family="Helvetica", base_size=6) +
  labs(shape = NULL, y = "Information transfer to\nbird (bits)", x = "Bird") +
  guides(fill = "none", color = "none") +
  scale_y_log10() +
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x = element_blank(),
             legend.position = c(0.95, 0.01),
             legend.justification = c("right", "bottom"),
             legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )
birdB_TE_p


dist_AB_p <- ggplot(data=all_pair_data, aes(lead_entAB, mean_dist_ahead))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  xlab("Information transfer from bird (bits)")+
  ylab("Distance bird ahead (m)")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()
dist_AB_p
dist_BA_p <- ggplot(data=all_pair_data, aes(lead_entBA, mean_dist_ahead))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  xlab("Information transfer to bird (bits)")+
  ylab("Distance bird ahead (m)")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()
dist_BA_p
plot_grid(dist_AB_p, dist_BA_p)

AB_dist_p <- ggplot(all_pair_data) +
  geom_point(aes(y = lead_entAB, x=mean_dist_ahead, colour = "from bird"), alpha = 0.5) +
  geom_point(aes(y = lead_entBA, x=mean_dist_ahead, colour = "to bird"), alpha = 0.5) +
  geom_smooth(aes(y = lead_entAB, x=mean_dist_ahead, colour = "from bird")) +
  geom_smooth(aes(y = lead_entBA, x=mean_dist_ahead, colour = "to bird")) +
  scale_colour_manual(
    name=NULL,
    values = c("from bird" = "red3", "to bird" = "blue4")
  ) +
  theme_nice(base_family="Helvetica", base_size=6) +
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=8),
        legend.position=c(0.83, 0.09),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )+
  ylab("Information transfer (bits)") +
  xlab("Mean distance bird ahead (m)") +
  scale_y_log10(limits=c(0.0029, 0.35))+
  guides(
    colour = guide_legend(override.aes = list(fill = NA))
  )
AB_dist_p


############## SOLO SPEED PREDICTING LEADERSHIP


mod_lead_speed <- lmer(log(mean_lead_entAB)~bird_speed+partner_speed
                       + site
                       + (1 | bird) + (1 | partner), 
                       data=pair_summary_data)
summary(mod_lead_speed)

mod_speed_lead_bird_emm_df <- as.data.frame(emmeans(
  mod_lead_speed,
  ~ bird_speed,
  at = list(
    bird_speed = seq(
      min(pair_summary_data$bird_speed, na.rm = TRUE),
      max(pair_summary_data$bird_speed, na.rm = TRUE),
      length.out = 100
    )
  )
))

mod_speed_lead_bird_p <- ggplot(pair_summary_data) +
  geom_point(alpha = 0.5, aes(bird_speed, log(mean_lead_entAB), 
                              color=site)) +
  geom_ribbon(
    data = mod_speed_lead_bird_emm_df,
    aes(bird_speed, ymin = lower.CL, ymax = upper.CL),
    alpha = 0.25,
    fill = "grey70"
  ) +
  scale_y_continuous(breaks=log(c(0.02, 0.05, 0.1)), labels=c(0.02, 0.05, 0.1), 
                     limits=log(c(0.015, 0.18)))+
  xlim(44, 66)+
  scale_color_manual(values = c(1,2), labels=c("Site 1", "Site 2"))+
  labs(x = "Solo homing speed (km/h)", 
       y = "Information transfer from bird (bits)", 
       color=NULL)+
  geom_line(data = mod_speed_lead_bird_emm_df, aes(bird_speed, y = emmean),
            linewidth = 1,linetype="dashed",color = "black") +
  theme_nice(base_family="Helvetica", base_size=6)+
  guides(color="none")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9)
  )

mod_speed_lead_bird_p

mod_lead_speed_reverse <- lmer(log(mean_lead_entBA)~bird_speed+partner_speed
                               + site
                               + (1 | bird) + (1 | partner), 
                               data=pair_summary_data)
summary(mod_lead_speed_reverse)

mod_speed_lead_reverse_emm_df <- as.data.frame(emmeans(
  mod_lead_speed_reverse,
  ~ bird_speed,
  at = list(
    bird_speed = seq(
      min(pair_summary_data$bird_speed, na.rm = TRUE),
      max(pair_summary_data$bird_speed, na.rm = TRUE),
      length.out = 100
    )
  )
))

mod_speed_lead_reverse_p <- ggplot(pair_summary_data) +
  geom_point(alpha = 0.5, aes(bird_speed, log(mean_lead_entBA), 
                              color=site)) +
  geom_ribbon(
    data = mod_speed_lead_reverse_emm_df,
    aes(bird_speed, ymin = lower.CL, ymax = upper.CL),
    alpha = 0.25,
    fill = "grey70"
  ) +
  scale_y_continuous(breaks=log(c(0.02, 0.05, 0.1)), labels=c(0.02, 0.05, 0.1), 
                     limits=log(c(0.015, 0.18)))+
  xlim(44, 66)+
  scale_color_manual(values = c(1,2), labels=c("Site 1", "Site 2"))+
  labs(x = "Solo homing speed (km/h)", 
       y = "Information transfer to bird (bits)", 
       color=NULL)+
  geom_line(data = mod_speed_lead_reverse_emm_df, aes(bird_speed, y = emmean),
            linewidth = 1,linetype="dashed",color = "black") +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        legend.position=c(0.9, 0.85),
        legend.text.position = "left",
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )
mod_speed_lead_reverse_p



mod_speed_lead_both_p <- ggplot(pair_summary_data) +
  geom_line(data = mod_speed_lead_reverse_emm_df, aes(bird_speed, y = emmean, 
                                                      color="to bird"),
            linewidth = 1,linetype="dashed") +
  geom_ribbon(
    data = mod_speed_lead_reverse_emm_df,
    aes(bird_speed, ymin = lower.CL, ymax = upper.CL, fill="to bird"),
    alpha = 0.25
  ) +
  geom_line(data = mod_speed_lead_bird_emm_df, aes(bird_speed, y = emmean, 
                                                   color="from bird"),
            linewidth = 1,linetype="dashed") +
  geom_ribbon(
    data = mod_speed_lead_bird_emm_df,
    aes(bird_speed, ymin = lower.CL, ymax = upper.CL, fill="from bird"),
    alpha = 0.25
  ) +
  scale_colour_manual(
    name=NULL,
    values = c("from bird" = "red3", "to bird" = "blue4"),
    breaks = c("from bird", "to bird")
  )+
  scale_fill_manual(
    name=NULL,
    values = c("from bird" = "red3", "to bird" = "blue4"),
    breaks = c("from bird", "to bird")
  )+
  scale_y_continuous(breaks=log(c(0.02, 0.05, 0.1)), labels=c(0.02, 0.05, 0.1), 
                     limits=log(c(0.015, 0.18)))+
  xlim(44, 66)+
  labs(x = "Solo homing speed (km/h)", 
       y = "Information transfer (bits)", 
       color=NULL)+
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=8),
        legend.position=c(0.8, 0.85),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )+
  guides(
    color = guide_legend(override.aes = list(linetype = "solid"))
  )
mod_speed_lead_both_p


fig3 <- plot_grid(R_CIs_plot, birdB_TE_p, AB_dist_p, mod_speed_lead_both_p, ncol=2)
fig3
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))

#pdf(file = paste0(plot_path, "Figure3_revised.pdf"), width = 6.9, height = 5, family = "Helvetica") 
fig3
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
dev.off()

################# LEADERSHIP / DELTA TRANSFER ENTROPIES

abs_lead_diff_p <- ggplot(data=pair_data, 
                          aes(x=Partner_old_new,y=abs_lead_diff, color=Partner_old_new))+
  geom_violin()+
  geom_point()+
  facet_grid(~paired_release_n)+
  scale_y_log10()+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Asymmetry strength (absolute delta transfer entropy)", x = NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank())
abs_lead_diff_p

W_TE_bird <- weights_from_vector(c(paste(pair_data$bird)))
W_TE_partner <- weights_from_vector(c(paste(pair_data$partner)))

common_rows_TE <- intersect(rownames(W_TE_bird), rownames(W_TE_partner))
W_TE_bird_common <- W_TE_bird[common_rows_TE, , drop = FALSE]
W_TE_partner_common <- W_TE_partner[common_rows_TE, , drop = FALSE]

W_TE_merge_common <- W_TE_bird_common + W_TE_partner_common

W_TE_bird_uncommon <- W_TE_bird[!rownames(W_TE_bird) %in% common_rows_TE, , drop = FALSE]
W_TE_partner_uncommon <- W_TE_partner[!rownames(W_TE_partner) %in% common_rows_TE, , drop = FALSE]

W_TE_merge_full <- rbind(W_TE_merge_common, W_TE_bird_uncommon, W_TE_partner_uncommon)
W_TE_merge_full <- W_TE_merge_full/2
W_TE_merge_full

mod_MM_TE <- lmerMultiMember::lmer(log(abs_lead_diff)~Partner_old_new*paired_release_n+split_any + site
                                   + (1 | birds) + (1 | Pair_ID), 
                                   memberships = list(birds = W_TE_merge_full), 
                                   data = pair_data)
summary(mod_MM_TE)

null_MM_TE <- lmerMultiMember::lmer(log(abs_lead_diff)~Partner_old_new+paired_release_n+split_any +site
                                    + (1 | birds) + (1 | Pair_ID), 
                                    memberships = list(birds = W_TE_merge_full), 
                                    data = pair_data)
anova(mod_MM_TE, null_MM_TE)

emms_lead_MM_TE <- emmeans(mod_MM_TE, ~ Partner_old_new*paired_release_n)
emm_pair_lead_corr_MM_TE <- pairs(emms_lead_MM_TE, 
                                  by = "paired_release_n")
summary(emm_pair_lead_corr_MM_TE)
p.adjust(as.data.frame(emm_pair_lead_corr_MM_TE)$p.value, method = "holm")

emm_pair_lead_corr_MM_TE2 <- pairs(emms_lead_MM_TE, 
                                   by = "Partner_old_new")
summary(emm_pair_lead_corr_MM_TE2, adjust="holm")

null_MM_TE_split <- lmerMultiMember::lmer(log(abs_lead_diff)~Partner_old_new*paired_release_n + site
                                          + (1 | birds) + (1 | Pair_ID), 
                                          memberships = list(birds = W_TE_merge_full), 
                                          data = pair_data)
anova(mod_MM_TE, null_MM_TE_split)

p_TE_abs <- ggplot(as.data.frame(emms_lead_MM_TE), 
                   aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(0.001), log(0.01), log(0.1)),  # Specify the y-axis breaks you want
    limits = c(log(0.001), log(0.1)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                     labels=c("High-familiarity", "Low-familiarity")) +  
  labs(
    x = "Paired release",
    y = "Information transfer\nasymmetry",
    color = NULL      # Title for color legend
  )+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             legend.position = c(0.97, 0),
             legend.justification = c("right", "bottom"),
             legend.background = element_rect(fill = alpha("white", 0.5), color = NA)  # slightly transparent background
  )
p_TE_abs



############ HOTELLING TESTS - TRANSFER ENTROPIES

TEs_R1 <- ggplot(data=all_pair_data[which(all_pair_data$paired_release_n=="1"),], 
                 aes(x=lead_entAB,y=lead_entBA, color=Partner_old_new))+
  geom_point()+
  coord_fixed(ratio = 1)+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(x="Information transfer from bird (bits)",
       y="Information transfer to bird (bits)",
       color=NULL)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                     labels = c("High-\nfamiliarity", "Low-\nfamiliarity"))+
  theme(
    axis.title = element_text(size = 10, face = "plain"),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 9),
    legend.position = "right",
    legend.key.width = unit(0.3, "cm"),
    legend.spacing.x = unit(0.05, "cm"),
    legend.background = element_rect(
      fill = alpha("white", 0.5),
      color = NA
    )
  )
TEs_R1

TEs_R2 <- ggplot(data=all_pair_data[which(all_pair_data$paired_release_n=="2"),], 
                 aes(x=lead_entAB,y=lead_entBA, color=Partner_old_new))+
  geom_point()+
  coord_fixed(ratio = 1)+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(x="Information transfer from bird (bits)",
       y="Information transfer to bird (bits)",
       color=NULL)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             legend.position = c(0.97, 0.97),
             legend.justification = c("right", "top"),
             legend.background = element_rect(fill = alpha("white", 0.5), color = NA)  # slightly transparent background
  )
TEs_R2

TEs_R3 <- ggplot(data=all_pair_data[which(all_pair_data$paired_release_n=="3"),], 
                 aes(x=lead_entAB,y=lead_entBA, color=Partner_old_new))+
  geom_point()+
  coord_fixed(ratio = 1)+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(x="Information transfer from bird (bits)",
       y="Information transfer to bird (bits)",
       color=NULL)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             legend.position = c(0.97, 0.97),
             legend.justification = c("right", "top"),
             legend.background = element_rect(fill = alpha("white", 0.5), color = NA)  # slightly transparent background
  )
TEs_R3


TEs_Split <- ggplot(data=all_pair_data, 
                    aes(x=lead_entAB,y=lead_entBA, color=split_any))+
  geom_point()+
  coord_fixed(ratio = 1)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("TRUE" = "red2", "FALSE" = "black"),
                     breaks = c("TRUE", "FALSE"),
                     labels=c("Split", "No split"))+
  labs(x="Information transfer from bird (bits)",
       y="Information transfer to bird (bits)",
       color=NULL)+
  theme(
    axis.title = element_text(size = 10, face = "plain"),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 9),
    legend.position = "right",
    legend.key.width = unit(0.3, "cm"),
    legend.spacing.x = unit(0.05, "cm"),
    legend.background = element_rect(
      fill = alpha("white", 0.5),
      color = NA
    )
  )
TEs_Split

biggestAB_results <- all_pair_data[which(all_pair_data$lead_entAB< all_pair_data$lead_entBA),]


familiar1 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Familiar" 
                                         & biggestAB_results$paired_release_n == "1"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
unfam1 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Unfamiliar" 
                                      & biggestAB_results$paired_release_n == "1"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_fam_1 <- hotelling.test(familiar1, unfam1, perm=T)
ht_fam_1


familiar2 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Familiar" 
                                         & biggestAB_results$paired_release_n == "2"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
unfam2 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Unfamiliar" 
                                      & biggestAB_results$paired_release_n == "2"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_fam_2 <- hotelling.test(familiar2, unfam2, perm=T)
ht_fam_2

familiar3 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Familiar" 
                                         & biggestAB_results$paired_release_n == "3"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
unfam3 <- log(biggestAB_results[which(biggestAB_results$Partner_old_new=="Unfamiliar" 
                                      & biggestAB_results$paired_release_n == "3"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_fam_3 <- hotelling.test(familiar3, unfam3, perm=T)
ht_fam_3


no_split1 <- log(biggestAB_results[which(biggestAB_results$split_any==F 
                                         & biggestAB_results$paired_release_n == "1"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
split1 <- log(biggestAB_results[which(biggestAB_results$split_any==T 
                                      & biggestAB_results$paired_release_n == "1"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_split1 <- hotelling.test(no_split1, split1, perm=T)
ht_split1

no_split2 <- log(biggestAB_results[which(biggestAB_results$split_any==F 
                                         & biggestAB_results$paired_release_n == "2"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
split2 <- log(biggestAB_results[which(biggestAB_results$split_any==T 
                                      & biggestAB_results$paired_release_n == "2"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_split2 <- hotelling.test(no_split2, split2, perm=T)
ht_split2

no_split3 <- log(biggestAB_results[which(biggestAB_results$split_any==F 
                                         & biggestAB_results$paired_release_n == "3"
                                         & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                   c("lead_entAB", "lead_entBA")])
split3 <- log(biggestAB_results[which(biggestAB_results$split_any==T 
                                      & biggestAB_results$paired_release_n == "3"
                                      & !is.na(biggestAB_results$lead_entAB) & !is.na(biggestAB_results$lead_entBA)),
                                c("lead_entAB", "lead_entBA")])
ht_split3 <- hotelling.test(no_split3, split3, perm=T)
ht_split3

fig2 <- plot_grid(p_TE, p_TE_abs, TEs_R1, TEs_Split,ncol=2,
                  label_x = 0.001,
                  label_y = 0.995,
                  hjust = 0,
                  vjust = 1)
fig2
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.51, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.51, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))


#pdf(file = paste0(plot_path, "Figure2_revised.pdf"), width = 6.9, height = 5, family = "Helvetica") 
fig2
grid.text("A", x = unit(0.01, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.51, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.01, "npc"), y = unit(0.51, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.51, "npc"), y = unit(0.51, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
dev.off()
################ VIRTUAL VANISHING TIMES & HOMING EFFICIENCY OF PAIRS BY TREATMENT


ggplot(pair_data, aes(x = Partner_old_new, 
                      y = VVT, 
                      color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_y_log10()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  facet_wrap(~ paired_release_n, 
             strip.position = "bottom") + 
  labs(
    x = "Paired release", color=NULL, y="Virtual Vanishing Time (s)") +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x  = element_blank())


W_pair_VVT <- weights_from_vector(c(paste(pair_data$bird[which(!is.na(pair_data$VVT))], 
                                          pair_data$partner[which(!is.na(pair_data$VVT))], sep = ",")))

mod_vvt_treat <- lmerMultiMember::lmer(log(VVT)~site+
                                         paired_release_n*Partner_old_new
                                       + (1 | birds) + (1|Pair_ID), 
                                       memberships = list(birds = W_pair_VVT), 
                                       data = pair_data[which(!is.na(pair_data$VVT)),])

summary(mod_vvt_treat)

null_vvt_treat <- lmerMultiMember::lmer(log(VVT)~site+
                                          paired_release_n+Partner_old_new
                                        + (1 | birds) + (1|Pair_ID), 
                                        memberships = list(birds = W_pair_VVT), 
                                        data = pair_data[which(!is.na(pair_data$VVT)),])

anova(mod_vvt_treat, null_vvt_treat)

null_vvt_treat2 <- lmerMultiMember::lmer(log(VVT)~site+
                                           paired_release_n
                                         + (1 | birds) + (1|Pair_ID), 
                                         memberships = list(birds = W_pair_VVT), 
                                         data = pair_data[which(!is.na(pair_data$VVT)),])

anova(null_vvt_treat, null_vvt_treat2)

emms_mod_vvt_treat <- emmeans(mod_vvt_treat, ~ Partner_old_new*paired_release_n)
emm_pair_vvt_treat <- pairs(emms_mod_vvt_treat, interaction = F,
                            by = "paired_release_n")

pairs_vvt_emms_p <- ggplot(as.data.frame(emms_mod_vvt_treat), 
                           aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(100), log(150), log(200), log(250), log(300), log(350)),  # Specify the y-axis breaks you want
    limits = c(log(100), log(350)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  labs(
    x = "Paired\nrelease",
    y = "Virtual Vanishing Time (seconds)",
    color = NULL      # Title for color legend
  )+
  theme(axis.title = element_text(size = 9, face = "plain"),
        axis.text = element_text(size=8))+
  guides(
    color = "none")
pairs_vvt_emms_p

ggplot(pair_data, aes(x = Partner_old_new, 
                      y = HEI, 
                      color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  facet_wrap(~ paired_release_n, 
             strip.position = "bottom") + 
  labs(
    x = "Paired release", y="Homing Efficiency Index", color=NULL) +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x  = element_blank())

ggplot(pair_data, aes(x = Partner_old_new, 
                      y = HEI_leaving, 
                      color = Partner_old_new)) +
  geom_boxplot() +
  geom_point()+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  facet_wrap(~ paired_release_n, 
             strip.position = "bottom") + 
  labs(
    x = "Paired release", y="Initial Homing Efficiency Index", color=NULL) +
  theme_nice(base_family="Helvetica", base_size=6)+
  theme(     axis.title = element_text(size = 10, face = "plain"),
             axis.text = element_text(size=8), legend.text = element_text(size=9),
             axis.text.x  = element_blank())




W_pair_HEI <- weights_from_vector(c(paste(pair_data$bird[which(!is.na(pair_data$HEI))], 
                                          pair_data$partner[which(!is.na(pair_data$HEI))], sep = ",")))

mod_hei_treat <- lmerMultiMember::lmer(HEI~site+
                                         paired_release_n*Partner_old_new
                                       + (1 | birds) + (1|Pair_ID), 
                                       memberships = list(birds = W_pair_HEI), 
                                       data = pair_data[which(!is.na(pair_data$HEI)),])

summary(mod_hei_treat)

null_hei_treat1 <- lmerMultiMember::lmer(HEI~site+
                                           paired_release_n+Partner_old_new
                                         + (1 | birds) + (1|Pair_ID), 
                                         memberships = list(birds = W_pair_HEI), 
                                         data = pair_data[which(!is.na(pair_data$HEI)),])

anova(mod_hei_treat, null_hei_treat1)

null_hei_treat2 <- lmerMultiMember::lmer(HEI~site+
                                           paired_release_n
                                         + (1 | birds) + (1|Pair_ID), 
                                         memberships = list(birds = W_pair_HEI), 
                                         data = pair_data[which(!is.na(pair_data$HEI)),])

anova(null_hei_treat1, null_hei_treat2)


emms_mod_hei_treat <- emmeans(mod_hei_treat, ~ Partner_old_new*paired_release_n, type="response")
emm_pair_hei_treat <- pairs(emms_mod_hei_treat, interaction = F,
                            by = "paired_release_n")

pairs_hei_emms_p <- ggplot(as.data.frame(emms_mod_hei_treat), 
                           aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  ylim(0.5, 1)+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  
  labs(
    x = "Paired\nrelease",
    y = "Homing Efficiency Index",
    color = NULL      # Title for color legend
  )+
  theme(axis.title = element_text(size = 9, face = "plain"),
        axis.text = element_text(size=8))+
  guides(
    color = "none")
pairs_hei_emms_p


W_pair_HEI_leaving <- weights_from_vector(c(paste(pair_data$bird[which(!is.na(pair_data$HEI_leaving))], 
                                                  pair_data$partner[which(!is.na(pair_data$HEI_leaving))], sep = ",")))


mod_hei_leaving_treat <- lmerMultiMember::lmer(HEI_leaving~site+
                                                 paired_release_n*Partner_old_new+
                                                 + (1 | birds) + (1|Pair_ID), 
                                               memberships = list(birds = W_pair_HEI_leaving), 
                                               data = pair_data[which(!is.na(pair_data$HEI_leaving)),])

summary(mod_hei_leaving_treat)

null_hei_leaving_treat <- lmerMultiMember::lmer(HEI_leaving~site+
                                                  paired_release_n+Partner_old_new+
                                                  + (1 | birds) + (1|Pair_ID), 
                                                memberships = list(birds = W_pair_HEI_leaving), 
                                                data = pair_data[which(!is.na(pair_data$HEI_leaving)),])
anova(mod_hei_leaving_treat, null_hei_leaving_treat)



emms_mod_hei_leaving_treat <- emmeans(mod_hei_leaving_treat, ~ Partner_old_new*paired_release_n)
emm_pair_hei_leaving_treat <- pairs(emms_mod_hei_leaving_treat, interaction = F,
                                    by = "paired_release_n")
summary(emm_pair_hei_leaving_treat)
p.adjust(as.data.frame(emm_pair_hei_leaving_treat)$p.value, method = "holm")


pairs_leaving_hei_emms_p <- ggplot(as.data.frame(emms_mod_hei_leaving_treat), 
                                   aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
  ylim(0, 1)+
  scale_x_continuous(
    breaks = c(1, 2, 3),  # Specify the y-axis breaks you want
    limits = c(0.8,3.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  
  labs(
    x = "Paired\nrelease",
    y = "Initial Homing Efficiency",
    color = NULL      # Title for color legend
  )+
  theme(axis.title = element_text(size = 9, face = "plain"),
        axis.text = element_text(size=8))+
  guides(
    color = "none")
pairs_leaving_hei_emms_p


treatment_point_legend <- get_legend(ggplot(as.data.frame(emms_mod_vvt_treat), 
                                            aes(x = as.numeric(as.character(paired_release_n)), y = emmean, color=Partner_old_new)) +
                                       geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
                                       geom_point(position = position_dodge(width = 0.35), size = 3) +
                                       geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                                                     width = 0.2, 
                                                     position = position_dodge(width = 0.35)) +
                                       theme_nice(base_family="Helvetica", base_size=6)+
                                       scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                                                          labels=c("High-familiarity", "Low-familiarity")) +  
                                       labs(
                                         color = NULL      # Title for color legend
                                       )+guides(color = guide_legend(
                                         nrow = 1,
                                         byrow=TRUE,
                                         override.aes = list(
                                           linetype = 0,
                                           size=1.5,
                                           shape = 16
                                         )
                                       )))

plot_grid(treatment_point_legend)



fig4 <- plot_grid(
  arrangeGrob(pairs_hei_emms_p,
              pairs_leaving_hei_emms_p,
              pairs_vvt_emms_p,
              ncol = 3),
  treatment_point_legend, nrow=2, rel_heights = c(0.95, 0.05)
)
fig4
grid.text("A", x = unit(0.02, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.34, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.68, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))


#pdf(file = paste0(plot_path, "Figure4_revised.pdf"), width = 3.35, height = 3, family = "Helvetica") 
fig4
grid.text("A", x = unit(0.02, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.34, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.68, "npc"), y = unit(0.975, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
dev.off()

########## EFFECTS OF TREATMENT ON SOLO LEARNING

summary(as.factor(solo_data$bird[which(solo_data$release==3 & solo_data$site==1 & solo_data$Partner_old_new=="Familiar")]))
summary(as.factor(solo_data$bird[which(solo_data$release==3 & solo_data$site==1 & solo_data$Partner_old_new=="Unfamiliar")]))
summary(as.factor(solo_data$bird[which(solo_data$release==3 & solo_data$site==2 & solo_data$Partner_old_new=="Familiar")]))
summary(as.factor(solo_data$bird[which(solo_data$release==3 & solo_data$site==2 & solo_data$Partner_old_new=="Unfamiliar")]))


ggplot(data=solo_data, aes(Partner_old_new, distance_solo_to_previous_track, 
                           color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  scale_y_log10()+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  labs(color=NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  facet_wrap(~solo_release_n)

ggplot(solo_data, aes(Partner_old_new, HEI, color = Partner_old_new)) +
  geom_boxplot() +
  geom_point() +
  theme_nice(base_family="Helvetica", base_size=6) +
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"))+
  labs(color = NULL) +
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  facet_wrap(
    ~interaction(solo_release_n, site),
    labeller = as_labeller(c(
      "1.1" = "First solo release at Site A, ",
      "2.1" = "Last solo release at Site A",
      "1.2" = "First solo release at Site B",
      "2.2" = "Last solo release at Site B"
    ))
  )


mod_fid_treat <- lmer(log(distance_solo_to_previous_track)~Partner_old_new*
                        solo_release_n + site
                      + (1 | bird) + (1 | Pair_ID), 
                      data=solo_data)
summary(mod_fid_treat)

null_fid_treat <- lmer(log(distance_solo_to_previous_track)~Partner_old_new+
                         solo_release_n + site
                       + (1 | bird) + (1 | Pair_ID), 
                       data=solo_data)

anova(mod_fid_treat, null_fid_treat)

null_fid_treat2 <- lmer(log(distance_solo_to_previous_track)~
                          solo_release_n + site
                        + (1 | bird) + (1 | Pair_ID), 
                        data=solo_data)

anova(null_fid_treat, null_fid_treat2)

emms_mod_fid_treat <- emmeans(mod_fid_treat, ~ Partner_old_new*solo_release_n)
emm_pair_mod_fid_treat <- pairs(emms_mod_fid_treat, by = "solo_release_n")


solo_fid_emms_p <- ggplot(as.data.frame(emms_mod_fid_treat), 
                          aes(x = as.numeric(as.character(solo_release_n)), y = emmean, color=Partner_old_new)) +
  scale_y_continuous(
    breaks = c(log(200), log(500), log(1000)),  # Specify the y-axis breaks you want
    limits = c(log(120), log(1000)),
    labels = function(y) exp(y)  # Format labels as needed
  )+
  scale_x_continuous(
    breaks = c(1, 2),  # Specify the y-axis breaks you want
    limits = c(0.8,2.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +  labs(
    x = "Solo Release",
    y = "Mean distance to\nprevious paired route (m)",
    color = NULL     # Title for color legend
  )+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  guides(color="none")
solo_fid_emms_p



mod_solo_hei_treat <- glmmTMB(HEI~Partner_old_new*solo_release_n + site + split_prev
                              + (1 | bird) + (1 | Pair_ID), 
                              family = beta_family(link = "logit"),
                              data=solo_data)
summary(mod_solo_hei_treat)

mod_solo_hei_treat_add <- glmmTMB(HEI~Partner_old_new+solo_release_n + site + split_prev
                                  + (1 | bird) + (1 | Pair_ID), 
                                  family = beta_family(link = "logit"),
                                  data=solo_data)
anova(mod_solo_hei_treat, mod_solo_hei_treat_add)

null_solo_hei_treat <- glmmTMB(HEI~solo_release_n + site + split_prev
                               + (1 | bird) + (1 | Pair_ID), 
                               family = beta_family(link = "logit"),
                               data=solo_data)
anova(mod_solo_hei_treat_add, null_solo_hei_treat)

emms_mod_solo_hei_treat <- emmeans(mod_solo_hei_treat, ~ Partner_old_new*solo_release_n,
                                   type="response")
emm_pair_emms_mod_solo_hei_treat <- pairs(emms_mod_solo_hei_treat, by = "solo_release_n")


solo_hei_emms_p <- ggplot(as.data.frame(emms_mod_solo_hei_treat), 
                          aes(x = as.numeric(as.character(solo_release_n)), y = response, color=Partner_old_new)) +
  ylim(0.4, 1)+
  scale_x_continuous(
    breaks = c(1, 2),  # Specify the y-axis breaks you want
    limits = c(0.8,2.2))+
  geom_line(aes(group=Partner_old_new),lty=2, size=0.3, position = position_dodge(width = 0.35))+
  geom_point(position = position_dodge(width = 0.35), size = 3) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), 
                width = 0.2, 
                position = position_dodge(width = 0.35)) +
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                     labels=c("High-familiarity", "Low-familiarity")) +  
  labs(
    x = "Solo Release",
    y = "Homing Efficiency",
    color = NULL      # Title for color legend
  )+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        legend.position = c(0.95, 0.02),  
        legend.justification = c("right", "bottom"),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA)  # slightly transparent background
  )
solo_hei_emms_p

plot_grid(solo_fid_emms_p, solo_hei_emms_p, ncol=2, labels=c("A", "B"))



ggplot(data=solo_data, aes(lead_entAB_prev, distance_solo_to_previous_track, 
                           color=interaction(site, solo_release_n)))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(color=NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()+
  scale_y_log10()


ggplot(data=solo_data, aes(lead_entBA_prev, distance_solo_to_previous_track, 
                           color=interaction(site, solo_release_n)))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(color=NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()+
  scale_y_log10()

mod_solo_fid_lead <- lmer(log(distance_solo_to_previous_track)~log(lead_entAB_prev) + log(lead_entBA_prev)
                          + solo_release_n + site
                          + (1 | bird) + (1 | Pair_ID), 
                          data=solo_data)
summary(mod_solo_fid_lead)


ggplot(data=solo_data, aes(lead_entAB_prev, HEI, 
                           color=interaction(site, solo_release_n)))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(color=NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()

ggplot(data=solo_data, aes(lead_entBA_prev, HEI, 
                           color=interaction(site, solo_release_n)))+
  geom_point()+
  theme_nice(base_family="Helvetica", base_size=6)+
  labs(color=NULL)+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9))+
  scale_x_log10()

mod_hei_lead <- glmmTMB(HEI~log(lead_entAB_prev) + log(lead_entBA_prev)
                        + solo_release_n + site + split_prev
                        + (1 | bird) + (1 | Pair_ID), 
                        family = beta_family(link = "logit"),
                        data=solo_data)
summary(mod_hei_lead)


treatment_line_legend <- get_legend(ggplot(solo_data) +
                                      geom_line(aes(lead_entBA_prev, HEI,
                                                    col=Partner_old_new), size=1)+
                                      theme_nice(base_family="Helvetica", base_size=6)+
                                      scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2"),
                                                         labels=c("High-familiarity", "Low-familiarity")) +  
                                      labs(
                                        color = NULL     # Title for color legend
                                      )+
                                      theme(legend.text = element_text(size=10))+
                                      guides(
                                        color = guide_legend(
                                          nrow = 1
                                        ))
)
plot_grid(treatment_line_legend)

mapA_plot <- ggdraw() +
  draw_image("SiteA-Release3_revised.png") +
  theme(     axis.title = element_text(size = 10, face = "plain"),         axis.text = element_text(size=8), legend.text = element_text(size=9),plot.background = element_rect(fill = "white", colour = NA))

mapB_plot <- ggdraw() +
  draw_image("SiteB-Release3_revised.png") +
  theme(     axis.title = element_text(size = 10, face = "plain"),         axis.text = element_text(size=8), legend.text = element_text(size=9),plot.background = element_rect(fill = "white", colour = NA))


fig5 <- plot_grid(arrangeGrob(mapA_plot, mapB_plot, ncol=2), 
                  treatment_line_legend, 
                  arrangeGrob(solo_fid_emms_p, solo_hei_emms_p, ncol=2),
                  rel_heights=c(1, 0.15, 1), nrow=3)
fig5
grid.text("A", x = unit(0.02, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.52, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.02, "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.52, "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))


#pdf(file = paste0(plot_path, "Figure5_revised.pdf"), width = 6.9, height = 5.5, family = "Helvetica") 
fig5
grid.text("A", x = unit(0.02, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("B", x = unit(0.52, "npc"), y = unit(0.98, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("C", x = unit(0.02, "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
grid.text("D", x = unit(0.52, "npc"), y = unit(0.45, "npc"), gp = gpar(fontsize = 10, fontfamily = "Helvetica", fontface = "bold"))
dev.off()

