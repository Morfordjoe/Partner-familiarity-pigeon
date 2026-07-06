rm(list=ls())
library(ggplot2)
library(jtools)
library(cowplot)
library(RTransferEntropy)


compute_rotation_from_bearing <- function(df, bearing_col = "Course", direction = FALSE) {
  if (!(bearing_col %in% names(df))) {
    stop("Dataframe must contain the specified bearing column")
  }
  
  rotation <- c(NA, diff(df[[bearing_col]]))
  
  rotation <- ((rotation + 180) %% 360) - 180
  
  if (direction) {
    rotation <- ifelse(rotation >= 0, 1, -1)
  }
  
  df$rotation_bin <- ifelse(rotation > 0, 1, 0)
  
  df$rotation <- rotation
  
  return(df)
}


compute_pairwise_TE <- function(rA, rB, lag = 1, history = 3) {
  
  lag0 <- lag - 1
  
  rA_lag <- rA[1:(length(rA) - lag0)]
  rB_lag <- rB[(1+lag0):length(rB)]
  
  
  TE <- transfer_entropy(
    x = rA_lag,
    y = rB_lag,
    lx = 1, 
    ly = history,        
    nboot = 0,
    shuffles = 0,
    quiet=T
  )
  
  TE
}

results_df1 <- read.csv("Partner_familiarity_stats_df_2026_upload.csv")
gps_list3 <- readRDS(file="Partner_familiarity_gpslist_2026_upload.rds")


pair_releases_ns <- results_df1$list_n[which(results_df1$experimental_release == "1" |
                                               results_df1$experimental_release == "3" |
                                               results_df1$experimental_release == "4")]


History_length <- 3
Min_sample_length <- (25*(2^History_length))

surrogate_results_df1 <- results_df1

surrogate_results_df1$surr_lead_entAB <- NA
surrogate_results_df1$surr_lead_entBA <- NA
surrogate_results_df1$surr_TE_sample_length <- NA
surrogate_results_df1$surrogate_parnter_n <- NA
surrogate_results_df1$surrogate_partner <- NA

set.seed(100)
for (p in pair_releases_ns) {
  print(p)
  
  track_data <- gps_list3[[p]]
  track_data <- track_data[which(track_data$split==F & track_data$Speed.km.h.>30), ]
  
  possible_partners <- surrogate_results_df1$partner_list_n[which(surrogate_results_df1$list_n != p &
                                                                    surrogate_results_df1$partner_list_n != p &
                                                                    surrogate_results_df1$site==track_data$site[1] &
                                                                    surrogate_results_df1$release==track_data$release[1] &
                                                                    surrogate_results_df1$Partner_old_new0==track_data$Partner_old_new[1])]
  if (!length(possible_partners)){
    next
  }
  
  partner_ind <- sample(possible_partners, 1)
  partner_ind
  if (length(partner_ind) & !is.na(partner_ind)) {
    
    partner_data <- gps_list3[[partner_ind]]
    partner_data <- partner_data[which(partner_data$split==F & partner_data$Speed.km.h.>30), ]
    
    if (nrow(track_data)>0 & nrow(partner_data)>0){
      track_data_rot <- compute_rotation_from_bearing(track_data)[-c(1,2),]
      partner_data_rot <- compute_rotation_from_bearing(partner_data)[-c(1,2),]
      
      track_data_rot <- track_data_rot[!duplicated(track_data_rot$DT), ]
      partner_data_rot <- partner_data_rot[!duplicated(partner_data_rot$DT), ]
      
      min_length <- min(nrow(track_data_rot), nrow(partner_data_rot))
      
      track_data_rot_cut2 <- track_data_rot[1:min_length,]
      partner_data_rot_cut2 <- partner_data_rot[1:min_length,]
      
      if (nrow(track_data_rot_cut2)!=nrow(partner_data_rot_cut2)){
        print("ERROR")
      }
      
      rA_in <- track_data_rot_cut2$rotation_bin
      rB_in <- partner_data_rot_cut2$rotation_bin
      
      out <- compute_pairwise_TE(rA_in, rB_in, history = History_length)
      out1 <- out[3]$coef[1]
      
      out_inv <- compute_pairwise_TE(rB_in, rA_in, history = History_length)
      outs_inv1 <- out_inv[3]$coef[1]
      
      surrogate_results_df1$surr_lead_entAB[p] <- out1
      surrogate_results_df1$surr_lead_entBA[p] <- outs_inv1
      surrogate_results_df1$surr_TE_sample_length[p] <- length(rA_in)
      surrogate_results_df1$surrogate_parnter_n[p] <- partner_ind
      surrogate_results_df1$surrogate_partner[p] <- results_df1$bird[partner_ind]
      
    }
  }
}

length(which(!is.na(surrogate_results_df1$surr_lead_entAB)))
length(which(!is.na(surrogate_results_df1$partner_list_n) & (surrogate_results_df1$release_cond=="NEWPAIR" | surrogate_results_df1$release_cond=="OLDPAIR")))
length(which(!is.na(surrogate_results_df1$surr_lead_entAB)))/length(which(!is.na(surrogate_results_df1$partner_list_n) & (surrogate_results_df1$release_cond=="NEWPAIR" | surrogate_results_df1$release_cond=="OLDPAIR")))

surrogate_results_df1$surr_lead_diff <- surrogate_results_df1$surr_lead_entAB - surrogate_results_df1$surr_lead_entBA
surrogate_results_df1$surr_abs_lead_diff <- abs(surrogate_results_df1$surr_lead_diff)


hist(surrogate_results_df1$surr_lead_entAB)
hist(results_df1$lead_entAB)


ylimits <- quantile(c(results_df1$lead_entAB, surrogate_results_df1$surr_lead_entAB), c(0, 1), na.rm=T)

plot_surrogate <- ggplot(data=surrogate_results_df1[which(!is.na(surrogate_results_df1$paired_release_n)),], 
                         aes(x=Partner_old_new,y=surr_lead_entAB, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Transfer entropy\n(bits)", x = NULL, title="Surrogate dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")


plot_real <- ggplot(data=results_df1[which(!is.na(results_df1$paired_release_n)),], 
                    aes(x=Partner_old_new,y=lead_entAB, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Transfer entropy\n(bits)", x = NULL, title="Real dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")

plot_grid(plot_real, plot_surrogate)

ylimits_diff <- quantile(c(results_df1$abs_lead_diff, surrogate_results_df1$surr_abs_lead_diff), c(0, 1), na.rm=T)

plot_diff_surrogate <- ggplot(data=surrogate_results_df1[which(!is.na(surrogate_results_df1$paired_release_n)),], 
                              aes(x=Partner_old_new,y=surr_abs_lead_diff, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits_diff)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Asymmetry strength\n(delta bits)", x = NULL, title="Surrogate dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")

plot_diff_real <- ggplot(data=surrogate_results_df1[which(!is.na(surrogate_results_df1$paired_release_n)),], 
                         aes(x=Partner_old_new,y=abs_lead_diff, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits_diff)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Asymmetry strength\n(delta bits)", x = NULL, title="Real dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")

plot_grid(plot_diff_real, plot_diff_surrogate)

plot_grid(plot_real, plot_surrogate, plot_diff_real, plot_diff_surrogate)

hist(surrogate_results_df1$surr_lead_entAB - surrogate_results_df1$lead_entAB)
t.test(surrogate_results_df1$surr_lead_entAB - surrogate_results_df1$lead_entAB)

hist(surrogate_results_df1$surr_abs_lead_diff - surrogate_results_df1$abs_lead_diff)
t.test(surrogate_results_df1$surr_abs_lead_diff - surrogate_results_df1$abs_lead_diff)


surrogate_results_df1$surr_abs_lead_norm <- surrogate_results_df1$surr_abs_lead_diff/rowMeans(data.frame(surrogate_results_df1$surr_lead_entAB, surrogate_results_df1$surr_lead_entBA))
surrogate_results_df1$abs_lead_norm <- surrogate_results_df1$abs_lead_diff/rowMeans(data.frame(surrogate_results_df1$lead_entAB, surrogate_results_df1$lead_entBA))

ylimits_diff_norm <- quantile(c(results_df1$surr_abs_lead_norm, surrogate_results_df1$surr_abs_lead_norm), c(0, 1), na.rm=T)

plot_diff_norm_surrogate <- ggplot(data=surrogate_results_df1[which(!is.na(surrogate_results_df1$paired_release_n)),], 
                              aes(x=Partner_old_new,y=surr_abs_lead_norm, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits_diff_norm)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Normalised asymmetry", x = NULL, title="Surrogate dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")

plot_diff_norm_real <- ggplot(data=surrogate_results_df1[which(!is.na(surrogate_results_df1$paired_release_n)),], 
                         aes(x=Partner_old_new,y=abs_lead_norm, color=Partner_old_new))+
  geom_boxplot()+
  geom_point()+
  facet_grid(~paired_release_n, switch = "x")+
  scale_y_log10(limits=ylimits_diff_norm)+
  theme_nice(base_family="Helvetica", base_size=6)+
  scale_color_manual(values = c("Familiar" = "steelblue2", "Unfamiliar" = "darkorange2")) +
  labs(color=NULL, y = "Normalised asymmetry", x = NULL, title="Real dataset")+
  theme(axis.title = element_text(size = 10, face = "plain"),
        axis.text = element_text(size=8), legend.text = element_text(size=9),
        axis.text.x = element_blank(),   plot.title = element_text(size = 10))+
  guides(col="none")

plot_grid(plot_diff_norm_real, plot_diff_norm_surrogate)


hist(surrogate_results_df1$surr_abs_lead_norm - surrogate_results_df1$abs_lead_norm)
t.test(surrogate_results_df1$surr_abs_lead_norm - surrogate_results_df1$abs_lead_norm)

