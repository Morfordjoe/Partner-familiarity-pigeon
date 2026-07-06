rm(list=ls())
library(geosphere)
library(dplyr)
library(circular)
library(RTransferEntropy)


directory <- "DATA/PATH"
out_path <- "/"

site1_coords <- c(-1.2732034, 51.7332639)
site2_coords <- c(-1.2260320, 51.8017334)
home_coords <- c(-1.3173753, 51.7828602)

bearing(home_coords, site1_coords)
distHaversine(site1_coords, home_coords)
bearing(home_coords, site2_coords)
distHaversine(site2_coords, home_coords)

csv_files <- paste(directory, list.files(directory), sep="")
track_files <- csv_files[grep("-", csv_files)]

meta_data <- read.csv("metadata_info_upload.csv")
full_meta_data <- meta_data %>%
  mutate(bird = Partner, partner=Bird, site=Site, Group_bird=Group_partner) %>%
  bind_rows(meta_data %>% mutate(bird=Bird, partner=Partner, site=Site))%>%
  dplyr::select(-Bird, -Partner, -Site, -Group_partner) %>%
  arrange(Pair_ID)
full_meta_data

gps_list <- lapply(track_files, function(file, full_meta_data) {
  # Read each CSV file
  data <- read.csv(file)
  # Ensure that time is in POSIXct format
  data$DT <- as.POSIXct(data$DT, tz="UTC")
  data$Course <- data$Course - 180
  ind_50_first <- which(data$DistRS>50)[1]
  ind_500h_first0 <- which(data$DistHome<500)[1]
  ind_500h_first <- ifelse(is.na(ind_500h_first0), nrow(data), ind_500h_first0)
  if (ind_500h_first < nrow(data)){
    data$homed <- T
  }else{
    data$homed <- F
  }
  data <- data[c(ind_50_first
                 :ind_500h_first),]
  # # Don't put in speed filter until after split detection
  
  data$LeftRS <- T
  left_RS_wholetrack <- which(data$DistRS<2000)[length(which(data$DistRS<2000))] #2km RS vicinity threshold
  data$LeftRS[1:left_RS_wholetrack] <- F
  
  split <- strsplit(file, "[/_.e]")[[1]]
  data$bird <- split[16]
  data$site <- as.integer(split[18])
  data$release <- as.integer(split[22])
  data$treatment <- split[23]
  data$release_cond <- split[24]
  return(data)
})


gps_list2 <- lapply(gps_list, function(df) {
  merge(df, full_meta_data, by = c("bird", "site"), all.x=T, all.y=F)
})
gps_list <- NULL

results_df  <- do.call(rbind, lapply(gps_list2, function(df) {
  df[1, c("bird", "Pair_ID", "partner", "site", "release", "Partner_old_new", "release_cond", "Group_bird"),
     drop = FALSE]  
}))
results_df$list_n <- c(1:nrow(results_df))

results_df$partner_list_n <- NA  # Create an empty column

assign_partner_list <- function(df) {
  df$partner_list_n <- NA
  
  for (i in 1:nrow(df)) {
    match_index <- which(df$Pair_ID == df$Pair_ID[i] & 
                           df$release == df$release[i] & 
                           df$partner == df$bird[i])
    
    if (length(match_index) > 0) {
      df$partner_list_n[i] <- match_index[1]  # Store the first index
    }
  }
  
  return(df)
}

results_df <- assign_partner_list(results_df)

###### EXCLUDING SOME DATA (BIRDS JOINING)
results_df <- results_df[-which(results_df$release==3 & results_df$site==2 &
                                  (results_df$bird == "16-S57" | 
                                     results_df$bird == "20-C92")),]
results_df <- results_df[-which(results_df$release==3 & results_df$site==1 &
                                  results_df$bird == "18-C41"),]

results_df <- results_df[-which(results_df$release==6 &  results_df$site==1 &
                                  (results_df$bird == "15-X40" | 
                                     results_df$bird == "19-C46" |
                                     results_df$bird == "17-S30" |
                                     results_df$bird == "20-C85")),]
results_df <- results_df[-which(results_df$release==6 &  results_df$site==2 &
                                  (results_df$bird == "15-X40" | 
                                     results_df$bird == "18-C44")),]

###### EXCLUDED -> PARTNER FAILED TO RETURN ON THESE RELEASES
results_df <- results_df[-which(results_df$release==4 &  results_df$site==1 &
                                  (results_df$bird == "20-C09")),]
results_df <- results_df[-which(results_df$release==4 &  results_df$site==2 &
                                  (results_df$bird == "20-C09")),]
results_df <- results_df[-which(results_df$release==2 &  results_df$site==2 &
                                  (results_df$bird == "20-C92")),]

##############################

get_gps_distances_between_tracks <- function(gps_list, ind1, ind2, N, split_threshold_in) {
  print(ind1)
  if (is.na(ind2)) {
    updated_track1 <- gps_list[[ind1]]
    updated_track1$Dist_partner <- NA
    updated_track1$split <- NA
    updated_track1$Dist_ahead <- NA
    updated_track1$Dist_sideways <- NA
    updated_track1$mean_pair_course <- NA
    updated_track1$course_diff <- NA
    updated_track1$partner_list_ind <- NA
    updated_track1$track_ind <- ind1
    return(updated_track1)
  }
  
  track1 <- gps_list[[ind1]]
  track2 <- gps_list[[ind2]]
  
  if (track1$release_cond[1] == "solo" | track1$release_cond[1] == "group"){
    updated_track1 <- gps_list[[ind1]]
    updated_track1$Dist_partner <- NA
    updated_track1$split <- NA
    updated_track1$Dist_ahead <- NA
    updated_track1$Dist_sideways <- NA
    updated_track1$mean_pair_course <- NA
    updated_track1$course_diff <- NA
    updated_track1$partner_list_ind <- NA
    updated_track1$track_ind <- ind1
    return(updated_track1)
  }
  
  DTs <- c(track1$DT, track2$DT)

  all_times0 <- seq(from = min(DTs, na.rm = TRUE), to = max(DTs, na.rm = TRUE), by = N)
  all_times <- data.frame(time = all_times0)
  
  combined <- merge(all_times, track1, by.x = "time", by.y = "DT", all = FALSE)
  combined <- merge(combined, track2, by.x = "time", by.y = "DT", all = FALSE, 
                    suffixes = c("_track1", "_track2"))
  
  if (nrow(combined)==0){
    updated_track1 <- gps_list[[ind1]]
    updated_track1$Dist_partner <- NA
    updated_track1$split <- NA
    updated_track1$Dist_ahead <- NA
    updated_track1$Dist_sideways <- NA
    updated_track1$mean_pair_course <- NA
    updated_track1$course_diff <- NA
    updated_track1$partner_list_ind <- NA
    updated_track1$track_ind <- ind1
    return(updated_track1)
  }
  
  combined$Dist_partner <- NA
  
  
  if (nrow(combined) > 0) {
    combined$Dist_partner <- distHaversine(
      cbind(combined$Longitude_track1, combined$Latitude_track1),
      cbind(combined$Longitude_track2, combined$Latitude_track2)
    )
  }
  
  combined$Dist_ahead <- NA
  
  inds_together <- which(combined$Dist_partner<split_threshold_in & 
                           combined$Speed.km.h._track1 >30 & 
                           combined$Speed.km.h._track2 >30)
  last_ind_together <- inds_together[length(inds_together)]
  
  inds_apart <- which(combined$Dist_partner>=split_threshold_in)
  inds_split <- inds_apart[which(inds_apart>last_ind_together)]
  
  combined$split <- NA
  combined$split[1:last_ind_together] <- F
  if (length(inds_split)>0){
    combined$split[(last_ind_together+1):nrow(combined)] <- T
  }
  
  combined$Course_track1 <- circular(combined$Course_track1, units='degrees')
  combined$Course_track2 <- circular(combined$Course_track2, units='degrees')
  
  combined$mean_pair_course <- apply(data.frame(combined$Course_track1, combined$Course_track2), 
                                     1, function(row) {
                                       row <- circular(row, units='degrees')
                                       return(mean.circular(row))
                                     })
  course_diff <- combined$Course_track1 - combined$Course_track2
  course_diff <- ifelse(course_diff > 180, -360 + course_diff, course_diff)
  combined$course_diff <- ifelse(course_diff < -180, 360 + course_diff, course_diff)
  
  
  bearing_between_birds <- deg2rad(bearing(cbind(combined$Longitude_track1, combined$Latitude_track1),
                                           cbind(combined$Longitude_track2, combined$Latitude_track2)))
  mean_pair_course_rad <- deg2rad(combined$mean_pair_course)
  
  
  delta_bearing <- abs(mean_pair_course_rad - bearing_between_birds)
  
  # Ensure the angle difference is within 0 to pi (0 to 180 degrees)
  delta_bearing <- ifelse(delta_bearing > pi, 2 * pi - delta_bearing, delta_bearing)
  
  combined$Dist_ahead <- combined$Dist_partner*cos(delta_bearing)
  
  
  delta_bearing2 <- abs(mean_pair_course_rad + pi/2 - bearing_between_birds)
  delta_bearing2 <- ifelse(delta_bearing2 > pi, 2 * pi - delta_bearing2, delta_bearing2)
  combined$Dist_sideways <- combined$Dist_partner*cos(delta_bearing2)
  
  first_common_time <- min(combined$time)
  
  updated_track1 <- merge(track1, combined[, c("time","Dist_partner", "split", "Dist_ahead", "Dist_sideways",
                                               "mean_pair_course", "course_diff")], 
                          by.x = "DT", by.y = "time", all.x = T)
  updated_track2 <- merge(track2, combined[, c("time","Dist_partner", "split", "Dist_ahead", "Dist_sideways",
                                               "mean_pair_course", "course_diff")], 
                          by.x = "DT", by.y = "time", all.x = T)
  
  updated_track1 <- updated_track1[updated_track1$DT >= first_common_time, ]  
  updated_track2 <- updated_track2[updated_track2$DT >= first_common_time, ]
  
  updated_track1_firstindsplit <- which(updated_track1$split)
  updated_track2_firstindsplit <- which(updated_track2$split)
  
  if (length(updated_track1_firstindsplit)>0){
    updated_track1$split[updated_track1_firstindsplit[1]:nrow(updated_track1)] <- T
  }
  if (length(updated_track2_firstindsplit)>0){
    updated_track2$split[updated_track2_firstindsplit[1]:nrow(updated_track2)] <- T
  }
  
  
  updated_track1$partner_list_ind <- ind2
  updated_track1$track_ind <- ind1
  
  return(updated_track1)
}

deg2rad <- function(degrees) {
  return(degrees * pi / 180)
}


split_threshold <- 150

gps_list3 <- lapply(c(1:nrow(results_df)), function(i) 
{get_gps_distances_between_tracks(gps_list2, results_df$list_n[i], 
                                  results_df$partner_list_n[i],
                                  1, split_threshold)})

gps_list2 <- NULL
results_df$list_n <- c(1:nrow(results_df))
results_df <- assign_partner_list(results_df)


par(mfrow=c(1,1))
plot_data1 <- gps_list3[[which(results_df$release_cond=="NEWPAIR" | results_df$release_cond=="OLDPAIR")[1]]]
plot_data1
plot(plot_data1$Dist_partner,
     type='p', pch=16, cex=0.5, xlim = c(0, 1000),  ylim=c(0, 1000), 
     ylab='Partner Distance (m)', 
     xlab="Time since release (s)",
     col=ifelse(plot_data1$split, 'red', 'black'))
lapply(which(results_df$release_cond=="NEWPAIR" | results_df$release_cond=="OLDPAIR"
), function(i) {
  plot_datan <- gps_list3[[i]][which(!is.na(gps_list3[[i]]$Dist_partner)),]
  points(plot_datan$Dist_partner, 
         pch=16, cex=0.5,
         col=ifelse(plot_datan$split, 'red', 'black'))
  lines(plot_datan$Dist_partner, lwd=0.25,
        col=ifelse(plot_datan$split, 'red', 'black'))
}
)
abline(h=split_threshold, col='purple', lty=2, lwd=2)


##################
results <- lapply(c(1:length(gps_list3)), function(i){
  df0 <- gps_list3[[i]]
  df0 <- df0[which(df0$Speed.km.h.>30),]

  time_homing_secs <- as.numeric(difftime(df0$DT[nrow(df0)], df0$DT[1], units='secs'))
  homing_speed <- mean(df0$Speed.km.h., na.rm=T)
  
  if (!nrow(df0)){
    return(c(df0$bird[1], df0$site[1], df0$release[1], NA, NA, NA,
             NA, NA, NA, NA, NA, NA,
             NA, NA, 
             NA, NA,
             NA))
  }
  
  if (any(df0$homed, na.rm=T)){homed <- T}else{homed <- F}

  front_back_swaps <- sum(diff(sign(df0$Dist_ahead[which(df0$split==F)])) != 0)

  leftRS <- which(df0$DistRS<2000)[length(which(df0$DistRS<2000))]
  df_leaving <- df0[1:leftRS,]
  
  if (leftRS<nrow(df0)){
    df_left <- df0[(leftRS+1):nrow(df0),]
    
    home_approach <- distHaversine(c(df_left$Longitude[1], df_left$Latitude[1]), home_coords) - 
      distHaversine(c(df_left$Longitude[nrow(df_left)], df_left$Latitude[nrow(df_left)]), home_coords)
    hei_incl_splitters <- home_approach/sum(df_left$Distance.m., na.rm=T)
    
    if (df0$release[1]==2 | df0$release[1]==4 | df0$release[1]==5){
      if (any(df_left$split, na.rm=T)){
        hei <- NA
      }else{
        home_approach <- distHaversine(c(df_left$Longitude[1], df_left$Latitude[1]), home_coords) - 
          distHaversine(c(df_left$Longitude[nrow(df_left)], df_left$Latitude[nrow(df_left)]), home_coords)
        hei <- home_approach/sum(df_left$Distance.m., na.rm=T)
      }}else{
        hei <- hei_incl_splitters
        }
    
  } else{
    hei_incl_splitters <- NA
    hei <- NA
  }
  
  first2km_partner_dist <- mean(df_leaving$Dist_partner[which(df_leaving$split==F)])
  
  
  if (df0$release[1]==2 | df0$release[1]==4 | df0$release[1]==5){
    split_any <- any(df0$split, na.rm=T)
    
    if (any(df_leaving$split, na.rm=T)){
      hei_leaving <- NA
      VVT <- NA
    }else{
      home_approach_leaving <- distHaversine(c(df_leaving$Longitude[1], df_leaving$Latitude[1]), home_coords) - 
        distHaversine(c(df_leaving$Longitude[nrow(df_leaving)], df_leaving$Latitude[nrow(df_leaving)]), home_coords)
      hei_leaving <- home_approach_leaving/sum(df_leaving$Distance.m., na.rm=T)
      
      VVT <- as.numeric(difftime(df_leaving$DT[nrow(df_leaving)], df_leaving$DT[1], units='secs'))
    }
    
    mean_partner_dist <- mean(df0$Dist_partner[which(df0$split==F)])
    
    mean_dist_ahead <- mean(df0$Dist_ahead[which(df0$split==F & df0$Dist_partner < 50)])
    mean_dist_sideways <- mean(df0$Dist_sideways[which(df0$split==F & df0$Dist_partner < 50)])
    
    if (split_any){
      df_beforesplit <- df0[which(!df0$split),]
      
      time_homing_secs_together <- as.numeric(difftime(df_beforesplit$DT[nrow(df_beforesplit)], df_beforesplit$DT[1], units='secs'))
    }else{
      time_homing_secs_together <- time_homing_secs
      HEI_before_without_split <- hei
    }
    
  }else{
    
    home_approach_leaving <- distHaversine(c(df_leaving$Longitude[1], df_leaving$Latitude[1]), home_coords) - 
      distHaversine(c(df_leaving$Longitude[nrow(df_leaving)], df_leaving$Latitude[nrow(df_leaving)]), home_coords)
    hei_leaving <- home_approach_leaving/sum(df_leaving$Distance.m., na.rm=T)
    
    VVT <- as.numeric(difftime(df_leaving$DT[nrow(df_leaving)], df_leaving$DT[1], units='secs'))
    
    split_any <- NA
    time_homing_secs_together <- NA
    
    mean_partner_dist <- NA
    mean_dist_ahead <- NA
    mean_dist_sideways <- NA
  }
  

  return(c(df0$bird[1], df0$site[1], df0$release[1], time_homing_secs, hei_incl_splitters, hei, homing_speed,
           mean_partner_dist, first2km_partner_dist, hei_leaving, split_any, VVT,
           mean_dist_ahead, mean_dist_sideways, 
           time_homing_secs_together, homed,
           front_back_swaps))
})
results <- do.call(rbind, lapply(results, function(x) as.data.frame(t(x))))
colnames(results) <- c("bird", "site", "release", "time_homing_secs", "HEI_incl_splitters", "HEI", "homing_speed",
                       "Mean_partner_distance", "Mean_partner_distance_leaving", 
                       "HEI_leaving",  "split_any", "VVT",
                       "mean_dist_ahead", "mean_dist_sideways", 
                       "time_homing_secs_together", "homed",
                       "FB_swaps")
results_df1 <- merge(results_df, results, by = c("bird", "site", "release"), all.x=T, all.y=F)

results_df1$time_homing_secs <- as.numeric(results_df1$time_homing_secs)
results_df1$time_homing_secs_together <- as.numeric(results_df1$time_homing_secs_together)

results_df1$homing_speed <- as.numeric(results_df1$homing_speed)

results_df1$HEI_incl_splitters <- as.numeric(results_df1$HEI_incl_splitters)

results_df1$HEI <- as.numeric(results_df1$HEI)
results_df1$Mean_partner_distance <- as.numeric(results_df1$Mean_partner_distance)

results_df1$Mean_partner_distance_leaving <- as.numeric(results_df1$Mean_partner_distance_leaving)
results_df1$HEI_leaving <- as.numeric(results_df1$HEI_leaving)

results_df1$VVT <- as.numeric(results_df1$VVT)

results_df1$experimental_release <- as.factor(results_df1$release - 1)
results_df1$release <- as.factor(results_df1$release)

results_df1$paired_release_n <- ifelse(results_df1$release == 2, 1, 
                                       ifelse(results_df1$release == 4, 2, 
                                              ifelse(results_df1$release == 5, 3, 
                                                     NA)))

results_df1$site <- as.factor(results_df1$site)
results_df1$Partner_old_new0 <- as.factor(results_df1$Partner_old_new)
results_df1$Partner_old_new <- factor(ifelse(results_df1$Partner_old_new=="Old", "Familiar", "Unfamiliar"), levels=c("Familiar", "Unfamiliar"))
results_df1$Pair_ID <- as.factor(results_df1$Pair_ID)
results_df1$partner <- ifelse(results_df1$release==1 | results_df1$release==3 | results_df1$release==6,
                              ",", results_df1$partner)
results_df1$split_any <- as.logical(unlist(results_df1$split_any))
results_df1$mean_dist_ahead <- as.numeric(results_df1$mean_dist_ahead)

results_df1$mean_dist_sideways <- as.numeric(results_df1$mean_dist_sideways)

results_df1$homed <- as.logical(results_df1$homed)

results_df1$FB_swaps <- as.numeric(results_df1$FB_swaps)

results_df1$birdAB <- NA
results_df1$birdAB[which(results_df1$release_cond=="NEWPAIR" | results_df1$release_cond=="OLDPAIR")] <- ifelse(
  results_df1$bird[which(results_df1$release_cond=="NEWPAIR" | results_df1$release_cond=="OLDPAIR")]>
    results_df1$partner[which(results_df1$release_cond=="NEWPAIR" | results_df1$release_cond=="OLDPAIR")], "A", "B")
length(which(results_df1$birdAB=="A"))
length(which(results_df1$birdAB=="B"))


find_nearest_distance <- function(point, track) {
  distances <- distHaversine(c(point[2], point[1]), 
                             cbind(track$Longitude, track$Latitude))
  return(min(distances))  # Return the minimum distance
}

track_distances <- function(ind_in, left_RS=T, track_baseline=NA, remove_splitting=T){
  list_n_solo <- results_df1$list_n[ind_in]
  
  if (is.na(track_baseline)){
    release_n_prev <- as.numeric(as.character(results_df1$release[ind_in]))-1
  }else{
    release_n_prev <- track_baseline
  }
  
  previous_track <- results_df1$list_n[which(results_df1$bird == results_df1$bird[ind_in] & 
                                               results_df1$site==results_df1$site[ind_in] &
                                               results_df1$release == release_n_prev)]
  
  if (length(previous_track)==0){
    return(NA)
  }
  df <- gps_list3[[list_n_solo]]
  
  df_prev <- gps_list3[[previous_track]]
  
  if (left_RS){
    df <- df[df$LeftRS==T,]
  }
  
  if (remove_splitting){
    if (any(df$split, na.rm=T) | any(df_prev$split, na.rm=T)){
      return(NA)
    }
  }
  df <- df[df$Speed.km.h.>30,]
  df_prev <- df_prev[df_prev$Speed.km.h.>30,]
  
  if (nrow(df)==0 | nrow(df_prev)==0){
    return(NA)
  }
  
  # Calculate the nearest neighbor distance for each point in track1
  nearest_distances <- apply(data.frame(df$Latitude, df$Longitude), 1,
                             find_nearest_distance, track = df_prev)
  # Calculate mean distance
  mean_distance <- mean(nearest_distances)
  return(mean_distance)
}

results_df1$distance_solo_to_previous_track <- NA
results_df1$distance_solo_to_previous_track[which(results_df1$release_cond=="solo")] <- unlist(
  lapply(which(results_df1$release_cond=="solo"), function(i) {
    print(i)
    track_distances(i)}))


########### TRANSFER ENTROPIES

compute_rotation_from_bearing <- function(df, bearing_col = "Course", direction = FALSE) {
  if (!(bearing_col %in% names(df))) {
    stop("Dataframe must contain the specified bearing column")
  }
  rotation <- c(NA, diff(df[[bearing_col]]))
  rotation <- ((rotation + 180) %% 360) - 180
  
  if (direction) {
    rotation <- ifelse(rotation >= 0, 1, -1)
  }
  
  # binary rotation column: positive = 1, negative = 0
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

pair_releases_ns <- results_df1$list_n[which(results_df1$experimental_release == "1" |
                                               results_df1$experimental_release == "3" |
                                               results_df1$experimental_release == "4")]



History_length <- 3
Min_sample_length <- (25*(2^History_length))

results_df1$lead_entAB <- NA
results_df1$lead_entBA <- NA
results_df1$TE_sample_length <- NA

for (p in pair_releases_ns) {
  print(p)
  
  track_data <- gps_list3[[p]]
  track_data <- track_data[which(track_data$split==F & track_data$Speed.km.h.>30), ]

  partner_ind <- results_df1$partner_list_n[which(results_df1$list_n == p)]
  
  if (length(partner_ind) & !is.na(partner_ind)) {
    
    partner_data <- gps_list3[[partner_ind]]
    partner_data <- partner_data[which(partner_data$split==F & partner_data$Speed.km.h.>30), ]
    
    if (nrow(track_data)>0 & nrow(partner_data)>0){
      track_data_rot <- compute_rotation_from_bearing(track_data)[-c(1,2),]
      partner_data_rot <- compute_rotation_from_bearing(partner_data)[-c(1,2),]
      
      track_data_rot <- track_data_rot[!duplicated(track_data_rot$DT), ]
      partner_data_rot <- partner_data_rot[!duplicated(partner_data_rot$DT), ]
      
      
      # Align times
      common_times <- intersect(track_data_rot$DT, partner_data_rot$DT)
      
      if (length(common_times) >= Min_sample_length) {
        
        track_data_rot_cut <- track_data_rot[which(track_data_rot$DT %in% common_times),]
        partner_data_rot_cut <- partner_data_rot[which(partner_data_rot$DT %in% common_times),]
        
        track_data_rot_cut2 <- track_data_rot_cut[!duplicated(track_data_rot_cut$DT), ]
        partner_data_rot_cut2 <- partner_data_rot_cut[!duplicated(partner_data_rot_cut$DT), ]
        
        if (nrow(track_data_rot_cut2)!=nrow(partner_data_rot_cut2)){
          print("ERROR")
        }
        
        rA_in <- track_data_rot_cut2$rotation_bin
        rB_in <- partner_data_rot_cut2$rotation_bin
        
        out <- compute_pairwise_TE(rA_in, rB_in, history = History_length)
        out1 <- out[3]$coef[1]
        
        out_inv <- compute_pairwise_TE(rB_in, rA_in, history = History_length)
        outs_inv1 <- out_inv[3]$coef[1]
        
        results_df1$lead_entAB[p] <- out1
        results_df1$lead_entBA[p] <- outs_inv1
        results_df1$TE_sample_length[p] <- length(rA_in)
    }
    }
  }
}

length(which(!is.na(results_df1$lead_entAB)))
length(which(!is.na(results_df1$partner_list_n) & (results_df1$release_cond=="NEWPAIR" | results_df1$release_cond=="OLDPAIR")))
length(which(!is.na(results_df1$lead_entAB)))/length(which(!is.na(results_df1$partner_list_n) & (results_df1$release_cond=="NEWPAIR" | results_df1$release_cond=="OLDPAIR")))

results_df1$lead_diff <- results_df1$lead_entAB - results_df1$lead_entBA
results_df1$abs_lead_diff <- abs(results_df1$lead_diff)


write.csv(results_df1, paste(out_path, "Partner_familiarity_stats_df_2026_upload.csv", sep=""))
saveRDS(gps_list3, paste(out_path, "Partner_familiarity_gpslist_2026_upload.rds", sep=""))





