## This is the script for eye-tracking data preprocessing
## by Dongyu Gong & Dejan Draschkow

## let's set a seed for replicability
set.seed(2024)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())

## let's load some libraries
library(eyelinker)
library(dplyr)
library(zoo)
library(intervals)

## let's read into the data
files <- list.files(path="/Users/dongyu/Documents/2022-2023AcademicYear/Second Project/data/eye",pattern = "28_AB.asc", recursive=F)
for (file in files){
  print(file)
  # check if the .asc file was already converted into csv
  if (!file.exists(paste('Output/csv',sub('.asc','.csv',file), sep = "/"))) {
    if (file.exists(paste('Output/Rdata',sub('.asc','.Rdata',file), sep = "/"))) {
      load(paste('Output/Rdata',sub('.asc','.Rdata',file), sep = "/"))
    } else {
      dat <- read.asc(paste('/Users/dongyu/Documents/2022-2023AcademicYear/Second Project/data/eye',file,sep = '/'))
      save(dat, file = paste('Output/Rdata',sub('.asc','.Rdata',file),sep = '/'))
    }
    raw <- dat$raw
    raw <- dplyr::mutate(raw,participant = sub('.asc','',file)) 
    sampling_rate <- dat$info['sample.rate'][1,1]
    
    # detect blinks and put a +/- 100 ms window around it
    Blink <- cbind(dat$blinks$stime, dat$blinks$etime)
    Suspect <- intervals::expand(intervals::Intervals(Blink), 100, "absolute")
    raw <- dplyr::mutate(raw, suspect = time %In% Suspect)
    
    if (unique(raw$participant)=='23_EB'){
      raw$xp <- raw$xpl
      raw$yp <- raw$ypl
      raw$ps <- raw$psl
      # rewrite the data 100 ms before and 100 ms after detected NaN clusters as NaN,so that the noisy data surrounding the blink is also interpolated.
      raw$xp[raw$suspect == TRUE] <- NA #expand the blink window by +/- 100 ms
      raw$yp[raw$suspect == TRUE] <- NA
      raw$ps[raw$suspect == TRUE] <- NA
      raw <- dplyr::mutate(raw, xp=zoo::na.approx(xp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, yp=zoo::na.approx(yp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, ps=zoo::na.approx(yp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, meanxp = xp,meanyp = yp,meanps = ps)
    }
    else if (dat$info$mono==TRUE) {
      # rewrite the data 100 ms before and 100 ms after detected NaN clusters as NaN,so that the noisy data surrounding the blink is also interpolated.
      raw$xp[raw$suspect == TRUE] <- NA #expand the blink window by +/- 100 ms
      raw$yp[raw$suspect == TRUE] <- NA
      raw$ps[raw$suspect == TRUE] <- NA
      raw <- dplyr::mutate(raw, xp=zoo::na.approx(xp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, yp=zoo::na.approx(yp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, ps=zoo::na.approx(yp, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, meanxp = xp,meanyp = yp,meanps = ps)
    } else {
      # rewrite the data 100 ms before and 100 ms after detected NaN clusters as NaN,so that the noisy data surrounding the blink is also interpolated.
      raw$xpl[raw$suspect == TRUE] <- NA #expand the trackloss window by +/- 100 ms raw$xpr [raw$suspect == TRUE] <- NA
      raw$xpr[raw$suspect == TRUE] <- NA
      raw$ypl[raw$suspect == TRUE] <- NA
      raw$ypr[raw$suspect == TRUE] <- NA
      raw$psl[raw$suspect == TRUE] <- NA
      raw$psr[raw$suspect == TRUE] <- NA
      raw <- dplyr::mutate(raw, xpl=zoo::na.approx(xpl, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, xpr=zoo::na.approx(xpr, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, ypl=zoo::na.approx(ypl, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, ypr=zoo::na.approx(ypr, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, psl=zoo::na.approx(psl, na.rm = FALSE, rule = 2))
      raw <- dplyr::mutate(raw, psr=zoo::na.approx(psr, na.rm = FALSE, rule = 2))      
      raw <- dplyr::mutate(raw, meanxp = (xpl+xpr)/2, meanyp = (ypl+ypr)/2, meanps = (psl+psr)/2)
    }
    
    # add messages column 
    triggerMsg <- subset(dat$msg,grepl('Trigger', dat$msg$text))
    raw <- left_join(raw,triggerMsg %>% select(time,text),by = c("time"))
    colnames(raw)[colnames(raw) == 'text'] <- 'trigger'
    
    # specify the cumulative time passed within each trial
    raw <- group_by(raw,block) %>% dplyr::mutate(time_elapsed = time - min(time)) %>% ungroup
    
    # specify trackloss
    raw <- dplyr::mutate(raw, trackloss = if_else(is.na(meanps),1,0))
    
    raw <- dplyr::select(raw,participant,time,block,time_elapsed,meanxp,meanyp,meanps,trigger,trackloss)
    
    # only include trials in the testing session
    if (unique(raw$participant)=='01_PY' | unique(raw$participant) == '28_AB') {
      raw$block <- raw$block + 80
    } # deal with an unusal situation on one participant
    testdata <- subset(raw, as.numeric(block) > 80)
    rm(raw)
    
    # set cue status (cue onset, cue delay period end) according to triggers
    testdata <- dplyr::mutate(testdata, cue_status = case_when(
      trigger %in% c("Trigger 210","Trigger 221","Trigger 222","Trigger 231","Trigger 232") ~ 'onset',
      trigger %in% c("Trigger 11","Trigger 12","Trigger 181","Trigger 182","Trigger 191","Trigger 192","Trigger 21","Trigger 22","Trigger 31","Trigger 32") ~ 'end'))
    
    # set cue type according to triggers
    testdata <- dplyr::mutate(testdata, cue_type = case_when(
      trigger == "Trigger 210" ~ 'neutral',
      trigger == "Trigger 231" ~'wm1',
      trigger == "Trigger 232" ~'wm2',
      trigger == "Trigger 221" ~'ltm1',
      trigger == "Trigger 222" ~'ltm2'))
    
    # set cue category by classifying different cue types
    testdata <- group_by(testdata,block) %>% 
      dplyr::mutate(cue_category = case_when(
        any(cue_type %in% c('wm1','wm2')) ~ "WM",
        any(cue_type %in% c('ltm1','ltm2')) ~ "LTM",
        any(cue_type %in% c('neutral')) ~ "Neutral")) %>% ungroup
    
    # extract the wm_locs  and ltm_locs
    if (any(as.numeric(substr(testdata$participant,1,2)) %% 2==0)){
      ltm_loc = c(1,4)
      wm_loc = c(3,2)
    } else {
      ltm_loc = c(3,2)
      wm_loc = c(1,4)
    }
    testdata$ltm_locs <- list(ltm_loc)
    testdata$wm_locs <- list(wm_loc)
    
    # set cue locs according to cue types
    testdata <- group_by(testdata,block) %>% 
      dplyr::mutate(cue_loc = case_when(
        any(cue_type %in% c('wm1')) ~ wm_loc[1],
        any(cue_type %in% c('wm2')) ~ wm_loc[2],
        any(cue_type %in% c('ltm1')) ~ ltm_loc[1],
        any(cue_type %in% c('ltm2')) ~ ltm_loc[2],
        any(cue_type %in% c('neutral')) ~ 0)) %>% ungroup
    
    # set left vs. right cue direction by classifying cue locs 
    testdata <- group_by(testdata,block) %>% 
      dplyr::mutate(cue_dir_lr = as.factor(case_when(
        cue_loc %in% c(1,3) ~ 'left',
        cue_loc %in% c(2,4) ~ 'right',
        cue_loc %in% c(0) ~ 'neutral'))) %>% ungroup
    
    # set top vs. bottom cue direction by classifying cue locs
    testdata <- group_by(testdata,block) %>% 
      dplyr::mutate(cue_dir_tb = as.factor(case_when(
        cue_loc %in% c(1,2) ~ 'top',
        cue_loc %in% c(3,4) ~ 'bottom',
        cue_loc %in% c(0) ~ 'neutral'))) %>% ungroup
    
    # pre-cue baseline
    from = -250/(1000/sampling_rate)
    to = 0
    precue_length = to - from
    # epoch pre-cue period (from:to)
    testdata$cueFrame <- NA
    testdata$cueFrame[rep(which(testdata$trigger == "Trigger 210"), each=precue_length+1) + from:to] <- from:to # + 1 because 0 is in the window
    testdata$cueFrame[rep(which(testdata$trigger == "Trigger 221"), each=precue_length+1) + from:to] <- from:to
    testdata$cueFrame[rep(which(testdata$trigger == "Trigger 222"), each=precue_length+1) + from:to] <- from:to # + 1 because 0 is in the window
    testdata$cueFrame[rep(which(testdata$trigger == "Trigger 231"), each=precue_length+1) + from:to] <- from:to
    testdata$cueFrame[rep(which(testdata$trigger == "Trigger 232"), each=precue_length+1) + from:to] <- from:to # + 1 because 0 is in the window
    # take out early samples to make the file smaller
    testdata$cueFrame[testdata$time_elapsed < 1800 & is.na(testdata$cueFrame)] <- "OUT"
    testdata$cueFrame[is.na(testdata$cueFrame)]<-"post"
    testdata <- testdata[testdata$cueFrame!="OUT",]
    # set cue frame post cue onset according to the length of each trial
    testdata$temp <- sequence(rle(as.character(testdata$cueFrame))$lengths)
    testdata$cueFrame[testdata$cueFrame=="post"] <- testdata$temp[testdata$cueFrame=="post"] 
    testdata <- subset(testdata, select = -c(temp))
    testdata$cueFrame <- as.numeric(testdata$cueFrame)
    # take out early and late samples to focus on cue period and make a more sparse file
    testdata <- testdata[testdata$cueFrame < 2000,]
    
    # Write CSV
    data.table::fwrite(testdata, paste('Output/csv',sub('.asc','.csv',file), sep = "/"))
  }
}

