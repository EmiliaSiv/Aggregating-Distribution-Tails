rm(list=ls())
# Load helper functions
source("addendum.R")

# Define 20-year time periods from 1981 to 2100
startingyear<-as.character(seq(1981,2100,by=20))
endingyear<-as.character(seq(2000,2100,by=20))

#################################
# 1. MRI-ESM2-0 (Standard Gregorian calendar)

climodel<-"MRI-ESM2-0_"
path<-"data/MRI/T_PR_7_Cities_CMIP6_mod_"
pr.xts<-NULL

# Load each 20-year period and append to a single xts time series
for (k in 1:length(startingyear)) {
  
  namefile<-paste(path,climodel,startingyear[k],"-",endingyear[k],".RData",sep = "")
  load(namefile)
  
  # Create daily date sequence and transpose data (rows = days, columns = cities)
  startingday<-paste(startingyear[k],"-01-01",sep = "")
  endingday<-paste(endingyear[k],"-12-31",sep = "")
  days<-seq.Date(as.Date(startingday), as.Date(endingday), by="day")
  precipitation<-t(PR_mod_cities)
  pr.xts<-xts::rbind.xts(pr.xts,xts::xts(precipitation, order.by = days))
}

# Name columns, split into meteorological seasons, and save
colnames(pr.xts)<-paste("city",1:7,sep="")
startingday<-paste(startingyear[1],"-01-01",sep = "")
endingday<-paste(endingyear[length(endingyear)],"-12-31",sep = "")
pr.xts<-season_split_xts(pr.xts,start_date = as.Date(startingday),end_date = as.Date(endingday))
save(pr.xts,file=paste(climodel,"all",".Rdata",sep=""))

#################################
# 2. IPSL-CM6A-LR (Standard Gregorian calendar)

climodel<-"IPSL-CM6A-LR_"
path<-"data/IPSL/T_PR_7_Cities_CMIP6_mod_"
pr.xts<-NULL
for (k in 1:length(startingyear)) {
  namefile<-paste(path,climodel,startingyear[k],"-",endingyear[k],".RData",sep = "")
  load(namefile)
  startingday<-paste(startingyear[k],"-01-01",sep = "")
  endingday<-paste(endingyear[k],"-12-31",sep = "")
  days<-seq.Date(as.Date(startingday), as.Date(endingday), by="day")
  precipitation<-t(PR_mod_cities)
  pr.xts<-xts::rbind.xts(pr.xts,xts::xts(precipitation, order.by = days))
}
colnames(pr.xts)<-paste("city",1:7,sep="")
startingday<-paste(startingyear[1],"-01-01",sep = "")
endingday<-paste(endingyear[length(endingyear)],"-12-31",sep = "")
pr.xts<-season_split_xts(pr.xts,start_date = as.Date(startingday),end_date = as.Date(endingday))
save(pr.xts,file=paste(climodel,"all",".Rdata",sep=""))

#################################
# 3. GFDL-CM4 (365-day calendar without leap days)

climodel<-"GFDL-CM4_"
path<-"data/GFDL/T_PR_7_Cities_CMIP6_mod_"
pr.xts<-NULL
for (k in 1:length(startingyear)) {
  namefile<-paste(path,climodel,startingyear[k],"-",endingyear[k],".RData",sep = "")
  load(namefile)
  
  # Insert NA rows on Feb 29 to align with the Gregorian calendar
  startingday<-paste(startingyear[k],"-01-01",sep = "")
  endingday<-paste(endingyear[k],"-12-31",sep = "")
  tmp<-insert_feb29_na(t(PR_mod_cities),startingday,endingday)
  pr.xts<-xts::rbind.xts(pr.xts,tmp)
}
colnames(pr.xts)<-paste("city",1:7,sep="")
startingday<-paste(startingyear[1],"-01-01",sep = "")
endingday<-paste(endingyear[length(endingyear)],"-12-31",sep = "")
pr.xts<-season_split_xts(pr.xts,start_date = as.Date(startingday),end_date = as.Date(endingday))
save(pr.xts,file=paste(climodel,"all",".Rdata",sep=""))

#################################
# 4. CNRM-CM6-1 (Standard Gregorian calendar)

climodel<-"CNRM-CM6-1_"
path<-"data/CNRM/T_PR_7_Cities_CMIP6_mod_"
pr.xts<-NULL
for (k in 1:length(startingyear)) {
  namefile<-paste(path,climodel,startingyear[k],"-",endingyear[k],".RData",sep = "")
  load(namefile)
  startingday<-paste(startingyear[k],"-01-01",sep = "")
  endingday<-paste(endingyear[k],"-12-31",sep = "")
  days<-seq.Date(as.Date(startingday), as.Date(endingday), by="day")
  precipitation<-t(PR_mod_cities)
  pr.xts<-xts::rbind.xts(pr.xts,xts::xts(precipitation, order.by = days))
}
colnames(pr.xts)<-paste("city",1:7,sep="")
startingday<-paste(startingyear[1],"-01-01",sep = "")
endingday<-paste(endingyear[length(endingyear)],"-12-31",sep = "")
pr.xts<-season_split_xts(pr.xts,start_date = as.Date(startingday),end_date = as.Date(endingday))
save(pr.xts,file=paste(climodel,"all",".Rdata",sep=""))

#################################
# 5. UKESM1-0-LL (360-day calendar: 12 months x 30 days)

climodel <- "UKESM1-0-LL_"
path <- "data/UKESM/T_PR_7_Cities_CMIP6_mod_"
pr.xts <- NULL

for (k in 1:length(startingyear)) {
  namefile <- paste(path, climodel, startingyear[k], "-", endingyear[k], ".RData", sep = "")
  load(namefile)
  
  # Convert 360-day calendar data to real Gregorian dates (padding/truncating months)
  startingday <- paste(startingyear[k], "-01-01", sep = "")
  endingday <- paste(endingyear[k], "-12-31", sep = "")
  tmp_pr <- convert_360_to_gregorian(t(PR_mod_cities), startingday, endingday)
  pr.xts <- xts::rbind.xts(pr.xts, tmp_pr)
}

colnames(pr.xts) <- paste("city", 1:7, sep = "")

startingday <- paste(startingyear[1], "-01-01", sep = "")
endingday <- paste(endingyear[length(endingyear)], "-12-31", sep = "")

pr.xts <- season_split_xts(pr.xts, start_date = as.Date(startingday), end_date = as.Date(endingday))

save(pr.xts, file = paste(climodel, "all", ".Rdata", sep = ""))
