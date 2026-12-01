rm(list=ls())
# Load helper functions
source('addendum.R')

# Define start and end years for the date index and input filenames
startingyear<-as.character(c("1981","2001"))
startingyear_file<-as.character(c("1980","2000"))
endingyear<-as.character(c("2000","2020"))
endingyear_file<-as.character(c("1999","2019"))

# Base file path for ERA5 data and empty object for the combined time series
path<-"data/ERA5/T_PR_7_Cities_ERA5_"
pr.xts<-NULL

# Loop over each period, load the data, and append it to the xts object
for (k in 1:length(startingyear)) {
  
  # Build filename and load the .RData file (contains PR_era_cities)
  namefile<-paste(path,startingyear_file[k],"-",endingyear_file[k],".RData",sep = "")
  load(namefile)
  
  # Create a daily date sequence for the current period
  startingday<-paste(startingyear[k],"-01-01",sep = "")
  endingday<-paste(endingyear[k],"-12-31",sep = "")
  days<-seq.Date(as.Date(startingday), as.Date(endingday), by="day")
  
  # Transpose matrix (rows = days, columns = cities) and append to xts series
  precipitation<-t(PR_era_cities)
  pr.xts<-xts::rbind.xts(pr.xts,xts::xts(precipitation, order.by = days))
}

# Assign column names for the 7 cities
colnames(pr.xts)<-paste("city",1:7,sep="")

# Define the full date range across all periods
startingday<-paste(startingyear[1],"-01-01",sep = "")
endingday<-paste(endingyear[length(endingyear)],"-12-31",sep = "")

# Split the combined time series into meteorological seasons
pr.xts<-season_split_xts(pr.xts,start_date = as.Date(startingday),end_date = as.Date(endingday))

# Save to file
save(pr.xts,file=paste("era5-all",".Rdata",sep=""))
