# Split a 360-day calendar matrix into four seasonal matrices (DJF, MAM, JJA, SON)
extract_seasons_from_matrix <- function(x) {
  
  # Check dimensions
  nr <- nrow(x)
  p  <- ncol(x)
  
  if (nr %% 360 != 0)
    stop("Number of rows must be a multiple of 360.")
  
  N <- nr / 360      # Number of years
  S <- 90            # Days per season
  
  # Preallocate list of 4 seasonal matrices
  out <- vector("list", 4)
  names(out) <- c("DJF","MAM","JJA","SON")
  out[[1]] <- matrix(NA_real_, nrow = N * S, ncol = p)
  out[[2]] <- matrix(NA_real_, nrow = N * S, ncol = p)
  out[[3]] <- matrix(NA_real_, nrow = N * S, ncol = p)
  out[[4]] <- matrix(NA_real_, nrow = N * S, ncol = p)
  
  row_start <- 1
  
  for (k in 1:N) {
    
    # Row offset for year k
    offset <- (k - 1) * 360
    
    # Row indices for each season in a 360-day year
    idx1 <- c(1:60, 331:360) + offset  # DJF: Jan, Feb, Dec
    idx2 <- 61:150 + offset            # MAM: Mar, Apr, May
    idx3 <- 151:240 + offset           # JJA: Jun, Jul, Aug
    idx4 <- 241:330 + offset           # SON: Sep, Oct, Nov
    
    row_end <- row_start + S - 1
    
    # Assign seasonal rows for year k
    out[[1]][row_start:row_end, ] <- x[idx1, ]
    out[[2]][row_start:row_end, ] <- x[idx2, ]
    out[[3]][row_start:row_end, ] <- x[idx3, ]
    out[[4]][row_start:row_end, ] <- x[idx4, ]
    
    row_start <- row_end + 1
  }
  
  return(out)
}

# Convert a daily matrix to an xts object and split it by meteorological season
season_split_xts <- function(x, start_date, end_date = NULL) {
  # x: daily data matrix
  # start_date: starting date of the series (string or Date)
  # end_date: optional ending date (if NULL, computed automatically)
  
  if (!requireNamespace("xts", quietly = TRUE)) {
    stop("Package 'xts' is required.")
  }
  if (!requireNamespace("zoo", quietly = TRUE)) {
    stop("Package 'zoo' is required.")
  }
  
  # Build date sequence
  if (is.null(end_date)) {
    end_date <- start_date + nrow(x) - 1
  } else {
    end_date <- as.Date(end_date)
  }
  
  dates <- seq.Date(from = start_date, to = end_date, by = "day")
  
  if (length(dates) != nrow(x)) {
    stop("Length of data does not match the date range.")
  }
  
  # Create xts object
  X <- xts::xts(x, order.by = dates)
  
  # Extract months using zoo::index()
  months <- format(zoo::index(X), "%m")
  
  # Split by season
  DJF <- X[months %in% c("12", "01", "02")]
  MAM <- X[months %in% c("03", "04", "05")]
  JJA <- X[months %in% c("06", "07", "08")]
  SON <- X[months %in% c("09", "10", "11")]
  
  list(
    DJF = DJF,
    MAM = MAM,
    JJA = JJA,
    SON = SON
  )
}

# Insert NA rows on Feb 29 to align a 365-day series with the Gregorian calendar
insert_feb29_na <- function(x,startingday,endingday) {
  # Load required package
  if (!requireNamespace("xts", quietly = TRUE)) {
    stop("Package 'xts' is required.")
  }
  
  # Create full date sequence including leap days
  full_dates <- seq.Date(from = as.Date(startingday),
                         to   = as.Date(endingday),
                         by   = "day")
  
  # Create date sequence without leap days (matching the input vector x)
  dates_no_feb29 <- full_dates[!(format(full_dates, "%m-%d") == "02-29")]
  
  # Check that the input vector length matches expectation
  if (nrow(x) != length(dates_no_feb29)) {
    stop("Length of 'x' does not match expected number of days without Feb 29.")
  }
  
  # Create a full vector initialized with NA
  full_values <- matrix(NA, length(full_dates),ncol(x))
  
  # Insert existing data into the correct (non-Feb-29) positions
  full_values[!(format(full_dates, "%m-%d") == "02-29"),] <- x
  
  # Convert to xts
  xts::xts(full_values, order.by = full_dates)
}

# Convert a 360-day calendar matrix (12 x 30 days) to a Gregorian xts object
convert_360_to_gregorian <- function(x, startingday, endingday) {
  if (!requireNamespace("xts", quietly = TRUE)) {
    stop("Package 'xts' is required.")
  }
  
  # Full Gregorian date sequence
  full_dates <- seq.Date(from = as.Date(startingday),
                         to   = as.Date(endingday),
                         by   = "day")
  
  years <- unique(format(full_dates, "%Y"))
  n_years <- length(years)
  p <- ncol(x)
  
  if (nrow(x) != n_years * 360) {
    stop("Length of 'x' does not match expected number of days.")
  }
  
  out_matrix <- matrix(NA_real_, nrow = length(full_dates), ncol = p)
  
  out_row_idx <- 1
  in_row_idx <- 1
  
  for (y in years) {
    y_num <- as.numeric(y)
    
    # Check leap year and get actual month lengths
    is_leap <- (y_num %% 4 == 0 & y_num %% 100 != 0) | (y_num %% 400 == 0)
    days_in_months <- c(31, if (is_leap) 29 else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
    
    for (m in 1:12) {
      dim_target <- days_in_months[m]
      
      # Extract 30-day month block from input
      model_month <- x[in_row_idx:(in_row_idx + 29), , drop = FALSE]
      in_row_idx <- in_row_idx + 30
      
      if (dim_target == 30) { # Copy 30-day months as is
        out_matrix[out_row_idx:(out_row_idx + 29), ] <- model_month
        out_row_idx <- out_row_idx + 30
      } else if (dim_target == 31) { # Copy 30 days and pad day 31 with NA
        out_matrix[out_row_idx:(out_row_idx + 29), ] <- model_month
        out_matrix[out_row_idx + 30, ] <- NA_real_
        out_row_idx <- out_row_idx + 31
      } else if (dim_target == 28) { # Keep first 28 days for non-leap February
        out_matrix[out_row_idx:(out_row_idx + 27), ] <- model_month[1:28, ]
        out_row_idx <- out_row_idx + 28
      } else if (dim_target == 29) { # Keep first 29 days for leap-year February
        out_matrix[out_row_idx:(out_row_idx + 28), ] <- model_month[1:29, ]
        out_row_idx <- out_row_idx + 29
      }
    }
  }
  
  # Convert to xts
  xts::xts(out_matrix, order.by = full_dates)
}