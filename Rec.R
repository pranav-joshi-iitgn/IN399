Seasonal_Water_Consumption <- function(
    t,                         # vector of days
    T_drought,                 # day of study when drought occurred
    Water_peak_pre_drought = 700,   # Gallons Per Day
    Water_trough_pre_drought = 300,
    Water_trough_post_drought = 200,
    Water_peak_post_drought = 500
) {
  # Using sigmoid to join smoothly
  sigmoid <- 1 / (1 + exp(-(t - T_drought) / 30))
  
  # Seasonal variation is sinusoidal
  s <- -cos(2 * pi * t / 365)
  
  # Calculate consumption levels for pre-drought period
  Water_pre_drought <- (
    (Water_trough_pre_drought + Water_peak_pre_drought) / 2 
    + s * (Water_peak_pre_drought - Water_trough_pre_drought) / 2
  )
  
  # Calculate consumption levels for post-drought period
  Water_post_drought <- (
    (Water_trough_post_drought + Water_peak_post_drought) / 2
    + s * (Water_peak_post_drought - Water_trough_post_drought) / 2
  )
  
  # Blend the two periods using the sigmoid transition
  Water <- Water_pre_drought * (1 - sigmoid) + sigmoid * Water_post_drought
  
  return(Water)
}


Rollout_Distributions <- function(
    start,
    t, T_val, T_volstart,
    initial_fraction_metered = 2/9,
    final_fraction_volumetric = 5/6,
    tracking_period = 365,
    # first peak around 2011 Jul. This is about 1/9
    first_peak_date = as.Date("2011-07-01"),
    first_peak = 1/9,
    first_peak_spread = 365,
    # two other peaks around 2018, merged as a single peak at 2019
    second_peak_date = as.Date("2019-01-01"),
    second_peak = 1/9,
    second_peak_spread = 2*365
) {
  # --- Initial Period (p_f) ---

  p_f <- (t < T_volstart) * initial_fraction_metered
  
  fpt <- as.numeric(first_peak_date - start)
  fp <- first_peak * exp(-(first_peak_spread^-2) * (t - fpt)^2)
  
  spt <- as.numeric(second_peak_date - start)
  sp <- second_peak * exp(-(second_peak_spread^-2) * (t - spt)^2)
  
  p_f <- p_f + sp + fp
  
  # --- Evolution (p_v) ---
  # Create the delayed p_f vector (p_f_delayed)
  zeros_padding <- rep(0, T_volstart + tracking_period)
  
  slice_end <- length(p_f) - tracking_period
  p_f_slice <- p_f[(T_volstart + 1):slice_end]
  
  p_f_delayed <- c(zeros_padding, p_f_slice)
  
  # Ensure p_f_delayed is the same length as t (handles edge cases)
  p_f_delayed <- p_f_delayed[1:length(t)]
  
  # Initialize p_v with zeros
  p_v <- rep(0, length(t))

  p_v[T_volstart + 1] <- p_f[T_volstart]
  
  # Calculate cumulative sum for the rollout period
  rollout_segment <- p_f_delayed[(T_volstart + 2):T_val]
  cumulative_rollout <- cumsum(rollout_segment)
  
  # Scale factor calculation
  raw_total <- cumulative_rollout[length(cumulative_rollout)]
  scale_factor <- (final_fraction_volumetric - initial_fraction_metered) / raw_total
  
  # Final calculation of p_v
  # We add the scaled cumulative sum to the starting value at T_volstart
  p_v[(T_volstart + 2):T_val] <- p_v[T_volstart + 1] + (cumulative_rollout * scale_factor)
  
  # Fill any remaining tail if T_val > length of cumulative sum
  if (T_val > (T_volstart + 1 + length(cumulative_rollout))) {
    p_v[T_val] <- p_v[T_val - 1]
  }

  return(list(p_v = p_v, p_f = p_f))
}

Create_Users <- function(
    T_val,           # number of days for which we have data
    p_f,             # fractions of houses in tracking period
    p_v,             # fractions of houses in volumetric period
    N = 1000,       # total number of houses
    tracking_period = 30 * 12 # days
) {
  # Initialize IDs and shuffle them
  IDs <- sample(0:(N - 1)) 
  used <- 0 # number of IDs used (0-based tracking to match IDs)
  
  # Initialize results with NA 
  Treatments_times <- rep(NA, N)
  Meter_start      <- rep(NA, N)
  
  # Round and convert fractions to counts
  N_f <- round(N * p_f)
  N_v <- round(N * p_v)
  
  # Tracking queue
  # In R, appending to a vector in a loop can be slow, 
  # but for N=10000, it's perfectly manageable.
  Track <- numeric(0)
  N_v_cur <- 0
  
  for (day in 0:(T_val - 1)) {
    # day + 1 for R indexing of N_f and N_v
    idx <- day + 1
    inc_N_f <- N_f[idx] - length(Track)
    inc_N_v <- N_v[idx] - N_v_cur
    
    if (used >= N) break
    if (used + inc_N_f + inc_N_v >= N) break
    if (inc_N_f + inc_N_v < 0) next # 'next' is R's 'continue'
    
    # Add new meters to the track
    if ((inc_N_f + inc_N_v) > 0) {
      new_indices <- (used + 1):(used + inc_N_f + inc_N_v)
      new_ids <- IDs[new_indices]
      
      Track <- c(Track, new_ids)
      
      # Assign start day to these IDs. 
      # Note: We use ID + 1 because IDs are 0 to N-1
      Meter_start[new_ids + 1] <- day
      used <- used + length(new_ids)
    }

    # Move users to volumetric treatment
    if (inc_N_v > 0) {
      for (i in 1:inc_N_v) {
        if (length(Track) == 0) break

        # Peek at the first ID in queue
        id_val <- Track[1]

        # Probabilistic treatment logic
        # Meter_start[id_val + 1] accesses the start day for that specific ID
        prob_treat <- 1 / (1 + exp(
                                   Meter_start[id_val + 1] 
                                   + tracking_period - day))
        prob_treat <- 1 - (1 - prob_treat)^length(Track)

        # R's runif(1) is equivalent to np.random.random()
        if (day > 1 && (runif(1) > prob_treat)) next

        # Equivalent to Track.popleft()
        id_val <- Track[1]
        Track <- Track[-1]

        Treatments_times[id_val + 1] <- day
        N_v_cur <- N_v_cur + 1
      }
    }
  }
  
  # Create a data frame
  house <- data.frame(
    "start.meter" = Meter_start,
    "start.treatment" = Treatments_times
  )

  return(house)
}


create_bills <- function(
    ID, info, Water, T_val,
    # extra params
    bill_days_mean = 30,
    bill_days_std = 2.5,
    alpha_i_mean = 0,
    alpha_i_std = 1,
    flat_bill_mean = 50,
    flat_bill_std = 10,
    epsilon_std = 1,
    price_mean = 1.2,
    price_std = 0.5,
    loser_factor = 0.6, 
    winner_factor = 1.04,
    rooms = 3
) {

  start_flat_bills <- as.integer(info$start.meter)

  # if(is.nan(start_flat_bills)){
  #   message("BAD")
  # }

  start_vol_bills <- info$start.treatment
  
  bills_list <- list()
  bill_days <- round(rnorm(1, mean = bill_days_mean, sd = bill_days_std))
  day <- start_flat_bills + bill_days
  
  # if(! ((day < T_val) == TRUE) && ((day < T_val) == FALSE)){
  #   message("BAAAD")
  # }

  alpha_i <- rnorm(1, mean = alpha_i_mean, sd = alpha_i_std)
  
  while (day < T_val) {
    # R uses 1-based indexing for the Water vector
    water_idx <- round(day - bill_days / 2) + 1
    # Boundary check for water index
    # water_idx <- max(1, min(length(Water), water_idx))
    
    alpha_t <- log(Water[water_idx])
    epsilon_it <- rnorm(1, mean = 0, sd = epsilon_std)
    
    log_water_fixed <- (alpha_t + alpha_i + epsilon_it)
    water_fixed <- 0.00133681 * bill_days * exp(log_water_fixed)
    
    price <- rnorm(1, mean = price_mean, sd = price_std)
    predicted_bill_vol <- water_fixed * price
    fixed_bill <- rnorm(1, mean = 30, sd = 10)
    
    predicted_bill <- predicted_bill_vol + fixed_bill
    flat_bill <- rnorm(1, mean = flat_bill_mean, sd = flat_bill_std)
    
    increment_bill <- predicted_bill - flat_bill_mean
    
    # Behavioral logic
    if (increment_bill > 5) {
      water_vol <- water_fixed * loser_factor
    } else if (increment_bill < 5) {
      water_vol <- water_fixed * winner_factor
    } else {
      water_vol <- water_fixed
    }
    
    bill_vol <- water_vol * price
    
    # Check if currently in volumetric billing period
    if (is.na(start_vol_bills)) {
      vol <- 0
    } else {
      vol <- as.integer(day >= start_vol_bills)
    }
    
    total_bill <- if (vol == 1) (bill_vol + fixed_bill) else flat_bill
    monthly_start_date <- day - bill_days + 1
    
    # Append row as a list
    bills_list[[length(bills_list) + 1]] <- list(
      id = ID,
      start.date = monthly_start_date,
      start.date.flat = if (vol == 1) NA else monthly_start_date,
      rooms = rooms,
      water = if (vol == 1) water_vol else water_fixed,
      total.bill = total_bill,
      price = price,
      bill.days = if (vol == 1) bill_days else NA,
      bill.days.flat = if (vol == 1) NA else bill_days,
      diff.dates = if (vol == 1) NA else 0,
      bill.vol = if (vol == 1) bill_vol else NA,
      bill.fix = if (vol == 1) fixed_bill else NA,
      vol = vol
    )
    
    # Increment days
    bill_days <- round(rnorm(1, mean = bill_days_mean, sd = bill_days_std))
    day <- day + bill_days
  }
  
  # Convert list of lists to a Data Frame
  if (length(bills_list) == 0) return(NULL)
  
  # Efficiently bind rows
  bills_df <- do.call(rbind, lapply(bills_list, as.data.frame))
  return(bills_df)
}

Generate <- function() {
  # 1. Setup Dates
  end      <- as.Date("2020-01-01")
  start    <- as.Date("2008-01-01")
  volstart <- as.Date("2010-01-01")
  drought  <- as.Date("2014-01-01")
  
  # Calculate T values (days)
  T_val      <- as.numeric(end - start)
  T_volstart <- as.numeric(volstart - start)
  T_drought  <- as.numeric(drought - start)
  t          <- 0:(T_val - 1)
  
  # 2. Baseline Consumption
  Water <- Seasonal_Water_Consumption(t, T_drought)
  
  # 3. Rollout Probabilities
  rollout <- Rollout_Distributions(start, t, T_val, T_volstart)
  p_v <- rollout$p_v
  p_f <- rollout$p_f
  
  # 4. Create Households
  house <- Create_Users(T_val, p_f, p_v)
  
  # Remove houses that aren't metered (dropna equivalent)
  house <- house[!is.na(house$start.meter), ]

  # 5. Iterative Bill Generation
  # Use the row names of the 'house' dataframe as IDs
  house_ids <- as.numeric(rownames(house)) - 1
  l <- length(house_ids)
  chunks <- list()
  
  message("Starting bill generation...")
  
  for (i in seq_along(house_ids)) {
    ID <- house_ids[i]
    
    # Generate bills and round to 2 decimals
    # lapply(..., round, 2) is a common R way to round an entire list/dataframe
    bills <- create_bills(ID, house[i, ], Water, T_val)
    
    # Only append if bills were generated (create_bills might return NULL)
    if (!is.null(bills)) {
      # Rounding numeric columns like Python's .round(2)
      nums <- sapply(bills, is.numeric)
      bills[nums] <- round(bills[nums], 2)
      chunks[[i]] <- bills
    }

    
    # Progress monitoring
    if (i %% 20 == 0) {
      message((paste(c(round(100 * i / l, 2), "% done\n"), collapse = " ")),appendLF = FALSE)
    }
  }
  
  # 6. Concatenate all chunks (pd.concat equivalent)
  # bind_rows is very efficient; do.call(rbind, ...) is the base R way
  final_bills <- do.call(rbind, chunks)
  
  return(final_bills)
}


# Run the full simulation
bills <- Generate()

print("\nSummary\n")

print("Volumetric Bills")

vol_bills <- bills[bills$vol == 1, ]
na_summary <- colMeans(is.na(vol_bills))
print(na_summary)

print("Flat Bills")

vol_bills <- bills[bills$vol == 0, ]
na_summary <- colMeans(is.na(vol_bills))
print(na_summary)

# Save the bills dataframe to a CSV file
write.csv(bills, "generated_data.csv", row.names = FALSE)

# Optional: To verify the file was saved and check its size
file_info <- file.info("generated_data.csv")
cat("File saved successfully. Size:", round(file_info$size / 1024^2, 2), "MB\n")

