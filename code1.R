################################################################################
#
# Heat- and cold-related occupational injuries in Europe: the first
# continent-wide analysis to inform occupational health policy actions
#
# R Code illustrating the analyses
#
# This is a simplified code with sample data.
# Results differ from those published in the article.
# 
# Contact: Tomáš Janoš (tomas.janos@isglobal.org)
# Last updated: 08 December 2026
#
################################################################################
#
# Important Notes!
#
# Occupational Injuries data cannot be shared with third parties.
# Therefore, this code uses sample of Belgium daily mortality data which is publicly available.
#
# Weekly occupational Injuries data uses novel methodological framework presented here:
# "Unbiased temperature-related mortality estimates using weekly and monthly health data: a new method for environmental epidemiology and climate impact studies"
# https://doi.org/10.1016/S2542-5196(24)00212-2
# Example code can be accessed via Github of the main author:
# https://github.com/xbasagana/aggregated
#
# This code uses example Principal Components for the second stage analysis.
#
################################################################################

# Clear the environment and the console
rm( list = ls() );
cat("\014");

# Required libraries
suppressMessages( library(dlnm) ); # Required Functions: logknots, crossbasis
suppressMessages( library(splines) ); # Required Functions: ns, bs
suppressMessages( library(lubridate) ); # Required Functions: wday, month
suppressMessages( library(mixmeta) ); # Required Functions: mixmeta
suppressMessages( library(ISOweek) ); # ISOweek2date
suppressMessages( library(ROCR) );
suppressMessages( library(dplyr) );


#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Definition of the parameters ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Formula for the Best Linear Unbiased Predictions and pooled coefficients
FORMULA_META = COEF_MODEL ~ PRINCIPAL_COMPONENT1 + PRINCIPAL_COMPONENT2;

# Formula of the model
FORMULA = health ~ splines::ns( date, df = round( DF_SEAS * length(date) / 365.25 ) ) + as.factor(dow) + as.factor(hol) + as.factor(pre_hol) + as.factor(post_hol) + CROSSBASIS_TEMP;

# Exposure-Response: type
FUNC_TEMP = "ns"

# Exposure-Response: percentiles of the temperature knots
PERC_TEMP = c(50) / 100;

# Lag-Response: minimum and maximum lag
MIN_LAG = 0;
MAX_LAG = 7;

# Lag-Response: lag knots
LAG_KNOTS = logknots( c( MIN_LAG, MAX_LAG ), 1 );

# Degrees of freedom per year for the seasonal and long-term trends
DF_SEAS = 8;

# Percentiles for the predictions of the cumulative Exposure-Response
vPERC_CROSSPRED = sort( unique( c( seq(  0.0,   1.0, 0.1 ),
                                   seq(  1.5,   5.0, 0.5 ),
                                   seq(  6.0,  94.0, 1.0 ),
                                   seq( 95.0,  98.5, 0.5 ),
                                   seq( 99.0, 100.0, 0.1 ) ) / 100 ) );

# Number of simulations
nSIM = 1000;

# Vector of time periods for all regions with health data: whole period
vPER = c( "Whole Period" );
nPER = length(vPER);

# Vector of temperature ranges
vRNG = c( "Total", "Total Cold", "Total Heat" );
nRNG = length(vRNG);

# 95% Confidence Interval
vCI95 = c(0.025,0.975);

# Value for seeding random variate generators
SET_SEED_VALUE = 76284739;


#xxxxxxxxxxxxxxxxxxxxxxxx#
#### Data Preparation ####
#xxxxxxxxxxxxxxxxxxxxxxxx#

# Reading the daily health data table
DATA_HEALTH_DAILY = read.csv( "./data_health_daily.csv" );
# Ensuring date is in a date format
DATA_HEALTH_DAILY$date = as.Date(DATA_HEALTH_DAILY$date, format = "%d/%m/%Y")

# Reading the daily temperature data table
DATA_TEMP_DAILY = read.csv( "./data_temp_daily.csv" );
# Ensuring date is in a date format
DATA_TEMP_DAILY$date = as.Date(DATA_TEMP_DAILY$date)

# Reading the daily public holidays data table
DATA_HOL_DAILY = read.csv( "./data_holidays_BE.csv" );
# Ensuring date is in a date format
DATA_HOL_DAILY$date = as.Date(DATA_HOL_DAILY$date, format = "%d/%m/%Y")

# Adding temperature data to daily health data table
DATA_HEALTH_DAILY = plyr::join( DATA_HEALTH_DAILY, DATA_TEMP_DAILY, by = c( "location", "date" ), type = "left" );

# Adding public holiday data to daily health data table
DATA_HEALTH_DAILY = plyr::join( DATA_HEALTH_DAILY, DATA_HOL_DAILY, by = c( "location", "date" ), type = "left" );

# Remove
rm(DATA_TEMP_DAILY, DATA_HOL_DAILY)

# Adding day of the week indicator to daily health data table
DATA_HEALTH_DAILY$dow = lubridate::wday( DATA_HEALTH_DAILY$date, week_start = 1 );

# Creating the vector of codes of the regions in the temperature and health Table
nREG = as.numeric(length(unique(DATA_HEALTH_DAILY$location)));
vREG = unique(DATA_HEALTH_DAILY$location);

# Creating the temperature and health lists with all the regions for the calibration and prediction periods
DATALIST_DATA_CALI = lapply( vREG, function(x) DATA_HEALTH_DAILY[ DATA_HEALTH_DAILY$location == x, ] );
names(DATALIST_DATA_CALI) = vREG;
rm(DATA_HEALTH_DAILY);


#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Location-Specific Associations ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Reduced coefficients
COEF_MODEL = matrix( data = NA, nREG, length(PERC_TEMP) +    1   , dimnames = list(vREG) );

# Reduced covariance matrices
VCOV_MODEL = vector( "list", nREG );
names(VCOV_MODEL) = vREG;

for( iREG in 1:nREG ){
  
  # Create pre- and post holidays variable
  DATALIST_DATA_CALI[[iREG]] <- DATALIST_DATA_CALI[[iREG]] %>%  mutate(pre_hol = dplyr::lead(hol, 1));
  DATALIST_DATA_CALI[[iREG]] <- DATALIST_DATA_CALI[[iREG]] %>%  mutate(post_hol = dplyr::lag(hol, 1));
  
  # This creates NA on the first and last day of analysis. Replace them with 0.
  DATALIST_DATA_CALI[[iREG]] <- DATALIST_DATA_CALI[[iREG]] %>% mutate(pre_hol = ifelse(is.na(pre_hol), 0, pre_hol), post_hol = ifelse(is.na(post_hol), 0, post_hol));
  
  # Cross-Basis of temperature
  CROSSBASIS_TEMP = crossbasis( DATALIST_DATA_CALI[[iREG]]$temp,
                                c( MIN_LAG, MAX_LAG ),
                                arglag = list( knots = LAG_KNOTS ),
                                argvar = list( knots = quantile( DATALIST_DATA_CALI[[iREG]]$temp, PERC_TEMP, na.rm = TRUE ),
                                               fun = FUNC_TEMP,
                                               Bound = range( DATALIST_DATA_CALI[[iREG]]$temp, na.rm = TRUE ) ) );

  # Fitting the Cross-Basis model
  GLM_MODEL = glm( formula = FORMULA,
                   DATALIST_DATA_CALI[[iREG]],
                   family = quasipoisson,
                   na.action = "na.exclude" );

  # For now, centering at median temperature
  CEN = median(DATALIST_DATA_CALI[[iREG]]$temp)
  
  # Regional reduced coefficients and covariance matrix: cumulative Exposure-Response
  REDUCED = crossreduce( CROSSBASIS_TEMP,
                         GLM_MODEL,
                         model.link = "log",
                         cen = CEN );
  COEF_MODEL[iREG,] = coef( REDUCED );
  VCOV_MODEL[[iREG]] = vcov( REDUCED );
  rm(REDUCED);
  
  rm(CROSSBASIS_TEMP, GLM_MODEL);
  
}
rm(iREG);


#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Multivariate Meta-Analysis and Best Linear Unbiased Predictions ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Creating objects
META = BLUP = vector( "list", 1 );

# Regional cumulative Exposure-Response after the meta-analysis
CROSSPRED = vector( "list", nREG );
names(CROSSPRED) = vREG;

# Regional Minimum Health Temperature after the meta-analysis
MMT = array( NA, dim = nREG, dimnames = list(vREG) );

# Regional meta-predictors (see FORMULA_META):
PRINCIPAL_COMPONENT1 = MP_TEMP_ANN = sapply( DATALIST_DATA_CALI, function(x) mean( x$temp, na.rm = TRUE ) );
PRINCIPAL_COMPONENT2 = MP_TEMP_IQR = sapply( DATALIST_DATA_CALI, function(x) IQR( x$temp, na.rm = TRUE ) );

# Multivariate meta-analysis of the cumulative Exposure-Response #
META = mixmeta( FORMULA_META,
                VCOV_MODEL,
                data = data.frame( vREG = vREG ),
                control = list( showiter = TRUE, igls.inititer = 10, maxiter = 1000 ),
                method = "reml" );

# Regional Best Linear Unbiased Predictions
BLUP = blup( META, vcov = TRUE );
rm(COEF_MODEL,VCOV_MODEL);

for( iREG in 1:nREG ){
  
  # Vector of temperatures for the cross-predictions
  TEMP_CROSSPRED = quantile( DATALIST_DATA_CALI[[iREG]]$temp, vPERC_CROSSPRED, na.rm = TRUE );
  
  # One-Basis of temperature
  ONEBASIS_TEMP = onebasis( TEMP_CROSSPRED,
                            knots = TEMP_CROSSPRED[ paste0( 100 * PERC_TEMP, ".0%" ) ],
                            fun = FUNC_TEMP,
                            Bound = range( TEMP_CROSSPRED, na.rm = TRUE ) );
  
  # Very exhaustive ordered vector with all possible temperatures to calculate the Minimum Health Temperature
  # This is done to minimize the occurrence of negative predicted Attributable Fractions due to lack of precision of the Minimum Health Temperature
  TIMESERIES_CROSSPRED = sort( unique( c( DATALIST_DATA_CALI[[iREG]]$temp ) ) );
  
  # Regional cumulative Exposure-Response without centering
  HEALTH_CROSSPRED = crosspred( ONEBASIS_TEMP,
                              coef = BLUP[[iREG]]$blup,
                              vcov = BLUP[[iREG]]$vcov,
                              model.link = "log",
                              at = TIMESERIES_CROSSPRED,
                              cen = mean( TEMP_CROSSPRED, na.rm = TRUE ) );

  # Regional Minimum Health Temperature after the meta-analysis
  # The Minimum Health Temperature is the lowest Relative Risk
  MMT[iREG] = HEALTH_CROSSPRED$predvar[ which.min( HEALTH_CROSSPRED$allRRfit ) ];
  
  rm(TIMESERIES_CROSSPRED, HEALTH_CROSSPRED);
  
  # Regional cumulative Exposure-Response with centering
  CROSSPRED[[iREG]] = crosspred( ONEBASIS_TEMP,
                                 coef = BLUP[[iREG]]$blup,
                                 vcov = BLUP[[iREG]]$vcov,
                                 model.link = "log",
                                 at = TEMP_CROSSPRED,
                                 cen = MMT[iREG] );

  }
rm(iREG);


#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Attributable Health Outcome for the Period               ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Values and simulations of the regional attributable number (in total deaths)
ATTNUM_VAL = array( NA, dim = c( nREG, nPER, nRNG       ), dimnames = list( vREG, vPER, vRNG         ) );
ATTNUM_SIM = array( NA, dim = c( nREG, nPER, nRNG, nSIM ), dimnames = list( vREG, vPER, vRNG, 1:nSIM ) );
ATTNUM     = array( NA, dim = c( nREG, nPER, nRNG, 3    ), dimnames = list( vREG, vPER, vRNG, c( "att_val", "att_low", "att_upp" ) ) );

# Thresholds of the regional temperature ranges
P025_REG = sapply( DATALIST_DATA_CALI, function(x) quantile( x$temp, 0.025, na.rm = TRUE ) ); names(P025_REG) = vREG;
P975_REG = sapply( DATALIST_DATA_CALI, function(x) quantile( x$temp, 0.975, na.rm = TRUE ) ); names(P975_REG) = vREG;

for( iREG in 1:nREG ){
  
  # One-Basis of temperature
    ONEBASIS_TEMP = onebasis( DATALIST_DATA_CALI[[iREG]]$temp,
                              knots = quantile( DATALIST_DATA_CALI[[iREG]]$temp, PERC_TEMP, na.rm = TRUE ),
                              fun = FUNC_TEMP,
                              Bound = range( DATALIST_DATA_CALI[[iREG]]$temp, na.rm = TRUE ) );

  # One-Basis of the Minimum Health Temperature to center the One-Basis of temperature
    ONEBASIS_MMT = onebasis( MMT[iREG],
                             knots = quantile( DATALIST_DATA_CALI[[iREG]]$temp, PERC_TEMP, na.rm = TRUE ),
                             fun = FUNC_TEMP,
                             Bound = range( DATALIST_DATA_CALI[[iREG]]$temp, na.rm = TRUE ) );
  
  # One-Basis of temperature centered at the Minimum Health Temperature
  ONEBASIS_CEN = scale( ONEBASIS_TEMP, center = ONEBASIS_MMT, scale = FALSE );
  rm(ONEBASIS_TEMP,ONEBASIS_MMT);
  
  # Matrix of health outcome with lags (dimensions: time x lags)
  LAGGED_HEALTH_MATRIX = tsModel::Lag( DATALIST_DATA_CALI[[iREG]]$health, -seq( MIN_LAG, MAX_LAG ) );
  
  # Average of health outcome across lags (dimensions: time x 1)
  LAGGED_HEALTH_VECTOR = rowMeans( LAGGED_HEALTH_MATRIX, na.rm = FALSE );

  # Daily time series of the regional Attributable Number (dimensions: time x 1)
  ATTNUM_TS_REF = ( 1 - exp( -ONEBASIS_CEN %*% BLUP[[iREG]]$blup ) ) * LAGGED_HEALTH_VECTOR;

  # Perturbed Best Linear Unbiased Predictions (dimensions: coefficients x simulations)
  set.seed(SET_SEED_VALUE);
  COEF_SIM = t( MASS::mvrnorm( nSIM, BLUP[[iREG]]$blup, BLUP[[iREG]]$vcov ) );
  
  # Matrix of perturbed daily time series of the regional Attributable Number (dimensions: time x simulations)
  ATTNUM_TS_SIM = ( 1 - exp( -ONEBASIS_CEN %*% COEF_SIM ) ) * LAGGED_HEALTH_VECTOR;
  rm(COEF_SIM);
  
  for( iPER in 1:length(vPER) ){
    
    # Data selection of the time period
    if( vPER[iPER] == "Whole Period" ){ vTIM = 1:length( DATALIST_DATA_CALI[[iREG]]$date ); }

      for( iRNG in 1:nRNG ){
        
        # Data selection of the temperature range      
        if     ( vRNG[iRNG] == "Total"         ){ vRNG_THRES = 1:length(vTIM); }
        else if( vRNG[iRNG] == "Total Cold"    ){ vRNG_THRES = which( DATALIST_DATA_CALI[[iREG]]$temp[vTIM] < MMT[iREG] ); }
        else if( vRNG[iRNG] == "Total Heat"    ){ vRNG_THRES = which( MMT[iREG] < DATALIST_DATA_CALI[[iREG]]$temp[vTIM] ); }
        else                                    { stop("ERROR: Invalid Temperature Range !!!"); }
        if( length(vRNG_THRES) > 0 ){
          
        # Attributable Number: Value
          ATTNUM_VAL[iREG,iPER,iRNG ] = sum( ATTNUM_TS_REF[ vTIM[vRNG_THRES] ], na.rm = TRUE ) *
            sum( rowMeans( LAGGED_HEALTH_MATRIX[ vTIM, , drop=FALSE ], na.rm = TRUE ), na.rm = TRUE ) /
            sum(           LAGGED_HEALTH_VECTOR[ vTIM               ]                , na.rm = TRUE );

        # Attributable Number: Simulations
          ATTNUM_SIM[iREG,iPER,iRNG,] = colSums( ATTNUM_TS_SIM[ vTIM[vRNG_THRES], , drop=FALSE ], na.rm = TRUE ) *
            sum( rowMeans( LAGGED_HEALTH_MATRIX[ vTIM, , drop=FALSE ], na.rm = TRUE ), na.rm = TRUE ) /
            sum(           LAGGED_HEALTH_VECTOR[ vTIM               ]                , na.rm = TRUE );

        # Attributable Number: Value and Confidence Interval
          ATTNUM[iREG,iPER,iRNG, 1 ] =           ATTNUM_VAL[iREG,iPER,iRNG ]                  ;
          ATTNUM[iREG,iPER,iRNG,2:3] = quantile( ATTNUM_SIM[iREG,iPER,iRNG,], vCI95 );
          
        }else{
          ATTNUM[iREG,iPER,iRNG,] = 0;
          ATTNUM_VAL[iREG,iPER,iRNG ] = 0;
          ATTNUM_SIM[iREG,iPER,iRNG,] = 0;
        }
        rm(vRNG_THRES);
      }
      rm(iRNG);
    }
  rm(ONEBASIS_CEN, LAGGED_HEALTH_MATRIX, LAGGED_HEALTH_VECTOR, ATTNUM_TS_REF, ATTNUM_TS_SIM, iPER);
}
rm(P025_REG,P975_REG, iREG);

