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
# Last updated: 09 December 2026
#
################################################################################
#
# Important Notes!!!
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
suppressMessages( library(tidyr) );
suppressMessages( library(tibble) );
suppressMessages( library(mvtnorm) );
suppressMessages( library(foreach));
suppressMessages( library(iterators));


#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Definition of the parameters ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Formula for the Best Linear Unbiased Predictions and pooled coefficients
FORMULA_META = COEF_MODEL ~ PRINCIPAL_COMPONENT1 + PRINCIPAL_COMPONENT2;

# Formula of the model
FORMULA = health ~ splines::ns( date, df = round( DF_SEAS * length(date) / 365.25 ) ) + as.factor(dow) + as.factor(hol) + as.factor(pre_hol) + as.factor(post_hol) + CROSSBASIS_TEMP;

# Formula of the mean annual cycle model
FORMULA_MAC = health ~ -1 + offset( log(offs) ) + mgcv::cSplineDes( foy, knots = 0:6 / 6 ) + as.factor(dow) + as.factor(hol) + as.factor(pre_hol) + as.factor(post_hol) + CROSSBASIS_TEMP;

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

# Creating the temperature and health lists with all the regions for the calibration period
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
# Note: Annual average temperature and interquartile range are used as example principal components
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
#### Uncertainty assessment                                   ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
# This part of the code follows approach described here:
# Modelling extensions for multi-location studies in environmental epidemiology
# https://journals.sagepub.com/doi/10.1177/09622802241313284?utm_source=researchgate.net&utm_medium=article
nc = 2 # Number of coefficients or ncol(ONEBASIS_CEN)
set.seed(SET_SEED_VALUE)
# Simulate meta-coefficients from multivariate normal distribution
METACOEFSIM <- mvtnorm::rmvnorm(nSIM, coef(META), vcov(META))
# Design matrix from second stage
design_mat <- model.matrix(delete.response(terms(META)), data.frame( vREG = vREG )) %x% diag(nc)
# Generate fixed part
fixsim <- design_mat %*% t(METACOEFSIM)
# PREDICTING ONLY THE RANDOM-EFFECT RESIDUALS
random <- mixmeta::blup(META, type="residual",vcov=T)
rancoef <- sapply(random, "[[", "blup") |> t()
ranvcov <- sapply(random, function(x) vechMat(x$vcov)) |> t()
# OUTSIDE of a loop #
set.seed(SET_SEED_VALUE)
ransim <- foreach(co = iter(rancoef, "row"), v = iter(ranvcov, "row"),
                  .combine = rbind) %do% {
                    t(mvtnorm::rmvnorm(nSIM, unlist(co), xpndMat(v)))
                  }
# Add them and rearrange as array
coefsim <- fixsim + ransim
METACOEFSIM <- aperm(array(c(coefsim), dim = c(nc, nrow( data.frame( vREG = vREG )), nSIM)), c(2, 1, 3))
rm(nc, design_mat, fixsim, random, rancoef, ranvcov, ransim, coefsim, co, v)



#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Attributable Health Outcome for the Period               ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Values and simulations of the regional attributable number (in total deaths)
ATTNUM_VAL = array( NA, dim = c( nREG, nPER, nRNG       ), dimnames = list( vREG, vPER, vRNG         ) );
ATTNUM_SIM = array( NA, dim = c( nREG, nPER, nRNG, nSIM ), dimnames = list( vREG, vPER, vRNG, 1:nSIM ) );
ATTNUM     = array( NA, dim = c( nREG, nPER, nRNG, 3    ), dimnames = list( vREG, vPER, vRNG, c( "att_val", "att_low", "att_upp" ) ) );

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
  ATTNUM_TS_SIM = ( 1 - exp( -ONEBASIS_CEN %*% METACOEFSIM[iREG,,] ) ) * LAGGED_HEALTH_VECTOR;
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
rm(iREG);



#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Correction for under-reporting                           ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Define period of calculations
PERIOD = 2015:2019

# Example national fatal health outcome data
# https://ec.europa.eu/eurostat/databrowser/bookmark/ee4bb85e-942b-4d54-b000-315ce2806bc1?lang=en&createdAt=2026-12-09T09:21:47Z
FATAL_DATA = array( c(64,64,59,77,52), dim = c( 1, length(PERIOD) ), dimnames = list( "BE", PERIOD ) );

# Regional Health Outcome Numbers (in annual n) 
NUM_DATA_REG = array( NA, dim = c( nREG, length(PERIOD) ), dimnames = list( vREG, PERIOD ) );

# National Health Outcome Numbers (in annual n)
NUM_DATA_COU = array( NA, dim = c( 1, length(PERIOD) ), dimnames = list( "BE", PERIOD ) );

# Table Regions
for( iREG in 1:nREG ){
  
  for( iPER in 1:length(PERIOD) ){
    
    vTIM = which( lubridate::year( DATALIST_DATA_CALI[[iREG]]$date ) == as.numeric( PERIOD[iPER] ) );
    ANN_OA = sum( DATALIST_DATA_CALI[[iREG]]$health[ vTIM ], na.rm = TRUE );
    NUM_DATA_REG[iREG, iPER] = ANN_OA
    rm(ANN_OA,vTIM)
    
  }
  rm(iPER)
}
rm(iREG)

# Table Country
NUM_DATA_COU["BE",] = colSums( NUM_DATA_REG[, , drop=FALSE] );

# Fatal to non-fatal ratio #
RATIO_DATA_COU = NUM_DATA_COU / FATAL_DATA

# Generate Theoretical Reference Ratio
# Defined as The theoretical reference level of non-fatal health outcome for 1 fatal health outcome.
# For the following nine countries: Germany, Belgium, Denmark, Finland, France, Netherlands, Portugal, Spain and Switzerland.
# Note: This example code uses following made-up theoretical reference ratios:
REF_RATIO = array( c(1400,1300,1500,1200,1500), dim = c( 1, length(PERIOD) ), dimnames = list( "REF_RATIO", PERIOD ) );

# Calcualte country level Under-reporting
UNDER_REPORTING_DATA_COU = RATIO_DATA_COU / REF_RATIO

# Make this table longer
UNDER_REPORTING_DATA_COU = UNDER_REPORTING_DATA_COU %>%  as.data.frame() %>%  rownames_to_column("country") %>%  pivot_longer(cols = -country, names_to = "year", values_to = "correction" ) %>% mutate(year = as.integer(year))



#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Attributable Health Outcome for the Period - CORRECTED   ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#

# Values and simulations of the regional attributable number (in total deaths)
ATTNUM_VAL_CORR = array( NA, dim = c( nREG, nPER, nRNG       ), dimnames = list( vREG, vPER, vRNG         ) );
ATTNUM_SIM_CORR = array( NA, dim = c( nREG, nPER, nRNG, nSIM ), dimnames = list( vREG, vPER, vRNG, 1:nSIM ) );
ATTNUM_CORR     = array( NA, dim = c( nREG, nPER, nRNG, 3    ), dimnames = list( vREG, vPER, vRNG, c( "att_val", "att_low", "att_upp" ) ) );

for( iREG in 1:nREG ){
  
  ### Preparing corrected health outcome - start ###
  # Adding the Fraction of the Year (from 0 to 1)
  DATALIST_DATA_CALI[[iREG]]$foy = lubridate::yday(DATALIST_DATA_CALI[[iREG]]$date) / ( 365 + lubridate::leap_year(DATALIST_DATA_CALI[[iREG]]$date) );
  
  # Adding the Offset as Annual Health Outcome
  DATALIST_DATA_CALI[[iREG]]$year = year(DATALIST_DATA_CALI[[iREG]]$date);
  HEALTH_ANNUAL =  DATALIST_DATA_CALI[[iREG]] %>% dplyr::group_by (year)  %>% dplyr::summarise( offs = sum(health, na.rm = F) );
  DATALIST_DATA_CALI[[iREG]] = plyr::join(DATALIST_DATA_CALI[[iREG]], HEALTH_ANNUAL, by = c("year"), type = "left" ); # Model Offset: Annual Health Outcome
  rm(HEALTH_ANNUAL)
  
  # Model Mean Annual Cycle
  # Cross-Basis of temperature
  CROSSBASIS_TEMP = crossbasis( DATALIST_DATA_CALI[[iREG]]$temp,
                                c( MIN_LAG, MAX_LAG ),
                                arglag = list( knots = LAG_KNOTS ),
                                argvar = list( knots = quantile( DATALIST_DATA_CALI[[iREG]]$temp, PERC_TEMP, na.rm = TRUE ),
                                               fun = FUNC_TEMP,
                                               Bound = range( DATALIST_DATA_CALI[[iREG]]$temp, na.rm = TRUE ) ) );
  
  # Model Fitting of the Mean Annual Cycle
  GLM_MAC = glm( formula = FORMULA_MAC,
                 data = DATALIST_DATA_CALI[[iREG]],
                 family = quasipoisson,
                 na.action = "na.exclude" )
  
  # Add correction to the data
  DATALIST_DATA_CALI[[iREG]] = plyr::join(DATALIST_DATA_CALI[[iREG]], UNDER_REPORTING_DATA_COU, by = c("year"), type = "left" ); # Model Offset: Annual Health Outcome
  
  # Corrected health outcome (offset) to be used when predicting corrected outcome
  DATALIST_DATA_CALI[[iREG]]$offs = DATALIST_DATA_CALI[[iREG]]$offs / DATALIST_DATA_CALI[[iREG]]$correction;
  
  # PREDICTING COUNTS using Corrected Offset
  DATALIST_DATA_CALI[[iREG]]$health_pred = predict( GLM_MAC, DATALIST_DATA_CALI[[iREG]], type = "response" );
  
  ### Preparing corrected health outcome - end ###
  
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
  # Note: We use corrected health outcome!
  LAGGED_HEALTH_MATRIX = tsModel::Lag( DATALIST_DATA_CALI[[iREG]]$health_pred, -seq( MIN_LAG, MAX_LAG ) );
  
  # Average of health outcome across lags (dimensions: time x 1)
  LAGGED_HEALTH_VECTOR = rowMeans( LAGGED_HEALTH_MATRIX, na.rm = FALSE );
  
  # Daily time series of the regional Attributable Number (dimensions: time x 1)
  ATTNUM_TS_REF = ( 1 - exp( -ONEBASIS_CEN %*% BLUP[[iREG]]$blup ) ) * LAGGED_HEALTH_VECTOR;
  
  # Perturbed Best Linear Unbiased Predictions (dimensions: coefficients x simulations)
  set.seed(SET_SEED_VALUE);
  COEF_SIM = t( MASS::mvrnorm( nSIM, BLUP[[iREG]]$blup, BLUP[[iREG]]$vcov ) );
  
  # Matrix of perturbed daily time series of the regional Attributable Number (dimensions: time x simulations)
  ATTNUM_TS_SIM = ( 1 - exp( -ONEBASIS_CEN %*% METACOEFSIM[iREG,,] ) ) * LAGGED_HEALTH_VECTOR;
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
        ATTNUM_VAL_CORR[iREG,iPER,iRNG ] = sum( ATTNUM_TS_REF[ vTIM[vRNG_THRES] ], na.rm = TRUE ) *
          sum( rowMeans( LAGGED_HEALTH_MATRIX[ vTIM, , drop=FALSE ], na.rm = TRUE ), na.rm = TRUE ) /
          sum(           LAGGED_HEALTH_VECTOR[ vTIM               ]                , na.rm = TRUE );
        
        # Attributable Number: Simulations
        ATTNUM_SIM_CORR[iREG,iPER,iRNG,] = colSums( ATTNUM_TS_SIM[ vTIM[vRNG_THRES], , drop=FALSE ], na.rm = TRUE ) *
          sum( rowMeans( LAGGED_HEALTH_MATRIX[ vTIM, , drop=FALSE ], na.rm = TRUE ), na.rm = TRUE ) /
          sum(           LAGGED_HEALTH_VECTOR[ vTIM               ]                , na.rm = TRUE );
        
        # Attributable Number: Value and Confidence Interval
        ATTNUM_CORR[iREG,iPER,iRNG, 1 ] =           ATTNUM_VAL_CORR[iREG,iPER,iRNG ]                  ;
        ATTNUM_CORR[iREG,iPER,iRNG,2:3] = quantile( ATTNUM_SIM_CORR[iREG,iPER,iRNG,], vCI95 );
        
      }else{
        ATTNUM_CORR[iREG,iPER,iRNG,] = 0;
        ATTNUM_VAL_CORR[iREG,iPER,iRNG ] = 0;
        ATTNUM_SIM_CORR[iREG,iPER,iRNG,] = 0;
      }
      rm(vRNG_THRES);
    }
    rm(iRNG);
  }
  rm(ONEBASIS_CEN, LAGGED_HEALTH_MATRIX, LAGGED_HEALTH_VECTOR, ATTNUM_TS_REF, ATTNUM_TS_SIM, iPER);
}
rm(iREG);



#xxxxxxxxxxxxxxxxxxxxxxxx#
####    Forecasts     ####
#xxxxxxxxxxxxxxxxxxxxxxxx#
# Note: For this example we use the summer of 2022 only!
# Note: For this example we use Lead Time of 7 days only!
# Note: For this example we use 5 forecast ensemble members only!

# Number of Simulations for forecasts
nSIM_for = 100

#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
#### Uncertainty assessment - forecasts                       ####
#xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx#
# This part of the code follows approach described here:
# Modelling extensions for multi-location studies in environmental epidemiology
# https://journals.sagepub.com/doi/10.1177/09622802241313284?utm_source=researchgate.net&utm_medium=article
nc = 2 # Number of coefficients or ncol(ONEBASIS_CEN)
set.seed(SET_SEED_VALUE)
# Simulate meta-coefficients from multivariate normal distribution
METACOEFSIM <- mvtnorm::rmvnorm(nSIM_for, coef(META), vcov(META))
# Design matrix from second stage
design_mat <- model.matrix(delete.response(terms(META)), data.frame( vREG = vREG )) %x% diag(nc)
# Generate fixed part
fixsim <- design_mat %*% t(METACOEFSIM)
# PREDICTING ONLY THE RANDOM-EFFECT RESIDUALS
random <- mixmeta::blup(META, type="residual",vcov=T)
rancoef <- sapply(random, "[[", "blup") |> t()
ranvcov <- sapply(random, function(x) vechMat(x$vcov)) |> t()
# OUTSIDE of a loop #
set.seed(SET_SEED_VALUE)
ransim <- foreach(co = iter(rancoef, "row"), v = iter(ranvcov, "row"),
                  .combine = rbind) %do% {
                    t(mvtnorm::rmvnorm(nSIM_for, unlist(co), xpndMat(v)))
                  }
# Add them and rearrange as array
coefsim <- fixsim + ransim
METACOEFSIM <- aperm(array(c(coefsim), dim = c(nc, nrow( data.frame( vREG = vREG )), nSIM_for)), c(2, 1, 3))
rm(nc, design_mat, fixsim, random, rancoef, ranvcov, ransim, coefsim, co, v)


# Reading the daily temperature observation data table
DATA_TEMP_DAILY = read.csv( "./data_temp_daily.csv" );
# Ensuring date is in a date format
DATA_TEMP_DAILY$date = as.Date(DATA_TEMP_DAILY$date)
# Restrict to summer 2022
DATA_TEMP_DAILY = dplyr::filter(DATA_TEMP_DAILY, date > as.Date("2022-05-31") &  date < as.Date("2022-10-01") )

# Reading the daily temperature forecasts data table
DATA_FORC_DAILY = read.csv( "./data_forecast_daily.csv" );
# Ensuring date is in a date format
DATA_FORC_DAILY$date = as.Date(DATA_FORC_DAILY$date)
# Restrict to summer 2022
DATA_FORC_DAILY = dplyr::filter(DATA_FORC_DAILY, date > as.Date("2022-05-31") &  date < as.Date("2022-10-01") ) 

# Creating the temperature list with all the regions for the prediction period
DATALIST_DATA_PRED = lapply( vREG, function(x) DATA_TEMP_DAILY[ DATA_TEMP_DAILY$location == x, ] );
names(DATALIST_DATA_PRED) = vREG;
rm(DATA_TEMP_DAILY);

# Data Preparation #
# Heat and Cold threshold from the overall curve.
# Note: In this example we use fixed RR thresholds.
unsafe_heat_thr = 1.15
caution_heat_thr = 1.10

# Vectors of Lead Times, Ensemble Members and Warning Categories
leatim_values = c( "lt07" )
ensmem_values = paste0("em", sprintf("%02d", 1:5))
warning_days = c( "heat_unsafe", "heat_caution" )

# Create object to store outputs
DATA_ALL_REG_AUC = array( NA, dim = c( length(vREG), length(leatim_values), length(warning_days)), dimnames = list( vREG, leatim_values, warning_days ) )
DATA_ALL_REG_ROC = vector( "list", length(vREG) ); names(DATA_ALL_REG_ROC) = vREG
DATA_ALL_REG_ROC = replicate(length(leatim_values), DATA_ALL_REG_ROC, simplify = FALSE); names(DATA_ALL_REG_ROC) = leatim_values
DATA_ALL_REG_ROC = replicate(length(warning_days), DATA_ALL_REG_ROC, simplify = FALSE); names(DATA_ALL_REG_ROC) = warning_days


for( iREG in 1:nREG ){
  
  # One-Basis of temperature
  ONEBASIS_TEMP = onebasis( DATALIST_DATA_PRED[[iREG]]$temp,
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
  
  # Compute daily RR and identify warning days
  # Select heat and cold days only
  vRNG_THRES_HEAT = as.integer( MMT[iREG] < DATALIST_DATA_PRED[[iREG]]$temp );
  # RR for Heat days only
  RR_TS = exp(ONEBASIS_CEN %*% BLUP[[iREG]]$blup) * vRNG_THRES_HEAT;
  DATALIST_DATA_PRED[[iREG]]$daily_heat_RR = as.vector( RR_TS );
  rm(RR_TS);
  # Identify Heat Unsafe
  DATALIST_DATA_PRED[[iREG]]$heat_unsafe = as.integer(DATALIST_DATA_PRED[[iREG]]$daily_heat_RR > unsafe_heat_thr)
  # Identify Heat Caution
  DATALIST_DATA_PRED[[iREG]]$heat_caution = as.integer(DATALIST_DATA_PRED[[iREG]]$daily_heat_RR < unsafe_heat_thr &
                                                       DATALIST_DATA_PRED[[iREG]]$daily_heat_RR > caution_heat_thr)
  
  # Loop each lead time and ensemble member
  for( iLEA in 1:length(leatim_values) ){
    
    # Create empty vectors for Heat Unsafe and Heat Caution Days
    # These vectors store proportion of all simulations(100) x ensemble members which identified respective days correctly
    VEC_heat_unsafe  = c()
    VEC_heat_caution = c()
    
    for( iENS in 1:length(ensmem_values) ){
     
  # Select respective data     
  DATA_FORC_REG = dplyr::filter(DATA_FORC_DAILY, location == vREG[iREG], leatim == leatim_values[iLEA], ensmem == ensmem_values[iENS])
  
  # One-Basis of temperature
  ONEBASIS_TEMP = onebasis( DATA_FORC_REG$temp,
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
  
  # Matrix of Perturbed Daily Time Series of the Regional RR (Dimensions: Time x Simulations)
  RR_TS_SIM = exp( ONEBASIS_CEN %*% METACOEFSIM[iREG,,] ) * vRNG_THRES_HEAT
  colnames(RR_TS_SIM) <- paste0("RR_sim", 1:nSIM_for)
  
  # Duplicate table to be used for Heat Unsafe and Heat Caution days
  # Identify Heat Unsafe
  RR_TS_SIM_UNSAFE = (RR_TS_SIM > unsafe_heat_thr) + 0L
  # Identify Heat Caution
  RR_TS_SIM_CAUTION = (RR_TS_SIM < unsafe_heat_thr & RR_TS_SIM > caution_heat_thr) + 0L
  
  if (is.null(VEC_heat_unsafe)) {
    VEC_heat_unsafe = rowSums(RR_TS_SIM_UNSAFE)
  } else {
    VEC_heat_unsafe = VEC_heat_unsafe + rowSums(RR_TS_SIM_UNSAFE)
  }
  
  if (is.null(VEC_heat_caution)) {
    VEC_heat_caution = rowSums(RR_TS_SIM_CAUTION)
  } else {
    VEC_heat_caution = VEC_heat_caution + rowSums(RR_TS_SIM_CAUTION)
  }
  
    } # end of ensemble member loop 
    rm(iENS)
  
    # Proportion of forecasts that identified respective days correctly
    VEC_heat_unsafe = VEC_heat_unsafe / (length(ensmem_values) * nSIM_for)
    VEC_heat_caution = VEC_heat_caution / (length(ensmem_values) * nSIM_for)
    
    ### ROC, AUC ###
    # Heat Unsafe
    if( sum( VEC_heat_unsafe ) == 0 | sum( VEC_heat_unsafe ) == 122 ) {
      # 0 means there is no warning day, 122 means all days are warning days. In none of these cases ROC and AUC can be evaluated.
      DATA_ALL_REG_AUC[iREG,iLEA,"heat_unsafe"] = NA
      DATA_ALL_REG_ROC[["heat_unsafe"]][[iLEA]][[iREG]] = NA
    }else{
      # Create prediction object prediction("predicted","truth")
      pred = ROCR::prediction( VEC_heat_unsafe, DATALIST_DATA_PRED[[iREG]]$heat_unsafe )
      rm(VEC_heat_unsafe)
      # AUC
      auc = ROCR::performance(pred, measure = "auc")
      DATA_ALL_REG_AUC[iREG,iLEA,"heat_unsafe"] <- auc@y.values[[1]]
      # ROC curve
      roc.perf = ROCR::performance(pred, measure = "tpr", x.measure = "fpr"); rm(pred)
      DATA_ALL_REG_ROC[["heat_unsafe"]][[iLEA]][[iREG]] = roc.perf
    }
    
    ### ROC, AUC ###
    # Heat Caution
    if( sum( VEC_heat_caution ) == 0 | sum( VEC_heat_caution ) == 122 ) {
      # 0 means there is no warning day, 122 means all days are warning days. In none of these cases ROC and AUC can be evaluated.
      DATA_ALL_REG_AUC[iREG,iLEA,"heat_caution"] = NA
      DATA_ALL_REG_ROC[["heat_caution"]][[iLEA]][[iREG]] = NA
    }else{
      # Create prediction object prediction("predicted","truth")
      pred = ROCR::prediction( VEC_heat_caution, DATALIST_DATA_PRED[[iREG]]$heat_caution )
      rm(VEC_heat_caution)
      # AUC
      auc = ROCR::performance(pred, measure = "auc")
      DATA_ALL_REG_AUC[iREG,iLEA,"heat_caution"] <- auc@y.values[[1]]
      # ROC curve
      roc.perf = ROCR::performance(pred, measure = "tpr", x.measure = "fpr"); rm(pred)
      DATA_ALL_REG_ROC[["heat_caution"]][[iLEA]][[iREG]] = roc.perf
    }
    
  } # end of lead time loop 
  rm(iLEA)
  
} # end of region loop 
rm(iREG)

