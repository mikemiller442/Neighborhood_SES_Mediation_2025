









### Load libraries
library(haven)
library(dplyr)
library(mice)
library(miceadds)
library(lme4)
library(betareg)

### set options for numeric values
options(digits=10)

### define function to process group level and group mean centered variables
processGroupData <- function(inputData) {
  inputData <- inputData %>%
    group_by(Tract_GeoID) %>%
    mutate(meanAge = mean(SCR_AGE,na.rm=TRUE),
           meanGender = mean(SCR_GNDR_bin,na.rm=TRUE),
           mean_EDU_CAT2 = mean(EDU_CAT2,na.rm=TRUE),
           mean_EDU_CAT3 = mean(EDU_CAT3,na.rm=TRUE),
           mean_race_bin1 = mean(race_bin1,na.rm=TRUE),
           meanInsured = mean(insured,na.rm=TRUE),
           meanMRS_CAT2 = mean(MRS_CAT2,na.rm=TRUE),
           meanMRS_CAT3 = mean(MRS_CAT3,na.rm=TRUE),
           meanIQB_CAT2 = mean(IQB_CAT2,na.rm=TRUE),
           meanIQB_CAT3 = mean(IQB_CAT3,na.rm=TRUE),
           meanlog_MR_NIHSSSCR_p1 = mean(log_MR_NIHSSSCR_p1,na.rm=TRUE),
           meanProxyBL = mean(ProxyBL,na.rm=TRUE),
           mean_marital_bin = mean(marital_bin,na.rm=TRUE),
           mean_BI_DXDPRES = mean(BI_DXDPRES,na.rm=TRUE),
           mean_combid_scr = mean(combid_scr,na.rm=TRUE)) %>%
    ungroup()
  
  inputData <- inputData %>%
    group_by(Tract_GeoID) %>%
    mutate(age_gmc = SCR_AGE - meanAge,
           gender_bin_gmc = SCR_GNDR_bin - meanGender,
           EDU_CAT2_gmc = EDU_CAT2 - mean_EDU_CAT2,
           EDU_CAT3_gmc = EDU_CAT3 - mean_EDU_CAT3,
           race_bin1_gmc = race_bin1 - mean_race_bin1,
           insured_gmc = insured - meanInsured,
           MRS_CAT2_gmc = MRS_CAT2 - meanMRS_CAT2,
           MRS_CAT3_gmc = MRS_CAT3 - meanMRS_CAT3,
           IQB_CAT2_gmc = IQB_CAT2 - meanIQB_CAT2,
           IQB_CAT3_gmc = IQB_CAT3 - meanIQB_CAT3,
           log_MR_NIHSSSCR_p1_gmc = log_MR_NIHSSSCR_p1 - meanlog_MR_NIHSSSCR_p1,
           ProxyBL_gmc = ProxyBL - meanProxyBL,
           marital_bin_gmc = marital_bin - mean_marital_bin,
           BI_DXDPRES_gmc = BI_DXDPRES - mean_BI_DXDPRES,
           combid_scr_gmc = combid_scr - mean_combid_scr) %>%
    ungroup()
  
  return(as.data.frame(inputData))
}

#########
### Read in data
#########
# initialize file paths
imputedDataMice_path <- "./"
# read imputed data
imputedDataMice <- readRDS(imputedDataMice_path)
# read in analytic sample to calculate descriptive statistics
analytic_data_path <- "./"
analytic_data <- readRDS(analytic_data_path)

### calculate quantiles for nSES
# get a list of the unique tract ID and year combinations
tract_data <- analytic_data[,c("Tract_GeoID","nSES_zscore")]

# query the unique tract geo IDs using match
unique_tracts <- unique(tract_data$Tract_GeoID)
tractIDs <- match(unique_tracts, tract_data$Tract_GeoID)

# query subset corresponding to unique tract level dataset
tract_data <- tract_data[tractIDs,]
tract_data <- tract_data[complete.cases(tract_data),]

# calculate nSES quants at the tract level
nSESQuants <- quantile(tract_data$nSES_zscore, probs=c(0.25,0.75))

### data analysis accounting for missing data
N_IMPUTATIONS <- 20

#########
### Calculate mediation analysis results for all mediators
#########
prepareALL <- function(imputedSub,outcomeString,boolNIHSS,includeProxies) {
  
  # include or exclude proxies
  if (!includeProxies) {
    imputedSub <- imputedSub[imputedSub$ProxyBL == 0,]
  }
  
  # delete healthcare services density outlier
  imputedSub <- imputedSub[imputedSub$Tract_GeoID != 48355003401,]
  
  # delete cluster with only one observation in the imputed data set and
  # zero observations in the analytic sample
  imputedSub <- imputedSub[imputedSub$Tract_GeoID != 48355002900,]
  
  #########
  ### Prepare TPA data
  #########
  # recast variables to be numeric types
  imputedSub$SCR_GNDR_bin <- as.numeric(as.character(imputedSub$SCR_GNDR_bin))
  imputedSub$insured <- as.numeric(as.character(imputedSub$insured))
  imputedSub$hyperacuteTreat <- as.numeric(as.character(imputedSub$hyperacuteTreat))
  imputedSub$Tract_GeoID <- as.numeric(imputedSub$Tract_GeoID)
  
  # convert factor variables to numeric for mathematical operations
  imputedSub$marital_bin <- as.numeric(as.character(imputedSub$marital_bin))
  imputedSub$BI_DXDPRES <- as.numeric(as.character(imputedSub$BI_DXDPRES))
  imputedSub$combid_scr <- as.numeric(as.character(imputedSub$combid_scr))
  imputedSub$ProxyBL <- as.numeric(as.character(imputedSub$ProxyBL))
  
  # add indicator variables to imputed data
  imputedSub$race_bin1 <- ifelse(imputedSub$race_bin == 1,1,0)
  imputedSub$race_bin2 <- ifelse(imputedSub$race_bin == 2,1,0)
  imputedSub$EDU_CAT2 <- ifelse(imputedSub$EDU_CAT == 2,1,0)
  imputedSub$EDU_CAT3 <- ifelse(imputedSub$EDU_CAT == 3,1,0)
  imputedSub$IQB_CAT2 <- ifelse(imputedSub$IQB_CAT == 2,1,0)
  imputedSub$IQB_CAT3 <- ifelse(imputedSub$IQB_CAT == 3,1,0)
  imputedSub$MRS_CAT2 <- ifelse(imputedSub$MRS_CAT == 2,1,0)
  imputedSub$MRS_CAT3 <- ifelse(imputedSub$MRS_CAT == 3,1,0)
  
  # calculate transformed NIHSS
  imputedSub$log_MR_NIHSSSCR_p1 <- log(imputedSub$MR_NIHSSSCR+1)
  
  if (boolNIHSS == "less or equal to 5") {
    imputedSub <- imputedSub[imputedSub$MR_NIHSSSCR <= 5,]
  } else if (boolNIHSS == "greater than 5") {
    imputedSub <- imputedSub[imputedSub$MR_NIHSSSCR > 5,]
  } else if (boolNIHSS == "total") {
    imputedSub <- imputedSub
  } else {
    stop("Invalid value for boolNIHSS")
  }
  
  ### select subset of imputed data set corresponding to those with observed outcomes
  obsImputedSub <- imputedSub[imputedSub$analytic_data_member == 1
                              & imputedSub$presentOutcome == 1,]
  
  ### calculate outcome model conditional on exposures and mediators
  # analytic sample
  analysis_sub_vars <- c("SSID","completedBaseline","survivalOutcome","presentOutcome",
                         "Tract_GeoID",outcomeString,"nSES_zscore",
                         "hyperacuteTreat","meanHealthDensity",
                         "SCR_AGE","SCR_GNDR_bin","race_bin1","race_bin2",
                         "MRS_CAT2","MRS_CAT3","EDU_CAT2","EDU_CAT3","IQB_CAT2","IQB_CAT3",
                         "marital_bin","insured","log_MR_NIHSSSCR_p1","ProxyBL",
                         "BI_DXDPRES","combid_scr")
  analysis_obsImputedSub <- obsImputedSub[,analysis_sub_vars]
  analysis_imputedSub <- imputedSub[,analysis_sub_vars]
  
  # calculate group level and group mean centered variables
  analysis_obsImputedSub <- processGroupData(analysis_obsImputedSub)
  analysis_imputedSub <- processGroupData(analysis_imputedSub)
  
  # select TPA outcome
  Ytpa_full <- as.numeric(imputedSub$hyperacuteTreat)
  Ytpa_reduced <- as.numeric(obsImputedSub$hyperacuteTreat)
  
  # create data frame for TPA logistic regression model
  data_tpa_vars <- c("nSES_zscore",
                     "age_gmc","gender_bin_gmc","race_bin1_gmc","EDU_CAT2_gmc","EDU_CAT3_gmc",
                     "marital_bin_gmc","insured_gmc","MRS_CAT2_gmc","MRS_CAT3_gmc","IQB_CAT2_gmc","IQB_CAT3_gmc",
                     "log_MR_NIHSSSCR_p1_gmc","ProxyBL_gmc","BI_DXDPRES_gmc","combid_scr_gmc")
  data_tpa <- analysis_obsImputedSub[,data_tpa_vars]
  data_tpa_impute <- analysis_imputedSub[,data_tpa_vars]
  
  #########
  ### Prepare NaNDA data
  #########
  # calculate group means for covariates
  analysis_obsImputedSub <- analysis_obsImputedSub %>%
    group_by(Tract_GeoID) %>%
    mutate(meanAge = mean(SCR_AGE,na.rm = TRUE)) %>%
    mutate(meanGender = mean(SCR_GNDR_bin,na.rm = TRUE)) %>%
    mutate(meanlog_MR_NIHSSSCR_p1 = mean(log_MR_NIHSSSCR_p1,na.rm = TRUE)) %>%
    ungroup()
  analysis_obsImputedSub <- as.data.frame(analysis_obsImputedSub)
  analysis_imputedSub <- analysis_imputedSub %>%
    group_by(Tract_GeoID) %>%
    mutate(meanAge = mean(SCR_AGE,na.rm = TRUE)) %>%
    mutate(meanGender = mean(SCR_GNDR_bin,na.rm = TRUE)) %>%
    mutate(meanlog_MR_NIHSSSCR_p1 = mean(log_MR_NIHSSSCR_p1,na.rm = TRUE)) %>%
    ungroup()
  analysis_imputedSub <- as.data.frame(analysis_imputedSub)
  
  # get a list of the unique tract IDs
  tract_analysis_obsImputedSub <- analysis_obsImputedSub[,c("Tract_GeoID","nSES_zscore","meanHealthDensity",
                                                            "meanAge","meanGender","meanlog_MR_NIHSSSCR_p1")]
  tract_analysis_imputedSub <- analysis_imputedSub[,c("Tract_GeoID","nSES_zscore","meanHealthDensity",
                                                      "meanAge","meanGender","meanlog_MR_NIHSSSCR_p1")]
  
  # query the unique tract geo IDs using match
  unique_tracts_obs <- unique(tract_analysis_obsImputedSub$Tract_GeoID)
  unique_tracts_impute <- unique(tract_analysis_imputedSub$Tract_GeoID)
  
  tractIDs <- match(unique_tracts_obs,tract_analysis_obsImputedSub$Tract_GeoID)
  tractIDsImpute <- match(unique_tracts_impute,tract_analysis_imputedSub$Tract_GeoID)
  
  # query subsets corresponding to unique tract level datasets
  tract_analysis_obsImputedSub <- tract_analysis_obsImputedSub[tractIDs,]
  tract_analysis_imputedSub <- tract_analysis_imputedSub[tractIDsImpute,]
  
  # calculate upper bounds for NaNDA variables - Full Data Analysis
  healthUB <- max(tract_analysis_imputedSub$meanHealthDensity)+0.0075
  
  # calculate upper bounds for NaNDA variables - Complete Case Analysis
  healthUB_cc <- max(tract_analysis_obsImputedSub$meanHealthDensity)+0.0075
  
  ### create data frames for healthcare services density model - Full Data Analysis
  data_health <- tract_analysis_imputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  
  ### create data frames for healthcare services density model - Complete Case Analysis
  data_health_cc <- tract_analysis_obsImputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  
  ### SCALE MEDIATOR VALUES IN THE OUTCOME REGRESSION MODELS
  # healthcare services density (full data analysis)
  analysis_imputedSub$meanHealthDensity <- analysis_imputedSub$meanHealthDensity/healthUB
  
  # healthcare services density (complete case analysis)
  analysis_obsImputedSub$meanHealthDensity <- analysis_obsImputedSub$meanHealthDensity/healthUB_cc
  
  # calculate ID vectors for the entire covariate distribution
  geoOutRecIDs <- match(analysis_obsImputedSub$Tract_GeoID,tract_analysis_obsImputedSub$Tract_GeoID)
  geoOutRecIDs_impute <- match(analysis_imputedSub$Tract_GeoID,tract_analysis_imputedSub$Tract_GeoID)
  
  #########
  ### Prepare outcome data
  #########
  # create data frame for binary rec density outcome
  if (outcomeString == "OUT3_PHQ8") {
    # have to add a small number such that PHQ-8 is strictly positive
    YOut <- as.numeric(analysis_obsImputedSub$OUT3_PHQ8+0.1)
    # outcome scale factor not used for PHQ-8 outcome,so setting it equal to
    # a place holder value that will not be used in the PHQ-8 script
    outcomeScaleFactor <- 1.0
  } else {
    # process SSQOL or ADL outcome data
    YOut <- as.numeric(analysis_obsImputedSub[,outcomeString])
    if (outcomeString == "OUT3_SSQOLSCR") {
      YOut <- (YOut - 1.0)/4.0
      outcomeScaleFactor <- 4.0
    } else if (outcomeString == "OUT3_ADL_IADL") {
      YOut <- (YOut - 1.0)/3.0
      outcomeScaleFactor <- 3.0
    } else {
      stop("Invalid value for outcomeString")
    }
    YOut <- (YOut*(nrow(analysis_obsImputedSub)-1.0)+0.5)/nrow(analysis_obsImputedSub)
  }
  
  # create data frame for outcome regression model
  data_outcome_vars <- c("nSES_zscore","hyperacuteTreat","meanHealthDensity",
                         "age_gmc","gender_bin_gmc","race_bin1_gmc","EDU_CAT2_gmc","EDU_CAT3_gmc",
                         "marital_bin_gmc","insured_gmc","MRS_CAT2_gmc","MRS_CAT3_gmc","IQB_CAT2_gmc","IQB_CAT3_gmc",
                         "log_MR_NIHSSSCR_p1_gmc","ProxyBL_gmc","BI_DXDPRES_gmc","combid_scr_gmc")
  data_outcome <- analysis_obsImputedSub[,data_outcome_vars]
  data_outcome_impute <- analysis_imputedSub[,data_outcome_vars]
  
  #########
  ### calculate weights for missing data
  #########
  if (includeProxies) {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES restrictions)
    baseline_missing_mod_formula <- completedBaseline ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+ProxyBL_gmc+combid_scr_gmc
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- survivalOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+insured_gmc+ProxyBL_gmc+combid_scr_gmc
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- presentOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+insured_gmc+ProxyBL_gmc+BI_DXDPRES_gmc+combid_scr_gmc
  } else {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES restrictions)
    baseline_missing_mod_formula <- completedBaseline ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+combid_scr_gmc
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- survivalOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+insured_gmc+combid_scr_gmc
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- presentOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+insured_gmc+BI_DXDPRES_gmc+combid_scr_gmc
  }
  
  # completed baseline
  baseline_missing_mod <- glm(baseline_missing_mod_formula,
                              family = "binomial",data = analysis_imputedSub)
  
  # survival to outcome
  out_survival_missing_mod <- glm(out_survival_missing_mod_formula,family = "binomial",
                                  data = analysis_imputedSub[analysis_imputedSub$completedBaseline == 1,])
  
  # completed outcomes
  out_missing_mod <- glm(out_missing_mod_formula,family = "binomial",
                         data = analysis_imputedSub[analysis_imputedSub$completedBaseline == 1
                                                    & analysis_imputedSub$survivalOutcome == 1,])
  
  ### calculate IPW weights
  # completed baseline weights
  baseline_missing_weightIPW <- 1.0/predict(baseline_missing_mod,newdata = analysis_obsImputedSub,type = "response")
  baseline_missing_max_weight <- quantile(baseline_missing_weightIPW,0.95)
  baseline_missing_weightIPW <- ifelse(baseline_missing_weightIPW > baseline_missing_max_weight,
                                       baseline_missing_max_weight,baseline_missing_weightIPW)
  
  # survival to outcome weights
  out_survival_missing_weightIPW <- 1.0/predict(out_survival_missing_mod,newdata = analysis_obsImputedSub,type = "response")
  out_survival_missing_max_weight <- quantile(out_survival_missing_weightIPW,0.95)
  out_survival_missing_weightIPW <- ifelse(out_survival_missing_weightIPW > out_survival_missing_max_weight,
                                           out_survival_missing_max_weight,out_survival_missing_weightIPW)
  
  # completed outcomes weights
  out_missing_weightIPW <- 1.0/predict(out_missing_mod,newdata = analysis_obsImputedSub,type = "response")
  out_missing_max_weight <- quantile(out_missing_weightIPW,0.95)
  out_missing_weightIPW <- ifelse(out_missing_weightIPW > out_missing_max_weight,
                                  out_missing_max_weight,out_missing_weightIPW)
  
  # calculate final weights
  weightIPW <- baseline_missing_weightIPW*out_survival_missing_weightIPW*out_missing_weightIPW
  
  # return design matrices and covariate distributions
  return(list(data_outcome = data_outcome,
              data_outcome_impute = data_outcome_impute,
              data_tpa = data_tpa,
              data_tpa_impute = data_tpa_impute,
              tract_analysis_obsImputedSub = tract_analysis_obsImputedSub,
              tract_analysis_imputedSub = tract_analysis_imputedSub,
              data_health = data_health,
              data_health_cc = data_health_cc,
              YOut = YOut,
              Ytpa_full = Ytpa_full,
              Ytpa_reduced = Ytpa_reduced,
              healthUB = healthUB,
              healthUB_cc = healthUB_cc,
              geoOutRecIDs = geoOutRecIDs,
              geoOutRecIDs_impute = geoOutRecIDs_impute,
              weightIPW = weightIPW,
              outcomeScaleFactor = outcomeScaleFactor))
}

##########
### Conduct mediation analyses using MLE techniques
##########

# function to simulate mediator values
sim_med_logit_vec <- function(logistic_model,data,nSims) {
  # calculated predicted probabilities from the logistic regression model
  predicted_probabilities <- predict(logistic_model,newdata = data,type = "response")
  predicted_matrix <- matrix(rep(predicted_probabilities,nSims),nrow = nrow(data),ncol = nSims)
  
  # simulate binary draws using the binomial distribution
  binary_simulations <- matrix(rbinom(n = length(predicted_matrix),size = 1,
                                      prob = as.vector(predicted_matrix)),
                               nrow = nrow(predicted_matrix),ncol = ncol(predicted_matrix))
  
  return(binary_simulations)
}

# simulate from the zero inflated beta distribution for the mediators
sim_zero_inf_med_vec <- function(continuous_model,binary_model,data,precision,nSims) {
  # continuous component
  fitted_values <- predict(continuous_model,newdata = data,type = "response")
  fitted_matrix <- matrix(rep(fitted_values,nSims),nrow = nrow(data),ncol = nSims)
  shape1 <- fitted_matrix * precision
  shape2 <- (1.0 - fitted_matrix) * precision

  # simulate draws using a vectorized method
  shape1_vector <- as.vector(shape1)
  shape2_vector <- as.vector(shape2)
  beta_values <- rbeta(length(shape1_vector),shape1 = shape1_vector,shape2 = shape2_vector)
  continuous_component <- matrix(beta_values,nrow = nrow(shape1),ncol = ncol(shape1))

  # binary component
  zero_fitted_values <- predict(binary_model,newdata = data,type = "response")
  zero_fitted_matrix <- matrix(rep(zero_fitted_values,nSims),nrow = nrow(data),ncol = nSims)
  zero_fitted_vector <- as.vector(zero_fitted_matrix)
  binary_values <- rbinom(length(zero_fitted_vector),1,prob = zero_fitted_vector)
  binary_component <- matrix(binary_values,nrow = nrow(zero_fitted_matrix),ncol = nSims)

  # combine the two components
  sim_matrix <- ifelse(binary_component == 0,0,continuous_component)

  return(sim_matrix)
}

mediation_all <- function(outcomeString,nSims,numBS,boolNIHSS,proxyBool) {
  # initialize result storage across all imputed datasets
  meany1Out_all <- rep(NA,N_IMPUTATIONS)
  meany1OutDE_all <- rep(NA,N_IMPUTATIONS)
  meany1OutIDE_all <- rep(NA,N_IMPUTATIONS)
  meany1Out_all_cc <- rep(NA,N_IMPUTATIONS)
  meany1OutDE_all_cc <- rep(NA,N_IMPUTATIONS)
  meany1OutIDE_all_cc <- rep(NA,N_IMPUTATIONS)
  
  # initialize storage for within-imputation variance
  within_imp_var_out <- rep(NA,N_IMPUTATIONS)
  within_imp_var_outDE <- rep(NA,N_IMPUTATIONS)
  within_imp_var_outIDE <- rep(NA,N_IMPUTATIONS)
  within_imp_var_out_cc <- rep(NA,N_IMPUTATIONS)
  within_imp_var_outDE_cc <- rep(NA,N_IMPUTATIONS)
  within_imp_var_outIDE_cc <- rep(NA,N_IMPUTATIONS)
  
  # initialize storage for all bootstrap estimates
  bs_effects_results_out <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  bs_effects_results_outDE <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  bs_effects_results_outIDE <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  bs_effects_results_out_cc <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  bs_effects_results_outDE_cc <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  bs_effects_results_outIDE_cc <- matrix(NA,nrow = N_IMPUTATIONS,ncol = numBS)
  
  # initialize list of outcome regression models
  listOutcomeMod <- list()
  listOutcomeModCC <- list()
  
  listTPAMod <- list()
  listTPAModCC <- list()
  
  # create model formula object
  if (proxyBool) {
    out_model_formula <- outcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      age_gmc+gender_bin_gmc+
      marital_bin_gmc+BI_DXDPRES_gmc+combid_scr_gmc+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+ProxyBL_gmc
    tpa_model_formula <- hyperacuteTreat ~ nSES_zscore*log_MR_NIHSSSCR_p1_gmc+
      age_gmc+gender_bin_gmc+
      marital_bin_gmc+BI_DXDPRES_gmc+combid_scr_gmc+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+ProxyBL_gmc
  } else {
    out_model_formula <- outcome ~ 1+
      nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
      age_gmc+gender_bin_gmc+
      marital_bin_gmc+BI_DXDPRES_gmc+combid_scr_gmc+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc
    tpa_model_formula <- hyperacuteTreat ~ nSES_zscore*log_MR_NIHSSSCR_p1_gmc+
      age_gmc+gender_bin_gmc+
      marital_bin_gmc+BI_DXDPRES_gmc+combid_scr_gmc+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc
  }
  
  ### define model formulas for the bootstrap iterations
  # for SSQOL and ADL/IADL can use the same formula as the main loop because
  # there are far more observed values
  # for PHQ8 need to use a reduced model definition so that the models converge
  # otherwise categorical variables with low cell counts will cause the models to fail
  if (outcomeString == "OUT3_PHQ8") {
    if(proxyBool){
      bs_out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
        log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
        age_gmc+gender_bin_gmc+combid_scr_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        IQB_CAT2_gmc+IQB_CAT3_gmc+
        ProxyBL_gmc
    }else{
      bs_out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+meanHealthDensity+log_MR_NIHSSSCR_p1_gmc)+
        log_MR_NIHSSSCR_p1_gmc*(hyperacuteTreat+meanHealthDensity)+
        age_gmc+gender_bin_gmc+combid_scr_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        IQB_CAT2_gmc+IQB_CAT3_gmc
    }
  } else {
    bs_out_model_formula <- out_model_formula
  }
  
  #########
  ### Calculate point estimates
  #########
  # iterate over all imputed datasets
  for (i in 1:N_IMPUTATIONS) {
    print(paste("Working on imputation:",i,"for outcome:",outcomeString))
    
    # select imputed data set
    imputedData <- complete(imputedDataMice,i)
    
    ### calculate indicator variables for the nested tiers of the missing data structure
    if (outcomeString == "OUT3_PHQ8") {
      imputedData$presentOutcome <- ifelse(imputedData[,"phq8_observed"] == 1,1,0)
    } else if (outcomeString == "OUT3_SSQOLSCR") {
      imputedData$presentOutcome <- ifelse(imputedData[,"ssqol_observed"] == 1,1,0)
    } else if (outcomeString == "OUT3_ADL_IADL") {
      imputedData$presentOutcome <- ifelse(imputedData[,"adl_observed"] == 1,1,0)
    } else {
      stop("Invalid value for outcome")
    }
    
    # calculate data frames
    ### process the IMPUTED data
    allData <- prepareALL(imputedData,outcomeString,boolNIHSS,proxyBool)
    data_outcome_impute_out <- allData$data_outcome_impute
    data_outcome_out <- allData$data_outcome
    data_outcome_out$outcome <- allData$YOut
    
    # fit outcome models for both analyses
    if (outcomeString == "OUT3_PHQ8") {
      # complete case model (unweighted)
      mod_out_cc <- glm(out_model_formula,
                        data = data_outcome_out,
                        family = Gamma(link = "log"))
      # weighted model (full data analysis)
      mod_out <- glm(out_model_formula,
                     weights = allData$weightIPW,
                     data = data_outcome_out,
                     family = Gamma(link = "log"))
      
    } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
      # complete case model (unweighted)
      mod_out_cc <- betareg(out_model_formula,
                            data = data_outcome_out)
      # weighted model (full data analysis)
      mod_out <- betareg(out_model_formula,
                         weights = allData$weightIPW/mean(allData$weightIPW),
                         data = data_outcome_out)
    } else {
      stop("Invalid value for outcome")
    }
    
    ### store outcome regression models
    listOutcomeModCC[[i]] <- mod_out_cc
    listOutcomeMod[[i]] <- mod_out
    
    ### fit TPA models for both analyses
    data_tpa_impute_out <- allData$data_tpa_impute
    data_tpa_out <- allData$data_tpa
    data_tpa_impute_out$hyperacuteTreat <- allData$Ytpa_full
    data_tpa_out$hyperacuteTreat <- allData$Ytpa_reduced
    
    # unweighted TPA model for complete case analysis
    mod_tpa_cc <- glm(tpa_model_formula,
                      data = data_tpa_out,
                      family = "binomial")
    
    # weighted TPA model for full data analysis
    mod_tpa <- glm(tpa_model_formula,
                   weights = allData$weightIPW,
                   data = data_tpa_out,
                   family = "binomial")
    
    # store TPA models for pooling
    listTPAModCC[[i]] <- mod_tpa_cc
    listTPAMod[[i]] <- mod_tpa
    
    ### initialize design matrices for TPA counterfactual outcomes - Complete Case
    # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
    X1atpa1_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[2] })
    # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
    X1btpa0_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[1] })
    # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
    X1ctpa0_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[1] })
    
    y1btpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1btpa0_cc,nSims)
    y1ctpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1ctpa0_cc,nSims)
    y1atpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1atpa1_cc,nSims)
    
    ### initialize design matrices for TPA counterfactual outcomes (full data)
    # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
    X1atpa1 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[2] })
    # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
    X1btpa0 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[1] })
    # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
    X1ctpa0 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[1] })
    
    y1btpa <- sim_med_logit_vec(mod_tpa,X1btpa0,nSims)
    y1ctpa <- sim_med_logit_vec(mod_tpa,X1ctpa0,nSims)
    y1atpa <- sim_med_logit_vec(mod_tpa,X1atpa1,nSims)
    
    ### fit healthcare services density models for both analyses
    ### full data analysis
    # fit binary component of mediator model (full data)
    data_health_out <- allData$data_health
    data_health_out$meanHealthDensity <- as.numeric(allData$tract_analysis_imputedSub$meanHealthDensity)/allData$healthUB
    data_health_out$zeroHealthDensity <- ifelse(data_health_out$meanHealthDensity == 0,1,0)
    mod_zero_health <- glm(zeroHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                           family = "binomial",data = data_health_out)
    # need to filter for non-zero health observations (full data)
    data_health_nz_out <- data_health_out[data_health_out$meanHealthDensity > 0,]
    mod_health <- betareg(meanHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                          data = data_health_nz_out)
    
    # initialize design matrices for health density counterfactual outcomes (full data)
    X1ahealth1 <- within(data_health_out,{ nSES_zscore <- nSESQuants[2] })
    X1bhealth0 <- within(data_health_out,{ nSES_zscore <- nSESQuants[1] })
    X1chealth0 <- within(data_health_out,{ nSES_zscore <- nSESQuants[1] })
    
    # query precision parameter (full data)
    precision_health <- as.numeric(coef(mod_health)["(phi)"])
    
    y1bhealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1bhealth0,precision_health,nSims)
    y1chealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1chealth0,precision_health,nSims)
    y1ahealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1ahealth1,precision_health,nSims)
    
    ### complete case analysis
    # fit binary component of mediator model (complete case)
    data_health_out_cc <- allData$data_health_cc
    data_health_out_cc$meanHealthDensity <- as.numeric(allData$tract_analysis_obsImputedSub$meanHealthDensity)/allData$healthUB_cc
    data_health_out_cc$zeroHealthDensity <- ifelse(data_health_out_cc$meanHealthDensity == 0,1,0)
    mod_zero_health_cc <- glm(zeroHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                              family = "binomial",data = data_health_out_cc)
    # need to filter for non-zero health observations (complete case)
    data_health_nz_out_cc <- data_health_out_cc[data_health_out_cc$meanHealthDensity > 0,]
    mod_health_cc <- betareg(meanHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                             data = data_health_nz_out_cc)
    
    # initialize design matrices for health density counterfactual outcomes (complete case)
    X1ahealth1_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[2] })
    X1bhealth0_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[1] })
    X1chealth0_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[1] })
    
    # query precision parameter (complete case)
    precision_health_cc <- as.numeric(coef(mod_health_cc)["(phi)"])
    
    y1bhealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1bhealth0_cc,precision_health_cc,nSims)
    y1chealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1chealth0_cc,precision_health_cc,nSims)
    y1ahealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1ahealth1_cc,precision_health_cc,nSims)
    
    #########
    ### calculate expected outcomes
    #########
    
    ### complete case analysis
    # reset design matrices for counterfactual outcomes (complete case)
    X1aOut1_cc <- do.call(rbind,replicate(nSims,
                                          within(data_outcome_out,{ nSES_zscore <- nSESQuants[2] }),
                                          simplify=FALSE))
    X1bOut0_cc <- do.call(rbind,replicate(nSims,
                                          within(data_outcome_out,{ nSES_zscore <- nSESQuants[1] }),
                                          simplify=FALSE))
    X1cOut1_cc <- do.call(rbind,replicate(nSims,
                                          within(data_outcome_out,{ nSES_zscore <- nSESQuants[2] }),
                                          simplify=FALSE))
    
    # subset level 2 data appropriately for level 1 outcomes (complete case)
    X1bOut0_cc <- X1bOut0_cc %>%
      mutate(hyperacuteTreat = as.vector(y1btpa_cc),
             meanHealthDensity = as.vector(y1bhealth[allData$geoOutRecIDs,]))
    
    X1cOut1_cc <- X1cOut1_cc %>%
      mutate(hyperacuteTreat = as.vector(y1ctpa_cc),
             meanHealthDensity = as.vector(y1chealth[allData$geoOutRecIDs,]))
    
    X1aOut1_cc <- X1aOut1_cc %>%
      mutate(hyperacuteTreat = as.vector(y1atpa_cc),
             meanHealthDensity = as.vector(y1ahealth[allData$geoOutRecIDs,]))
    
    # predictions for complete case analysis
    y1bOutmu_cc <- predict(mod_out_cc,newdata = X1bOut0_cc,type = "response") * allData$outcomeScaleFactor
    y1cOutmu_cc <- predict(mod_out_cc,newdata = X1cOut1_cc,type = "response") * allData$outcomeScaleFactor
    y1aOutmu_cc <- predict(mod_out_cc,newdata = X1aOut1_cc,type = "response") * allData$outcomeScaleFactor
    
    ### full data analysis (weighted)
    # reset design matrices for counterfactual outcomes (full data)
    X1aOut1 <- do.call(rbind,replicate(nSims,
                                       within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[2] }),
                                       simplify=FALSE))
    X1bOut0 <- do.call(rbind,replicate(nSims,
                                       within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[1] }),
                                       simplify=FALSE))
    X1cOut1 <- do.call(rbind,replicate(nSims,
                                       within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[2] }),
                                       simplify=FALSE))
    
    # subset level 2 data appropriately for level 1 outcomes (full data)
    X1bOut0 <- X1bOut0 %>%
      mutate(hyperacuteTreat = as.vector(y1btpa),
             meanHealthDensity = as.vector(y1bhealth[allData$geoOutRecIDs_impute,]))
    
    X1cOut1 <- X1cOut1 %>%
      mutate(hyperacuteTreat = as.vector(y1ctpa),
             meanHealthDensity = as.vector(y1chealth[allData$geoOutRecIDs_impute,]))
    
    X1aOut1 <- X1aOut1 %>%
      mutate(hyperacuteTreat = as.vector(y1atpa),
             meanHealthDensity = as.vector(y1ahealth[allData$geoOutRecIDs_impute,]))
    
    # predictions for full data analysis
    y1bOutmu <- predict(mod_out,newdata = X1bOut0,type = "response") * allData$outcomeScaleFactor
    y1cOutmu <- predict(mod_out,newdata = X1cOut1,type = "response") * allData$outcomeScaleFactor
    y1aOutmu <- predict(mod_out,newdata = X1aOut1,type = "response") * allData$outcomeScaleFactor
    
    ### calculate within imputation results averaging over simulated values
    # complete case analysis results
    meany1Out_all_cc[i] <- mean(y1aOutmu_cc - y1bOutmu_cc)
    meany1OutDE_all_cc[i] <- mean(y1cOutmu_cc - y1bOutmu_cc)
    meany1OutIDE_all_cc[i] <- mean(y1aOutmu_cc - y1cOutmu_cc)
    
    # full data analysis results
    meany1Out_all[i] <- mean(y1aOutmu - y1bOutmu)
    meany1OutDE_all[i] <- mean(y1cOutmu - y1bOutmu)
    meany1OutIDE_all[i] <- mean(y1aOutmu - y1cOutmu)
    
    #########
    ### Calculate within-imputation variance estimate using the bootstrap
    #########
    for (b in 1:numBS) {
      max_retries <- 5
      retry_count <- 0
      success <- FALSE
      
      while (retry_count < max_retries && !success) {
        retry_count <- retry_count + 1
        tryCatch({
          if (b %% 10 == 0) {
            print(paste("Bootstrap",b))
          }
          
          # bootstrap sample a new data set
          sample_indices <- sample(1:nrow(imputedData),size = nrow(imputedData),replace = TRUE)
          bootstrap_data <- imputedData[sample_indices,]
          
          # calculate data frames
          ### process the IMPUTED data
          allData <- prepareALL(bootstrap_data,outcomeString,boolNIHSS,proxyBool)
          data_outcome_impute_out <- allData$data_outcome_impute
          data_outcome_out <- allData$data_outcome
          data_outcome_out$outcome <- allData$YOut
          
          # fit outcome models for both analyses
          if (outcomeString == "OUT3_PHQ8") {
            # complete case model (unweighted)
            mod_out_cc <- glm(bs_out_model_formula,
                              data = data_outcome_out,
                              family = Gamma(link = "log"))
            # weighted model (full data analysis)
            mod_out <- glm(bs_out_model_formula,
                           weights = allData$weightIPW,
                           data = data_outcome_out,
                           family = Gamma(link = "log"))
            
          } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
            # complete case model (unweighted)
            mod_out_cc <- betareg(bs_out_model_formula,
                                  data = data_outcome_out)
            # weighted model (full data analysis)
            mod_out <- betareg(bs_out_model_formula,
                               weights = allData$weightIPW/mean(allData$weightIPW),
                               data = data_outcome_out)
          } else {
            stop("Invalid value for outcome")
          }
          
          ### fit mediator models
          data_tpa_impute_out <- allData$data_tpa_impute
          data_tpa_out <- allData$data_tpa
          data_tpa_impute_out$hyperacuteTreat <- allData$Ytpa_full
          data_tpa_out$hyperacuteTreat <- allData$Ytpa_reduced
          
          # fit TPA model for complete case analysis (unweighted)
          mod_tpa_cc <- glm(tpa_model_formula,
                            data = data_tpa_out,
                            family = "binomial")
          
          # fit TPA model for full data analysis (weighted)
          mod_tpa <- glm(tpa_model_formula,
                         weights = allData$weightIPW,
                         data = data_tpa_out,
                         family = "binomial")
          
          ### initialize design matrices for TPA counterfactual outcomes (complete case)
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1atpa1_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1btpa0_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1ctpa0_cc <- within(data_tpa_out,{ nSES_zscore <- nSESQuants[1] })
          
          y1btpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1btpa0_cc,nSims)
          y1ctpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1ctpa0_cc,nSims)
          y1atpa_cc <- sim_med_logit_vec(mod_tpa_cc,X1atpa1_cc,nSims)
          
          ### initialize design matrices for TPA counterfactual outcomes (full data)
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1atpa1 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1btpa0 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1ctpa0 <- within(data_tpa_impute_out,{ nSES_zscore <- nSESQuants[1] })
          
          y1btpa <- sim_med_logit_vec(mod_tpa,X1btpa0,nSims)
          y1ctpa <- sim_med_logit_vec(mod_tpa,X1ctpa0,nSims)
          y1atpa <- sim_med_logit_vec(mod_tpa,X1atpa1,nSims)
          
          # set warnings as errors for this iteration
          ### only do for the health density mediator because weighted logistic
          ### regression model for the tpa mediator will always throw a warning
          old_warn <- getOption("warn")
          options(warn = 2)
          
          #########
          ### fit healthcare services density model
          #########
          
          ### full data analysis for health density
          # fit binary component of mediator model (full data)
          data_health_out <- allData$data_health
          data_health_out$meanHealthDensity <- as.numeric(allData$tract_analysis_imputedSub$meanHealthDensity)/allData$healthUB
          data_health_out$zeroHealthDensity <- ifelse(data_health_out$meanHealthDensity == 0,1,0)
          mod_zero_health <- glm(zeroHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                                 family = "binomial",data = data_health_out)
          # need to filter for non-zero health observations (full data)
          data_health_nz_out <- data_health_out[data_health_out$meanHealthDensity > 0,]
          mod_health <- betareg(meanHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                                data = data_health_nz_out)
          
          ## complete case analysis for health density
          # fit binary component of mediator model (complete case)
          data_health_out_cc <- allData$data_health_cc
          data_health_out_cc$meanHealthDensity <- as.numeric(allData$tract_analysis_obsImputedSub$meanHealthDensity)/allData$healthUB_cc
          data_health_out_cc$zeroHealthDensity <- ifelse(data_health_out_cc$meanHealthDensity == 0,1,0)
          mod_zero_health_cc <- glm(zeroHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                                    family = "binomial",data = data_health_out_cc)
          # need to filter for non-zero health observations (complete case)
          data_health_nz_out_cc <- data_health_out_cc[data_health_out_cc$meanHealthDensity > 0,]
          mod_health_cc <- betareg(meanHealthDensity ~ nSES_zscore+meanAge+meanGender+meanlog_MR_NIHSSSCR_p1,
                                   data = data_health_nz_out_cc)
          
          ### initialize design matrices for health density counterfactual outcomes - Full Data
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1ahealth1 <- within(data_health_out,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1bhealth0 <- within(data_health_out,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1chealth0 <- within(data_health_out,{ nSES_zscore <- nSESQuants[1] })
          
          # query precision parameter (full data)
          precision_health <- as.numeric(coef(mod_health)["(phi)"])
          
          y1bhealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1bhealth0,precision_health,nSims)
          y1chealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1chealth0,precision_health,nSims)
          y1ahealth <- sim_zero_inf_med_vec(mod_health,mod_zero_health,X1ahealth1,precision_health,nSims)
          
          ### initialize design matrices for health density counterfactual outcomes - Complete Case
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1ahealth1_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1bhealth0_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1chealth0_cc <- within(data_health_out_cc,{ nSES_zscore <- nSESQuants[1] })
          
          # query precision parameter (complete case)
          precision_health_cc <- as.numeric(coef(mod_health_cc)["(phi)"])
          
          y1bhealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1bhealth0_cc,precision_health_cc,nSims)
          y1chealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1chealth0_cc,precision_health_cc,nSims)
          y1ahealth_cc <- sim_zero_inf_med_vec(mod_health_cc,mod_zero_health_cc,X1ahealth1_cc,precision_health_cc,nSims)
          
          # reset warning option
          options(warn = old_warn)
          
          ### calculate expected outcomes
          ### complete case analysis
          # reset design matrices for counterfactual outcomes (complete case)
          X1aOut1_cc <- do.call(rbind,replicate(nSims,
                                                within(data_outcome_out,{ nSES_zscore <- nSESQuants[2] }),
                                                simplify=FALSE))
          X1bOut0_cc <- do.call(rbind,replicate(nSims,
                                                within(data_outcome_out,{ nSES_zscore <- nSESQuants[1] }),
                                                simplify=FALSE))
          X1cOut1_cc <- do.call(rbind,replicate(nSims,
                                                within(data_outcome_out,{ nSES_zscore <- nSESQuants[2] }),
                                                simplify=FALSE))
          
          # subset level 2 data appropriately for level 1 outcomes (complete case)
          X1bOut0_cc <- X1bOut0_cc %>%
            mutate(hyperacuteTreat = as.vector(y1btpa_cc),
                   meanHealthDensity = as.vector(y1bhealth[allData$geoOutRecIDs,]))
          
          X1cOut1_cc <- X1cOut1_cc %>%
            mutate(hyperacuteTreat = as.vector(y1ctpa_cc),
                   meanHealthDensity = as.vector(y1chealth[allData$geoOutRecIDs,]))
          
          X1aOut1_cc <- X1aOut1_cc %>%
            mutate(hyperacuteTreat = as.vector(y1atpa_cc),
                   meanHealthDensity = as.vector(y1ahealth[allData$geoOutRecIDs,]))
          
          # predictions for complete case analysis
          y1bOutmu_cc <- predict(mod_out_cc,newdata = X1bOut0_cc,type = "response") * allData$outcomeScaleFactor
          y1cOutmu_cc <- predict(mod_out_cc,newdata = X1cOut1_cc,type = "response") * allData$outcomeScaleFactor
          y1aOutmu_cc <- predict(mod_out_cc,newdata = X1aOut1_cc,type = "response") * allData$outcomeScaleFactor
          
          ### full data analysis (weighted)
          # reset design matrices for counterfactual outcomes (full data)
          X1aOut1 <- do.call(rbind,replicate(nSims,
                                             within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[2] }),
                                             simplify=FALSE))
          X1bOut0 <- do.call(rbind,replicate(nSims,
                                             within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[1] }),
                                             simplify=FALSE))
          X1cOut1 <- do.call(rbind,replicate(nSims,
                                             within(data_outcome_impute_out,{ nSES_zscore <- nSESQuants[2] }),
                                             simplify=FALSE))
          
          # subset level 2 data appropriately for level 1 outcomes (full data)
          X1bOut0 <- X1bOut0 %>%
            mutate(hyperacuteTreat = as.vector(y1btpa),
                   meanHealthDensity = as.vector(y1bhealth[allData$geoOutRecIDs_impute,]))
          
          X1cOut1 <- X1cOut1 %>%
            mutate(hyperacuteTreat = as.vector(y1ctpa),
                   meanHealthDensity = as.vector(y1chealth[allData$geoOutRecIDs_impute,]))
          
          X1aOut1 <- X1aOut1 %>%
            mutate(hyperacuteTreat = as.vector(y1atpa),
                   meanHealthDensity = as.vector(y1ahealth[allData$geoOutRecIDs_impute,]))
          
          # predictions for full data analysis
          y1bOutmu <- predict(mod_out,newdata = X1bOut0,type = "response") * allData$outcomeScaleFactor
          y1cOutmu <- predict(mod_out,newdata = X1cOut1,type = "response") * allData$outcomeScaleFactor
          y1aOutmu <- predict(mod_out,newdata = X1aOut1,type = "response") * allData$outcomeScaleFactor
          
          ### calculate within imputation results averaging over simulated values
          # complete case analysis results
          bs_effects_results_out_cc[i,b] <- mean(y1aOutmu_cc - y1bOutmu_cc)
          bs_effects_results_outDE_cc[i,b] <- mean(y1cOutmu_cc - y1bOutmu_cc)
          bs_effects_results_outIDE_cc[i,b] <- mean(y1aOutmu_cc - y1cOutmu_cc)
          
          # full data analysis results
          bs_effects_results_out[i,b] <- mean(y1aOutmu - y1bOutmu)
          bs_effects_results_outDE[i,b] <- mean(y1cOutmu - y1bOutmu)
          bs_effects_results_outIDE[i,b] <- mean(y1aOutmu - y1cOutmu)
          
          ### add success flag to break out of loop
          success <- TRUE
          
        },error = function(e) {
          # reset warning option in case of error (if using the options(warn=2) approach)
          options(warn = old_warn)
          
          if (grepl("glm.fit: algorithm did not converge",e$message)) {
            stop("Model fitting error: 'glm.fit: algorithm did not converge'. The model did not converge.")
          } else if (grepl("inner loop 1; cannot correct step size",e$message)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("NA/NaN/Inf in 'x'",e$message)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("non-finite value supplied by optim",e$message)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("optimization failed to converge",e$message,ignore.case = TRUE)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("glm.fit: fitted probabilities numerically 0 or 1 occurred",e$message)) {
            message("Encountered error: '",e$message,"'. This may be due to perfect separation in your data. Consider checking your model or data.")
          } else {
            stop("Unexpected error: ",e$message)
          }
        })
      }
    }

    ### need to discard outlier effects in the bootstrap distribution before
    ### calculating the variance
    
    ## full data analysis
    ft_bs_effects_results_out <- bs_effects_results_out[i,]
    ft_bs_effects_results_outDE <- bs_effects_results_outDE[i,]
    ft_bs_effects_results_outIDE <- bs_effects_results_outIDE[i,]
    
    # filter out all observations where the direct and indirect effects
    # are outside of reasonable bounds (full data)
    bool_valid_bs_samples <- ifelse((ft_bs_effects_results_outDE < 3.0 & ft_bs_effects_results_outDE > -4.0)
                                    & (ft_bs_effects_results_outIDE < 3.0 & ft_bs_effects_results_outIDE > -4.0),1,0)
    ft_bs_effects_results_out <- ft_bs_effects_results_out[bool_valid_bs_samples == 1]
    ft_bs_effects_results_outDE <- ft_bs_effects_results_outDE[bool_valid_bs_samples == 1]
    ft_bs_effects_results_outIDE <- ft_bs_effects_results_outIDE[bool_valid_bs_samples == 1]
    
    # calculate within-imputation variance (full data)
    within_imp_var_out[i] <- var(ft_bs_effects_results_out)
    within_imp_var_outDE[i] <- var(ft_bs_effects_results_outDE)
    within_imp_var_outIDE[i] <- var(ft_bs_effects_results_outIDE)
    
    ## complete case analysis
    ft_bs_effects_results_out_cc <- bs_effects_results_out_cc[i,]
    ft_bs_effects_results_outDE_cc <- bs_effects_results_outDE_cc[i,]
    ft_bs_effects_results_outIDE_cc <- bs_effects_results_outIDE_cc[i,]
    
    # filter out all observations where the direct and indirect effects
    # are outside of reasonable bounds (complete case)
    bool_valid_bs_samples_cc <- ifelse((ft_bs_effects_results_outDE_cc < 3.0 & ft_bs_effects_results_outDE_cc > -4.0)
                                       & (ft_bs_effects_results_outIDE_cc < 3.0 & ft_bs_effects_results_outIDE_cc > -4.0),1,0)
    ft_bs_effects_results_out_cc <- ft_bs_effects_results_out_cc[bool_valid_bs_samples_cc == 1]
    ft_bs_effects_results_outDE_cc <- ft_bs_effects_results_outDE_cc[bool_valid_bs_samples_cc == 1]
    ft_bs_effects_results_outIDE_cc <- ft_bs_effects_results_outIDE_cc[bool_valid_bs_samples_cc == 1]
    
    # calculate within-imputation variance (complete case)
    within_imp_var_out_cc[i] <- var(ft_bs_effects_results_out_cc)
    within_imp_var_outDE_cc[i] <- var(ft_bs_effects_results_outDE_cc)
    within_imp_var_outIDE_cc[i] <- var(ft_bs_effects_results_outIDE_cc)
  }
  
  ### pool results over all imputations
  ### full data analysis (weighted)
  mean_meany1Out <- mean(meany1Out_all)
  mean_meany1OutDE <- mean(meany1OutDE_all)
  mean_meany1OutIDE <- mean(meany1OutIDE_all)
  
  # calculate interval estimates using Rubin's rules (full data)
  var_out <- mean(within_imp_var_out)+(1.0+1.0/N_IMPUTATIONS) * var(meany1Out_all)
  var_outDE <- mean(within_imp_var_outDE)+(1.0+1.0/N_IMPUTATIONS) * var(meany1OutDE_all)
  var_outIDE <- mean(within_imp_var_outIDE)+(1.0+1.0/N_IMPUTATIONS) * var(meany1OutIDE_all)
  
  # pool outcome regression models (full data)
  poolMod <- mice::pool(listOutcomeMod)
  pooledModResults <- data.frame(Name = summary(poolMod)[,"term"],
                                 Coefficient = round(summary(poolMod)[,"estimate"],3),
                                 Standard.Error = round(summary(poolMod)[,"std.error"],3),
                                 P.Value = round(summary(poolMod)[,"p.value"],3))
  
  # pool TPA regression models (full data)
  poolModTPA <- mice::pool(listTPAMod)
  pooledModResultsTPA <- data.frame(Name = summary(poolModTPA)[,"term"],
                                    Coefficient = round(summary(poolModTPA)[,"estimate"],3),
                                    Standard.Error = round(summary(poolModTPA)[,"std.error"],3),
                                    P.Value = round(summary(poolModTPA)[,"p.value"],3))
  
  ### complete case analysis
  mean_meany1Out_cc <- mean(meany1Out_all_cc)
  mean_meany1OutDE_cc <- mean(meany1OutDE_all_cc)
  mean_meany1OutIDE_cc <- mean(meany1OutIDE_all_cc)
  
  # calculate interval estimates using Rubin's rules (complete case)
  var_out_cc <- mean(within_imp_var_out_cc)+(1.0+1.0/N_IMPUTATIONS) * var(meany1Out_all_cc)
  var_outDE_cc <- mean(within_imp_var_outDE_cc)+(1.0+1.0/N_IMPUTATIONS) * var(meany1OutDE_all_cc)
  var_outIDE_cc <- mean(within_imp_var_outIDE_cc)+(1.0+1.0/N_IMPUTATIONS) * var(meany1OutIDE_all_cc)
  
  # pool outcome regression models (complete case)
  poolMod_cc <- mice::pool(listOutcomeModCC)
  pooledModResults_cc <- data.frame(Name = summary(poolMod_cc)[,"term"],
                                    Coefficient = round(summary(poolMod_cc)[,"estimate"],3),
                                    Standard.Error = round(summary(poolMod_cc)[,"std.error"],3),
                                    P.Value = round(summary(poolMod_cc)[,"p.value"],3))
  
  # pool TPA regression models (complete case)
  poolModTPA_cc <- mice::pool(listTPAModCC)
  pooledModResultsTPA_cc <- data.frame(Name = summary(poolModTPA_cc)[,"term"],
                                       Coefficient = round(summary(poolModTPA_cc)[,"estimate"],3),
                                       Standard.Error = round(summary(poolModTPA_cc)[,"std.error"],3),
                                       P.Value = round(summary(poolModTPA_cc)[,"p.value"],3))
  
  # pool results over all imputations
  pooled_results <- list(
    # full data analysis results
    mean_meany1Out = mean_meany1Out,
    mean_meany1OutDE = mean_meany1OutDE,
    mean_meany1OutIDE = mean_meany1OutIDE,
    var_out = var_out,
    var_outDE = var_outDE,
    var_outIDE = var_outIDE,
    meany1Out_all = meany1Out_all,
    meany1OutDE_all = meany1OutDE_all,
    meany1OutIDE_all = meany1OutIDE_all,
    bs_effects_results_out = bs_effects_results_out,
    bs_effects_results_outDE = bs_effects_results_outDE,
    bs_effects_results_outIDE = bs_effects_results_outIDE,
    pooledModResults = pooledModResults,
    pooledModResultsTPA = pooledModResultsTPA,
    
    # complete case analysis results
    mean_meany1Out_cc = mean_meany1Out_cc,
    mean_meany1OutDE_cc = mean_meany1OutDE_cc,
    mean_meany1OutIDE_cc = mean_meany1OutIDE_cc,
    var_out_cc = var_out_cc,
    var_outDE_cc = var_outDE_cc,
    var_outIDE_cc = var_outIDE_cc,
    meany1Out_all_cc = meany1Out_all_cc,
    meany1OutDE_all_cc = meany1OutDE_all_cc,
    meany1OutIDE_all_cc = meany1OutIDE_all_cc,
    bs_effects_results_out_cc = bs_effects_results_out_cc,
    bs_effects_results_outDE_cc = bs_effects_results_outDE_cc,
    bs_effects_results_outIDE_cc = bs_effects_results_outIDE_cc,
    pooledModResults_cc = pooledModResults_cc,
    pooledModResultsTPA_cc = pooledModResultsTPA_cc
  )
  
  return(pooled_results)
}

# process arguments
# args <- commandArgs(trailingOnly = TRUE)
# arg1 <- args[1]
# arg2 <- as.numeric(args[2])
# arg3 <- args[3]
# arg4 <- args[4]

arg1 <- "OUT3_ADL_IADL"
arg2 <- 3
arg3 <- "total"
arg4 <- "no proxy"

# set hyperparameters
N_IMPUTATIONS <- 20
nSims <- 300
outcome <- arg1
numBS <- arg2
boolNIHSS <- arg3
if (arg4 == "proxy") {
  proxyBool <- TRUE
} else if (arg4 == "no proxy") {
  proxyBool <- FALSE
}

if (boolNIHSS == "less or equal to 5") {
  if (proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_allWeighted_",outcome,"_NIHSS_LTE5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_allWeighted_",outcome,"_NIHSS_LTE5.rds")
  }
} else if (boolNIHSS == "greater than 5") {
  if (proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_allWeighted_",outcome,"_NIHSS_GT5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_allWeighted_",outcome,"_NIHSS_GT5.rds")
  }
} else if (boolNIHSS == "total") {
  if(proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_allWeighted_",outcome,"_NIHSS_total.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_allWeighted_",outcome,"_NIHSS_total.rds")
  }
}

# calculate mediating effects
results_weighted_all <- mediation_all(outcomeString = outcome,nSims = nSims,numBS = numBS,
                                      boolNIHSS = boolNIHSS,proxyBool = proxyBool)

# store mediating effects
saveRDS(results_weighted_all,results_file_string)












