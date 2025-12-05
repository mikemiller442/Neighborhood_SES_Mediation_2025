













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

prepareWalkTransit <- function(imputedSub,outcomeString,covariateString,boolNIHSS,includeProxies) {
  
  # include or exclude proxies
  if (!includeProxies) {
    imputedSub <- imputedSub[imputedSub$ProxyBL == 0,]
  }
  
  # delete walk/transit score outlier
  imputedSub <- imputedSub[imputedSub$Tract_GeoID != 48355000500,]
  
  # recast variables to be numeric types
  imputedSub$SCR_GNDR_bin <- as.numeric(as.character(imputedSub$SCR_GNDR_bin))
  imputedSub$insured <- as.numeric(as.character(imputedSub$insured))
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
  
  # select variables used in the analysis
  analysis_sub_vars <- c("completedBaseline","survivalOutcome","presentOutcome",
                         "Tract_GeoID",outcomeString,"nSES_zscore",
                         "Walk_Score","Transit_Score",
                         "SCR_AGE","SCR_GNDR_bin","marital_bin","BI_DXDPRES","combid_scr",
                         "race_bin1","race_bin2",
                         "MRS_CAT2","MRS_CAT3","EDU_CAT2","EDU_CAT3","IQB_CAT2","IQB_CAT3",
                         "insured","log_MR_NIHSSSCR_p1","ProxyBL")
  analysis_obsImputedSub <- obsImputedSub[,analysis_sub_vars]
  analysis_imputedSub <- imputedSub[,analysis_sub_vars]
  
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
  tract_analysis_obsImputedSub <- analysis_obsImputedSub[,c("Tract_GeoID","nSES_zscore","Walk_Score","Transit_Score",
                                                            "meanAge","meanGender","meanlog_MR_NIHSSSCR_p1")]
  tract_analysis_imputedSub <- analysis_imputedSub[,c("Tract_GeoID","nSES_zscore","Walk_Score","Transit_Score",
                                                      "meanAge","meanGender","meanlog_MR_NIHSSSCR_p1")]
  
  # query the unique tract geo IDs using match
  unique_tracts_obs <- unique(tract_analysis_obsImputedSub$Tract_GeoID)
  unique_tracts_impute <- unique(tract_analysis_imputedSub$Tract_GeoID)
  
  tractIDs <- match(unique_tracts_obs,tract_analysis_obsImputedSub$Tract_GeoID)
  tractIDsImpute <- match(unique_tracts_impute,tract_analysis_imputedSub$Tract_GeoID)
  
  # query subsets corresponding to unique tract level datasets
  tract_analysis_obsImputedSub <- tract_analysis_obsImputedSub[tractIDs,]
  tract_analysis_imputedSub <- tract_analysis_imputedSub[tractIDsImpute,]
  
  ### create data frames for walk and transit score models - Full Data Analysis
  data_walk <- tract_analysis_imputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  data_transit <- tract_analysis_imputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  
  ### create data frames for walk and transit score models - Complete Case Analysis
  data_walk_cc <- tract_analysis_obsImputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  data_transit_cc <- tract_analysis_obsImputedSub[,c("nSES_zscore","meanlog_MR_NIHSSSCR_p1","meanAge","meanGender")]
  
  # calculate group level and group mean centered variables
  analysis_obsImputedSub <- processGroupData(analysis_obsImputedSub)
  analysis_imputedSub <- processGroupData(analysis_imputedSub)
  
  # calculate ID vectors for the entire covariate distribution
  geoOutRecIDs <- match(analysis_obsImputedSub$Tract_GeoID,tract_analysis_obsImputedSub$Tract_GeoID)
  geoOutRecIDs_impute <- match(analysis_imputedSub$Tract_GeoID,tract_analysis_imputedSub$Tract_GeoID)
  
  # create data frame for binary rec density outcome
  if (outcomeString == "OUT3_PHQ8") {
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
      stop("Invalid value for outcome")
    }
    YOut <- (YOut*(nrow(analysis_obsImputedSub)-1.0)+0.5)/nrow(analysis_obsImputedSub)
  }
  
  data_outcome_vars <- c("completedBaseline","survivalOutcome","presentOutcome",
                         "nSES_zscore",covariateString,
                         "age_gmc","gender_bin_gmc","race_bin1_gmc","EDU_CAT2_gmc","EDU_CAT3_gmc",
                         "insured_gmc","MRS_CAT2_gmc","MRS_CAT3_gmc","IQB_CAT2_gmc","IQB_CAT3_gmc",
                         "BI_DXDPRES_gmc","combid_scr_gmc","marital_bin_gmc",
                         "log_MR_NIHSSSCR_p1_gmc","ProxyBL_gmc")
  data_outcome <- analysis_obsImputedSub[,data_outcome_vars]
  data_outcome_impute <- analysis_imputedSub[,data_outcome_vars]
  
  ### estimate missing data model on the sample with imputed covariates
  if (includeProxies) {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES)
    baseline_missing_mod_formula <- bquote(
      completedBaseline ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        insured_gmc+ProxyBL_gmc+combid_scr_gmc)
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- bquote(
      survivalOutcome ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        marital_bin_gmc+insured_gmc+ProxyBL_gmc+combid_scr_gmc)
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- bquote(
      presentOutcome ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        marital_bin_gmc+insured_gmc+ProxyBL_gmc+BI_DXDPRES_gmc+combid_scr_gmc)
  } else {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES)
    baseline_missing_mod_formula <- bquote(
      completedBaseline ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        insured_gmc+combid_scr_gmc)
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- bquote(
      survivalOutcome ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        marital_bin_gmc+insured_gmc+combid_scr_gmc)
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- bquote(
      presentOutcome ~ 1+
        nSES_zscore*(.(as.name(covariateString))+log_MR_NIHSSSCR_p1_gmc)+
        .(as.name(covariateString))*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
        marital_bin_gmc+insured_gmc+BI_DXDPRES_gmc+combid_scr_gmc)
  }
  
  #########
  ### calculate weights for missing data
  #########
  # completed baseline
  baseline_missing_mod <- glm(baseline_missing_mod_formula,
                              family = "binomial",data = data_outcome_impute)
  
  # survival to outcome
  out_survival_missing_mod <- glm(out_survival_missing_mod_formula,
                                  family = "binomial",data = data_outcome_impute[data_outcome_impute$completedBaseline == 1,])
  
  # completed outcomes
  out_missing_mod <- glm(out_missing_mod_formula,family = "binomial",
                         data = data_outcome_impute[data_outcome_impute$completedBaseline == 1
                                                    & data_outcome_impute$survivalOutcome == 1,])
  
  ### calculate IPW weights
  # completed baseline weights
  baseline_missing_weightIPW <- 1.0/predict(baseline_missing_mod,newdata = data_outcome,type = "response")
  baseline_missing_max_weight <- quantile(baseline_missing_weightIPW,0.95)
  baseline_missing_weightIPW <- ifelse(baseline_missing_weightIPW > baseline_missing_max_weight,
                                       baseline_missing_max_weight,baseline_missing_weightIPW)
  
  # survival to outcome weights
  out_survival_missing_weightIPW <- 1.0/predict(out_survival_missing_mod,newdata = data_outcome,type = "response")
  out_survival_missing_max_weight <- quantile(out_survival_missing_weightIPW,0.95)
  out_survival_missing_weightIPW <- ifelse(out_survival_missing_weightIPW > out_survival_missing_max_weight,
                                           out_survival_missing_max_weight,out_survival_missing_weightIPW)
  
  # completed outcomes weights
  out_missing_weightIPW <- 1.0/predict(out_missing_mod,newdata = data_outcome,type = "response")
  out_missing_max_weight <- quantile(out_missing_weightIPW,0.95)
  out_missing_weightIPW <- ifelse(out_missing_weightIPW > out_missing_max_weight,
                                  out_missing_max_weight,out_missing_weightIPW)
  
  # calculate final weights
  weightIPW <- baseline_missing_weightIPW*out_survival_missing_weightIPW*out_missing_weightIPW
  
  # return design matrices and covariate distributions
  return(list(data_outcome = data_outcome,
              data_outcome_impute = data_outcome_impute,
              tract_analysis_obsImputedSub = tract_analysis_obsImputedSub,
              tract_analysis_imputedSub = tract_analysis_imputedSub,
              data_walk = data_walk,
              data_transit = data_transit,
              data_walk_cc = data_walk_cc,
              data_transit_cc = data_transit_cc,
              YOut = YOut,
              geoOutRecIDs = geoOutRecIDs,
              geoOutRecIDs_impute = geoOutRecIDs_impute,
              weightIPW = weightIPW,
              outcomeScaleFactor = outcomeScaleFactor))
}

# simulate from the truncated normal distribution for the mediators
sim_truncated_normal_vec <- function(normal_model,data,errorVar,nSims,a,b) {
  fitted_values <- predict(normal_model,newdata = data,type = "response")
  n <- length(fitted_values)
  continuous_component <- matrix(NA,nrow = n,ncol = nSims)
  for (j in 1:nSims) {
    for (i in 1:n) {
      repeat {
        norm_value <- rnorm(1,mean = fitted_values[i],sd = sqrt(errorVar))
        if (norm_value > a && norm_value < b) {
          continuous_component[i,j] <- norm_value
          break
        }
      }
    }
  }
  return(continuous_component)
}

### calculate mediating effects for transit score
mediation_transit <- function(outcomeString,nSims,numBS,boolNIHSS,proxyBool) {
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
  
  # create model formula object
  if(proxyBool){
    model_formula <- outcome ~ nSES_zscore*(Transit_Score+log_MR_NIHSSSCR_p1_gmc)+
      Transit_Score*log_MR_NIHSSSCR_p1_gmc+
      age_gmc+gender_bin_gmc+
      marital_bin_gmc+BI_DXDPRES_gmc+combid_scr_gmc+
      race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+ProxyBL_gmc
  }else{
    model_formula <- outcome ~ nSES_zscore*(Transit_Score+log_MR_NIHSSSCR_p1_gmc)+
      Transit_Score*log_MR_NIHSSSCR_p1_gmc+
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
      bs_model_formula <- outcome ~ nSES_zscore*(Transit_Score+log_MR_NIHSSSCR_p1_gmc)+
        Transit_Score*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+combid_scr_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        IQB_CAT2_gmc+IQB_CAT3_gmc+
        ProxyBL_gmc
    }else{
      bs_model_formula <- outcome ~ nSES_zscore*(Transit_Score+log_MR_NIHSSSCR_p1_gmc)+
        Transit_Score*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+combid_scr_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        IQB_CAT2_gmc+IQB_CAT3_gmc
    }
  } else {
    bs_model_formula <- model_formula
  }
  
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
    }
    
    # calculate effects for transit score
    ### process the IMPUTED data
    transitData <- prepareWalkTransit(imputedData,outcomeString,"Transit_Score",boolNIHSS,proxyBool)
    data_outcome_impute_out <- transitData$data_outcome_impute
    data_outcome_out <- transitData$data_outcome
    data_outcome_out$outcome <- transitData$YOut
    
    # fit outcome models for both analyses
    if (outcomeString == "OUT3_PHQ8") {
      # complete case model (unweighted)
      mod_out_cc <- glm(model_formula,
                        data = data_outcome_out,
                        family = Gamma(link = "log"))
      # weighted model (full data analysis)
      mod_out <- glm(model_formula,
                     weights = transitData$weightIPW,
                     data = data_outcome_out,
                     family = Gamma(link = "log"))
    } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
      # complete case model (unweighted)
      mod_out_cc <- betareg(model_formula,
                            data = data_outcome_out)
      # weighted model (full data analysis)
      mod_out <- betareg(model_formula,
                         weights = transitData$weightIPW/mean(transitData$weightIPW),
                         data = data_outcome_out)
    } else {
      stop("Invalid value for outcome")
    }
    
    ### store outcome regression models
    listOutcomeModCC[[i]] <- mod_out_cc
    listOutcomeMod[[i]] <- mod_out
    
    ### fit mediator models for both analyses
    ### full data analysis
    # fit mediator model (full data)
    data_transit_out <- transitData$data_transit
    data_transit_out$Transit_Score <- as.numeric(transitData$tract_analysis_imputedSub$Transit_Score)
    mod_transit <- lm(Transit_Score ~ nSES_zscore+meanlog_MR_NIHSSSCR_p1+meanAge+meanGender,
                      data = data_transit_out)
    
    # initialize design matrices for counterfactual outcomes (full data)
    X1atransit1 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[2] })
    X1btransit0 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[1] })
    X1ctransit0 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[1] })
    
    # query regression variance parameter (full data)
    regVar <- summary(mod_transit)$sigma^2
    
    y1btransit <- sim_truncated_normal_vec(mod_transit,X1btransit0,regVar,nSims,0.0,70.0)
    y1ctransit <- sim_truncated_normal_vec(mod_transit,X1ctransit0,regVar,nSims,0.0,70.0)
    y1atransit <- sim_truncated_normal_vec(mod_transit,X1atransit1,regVar,nSims,0.0,70.0)
    
    ### complete case analysis
    # fit mediator model (complete case)
    data_transit_out_cc <- transitData$data_transit_cc
    data_transit_out_cc$Transit_Score <- as.numeric(transitData$tract_analysis_obsImputedSub$Transit_Score)
    mod_transit_cc <- lm(Transit_Score ~ nSES_zscore+meanlog_MR_NIHSSSCR_p1+meanAge+meanGender,
                         data = data_transit_out_cc)
    
    # initialize design matrices for counterfactual outcomes (complete case)
    X1atransit1_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[2] })
    X1btransit0_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[1] })
    X1ctransit0_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[1] })
    
    # query regression variance parameter (complete case)
    regVar_cc <- summary(mod_transit_cc)$sigma^2
    
    y1btransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1btransit0_cc,regVar_cc,nSims,0.0,70.0)
    y1ctransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1ctransit0_cc,regVar_cc,nSims,0.0,70.0)
    y1atransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1atransit1_cc,regVar_cc,nSims,0.0,70.0)
    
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
      mutate(Transit_Score = as.vector(y1btransit_cc[transitData$geoOutRecIDs,]))
    
    X1cOut1_cc <- X1cOut1_cc %>%
      mutate(Transit_Score = as.vector(y1ctransit_cc[transitData$geoOutRecIDs,]))
    
    X1aOut1_cc <- X1aOut1_cc %>%
      mutate(Transit_Score = as.vector(y1atransit_cc[transitData$geoOutRecIDs,]))
    
    # predictions for complete case analysis
    y1bOutmu_cc <- predict(mod_out_cc,newdata = X1bOut0_cc,type = "response") * transitData$outcomeScaleFactor
    y1cOutmu_cc <- predict(mod_out_cc,newdata = X1cOut1_cc,type = "response") * transitData$outcomeScaleFactor
    y1aOutmu_cc <- predict(mod_out_cc,newdata = X1aOut1_cc,type = "response") * transitData$outcomeScaleFactor
    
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
      mutate(Transit_Score = as.vector(y1btransit[transitData$geoOutRecIDs_impute,]))
    
    X1cOut1 <- X1cOut1 %>%
      mutate(Transit_Score = as.vector(y1ctransit[transitData$geoOutRecIDs_impute,]))
    
    X1aOut1 <- X1aOut1 %>%
      mutate(Transit_Score = as.vector(y1atransit[transitData$geoOutRecIDs_impute,]))
    
    # predictions for full data analysis
    y1bOutmu <- predict(mod_out,newdata = X1bOut0,type = "response") * transitData$outcomeScaleFactor
    y1cOutmu <- predict(mod_out,newdata = X1cOut1,type = "response") * transitData$outcomeScaleFactor
    y1aOutmu <- predict(mod_out,newdata = X1aOut1,type = "response") * transitData$outcomeScaleFactor
    
    ### calculate within imputation results averaging over simulated values
    # complete case analysis results
    meany1Out_all_cc[i] <- mean(y1aOutmu_cc - y1bOutmu_cc)
    meany1OutDE_all_cc[i] <- mean(y1cOutmu_cc - y1bOutmu_cc)
    meany1OutIDE_all_cc[i] <- mean(y1aOutmu_cc - y1cOutmu_cc)
    
    # full data analysis results
    meany1Out_all[i] <- mean(y1aOutmu - y1bOutmu)
    meany1OutDE_all[i] <- mean(y1cOutmu - y1bOutmu)
    meany1OutIDE_all[i] <- mean(y1aOutmu - y1cOutmu)
    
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
          
          # set warnings as errors for this iteration
          old_warn <- getOption("warn")
          options(warn = 2)
          
          # bootstrap sample a new data set
          sample_indices <- sample(1:nrow(imputedData),size = nrow(imputedData),replace = TRUE)
          bootstrap_data <- imputedData[sample_indices,]
          
          # calculate effects for transit score
          ### process the IMPUTED data
          transitData <- prepareWalkTransit(bootstrap_data,outcomeString,"Transit_Score",boolNIHSS,proxyBool)
          data_outcome_impute_out <- transitData$data_outcome_impute
          data_outcome_out <- transitData$data_outcome
          data_outcome_out$outcome <- transitData$YOut
          
          # fit outcome models for both analyses
          if (outcomeString == "OUT3_PHQ8") {
            # complete case model (unweighted)
            mod_out_cc <- glm(bs_model_formula,
                              data = data_outcome_out,
                              family = Gamma(link = "log"))
            
            # weighted model (full data analysis)
            mod_out <- glm(bs_model_formula,
                           weights = transitData$weightIPW,
                           data = data_outcome_out,
                           family = Gamma(link = "log"))
            
          } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
            # complete case model (unweighted)
            mod_out_cc <- betareg(bs_model_formula,
                                  data = data_outcome_out)
            
            # weighted model (full data analysis)
            mod_out <- betareg(bs_model_formula,
                               weights = transitData$weightIPW/mean(transitData$weightIPW),
                               data = data_outcome_out)
          }
          
          ### fit mediator models for both analyses
          ## full data analysis
          # fit mediator model (full data)
          data_transit_out <- transitData$data_transit
          data_transit_out$Transit_Score <- as.numeric(transitData$tract_analysis_imputedSub$Transit_Score)
          mod_transit <- lm(Transit_Score ~ nSES_zscore+meanlog_MR_NIHSSSCR_p1+meanAge+meanGender,
                            data = data_transit_out)
          
          ## complete case analysis
          # fit mediator model (complete case)
          data_transit_out_cc <- transitData$data_transit_cc
          data_transit_out_cc$Transit_Score <- as.numeric(transitData$tract_analysis_obsImputedSub$Transit_Score)
          mod_transit_cc <- lm(Transit_Score ~ nSES_zscore+meanlog_MR_NIHSSSCR_p1+meanAge+meanGender,
                               data = data_transit_out_cc)
          
          # reset warning option
          options(warn = old_warn)
          
          ### initialize design matrices for counterfactual outcomes - Full Data
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1atransit1 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1btransit0 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1ctransit0 <- within(data_transit_out,{ nSES_zscore <- nSESQuants[1] })
          
          # query regression variance parameter (full data)
          regVar <- summary(mod_transit)$sigma^2
          
          y1btransit <- sim_truncated_normal_vec(mod_transit,X1btransit0,regVar,nSims,0.0,70.0)
          y1ctransit <- sim_truncated_normal_vec(mod_transit,X1ctransit0,regVar,nSims,0.0,70.0)
          y1atransit <- sim_truncated_normal_vec(mod_transit,X1atransit1,regVar,nSims,0.0,70.0)
          
          ### initialize design matrices for counterfactual outcomes - Complete Case
          # exposure level set to 1,joint mediator distribution set to be conditional on the exposure 1
          X1atransit1_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[2] })
          # exposure level set to 0,joint mediator distribution set to be conditional on the exposure 0
          X1btransit0_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[1] })
          # exposure level set to 1 for outcomes,joint mediator distribution conditional on the exposure 0
          X1ctransit0_cc <- within(data_transit_out_cc,{ nSES_zscore <- nSESQuants[1] })
          
          # query regression variance parameter (complete case)
          regVar_cc <- summary(mod_transit_cc)$sigma^2
          
          y1btransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1btransit0_cc,regVar_cc,nSims,0.0,70.0)
          y1ctransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1ctransit0_cc,regVar_cc,nSims,0.0,70.0)
          y1atransit_cc <- sim_truncated_normal_vec(mod_transit_cc,X1atransit1_cc,regVar_cc,nSims,0.0,70.0)
          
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
            mutate(Transit_Score = as.vector(y1btransit_cc[transitData$geoOutRecIDs,]))
          
          X1cOut1_cc <- X1cOut1_cc %>%
            mutate(Transit_Score = as.vector(y1ctransit_cc[transitData$geoOutRecIDs,]))
          
          X1aOut1_cc <- X1aOut1_cc %>%
            mutate(Transit_Score = as.vector(y1atransit_cc[transitData$geoOutRecIDs,]))
          
          # predictions for complete case analysis
          y1bOutmu_cc <- predict(mod_out_cc,newdata = X1bOut0_cc,type = "response") * transitData$outcomeScaleFactor
          y1cOutmu_cc <- predict(mod_out_cc,newdata = X1cOut1_cc,type = "response") * transitData$outcomeScaleFactor
          y1aOutmu_cc <- predict(mod_out_cc,newdata = X1aOut1_cc,type = "response") * transitData$outcomeScaleFactor
          
          ## full data analysis (weighted)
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
            mutate(Transit_Score = as.vector(y1btransit[transitData$geoOutRecIDs_impute,]))
          
          X1cOut1 <- X1cOut1 %>%
            mutate(Transit_Score = as.vector(y1ctransit[transitData$geoOutRecIDs_impute,]))
          
          X1aOut1 <- X1aOut1 %>%
            mutate(Transit_Score = as.vector(y1atransit[transitData$geoOutRecIDs_impute,]))
          
          # predictions for full data analysis
          y1bOutmu <- predict(mod_out,newdata = X1bOut0,type = "response") * transitData$outcomeScaleFactor
          y1cOutmu <- predict(mod_out,newdata = X1cOut1,type = "response") * transitData$outcomeScaleFactor
          y1aOutmu <- predict(mod_out,newdata = X1aOut1,type = "response") * transitData$outcomeScaleFactor
          
          # store bootstrap mean effects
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
    
    # calculate within-imputation variance
    # full data analysis
    within_imp_var_out[i] <- var(bs_effects_results_out[i,])
    within_imp_var_outDE[i] <- var(bs_effects_results_outDE[i,])
    within_imp_var_outIDE[i] <- var(bs_effects_results_outIDE[i,])
    
    # complete case analysis
    within_imp_var_out_cc[i] <- var(bs_effects_results_out_cc[i,])
    within_imp_var_outDE_cc[i] <- var(bs_effects_results_outDE_cc[i,])
    within_imp_var_outIDE_cc[i] <- var(bs_effects_results_outIDE_cc[i,])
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
    pooledModResults_cc = pooledModResults_cc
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
nSims <- 200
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
    results_file_string <- paste0("./rdsObjects/proxy_transitWeighted_",outcome,"_NIHSS_LTE5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_transitWeighted_",outcome,"_NIHSS_LTE5.rds")
  }
} else if (boolNIHSS == "greater than 5") {
  if (proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_transitWeighted_",outcome,"_NIHSS_GT5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_transitWeighted_",outcome,"_NIHSS_GT5.rds")
  }
} else if (boolNIHSS == "total") {
  if(proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_transitWeighted_",outcome,"_NIHSS_total.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_transitWeighted_",outcome,"_NIHSS_total.rds")
  }
}

# calculate mediating effects
results_weighted_transit <- mediation_transit(outcomeString = outcome,nSims = nSims,numBS = numBS,
                                              boolNIHSS = boolNIHSS,proxyBool = proxyBool)

# store mediating effects
saveRDS(results_weighted_transit,results_file_string)













