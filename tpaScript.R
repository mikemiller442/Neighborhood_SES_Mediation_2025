









### Load libraries
library(haven)
library(dplyr)
library(mice)
library(miceadds)
library(lme4)
library(betareg)

### set RNG seed
set.seed(80924)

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

prepareTPA <- function(imputedSub,outcomeString,boolNIHSS,includeProxies) {
  
  # include or exclude proxies
  if (!includeProxies) {
    imputedSub <- imputedSub[imputedSub$ProxyBL == 0,]
  }
  
  # recast variables to be numeric types
  imputedSub$SCR_GNDR_bin <- as.numeric(as.character(imputedSub$SCR_GNDR_bin))
  imputedSub$insured <- as.numeric(as.character(imputedSub$insured))
  imputedSub$hyperacuteTreat <- as.numeric(as.character(imputedSub$hyperacuteTreat))
  imputedSub$Tract_GeoID <- as.numeric(imputedSub$Tract_GeoID)
  
  # Convert factor variables to numeric for mathematical operations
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
  
  ### calculate outcome model conditional on exposures and mediators
  # allows for exposure-mediator interactions
  # TPA is a level one variable,so process mediator and outcome data simultaneously
  # analytic sample
  analysis_sub_vars <- c("completedBaseline","survivalOutcome","presentOutcome",
                         "Tract_GeoID",outcomeString,"nSES_zscore","hyperacuteTreat",
                         "SCR_AGE","SCR_GNDR_bin","marital_bin","BI_DXDPRES","combid_scr",
                         "race_bin1","race_bin2",
                         "MRS_CAT2","MRS_CAT3","EDU_CAT2","EDU_CAT3","IQB_CAT2","IQB_CAT3",
                         "insured","log_MR_NIHSSSCR_p1","ProxyBL")
  analysis_obsImputedSub <- obsImputedSub[,analysis_sub_vars]
  analysis_imputedSub <- imputedSub[,analysis_sub_vars]
  
  # calculate group level and group mean centered variables
  analysis_obsImputedSub <- processGroupData(analysis_obsImputedSub)
  analysis_imputedSub <- processGroupData(analysis_imputedSub)
  
  # select TPA outcome
  Ytpa_full <- as.numeric(imputedSub$hyperacuteTreat)
  Ytpa_reduced <- as.numeric(obsImputedSub$hyperacuteTreat)
  
  # create data frame for TPA logistic regression model
  tpa_vars <- c("nSES_zscore",
                "age_gmc","gender_bin_gmc","marital_bin_gmc",
                "BI_DXDPRES_gmc","combid_scr_gmc",
                "race_bin1_gmc","EDU_CAT2_gmc","EDU_CAT3_gmc",
                "insured_gmc","MRS_CAT2_gmc","MRS_CAT3_gmc",
                "IQB_CAT2_gmc","IQB_CAT3_gmc",
                "log_MR_NIHSSSCR_p1_gmc","ProxyBL_gmc")
  data_tpa <- analysis_obsImputedSub[,tpa_vars]
  data_tpa_impute <- analysis_imputedSub[,tpa_vars]
  
  data_tpa <- as.data.frame(data_tpa)
  data_tpa_impute <- as.data.frame(data_tpa_impute)
  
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
  
  # create data frame for gamma PHQ-8 regression model
  data_outcome_vars <- c("completedBaseline","survivalOutcome","presentOutcome",
                         "nSES_zscore","hyperacuteTreat",
                         "age_gmc","gender_bin_gmc","marital_bin_gmc",
                         "BI_DXDPRES_gmc","combid_scr_gmc",
                         "race_bin1_gmc","EDU_CAT2_gmc","EDU_CAT3_gmc",
                         "insured_gmc","MRS_CAT2_gmc","MRS_CAT3_gmc",
                         "IQB_CAT2_gmc","IQB_CAT3_gmc",
                         "log_MR_NIHSSSCR_p1_gmc","ProxyBL_gmc")
  data_outcome <- analysis_obsImputedSub[,data_outcome_vars]
  data_outcome_impute <- analysis_imputedSub[,data_outcome_vars]
  
  data_outcome <- as.data.frame(data_outcome)
  data_outcome_impute <- as.data.frame(data_outcome_impute)
  
  #########
  ### calculate weights for missing data
  #########
  if (includeProxies) {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES)
    baseline_missing_mod_formula <- completedBaseline ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+ProxyBL_gmc+combid_scr_gmc
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- survivalOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      insured_gmc+ProxyBL_gmc+combid_scr_gmc
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- presentOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      insured_gmc+ProxyBL_gmc+BI_DXDPRES_gmc+combid_scr_gmc
  } else {
    # tier 1: baseline completion (no marital_bin, MRS_CAT, or BI_DXDPRES)
    baseline_missing_mod_formula <- completedBaseline ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      insured_gmc+combid_scr_gmc
    # tier 2: survival to outcome (add marital_bin and MRS_CAT)
    out_survival_missing_mod_formula <- survivalOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      insured_gmc+combid_scr_gmc
    # tier 3: present outcome (add BI_DXDPRES to tier 2 variables)
    out_missing_mod_formula <- presentOutcome ~ 1+
      nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
      age_gmc+gender_bin_gmc+race_bin1_gmc+
      EDU_CAT2_gmc+EDU_CAT3_gmc+IQB_CAT2_gmc+IQB_CAT3_gmc+
      marital_bin_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
      insured_gmc+BI_DXDPRES_gmc+combid_scr_gmc
  }
  
  # completed baseline
  baseline_missing_mod <- glm(baseline_missing_mod_formula,
                              family = "binomial",data = data_outcome_impute)
  
  # survival to outcome
  out_survival_missing_mod <- glm(out_survival_missing_mod_formula,family = "binomial",
                                  data = data_outcome_impute[data_outcome_impute$completedBaseline == 1,])
  
  # completed outcomes
  out_missing_mod <- glm(out_missing_mod_formula,family = "binomial",
                         data = data_outcome_impute[data_outcome_impute$completedBaseline == 1
                                                    & data_outcome_impute$survivalOutcome == 1,])
  
  ### calculate IPW weights
  baseline_missing_weightIPW <- 1.0 / predict(baseline_missing_mod,newdata = data_outcome,type = "response")
  baseline_missing_max_weight <- quantile(baseline_missing_weightIPW,0.95)
  baseline_missing_weightIPW <- ifelse(baseline_missing_weightIPW > baseline_missing_max_weight,
                                       baseline_missing_max_weight,baseline_missing_weightIPW)
  
  out_survival_missing_weightIPW <- 1.0 / predict(out_survival_missing_mod,newdata = data_outcome,type = "response")
  out_survival_missing_max_weight <- quantile(out_survival_missing_weightIPW,0.95)
  out_survival_missing_weightIPW <- ifelse(out_survival_missing_weightIPW > out_survival_missing_max_weight,
                                           out_survival_missing_max_weight,out_survival_missing_weightIPW)
  
  out_missing_weightIPW <- 1.0 / predict(out_missing_mod,newdata = data_outcome,type = "response")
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
              YOut = YOut,
              Ytpa_full = Ytpa_full,
              Ytpa_reduced = Ytpa_reduced,
              weightIPW = weightIPW,
              outcomeScaleFactor = outcomeScaleFactor))
}

##########
### Conduct mediation analyses using MLE techniques
##########

# define function to calculate effect and interval estimates for mediation analysis
mediation_tpa <- function(outcomeString,numBS,boolNIHSS,proxyBool) {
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
  if(proxyBool){
    out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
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
  }else{
    out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
      log_MR_NIHSSSCR_p1_gmc*hyperacuteTreat+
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
      bs_out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
        hyperacuteTreat*log_MR_NIHSSSCR_p1_gmc+
        age_gmc+gender_bin_gmc+combid_scr_gmc+
        race_bin1_gmc+MRS_CAT2_gmc+MRS_CAT3_gmc+
        IQB_CAT2_gmc+IQB_CAT3_gmc+
        ProxyBL_gmc
    }else{
      bs_out_model_formula <- outcome ~ nSES_zscore*(hyperacuteTreat+log_MR_NIHSSSCR_p1_gmc)+
        hyperacuteTreat*log_MR_NIHSSSCR_p1_gmc+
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
    # calculate data frames for the ith imputation
    imputedData <- complete(imputedDataMice,i)
    
    ### calculate indicator variables for the nested tiers of the missing data structure
    if (outcomeString == "OUT3_PHQ8") {
      imputedData$presentOutcome <- ifelse(imputedData[,"phq8_observed"] == 1,1,0)
    } else if (outcomeString == "OUT3_SSQOLSCR") {
      imputedData$presentOutcome <- ifelse(imputedData[,"ssqol_observed"] == 1,1,0)
    } else if (outcomeString == "OUT3_ADL_IADL") {
      imputedData$presentOutcome <- ifelse(imputedData[,"adl_observed"] == 1,1,0)
    } else {
      stop("Invalid value for outcomeString")
    }
    
    # calculate data frames for the ith imputation
    tpaData <- prepareTPA(imputedData,outcomeString,boolNIHSS,proxyBool)
    data_outcome_impute_out <- tpaData$data_outcome_impute
    data_outcome_out <- tpaData$data_outcome
    data_outcome_out$outcome <- as.numeric(tpaData$YOut)
    
    # fit outcome models for both analyses
    if (outcomeString == "OUT3_PHQ8") {
      # complete case model (unweighted)
      mod_out_cc <- glm(out_model_formula,
                        data = data_outcome_out,
                        family = Gamma(link = "log"))
      
      # weighted model (full data analysis)
      mod_out <- glm(out_model_formula,
                     weights = tpaData$weightIPW,
                     data = data_outcome_out,
                     family = Gamma(link = "log"))
      
    } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
      # complete case model (unweighted)
      mod_out_cc <- betareg(out_model_formula,
                            data = data_outcome_out)
      
      # weighted model (full data analysis)
      mod_out <- betareg(out_model_formula,
                         weights = tpaData$weightIPW/mean(tpaData$weightIPW),
                         data = data_outcome_out)
    } else {
      stop("Invalid value for outcome")
    }
    
    ### store outcome regression model
    listOutcomeModCC[[i]] <- mod_out_cc
    listOutcomeMod[[i]] <- mod_out
    
    ### fit mediator models for both analyses
    data_tpa_impute_out <- tpaData$data_tpa_impute
    data_tpa_out <- tpaData$data_tpa
    data_tpa_impute_out$hyperacuteTreat <- tpaData$Ytpa_full
    data_tpa_out$hyperacuteTreat <- tpaData$Ytpa_reduced
    
    # complete case mediator model (unweighted)
    mod_tpa_cc <- glm(tpa_model_formula,
                      data = data_tpa_out,family = "binomial")
    
    # weighted mediator model (full data analysis)
    mod_tpa <- glm(tpa_model_formula,
                   weights = tpaData$weightIPW,
                   data = data_tpa_out,family = "binomial")
    
    # Store TPA models for pooling
    listTPAModCC[[i]] <- mod_tpa_cc
    listTPAMod[[i]] <- mod_tpa
    
    ### calculate mediating effects analytically for both analyses
    ## complete case analysis
    # initialize potential outcomes for complete case
    potential_out_cc <- list(y_0 = matrix(NA,nrow = nrow(data_outcome_out),ncol = 2),
                             y_1 = matrix(NA,nrow = nrow(data_outcome_out),ncol = 2))
    
    # calculate estimated probabilities for complete case
    tpa_fitted_0_cc <- predict(mod_tpa_cc,
                               newdata = within(data_tpa_out,nSES_zscore <- nSESQuants[1]),
                               type = "response")
    tpa_fitted_1_cc <- predict(mod_tpa_cc,
                               newdata = within(data_tpa_out,nSES_zscore <- nSESQuants[2]),
                               type = "response")
    
    tpa_probs_0_cc <- cbind(1.0 - tpa_fitted_0_cc,tpa_fitted_0_cc)
    tpa_probs_1_cc <- cbind(1.0 - tpa_fitted_1_cc,tpa_fitted_1_cc)
    
    # iterate over the possible mediator values for complete case
    for (k in 0:1) {
      pred_out_0_cc <- predict(mod_out_cc,
                               newdata = within(data_outcome_out,{
                                 nSES_zscore <- nSESQuants[1]
                                 hyperacuteTreat <- k
                               }),type = "response")
      pred_out_1_cc <- predict(mod_out_cc,
                               newdata = within(data_outcome_out,{
                                 nSES_zscore <- nSESQuants[2]
                                 hyperacuteTreat <- k
                               }),type = "response")
      
      # store potential outcomes for complete case
      potential_out_cc$y_0[,k+1] <- pred_out_0_cc*tpaData$outcomeScaleFactor
      potential_out_cc$y_1[,k+1] <- pred_out_1_cc*tpaData$outcomeScaleFactor
    }
    
    # calculate effects for complete case
    effects_out_cc <- data.frame(DE = rowSums(tpa_probs_0_cc*(potential_out_cc$y_1-potential_out_cc$y_0)),
                                 IDE = rowSums((tpa_probs_1_cc-tpa_probs_0_cc)*potential_out_cc$y_1),
                                 TE = rowSums(tpa_probs_1_cc*potential_out_cc$y_1-tpa_probs_0_cc*potential_out_cc$y_0))
    
    ## full data analysis (weighted)
    # initialize potential outcomes for full data
    potential_out <- list(y_0 = matrix(NA,nrow = nrow(data_outcome_impute_out),ncol = 2),
                          y_1 = matrix(NA,nrow = nrow(data_outcome_impute_out),ncol = 2))
    
    # calculate estimated probabilities for full data
    tpa_fitted_0 <- predict(mod_tpa,
                            newdata = within(data_tpa_impute_out,nSES_zscore <- nSESQuants[1]),
                            type = "response")
    tpa_fitted_1 <- predict(mod_tpa,
                            newdata = within(data_tpa_impute_out,nSES_zscore <- nSESQuants[2]),
                            type = "response")
    
    tpa_probs_0 <- cbind(1.0 - tpa_fitted_0,tpa_fitted_0)
    tpa_probs_1 <- cbind(1.0 - tpa_fitted_1,tpa_fitted_1)
    
    # iterate over the possible mediator values for full data
    for (k in 0:1) {
      pred_out_0 <- predict(mod_out,
                            newdata = within(data_outcome_impute_out,{
                              nSES_zscore <- nSESQuants[1]
                              hyperacuteTreat <- k
                            }),type = "response")
      pred_out_1 <- predict(mod_out,
                            newdata = within(data_outcome_impute_out,{
                              nSES_zscore <- nSESQuants[2]
                              hyperacuteTreat <- k
                            }),type = "response")
      
      # store potential outcomes for full data
      potential_out$y_0[,k+1] <- pred_out_0*tpaData$outcomeScaleFactor
      potential_out$y_1[,k+1] <- pred_out_1*tpaData$outcomeScaleFactor
    }
    
    # calculate effects for full data
    effects_out <- data.frame(DE = rowSums(tpa_probs_0*(potential_out$y_1-potential_out$y_0)),
                              IDE = rowSums((tpa_probs_1-tpa_probs_0)*potential_out$y_1),
                              TE = rowSums(tpa_probs_1*potential_out$y_1-tpa_probs_0*potential_out$y_0))
    
    ### calculate within imputation results averaging over simulated values
    # complete case analysis results
    meany1Out_all_cc[i] <- mean(effects_out_cc$TE)
    meany1OutDE_all_cc[i] <- mean(effects_out_cc$DE)
    meany1OutIDE_all_cc[i] <- mean(effects_out_cc$IDE)
    
    # full data analysis results
    meany1Out_all[i] <- mean(effects_out$TE)
    meany1OutDE_all[i] <- mean(effects_out$DE)
    meany1OutIDE_all[i] <- mean(effects_out$IDE)
    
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
          
          ### prepare the bootstrapped data for analysis
          tpaData <- prepareTPA(bootstrap_data,outcomeString,boolNIHSS,proxyBool)
          data_outcome_impute_out <- tpaData$data_outcome_impute
          data_outcome_out <- tpaData$data_outcome
          data_outcome_out$outcome <- as.numeric(tpaData$YOut)
          
          # fit outcome models for both analyses
          if (outcomeString == "OUT3_PHQ8") {
            # complete case model (unweighted)
            mod_out_cc <- glm(bs_out_model_formula,
                              data = data_outcome_out,
                              family = Gamma(link = "log"))
            
            # weighted model (full data analysis)
            mod_out <- glm(bs_out_model_formula,
                           weights = tpaData$weightIPW,
                           data = data_outcome_out,
                           family = Gamma(link = "log"))
            
          } else if (outcomeString %in% c("OUT3_SSQOLSCR","OUT3_ADL_IADL")) {
            # complete case model (unweighted)
            mod_out_cc <- betareg(bs_out_model_formula,
                                  data = data_outcome_out)
            
            # weighted model (full data analysis)
            mod_out <- betareg(bs_out_model_formula,
                               weights = tpaData$weightIPW/mean(tpaData$weightIPW),
                               data = data_outcome_out)
          }
          
          ### fit mediator models for both analyses
          data_tpa_impute_out <- tpaData$data_tpa_impute
          data_tpa_out <- tpaData$data_tpa
          data_tpa_impute_out$hyperacuteTreat <- tpaData$Ytpa_full
          data_tpa_out$hyperacuteTreat <- tpaData$Ytpa_reduced
          
          # complete case mediator model (unweighted)
          mod_tpa_cc <- glm(tpa_model_formula,
                            data = data_tpa_out,family = "binomial")
          
          # weighted mediator model (full data analysis)
          mod_tpa <- glm(tpa_model_formula,
                         weights = tpaData$weightIPW,
                         data = data_tpa_out,family = "binomial")
          
          ### calculate mediating effects analytically for both analyses
          # initialize potential outcomes for complete case
          potential_out_cc <- list(y_0 = matrix(NA,nrow = nrow(data_outcome_out),ncol = 2),
                                   y_1 = matrix(NA,nrow = nrow(data_outcome_out),ncol = 2))
          
          # calculate estimated probabilities for complete case
          tpa_fitted_0_cc <- predict(mod_tpa_cc,
                                     newdata = within(data_tpa_out,nSES_zscore <- nSESQuants[1]),
                                     type = "response")
          tpa_fitted_1_cc <- predict(mod_tpa_cc,
                                     newdata = within(data_tpa_out,nSES_zscore <- nSESQuants[2]),
                                     type = "response")
          
          tpa_probs_0_cc <- cbind(1.0 - tpa_fitted_0_cc,tpa_fitted_0_cc)
          tpa_probs_1_cc <- cbind(1.0 - tpa_fitted_1_cc,tpa_fitted_1_cc)
          
          # iterate over the possible mediator values for complete case
          for (k in 0:1) {
            pred_out_0_cc <- predict(mod_out_cc,
                                     newdata = within(data_outcome_out,{
                                       nSES_zscore <- nSESQuants[1]
                                       hyperacuteTreat <- k
                                     }),type = "response")
            pred_out_1_cc <- predict(mod_out_cc,
                                     newdata = within(data_outcome_out,{
                                       nSES_zscore <- nSESQuants[2]
                                       hyperacuteTreat <- k
                                     }),type = "response")
            
            # store potential outcomes for complete case
            potential_out_cc$y_0[,k+1] <- pred_out_0_cc*tpaData$outcomeScaleFactor
            potential_out_cc$y_1[,k+1] <- pred_out_1_cc*tpaData$outcomeScaleFactor
          }
          
          # calculate effects for complete case
          effects_out_cc <- data.frame(DE = rowSums(tpa_probs_0_cc*(potential_out_cc$y_1-potential_out_cc$y_0)),
                                       IDE = rowSums((tpa_probs_1_cc-tpa_probs_0_cc)*potential_out_cc$y_1),
                                       TE = rowSums(tpa_probs_1_cc*potential_out_cc$y_1-tpa_probs_0_cc*potential_out_cc$y_0))
          
          ## full data analysis (weighted)
          # initialize potential outcomes for full data
          potential_out <- list(y_0 = matrix(NA,nrow = nrow(data_outcome_impute_out),ncol = 2),
                                y_1 = matrix(NA,nrow = nrow(data_outcome_impute_out),ncol = 2))
          
          # calculate estimated probabilities for full data
          tpa_fitted_0 <- predict(mod_tpa,
                                  newdata = within(data_tpa_impute_out,nSES_zscore <- nSESQuants[1]),
                                  type = "response")
          tpa_fitted_1 <- predict(mod_tpa,
                                  newdata = within(data_tpa_impute_out,nSES_zscore <- nSESQuants[2]),
                                  type = "response")
          
          tpa_probs_0 <- cbind(1.0 - tpa_fitted_0,tpa_fitted_0)
          tpa_probs_1 <- cbind(1.0 - tpa_fitted_1,tpa_fitted_1)
          
          # iterate over the possible mediator values for full data
          for (k in 0:1) {
            pred_out_0 <- predict(mod_out,
                                  newdata = within(data_outcome_impute_out,{
                                    nSES_zscore <- nSESQuants[1]
                                    hyperacuteTreat <- k
                                  }),type = "response")
            pred_out_1 <- predict(mod_out,
                                  newdata = within(data_outcome_impute_out,{
                                    nSES_zscore <- nSESQuants[2]
                                    hyperacuteTreat <- k
                                  }),type = "response")
            
            # store potential outcomes for full data
            potential_out$y_0[,k+1] <- pred_out_0*tpaData$outcomeScaleFactor
            potential_out$y_1[,k+1] <- pred_out_1*tpaData$outcomeScaleFactor
          }
          
          # calculate effects for full data
          effects_out <- data.frame(DE = rowSums(tpa_probs_0*(potential_out$y_1-potential_out$y_0)),
                                    IDE = rowSums((tpa_probs_1-tpa_probs_0)*potential_out$y_1),
                                    TE = rowSums(tpa_probs_1*potential_out$y_1-tpa_probs_0*potential_out$y_0))
          
          ### calculate within imputation results averaging over simulated values
          # complete case analysis results
          bs_effects_results_out_cc[i,b] <- mean(effects_out_cc$TE)
          bs_effects_results_outDE_cc[i,b] <- mean(effects_out_cc$DE)
          bs_effects_results_outIDE_cc[i,b] <- mean(effects_out_cc$IDE)
          
          # full data analysis results
          bs_effects_results_out[i,b] <- mean(effects_out$TE)
          bs_effects_results_outDE[i,b] <- mean(effects_out$DE)
          bs_effects_results_outIDE[i,b] <- mean(effects_out$IDE)
          
          ### add success flag to break out of loop
          success <- TRUE

        },error = function(e) {
          if (grepl("glm.fit: algorithm did not converge",e$message)) {
            stop("Model fitting error: 'glm.fit: algorithm did not converge'. The model did not converge.")
          } else if (grepl("inner loop 1; cannot correct step size",e$message)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("NA/NaN/Inf in 'x'",e$message)) {
            message("Encountered error: '",e$message,"'. Retrying... (Attempt: ",retry_count,")")
          } else if (grepl("NA/NaN/Inf in 'y'",e$message)) {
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
    
    # calculate within imputation variance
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
  ### full data analysis (Weighted)
  # calculate point estimates
  mean_meany1Out <- mean(meany1Out_all)
  mean_meany1OutDE <- mean(meany1OutDE_all)
  mean_meany1OutIDE <- mean(meany1OutIDE_all)
  
  # calculate interval estimates using Rubin's rules (full data)
  var_out <- mean(within_imp_var_out)+(1.0+1.0/N_IMPUTATIONS)*var(meany1Out_all)
  var_outDE <- mean(within_imp_var_outDE)+(1.0+1.0/N_IMPUTATIONS)*var(meany1OutDE_all)
  var_outIDE <- mean(within_imp_var_outIDE)+(1.0+1.0/N_IMPUTATIONS)*var(meany1OutIDE_all)
  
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
  # calculate point estimates
  mean_meany1Out_cc <- mean(meany1Out_all_cc)
  mean_meany1OutDE_cc <- mean(meany1OutDE_all_cc)
  mean_meany1OutIDE_cc <- mean(meany1OutIDE_all_cc)
  
  # calculate interval estimates using Rubin's rules (complete case)
  var_out_cc <- mean(within_imp_var_out_cc)+(1.0+1.0/N_IMPUTATIONS)*var(meany1Out_all_cc)
  var_outDE_cc <- mean(within_imp_var_outDE_cc)+(1.0+1.0/N_IMPUTATIONS)*var(meany1OutDE_all_cc)
  var_outIDE_cc <- mean(within_imp_var_outIDE_cc)+(1.0+1.0/N_IMPUTATIONS)*var(meany1OutIDE_all_cc)
  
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
arg2 <- 50
arg3 <- "total"
arg4 <- "no proxy"

# set hyperparameters
N_IMPUTATIONS <- 20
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
    results_file_string <- paste0("./rdsObjects/proxy_tpaWeighted_",outcome,"_NIHSS_LTE5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_tpaWeighted_",outcome,"_NIHSS_LTE5.rds")
  }
} else if (boolNIHSS == "greater than 5") {
  if (proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_tpaWeighted_",outcome,"_NIHSS_GT5.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_tpaWeighted_",outcome,"_NIHSS_GT5.rds")
  }
} else if (boolNIHSS == "total") {
  if(proxyBool) {
    results_file_string <- paste0("./rdsObjects/proxy_tpaWeighted_",outcome,"_NIHSS_total.rds")
  } else {
    results_file_string <- paste0("./rdsObjects/no_proxy_tpaWeighted_",outcome,"_NIHSS_total.rds")
  }
}

# calculate mediating effects
results_weighted_tpa <- mediation_tpa(outcomeString = outcome,numBS = numBS,
                                      boolNIHSS = boolNIHSS,proxyBool = proxyBool)

# store mediating effects
saveRDS(results_weighted_tpa,results_file_string)













