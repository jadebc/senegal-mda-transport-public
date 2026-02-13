
##############################################
##############################################
# Documentation: get_bootstrap_SEs
# Usage: get_bootstrap_SEs(s1_data_A1, s1_data_A0, s0_data, Xs, Y, nboot, label, transport_fun)
# Description: Performs bootstrap resampling to estimate standard errors for transportability analysis.
# Creates bootstrap samples from three data subsets (S1 treated, S1 control, S0) and applies a
# transport function to each bootstrap iteration to generate sampling distribution estimates.

# Args/Options:
# s1_data_A1: data frame containing treated group data from study S1 (must have 'id' column)
# s1_data_A0: data frame containing control group data from study S1 (must have 'id' column)
# s0_data: data frame containing data from study S0 (must have 'id' column)
# Xs: vector of covariate names to be used in the transport function
# Y: string specifying the outcome variable name
# nboot: integer specifying the number of bootstrap iterations
# label: string label for identification purposes in the transport function
# transport_fun: function that performs the transportability analysis on the data subsets

# Returns: data frame containing bootstrap results with estimates from each successful iteration
# and a 'boot_rep' column indicating the bootstrap repetition number
# Output: error messages to console if bootstrap iterations fail

# stratified bootstrap to obtain SEs   -----------------
get_bootstrap_SEs <- function(s1_data_A1, s1_data_A0, s0_data, Xs, Y, nboot, label, transport_fun){
  N_S1A1 = nrow(s1_data_A1)
  N_S1A0 = nrow(s1_data_A0)
  N_S0 = nrow(s0_data)

  s1A1_bs_sample = matrix(sample(s1_data_A1$id, size = N_S1A1*nboot, replace = T), ncol = nboot, nrow = N_S1A1)
  s1A0_bs_sample = matrix(sample(s1_data_A0$id, size = N_S1A0*nboot, replace = T), ncol = nboot, nrow = N_S1A0)
  s0_bs_sample = matrix(sample(s0_data$id, size = N_S0*nboot, replace = T), ncol = nboot, nrow = N_S0)

  registerDoParallel(detectCores()-2)
  boot_res = foreach(booti = 1:nboot, .combine = rbind, .options.RNG= 28405) %dorng% {
    tryCatch({
      s1A1_data_boot = left_join(data.frame(id = s1A1_bs_sample[, booti],  stringsAsFactors = F), s1_data_A1, by = "id")
      s1A0_data_boot = left_join(data.frame(id = s1A0_bs_sample[, booti],  stringsAsFactors = F), s1_data_A0, by = "id")
      s0_data_boot = left_join(data.frame(id = s0_bs_sample[, booti],  stringsAsFactors = F), s0_data, by = "id")

      estimate = transport_fun(s1_data_A1 = s1A1_data_boot,
                               s1_data_A0 = s1A0_data_boot,
                               s0_data = s0_data_boot,
                               label = label,
                               Y = Y,
                               Xs = Xs)

      estimate = estimate %>%
        as.data.frame() %>%
        mutate(boot_rep = booti)

      return(estimate)
    }, error = function(e) {
      message(sprintf("Error in bootstrap iteration %d for label '%s': %s", booti, label, e$message))
      return(NULL)
    })
  }

  # Remove NULL results (if any) and return the non-NULL results
  boot_res <- boot_res[!sapply(boot_res, is.null)]
  return(boot_res)
}


##############################################
##############################################
# Documentation: probability_in_trial
# Usage: probability_in_trial(s1_data_A1, s1_data_A0, s0_data, Xs_pos)
# Description: check for positivity violations using probability of trial enrollment

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Xs_pos: vector of covariates to include in positivity check

# Returns: vector with quantiles of the propensity score
# Output: none

probability_in_trial <- function(s1_data_A1, s1_data_A0, s0_data, Xs_pos){
  all_data <- bind_rows(s1_data_A1, s1_data_A0, s0_data)

  S_formula = paste0("S ~  ", paste0(Xs_pos, collapse = "+")) %>% as.formula()

  S_mod <- glm(S_formula,
               data = all_data %>% droplevels(),
               family = "binomial")

  Spred_quantiles <- quantile(predict(S_mod, type="response"), probs=c(0,0.5,1))

  return(Spred_quantiles)
}

##############################################
##############################################
# Documentation: check_covariate_overlap
# Usage: check_covariate_overlap(s1_data_A1, s1_data_A0, s0_data, Xs)
# Description:  check for overlap in covariates between trial area and non trial areas
#               return a data frame with rows for each covariate and an indicator
#               for whether the range for S1 includes S0

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Xs: vector of covariates

# Returns: vector of covariates for which there is sufficient overlap
# Output: none

check_covariate_overlap <- function(s1_data_A1, s1_data_A0, s0_data, Xs){

  # combine trial and non-trial data
  all_data <- bind_rows(s1_data_A1, s1_data_A0, s0_data)
  all_data <- as.data.frame(all_data)

  # first, check for missingness
  # create data frame with missingness for each covariate within S=1 and S=0
  check_missing <- function(x){
    N_S1 = nrow(all_data[all_data$S==1,])
    N_S0 = nrow(all_data[all_data$S==0,])
    n_S1 = length(na.omit(all_data[all_data$S==1, x]))
    n_S0 = length(na.omit(all_data[all_data$S==0, x]))

    return(data.frame(
      S = c(1,0),
      variable = x,
      percent_nonmissing = c(n_S1/N_S1, n_S0/N_S0)
    ) %>% pivot_wider(names_from = S, values_from = percent_nonmissing) %>%
      rename(S1_percent_nonmissing = `1`,
             S0_percent_nonmissing = `0`)
    )
  }

  # subset to covariates with missingness < 20%
  nonmissing_covariates <- lapply(as.list(Xs), check_missing) %>% bind_rows() %>%
    filter(S1_percent_nonmissing >= 0.8 & S0_percent_nonmissing >= 0.75) %>%
    pull(variable) %>% unique()

  Xs_nonmissing <- nonmissing_covariates

  # calculate min, mean, max of each covariate for each study
  if(length(Xs_nonmissing)>0){
    summarise_study <- function(variable){
      suppressWarnings(all_data %>% group_by(S) %>%
                         summarise(mean = mean(!!sym(variable),na.rm=T),
                                   min = min(!!sym(variable),na.rm=T),
                                   max = max(!!sym(variable),na.rm=T))  %>%
                         mutate(min = ifelse(is.na(min), NA, min),
                                max = ifelse(is.na(max), NA, max)) %>%
                         mutate(min = ifelse(is.infinite(min), NA, min),
                                max = ifelse(is.infinite(max), NA, max)) %>%
                         mutate(variable = variable)) %>%
        dplyr::select(-mean)
    }

    # apply summarise_study to each covariate in Xs
    result <- lapply(as.list(Xs), function(x) summarise_study(variable = x)) %>% bind_rows() %>%
      pivot_wider(names_from = S, values_from = c(min, max)) %>%
      dplyr::select(variable, min_0, max_0, min_1, max_1)

    # for each variable, create indicator for whether the range for S1 includes S0
    # return a 1 if there is overlap with S0 with the S1 range for that covariate, 0 otherwise
    check_overlap_row <- function(row){
      row <- as.data.frame(row)
      overlap <- ifelse((row[["max_0"]] < row[["min_1"]]) |
                          (row[["max_1"]] < row[["min_0"]]), 0, 1)

      if(overlap==1 & !is.na(overlap)){
        return(as.data.frame(row[["variable"]]))
      }else{
        return(NULL)
      }
    }

    final_result_list <- list()
    for(i in 1:nrow(result)){
      final_result_list[[i]] <- check_overlap_row(result[i,])
    }

    final_result <- pull(bind_rows(final_result_list))

    return(final_result)

  }
}

##############################################
##############################################
# Documentation: combine_data
# Usage: combine_data(s1_data_A1, s1_data_A0, s0_data, Y)
# Description: Combined 3 groups of data

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Y: the outcome variable ("ea_local_cases_post_8wks")

# Returns: a list of 4 data frames with treatment arm indicator
#          s1_data_A1_A, s1_data_A0_A, s0_data_A are the updated input data frames with an
#          extra column of A to indicate intervention
#          data_w is a combined-by-row data frame for all three data frames with
#          common columns kept
# Output: none

combine_data <- function(s1_data_A1, s1_data_A0, s0_data, Y){
  s0_data[["Y"]] = 0
  s0_data$A = 0
  s1_data_A1$A = 1
  s1_data_A0$A = 0

  s1_data <- rbind(s1_data_A1, s1_data_A0)
  s1_data[["Y"]] = s1_data[[Y]]
  common_cols <- intersect(colnames(s1_data), colnames(s0_data))
  data <- rbind(s1_data[, common_cols], s0_data[, common_cols])

  list_data <- list(s1_data_A1_A = s1_data_A1,
                    s1_data_A0_A = s1_data_A0,
                    s1_data_A = s1_data,
                    s0_data_A = s0_data,
                    data_A = data)

  return(list_data)
}





##############################################
##############################################
# Documentation: generate_weights
# Usage: generate_weights(s1_data_A1, s1_data_A0, s0_data, covariates, Y)
# Description: weight generator for IOW and DR models

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# covariates: covariates to adjust for in transportability models, as a character vector
# Y: the outcome variable ("ea_local_cases_post_8wks")

# Returns: a list of 4 data frames with weights and glm models for S and A
#          s1_data_A1_w, s1_data_A0_w, s0_data_w are the updated input data frames with
#          extra columns of weights and A to indicate intervention
#          data_w is a combined-by-row data frame for all three input data frames
#          Smod and Amod are glm models for weight calculation
#          (will be used for M-estimation)
# Output: none

generate_weights<- function(s1_data_A1, s1_data_A0, s0_data, Xs, Y){

  # combine trial data from both arms
  s1_data <- bind_rows(s1_data_A1, s1_data_A0)

  # preprocess trial and non-trial datasets
  data_list_A = combine_data(s1_data_A1, s1_data_A0, s0_data, Y)

  s1_data_A1 = data_list_A[[1]]
  s1_data_A0 = data_list_A[[2]]
  s1_data = data_list_A[[3]]
  s0_data = data_list_A[[4]]
  combined_data = data_list_A[[5]]

  # for groups of highly correlated covariates, keep one from each group
  covar_roots = c("precip",
                  "temp",
                  "EVI")

  non_grouped_covs = c("age_u10")

  S_covs <- select_strongest_predictors(
    data = combined_data %>% dplyr::select(all_of(Xs)),
    y = combined_data$S,
    groups  = covar_roots
  )

  final_covs <- c(S_covs, non_grouped_covs[non_grouped_covs %in% Xs])

  S_X_uncorr <- combined_data %>% dplyr::select(all_of(final_covs))
  S1_X_uncorr <- s1_data %>% dplyr::select(all_of(final_covs))

  if(length(final_covs)>1){
    # define data matrices for elastic net regression
    S_X_input <- as.matrix(cbind(S_X_uncorr))
    S1_X_input <- as.matrix(cbind(S1_X_uncorr))

    # fit elastic net regression model for probability of trial selection
    # using both trial and non-trial data
    w_reg_S <- try(cv.glmnet(X <- S_X_input,
                             Y <- combined_data$S,
                             family = binomial,
                             na.action = na.omit,
                             alpha=0.5,
                             standardize = TRUE,
                             relax = TRUE,
                             lambda =  seq(0.01, 100, length.out = 100)))

    # predict probability of trial selection
    # using both trial and non-trial data
    p_S <- predict(w_reg_S, newx = S_X_input, s = "lambda.min", type = "response")

    # fit elastic net regression model for probability of MDA treatment arm
    # using both trial data
    w_reg_A <- try(cv.glmnet(X <- S1_X_input,
                             Y <- s1_data$A,
                             family = binomial,
                             alpha=0.5,
                             standardize = TRUE,
                             relax = TRUE,
                             lambda =  seq(0.01, 100, length.out = 100)))

    # predict probability of MDA treatment arm
    # using both trial data
    p_A <- predict(w_reg_A, newx = S_X_input, s = "lambda.min", type = "response")

    # obtain covariates retained by elastic net regression
    cov_Smod = get_non_zero_vars(coef(w_reg_S, s = "lambda.min"))
    cov_Amod = get_non_zero_vars(coef(w_reg_A, s = "lambda.min"))

    # obtain coefficients for each covariate retained by elastic net regression
    coef_Smod = get_non_zero_coefs(coef(w_reg_S, s = "lambda.min"))
    coef_Amod = get_non_zero_coefs(coef(w_reg_A, s = "lambda.min"))

    Smod_metrics = extract_binomial_metrics(w_reg_S, "Smod", S_X_input, combined_data$S)


  }else{
    # if only one covariate was selected, fit gam model
    S_formula <- as.formula(paste0("S ~ ", paste0(final_covs, collapse = "+")))
    w_reg_S <- glm(S_formula,
                   data= combined_data,
                   family = binomial)
    p_S <- predict(w_reg_S, newx = combined_data,  type = "response")

    A_formula <- as.formula(paste0("A ~ ", paste0(final_covs, collapse = "+")))
    w_reg_A <- glm(A_formula,
                   data= combined_data,
                   family = binomial)
    p_A <- predict(w_reg_S, newx = combined_data,  type = "response")

    cov_Smod = coef(w_reg_S)[2:length(coef(w_reg_S))]
    cov_Amod = coef(w_reg_A)[2:length(coef(w_reg_A))]

  }

  # calculate weights
  w= (combined_data$A*combined_data$S*(1-p_S) )/(p_A*p_S) +
    ((1 -combined_data$A) *combined_data$S*(1-p_S) ) /(p_S*(1-p_A))

  combined_data$w<-w
  combined_data$pS<-p_S

  s1_data_A1$w <- w[1:nrow(s1_data_A1)]
  s1_data_A0$w <- w[(nrow(s1_data_A1) + 1):(nrow(s1_data_A1) + nrow(s1_data_A0))]
  s0_data$w <- w[(nrow(s1_data_A1) + nrow(s1_data_A0) + 1):nrow(combined_data)]

  # create output list
  list <- list(w = w,
               s1_data_A1_w = s1_data_A1,
               s1_data_A0_w = s1_data_A0,
               s0_data_w = s0_data,
               data_w = combined_data,
               Smod=w_reg_S,
               Amod=w_reg_A,
               cov_Smod = cov_Smod,
               cov_Amod = cov_Amod,
               coef_Smod = coef_Smod,
               coef_Amod = coef_Amod,
               AUC_Smod = Smod_metrics$AUC,
               Brier_Smod = Smod_metrics$Brier_Score)

  return(list)

}



##############################################
##############################################
# Documentation: transport_OM
# Usage: transport_OM(s1_data_A1, s1_data_A0, Y, Xs)
# Description: Transportability estimator using outcome model to
#              generate predicted values for DR2 model
# based on  Dahabreh et al., 2019

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Y: the outcome variable ("ea_local_cases_post_8wks")
# Xs: covariates to adjust for in transportability models, as a character vector

# Returns: a list of outcome model results and intermediate values
#          OM_1 and OM_0 are the outcome model results for intervention and comparison groups
#          OM is their difference
#          p1 and p0 are predicted values for intervention and comparison groups
#          OM1mod and OM0mod are the glm.nb models respectively
# Output: none

transport_OM <- function(s1_data_A1, s1_data_A0, s0_data, Y, Xs){

  # pre-process trial and non-trial data
  data = combine_data(s1_data_A1, s1_data_A0, s0_data, Y)$data_A
  data = cbind(data, dummy = 1)

  s1_data = bind_rows(s1_data_A1, s1_data_A0)
  s1_data_A1 = s1_data_A1 %>% droplevels()
  s1_data_A0 = s1_data_A0 %>% droplevels()

  # for groups of highly correlated covariates, keep one from each group
  covar_roots = c("precip",
                  "temp",
                  "EVI")

  non_grouped_covs = c("age_u10")

  covs <- select_strongest_predictors(
    data = s1_data %>% dplyr::select(all_of(Xs)),
    y = s1_data$numcases,
    groups = covar_roots)

  final_covs <- c(covs, non_grouped_covs[non_grouped_covs %in% Xs])

  if(length(final_covs)>1){
    # if there is at least one covariate, fit elastic net regression ---------

    # prepare data matrices for elastic net regression
    A1_X_uncorr <- s1_data_A1 %>% dplyr::select(all_of(final_covs))
    A0_X_uncorr <- s1_data_A0 %>% dplyr::select(all_of(final_covs))

    # when there is only one covariate, a dummy variable column is added
    # to ensure the X parameter in glmnet() is a matrix with >= 2 columns
    if (ncol(A1_X_uncorr) == 1) {
      A1_X_input <- as.matrix(cbind(A1_X_uncorr, dummy = 1))
    } else {
      A1_X_input <- as.matrix(A1_X_uncorr)
    }

    if (ncol(A0_X_uncorr) == 1) {
      A0_X_input <- as.matrix(cbind(A0_X_uncorr, dummy = 1))
    } else {
      A0_X_input <- as.matrix(A0_X_uncorr)
    }

    # fit elastic net regression for malaria cases as a function of treatment arm
    # and effect modifiers using trial dataset
    OM1_mod <- try(cv.glmnet(X <- A1_X_input,
                             Y <- s1_data_A1$numcases,
                             family = quasipoisson(),
                             na.action = na.omit,
                             alpha=0.5,
                             standardize = TRUE,
                             relax = TRUE,
                             lambda =  seq(0.01, 100, length.out = 100)))

    # fit elastic net regression for malaria cases as a function of control arm
    # and effect modifiers using trial dataset
    OM0_mod <- try(cv.glmnet(X <- A0_X_input,
                             Y <- s1_data_A0$numcases,
                             family = quasipoisson(),
                             na.action = na.omit,
                             alpha=0.5,
                             standardize = TRUE,
                             relax = TRUE,
                             lambda =  seq(0.01, 100, length.out = 100)))

    # define datasets containing trial and non-trial data for prediction by arm
    newdata_A1 <- as.matrix(data[colnames(A1_X_input)])
    newdata_A0 <- as.matrix(data[colnames(A0_X_input)])

    # predict malaria cases by arm in the non-trial data
    p1 <- predict(OM1_mod, newx = newdata_A1, type = "response", s = "lambda.min")
    p0 <- predict(OM0_mod, newx = newdata_A0, type = "response", s = "lambda.min")

    # obtain coefficients retained by elastic net regression
    coef_OM1 <- get_non_zero_vars(coef(OM1_mod, s = "lambda.min"))
    coef_OM0 <- get_non_zero_vars(coef(OM0_mod, s = "lambda.min"))

    # obtain number of coefficients retained by elastic net regression
    ncov_OM1 <- length(coef_OM1)
    ncov_OM0 <- length(coef_OM0)

    metrics_OM1 <- extract_quasipoisson_metrics(OM1_mod, "Treatment", A1_X_input, s1_data_A1$numcases)
    metrics_OM0 <- extract_quasipoisson_metrics(OM0_mod, "Control", A0_X_input, s1_data_A0$numcases)


  }else{
    # if there is one covariate, fit generalized log-linear model ---------

    # define regression formulas
    OM1_formula <- as.formula(paste0("Y ~ ", paste0(final_covs, collapse = "+")))
    OM0_formula <- as.formula(paste0("Y ~ ", paste0(final_covs, collapse = "+")))

    # fit GLM model
    OM1_mod <- glm(OM1_formula, data = data, family = poisson)
    OM0_mod <- glm(OM0_formula, data = data, family = poisson)

    # predict malaria cases by arm in the non-trial data
    p1 <- predict(OM1_mod, newx = newdata_A1, type = "response")
    p0 <- predict(OM0_mod, newx = newdata_A0, type = "response")

    # obtain coefficients retained by elastic net regression
    coef_OM1 <- final_covs
    coef_OM0 <- final_covs

    # obtain number of coefficients retained by elastic net regression
    ncov_OM1 <- length(coef_OM)
    ncov_OM0 <- length(coef_OM)
  }

  # calculate mean predicted cases within each arm
  mean_p1 <- mean(p1, na.rm=T)
  mean_p0 <-mean(p0, na.rm=T)

  # percent reduction
  # not dividing by population because using population over one time period
  OM <- 1 - (mean_p1 / mean_p0)

  # define output list
  out <- list(
    p1=p1,
    p0=p0,
    OM_1= mean_p1,
    OM_0=mean_p0,
    OM=OM,
    OM1mod = OM1_mod,
    OM0mod = OM0_mod,
    ncov_OM1 = ncov_OM1,
    ncov_OM0 = ncov_OM0,
    coef_OM1 = coef_OM1,
    coef_OM0 = coef_OM0,
    OM1_MAE = metrics_OM1$MAE,
    OM0_MAE = metrics_OM0$MAE,
    OM1_R2 = metrics_OM1$Pseudo_R2,
    OM0_R2 = metrics_OM0$Pseudo_R2,
    OM1_Dispersion = metrics_OM1$Dispersion,
    OM0_Dispersion = metrics_OM0$Dispersion
  )

  rownames(out) = NULL

  return(out)
}

##############################################
##############################################
# Documentation: get_non_zero_vars
# Usage: get_non_zero_vars(coef_matrix, intercept_name = "(Intercept)", threshold = 0)
# Description: Extracts the names of variables with non-zero coefficients from a coefficient matrix,
# excluding the intercept term. Useful for identifying which variables were selected or have
# meaningful coefficients in regression models (e.g., after LASSO regularization).

# Args/Options:
# coef_matrix: matrix or vector containing model coefficients with variable names as row names
# intercept_name: string specifying the name of the intercept term to exclude (DEFAULT: "(Intercept)")
# threshold: numeric threshold above which coefficients are considered non-zero (DEFAULT: 0)

# Returns: character vector of variable names with non-zero coefficients (excluding intercept),
# or "None" if no non-zero coefficients are found or if input has length 1
# Output: none

get_non_zero_vars <- function(coef_matrix, intercept_name = "(Intercept)", threshold = 0) {
  if(length(coef_matrix) == 1) return("None")

  # Get all row names
  all_names <- rownames(coef_matrix)

  # Find the index of the intercept (if it exists)
  intercept_index <- which(all_names == intercept_name)

  # Create a logical vector for non-intercept rows
  non_intercept <- if (length(intercept_index) > 0) -intercept_index else seq_along(all_names)

  # Find non-zero coefficients
  non_zero <- which(abs(coef_matrix[non_intercept, ]) > threshold)

  # Return the names of non-zero, non-intercept variables
  if(length(non_zero)>0){
    return(all_names[non_intercept][non_zero])
  }else{
    return("None")
  }
}

##############################################
##############################################
# Documentation: get_non_zero_coefs
# Usage: get_non_zero_coefs(coef_matrix, intercept_name = "(Intercept)", threshold = 0)
# Description: Extracts the values of non-zero coefficients from a coefficient matrix,
# excluding the intercept term. Useful for obtaining the actual coefficient values
# for variables that were selected or have meaningful coefficients in regression models
# (e.g., after LASSO regularization).

# Args/Options:
# coef_matrix: matrix or vector containing model coefficients with variable names as row names
# intercept_name: string specifying the name of the intercept term to exclude (DEFAULT: "(Intercept)")
# threshold: numeric threshold above which coefficients are considered non-zero (DEFAULT: 0)

# Returns: numeric vector of non-zero coefficient values (excluding intercept),
# or "None" if no non-zero coefficients are found or if input has length 1
# Output: none
get_non_zero_coefs <- function(coef_matrix, intercept_name = "(Intercept)", threshold = 0) {

  if(length(coef_matrix) == 1) return("None")

  # Get all row names
  all_names <- rownames(coef_matrix)

  # Find the index of the intercept (if it exists)
  intercept_index <- which(all_names == intercept_name)

  # Create a logical vector for non-intercept rows
  non_intercept <- if (length(intercept_index) > 0) -intercept_index else seq_along(all_names)

  # Find non-zero coefficients
  non_zero <- which(abs(coef_matrix[non_intercept, ]) > threshold)

  # Return the names of non-zero, non-intercept variables
  if(length(non_zero)>0){
    return(coef_matrix[non_intercept][non_zero])
  }else{
    return("None")
  }

}

##############################################
##############################################
# Documentation: select_strongest_predictors
# Usage: select_strongest_predictors(data, y, groups, cor_threshold = 0.7, association_method = "correlation")
# Description: Selects the strongest predictor variables from predefined groups of related variables
# by identifying highly correlated variables within each group and selecting the one with the
# strongest association to the outcome. Helps reduce multicollinearity while retaining predictive power.

# Args/Options:
# data: data frame containing predictor variables
# y: numeric vector of outcome variable values
# groups: character vector of group patterns to search for in column names (uses grep matching)
# cor_threshold: numeric threshold for identifying high correlations within groups (DEFAULT: 0.7)
# association_method: string specifying method for measuring association with outcome (DEFAULT: "correlation")

# Returns: character vector of selected variable names, with "village_id" automatically excluded
# if present in the selection
# Output: none
select_strongest_predictors <- function(data, y, groups, cor_threshold = 0.7, association_method = "correlation") {
  selected_vars <- c()

  for (group in groups) {

    # select columns that have "age" in them
    col_ids <- grep(group, colnames(data))

    if(length(col_ids)==0) next

    group_data <- as.data.frame(data[,col_ids])
    if(length(col_ids)==1) colnames(group_data) = colnames(data)[col_ids]

    # If the group has only one variable, select it
    if (ncol(group_data) == 1) {
      selected_vars <- c(selected_vars, colnames(group_data))
      next
    }

    # Check correlations within the group
    cor_matrix <- cor(group_data, use = "pairwise.complete.obs")
    high_cor <- findCorrelation(cor_matrix, cutoff = cor_threshold, names = TRUE)

    # If no high correlations, keep all variables in the group
    if (length(high_cor) == 0) {
      selected_vars <- c(selected_vars, colnames(group_data))
      next
    }

    # Measure association with the outcome
    associations <- sapply(group_data, function(x) abs(cor(x, y, use = "pairwise.complete.obs")))

    # Select the variable with the strongest association
    selected_var <- names(which.max(associations))
    selected_vars <- c(selected_vars, selected_var)
  }

  if("village_id" %in% selected_vars) selected_vars = selected_vars[-which(selected_vars == "village_id")]

  return(selected_vars)
}

##############################################
##############################################
# Documentation: cov_prescreen
# Usage: cov_prescreen(Y, Ws, family="gaussian", pval=0.2, print=TRUE)
# Description: Performs univariate screening of candidate covariates using likelihood ratio tests
# to identify variables significantly associated with the outcome. Useful for reducing the
# covariate space before fitting more complex models by filtering out weakly associated variables.

# Args/Options:
# Y: numeric vector of outcome variable values
# Ws: data frame of candidate covariates to screen
# family: string or family object specifying exponential model family - "gaussian" for continuous outcomes,
#         "binomial" for binary outcomes, "poisson" for counts, "neg.binom" for negative binomial (DEFAULT: "gaussian")
# pval: numeric p-value threshold for covariate selection (must be between 0 and 1) (DEFAULT: 0.2)
# print: logical indicating whether to print results to console (DEFAULT: TRUE)

# Returns: character vector of covariate names with p-values below the specified threshold
# Output: prints likelihood ratio test p-values and selected covariates if print=TRUE

cov_prescreen <- function(Y,Ws,family="gaussian", pval=0.2, print=TRUE) {
  require(lmtest)
  if(family[[1]]=="neg.binom"){
    require(MASS)
  }

  #Check pvalue
  if(pval>1|pval<0){
    stop("P-value threshold not set between 0 and 1.")
  }

  # ensure Ws are a data frame
  Ws <- as.data.frame(Ws)

  dat <- data.frame(Ws,Y)
  dat <- dat[complete.cases(dat),]
  nW <- ncol(Ws)
  LRp <- matrix(rep(NA,nW),nrow=nW,ncol=1)
  rownames(LRp) <- names(Ws)
  colnames(LRp) <- "P-value"
  if(family[[1]]!="neg.binom"){
    for(i in 1:nW) {
      dat$W <- dat[,i]
      if(class(dat$W)=="factor" & dim(table(dat$W))==1){
        #skip factors with a single level to avoid error
        fit1 <- fit0 <- glm(Y~1,data=dat,family=family)
      }else{
        fit1 <- glm(Y~W,data=dat,family=family)
        fit0 <- glm(Y~1,data=dat,family=family)
      }
      LRp[i] <- lrtest(fit1,fit0)[2,5]
    }
  }else{
    if (!requireNamespace("MASS", quietly = TRUE)) {
      stop("Pkg needed for this function to work. Please install it.",
           call. = FALSE)
    }else{
      for(i in 1:nW) {
        dat$W <- dat[,i]
        if(class(dat$W)=="factor" & dim(table(dat$W))==1){
          #skip factors with a single level to avoid error
          fit1 <- fit0 <- glm.nb(Y~1,data=dat)
        }else{
          fit1 <- glm.nb(Y~W,data=dat)
          fit0 <- glm.nb(Y~1,data=dat)
        }
        LRp[i] <- lrtest(fit1,fit0)[2,5]
      }
    }
  }
  p20 <- ifelse(LRp<pval,1,0)

  if(print==TRUE){
    cat("\nLikelihood Ratio Test P-values:\n")
    print(round(LRp,5))
    if(sum(p20)>0) {
      LRps <- matrix(LRp[p20==1,],ncol=1)
      rownames(LRps) <- names(Ws)[p20==1]
      colnames(LRps) <- "P-value"
      cat(paste("\n\nCovariates selected (P<",pval,"):\n",sep=""))
      print(LRps)
    } else{
      cat(paste("\nNo covariates were associated with the outcome at P<",pval))
    }
  }

  return(names(Ws)[p20==1])

}



##############################################
##############################################
# Documentation: transport_DR
# Usage: transport_DR(s1_data_A1, s1_data_A0, s0_data, Xs, Y, label)
# Description: Transportability estimator using DR2 model
# based on Dahabreh et al., 2019

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Xs: covariates to adjust for in transportability models, as a character vector
# Y: name of the outcome variable (character)
# label: identifier/label for the analysis (character)

# Returns: a list with two components:
#          pS: dataframe with trial membership probabilities
#          res: dataframe with transportability analysis results including
#               DR2_diff (difference form) and DR2_reduction (reduction form)
# Output: none

transport_DR <- function(s1_data_A1, s1_data_A0, s0_data, Xs, Y, label){

  # combine trial datasets
  s1_data <- bind_rows(s1_data_A1, s1_data_A0)

  assert_that(nrow(s1_data_A1)>0, msg = "No data in S1 A1")
  assert_that(nrow(s1_data_A0)>0, msg = "No data in S1 A0")

  # drop covariate columns with any missingness
  s0_data = s0_data %>% dplyr::select(c(id, S, GID_0, NAME_0, GID_2, NAME_2, GID_3, NAME_3,
                                        GID_4, NAME_4, year), all_of(Xs))
  s1_data = s1_data %>% dplyr::select(c(id, S, arm, numcases, GID_0, NAME_0, GID_2, NAME_2, GID_3, NAME_3,
                                        GID_4, NAME_4, year), all_of(Xs))

  s1_missing_cols = colnames(s1_data)[apply(s1_data, 2, anyNA)]
  s1_data = s1_data %>% dplyr::select(-one_of(s1_missing_cols))

  s0_missing_cols = colnames(s0_data)[apply(s0_data, 2, anyNA)]
  s0_data = s0_data %>% dplyr::select(-one_of(s0_missing_cols))

  # check covariate overlap
  overlapping_covariates <- check_covariate_overlap(s1_data_A1, s1_data_A0, s0_data, Xs)
  non_overlapping_covariates <- paste0(Xs[!Xs %in% overlapping_covariates], collapse = ", ")

  assert_that(!all(overlapping_covariates %in% c(s1_missing_cols, s0_missing_cols)),
              msg = "Overlapping covariates including some covariates with missingness")

  if(length(overlapping_covariates)>0) {

    # subset to complete cases
    s0_data = s0_data[complete.cases(s0_data),]
    n_s0_after = nrow(s0_data)
    assert_that(n_s0_after>0, msg = "After restricting S0 to complete cases, no data remains.")

    s1_data = s1_data[complete.cases(s1_data),]
    n_s1_after = nrow(s1_data)
    assert_that(n_s1_after>0, msg = "After restricting S1 to complete cases, no data remains.")
    s1_data_A0 = s1_data %>% filter(arm=="SMC")
    s1_data_A1 = s1_data %>% filter(arm=="MDA")

    # check for possible positivity violations
    check_pos <- probability_in_trial(s1_data_A1, s1_data_A0, s0_data,
                                      Xs_pos = overlapping_covariates)

    # list non-missing covariates in Xs
    Xs_nonmissing <- intersect(colnames(s0_data)[colnames(s0_data) %in% Xs],
                               colnames(s1_data)[colnames(s1_data) %in% Xs])
    Xs_nonmiss_overlap <- intersect(Xs_nonmissing, overlapping_covariates)

    # generate weights
    weights = generate_weights(s1_data_A1, s1_data_A0, s0_data,
                               Xs = Xs_nonmiss_overlap, Y = Y)
    data_w = weights$data_w

    # identify months with any pS < 0.75; if so, don't proceed with transport estimation
    if(all(data_w$pS[data_w$S==0] >= 0.75)){

      # covariate screening with likelihood ratio test
      screened_covariates <- cov_prescreen(Y = s1_data$numcases,
                                           Ws = s1_data %>% dplyr::select(all_of(Xs_nonmiss_overlap)),
                                           family = "poisson", print = F)

      if(length(screened_covariates)==0){
        print("None passed screening")
        out <- list(
          label = label,
          N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
          DR2_1 = NA,
          DR2_0 = NA,
          DR2_diff = NA,
          DR2_reduction = NA
        )
        return(out)
      }

      # generate predicted malaria cases by arm with outcome model
      OM = transport_OM(
        s1_data_A1 = s1_data_A1,
        s1_data_A0 = s1_data_A0,
        s0_data = s0_data,
        Xs = screened_covariates,
        Y = "numcases"
      )

      if(!all(is.na(weights$w))){
        # obtain double robust estimator
        data_w$p1 = OM$p1
        data_w$p0 = OM$p0

        A <- data_w$A
        S <- data_w$S
        Y <- data_w[["Y"]]
        p1 <- data_w$p1
        p0 <- data_w$p0
        w <- data_w$w

        sum1_DR <- sum(S * A * w * (Y - p1), na.rm = T)
        sum0_DR <- sum(S * (1 - A) * w * (Y - p0), na.rm = T)

        norm1 <- (sum(S * A * w, na.rm = T)) ^ (-1)
        norm0 <- (sum(S * (1 - A) * w, na.rm = T)) ^ (-1)

        DR_1 <- norm1 * sum1_DR + (sum(1 - S, na.rm = T) ^ (-1)) * sum((1 - S) * p1, na.rm = T)
        DR_0 <- norm0 * sum0_DR + (sum(1 - S, na.rm = T) ^ (-1)) * sum((1 - S) * p0, na.rm = T)

        DR_diff <- DR_1 - DR_0
        DR_reduction <- 1 - (DR_1 / DR_0)

        # define output
        out = data.frame(
          label = label,
          N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
          OM = OM$OM,
          DR2_1 = DR_1,
          DR2_0 = DR_0,
          DR2_diff = DR_diff,
          DR2_reduction = DR_reduction,
          ncov_Amod = length(weights$cov_Amod[weights$cov_Amod!="None"]),
          ncov_Smod = length(weights$cov_Smod[weights$cov_Smod!="None"]),
          cov_Amod = paste0(weights$cov_Amod, collapse = ", "),
          cov_Smod = paste0(weights$cov_Smod, collapse = ", "),
          coef_Amod = paste0(weights$coef_Amod, collapse = ", "),
          coef_Smod = paste0(weights$coef_Smod, collapse = ", "),
          AUC_Smod = weights$AUC_Smod,
          Brier_Smod = weights$Brier_Smod,
          ncov_overlapping = length(overlapping_covariates),
          non_overlapping_covs = non_overlapping_covariates,
          ncov_screened = length(screened_covariates),
          ncov_OM1 = OM$ncov_OM1,
          ncov_OM0 = OM$ncov_OM0,
          cov_overlapping = paste0(overlapping_covariates, collapse = ", "),
          cov_screened = paste0(screened_covariates, collapse = ", "),
          OM1_covs = paste0(OM$coef_OM1, collapse=", "),
          OM0_covs = paste0(OM$coef_OM0, collapse=", "),
          OM1_MAE = OM$OM1_MAE,
          OM0_MAE = OM$OM0_MAE,
          OM1_R2 = OM$OM1_R2,
          OM0_R2 = OM$OM0_R2,
          OM1_Dispersion = OM$OM1_Dispersion,
          OM0_Dispersion = OM$OM0_Dispersion,
          remark = "None"
        )

        this_GID4 = unique(s0_data$GID_4)
        trial_GIDs = c("SEN.12.4.1.1_1", "SEN.12.4.1.2_1", "SEN.12.4.3.2_1", "SEN.12.4.3.3_1")
        pS = data.frame(S = data_w$S, pS = as.numeric(data_w$pS))

      }else{
        print("Only one covariate picked for weights; no IOW or DR estimate")
        out = data.frame(
          label = label,
          N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
          DR2_1 = NA,
          DR2_0 = NA,
          DR2_diff = NA,
          DR2_reduction = NA,
          ncov_Amod = NA,
          ncov_Smod = NA,
          cov_Amod = NA,
          cov_Smod = NA,
          coef_Amod = NA,
          coef_Smod = NA,
          AUC_Smod = NA,
          Brier_Smod = NA,
          ncov_overlapping = NA,
          non_overlapping_covs = non_overlapping_covariates,
          ncov_screened = NA,
          ncov_OM1 = NA,
          ncov_OM0 = NA,
          cov_overlapping = NA,
          cov_screened = NA,
          OM1_covs = NA,
          OM0_covs = NA,
          OM1_MAE = NA,
          OM0_MAE = NA,
          OM1_R2 = NA,
          OM0_R2 = NA,
          OM1_Dispersion = NA,
          OM0_Dispersion = NA,
          remark = "Only one covariate picked for weights; no IOW or DR estimate"
        )

        pS=data.frame(S = NA, pS = NA)
      }

    }else{
      # Some months with pS<0.75; no transported estimates"
      out = data.frame(
        label = label,
        N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
        DR2_1 = NA,
        DR2_0 = NA,
        DR2_diff = NA,
        DR2_reduction = NA,
        ncov_Amod = NA,
        ncov_Smod = NA,
        cov_Amod = NA,
        cov_Smod = NA,
        coef_Amod = NA,
        coef_Smod = NA,
        AUC_Smod = NA,
        Brier_Smod = NA,
        ncov_overlapping = NA,
        non_overlapping_covs = non_overlapping_covariates,
        ncov_screened = NA,
        ncov_OM1 = NA,
        ncov_OM0 = NA,
        cov_overlapping = NA,
        cov_screened = NA,
        OM1_covs = NA,
        OM0_covs = NA,
        OM1_MAE = NA,
        OM0_MAE = NA,
        OM1_R2 = NA,
        OM0_R2 = NA,
        OM1_Dispersion = NA,
        OM0_Dispersion = NA,
        remark = "pS < 0.75"
      )

      pS=data.frame(S = NA, pS = NA)
    }

  } else{
    # "No overlapping covariates"
    out = data.frame(
      label = label,
      N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
      DR2_1 = NA,
      DR2_0 = NA,
      DR2_diff = NA,
      DR2_reduction = NA,
      ncov_Amod = NA,
      ncov_Smod = NA,
      cov_Amod = NA,
      cov_Smod = NA,
      coef_Amod = NA,
      coef_Smod = NA,
      AUC_Smod = NA,
      Brier_Smod = NA,
      ncov_overlapping = NA,
      non_overlapping_covs = non_overlapping_covariates,
      ncov_screened = NA,
      ncov_OM1 = NA,
      ncov_OM0 = NA,
      cov_overlapping = NA,
      cov_screened = NA,
      OM1_covs = NA,
      OM0_covs = NA,
      OM1_MAE = NA,
      OM0_MAE = NA,
      OM1_R2 = NA,
      OM0_R2 = NA,
      OM1_Dispersion = NA,
      OM0_Dispersion = NA,
      remark = "No overlapping covariates"
    )
    pS=data.frame(S = NA, pS = NA)

  }

  rownames(out) = NULL

  return(list(pS=pS, res=out))
}


##############################################
##############################################
# Documentation: transport_DR_BS
# Usage: transport_DR_BS(s1_data_A1, s1_data_A0, s0_data, Xs, Y, label)
# Description: Streamlined transportability estimator using DR2 model
# (fewer saved results for the bootstrap)
# based on Dahabreh et al., 2019. Returns core results only.

# Args/Options:
# s1_data_A1: data frame containing trial data from intervention arm
# s1_data_A0: data frame containing trial data from comparison arm
# s0_data: data frame containing non-trial data in which effect will be transported
# Xs: covariates to adjust for in transportability models, as a character vector
# Y: name of the outcome variable (character)
# label: identifier/label for the analysis (character)

# Returns: dataframe with core transportability analysis results:
#          DR2_1, DR2_0 (treatment-specific estimates)
#          DR2_diff (difference form), DR2_reduction (reduction form)
# Output: none
transport_DR_BS <- function(s1_data_A1, s1_data_A0, s0_data, Xs, Y, label){

  s1_data <- bind_rows(s1_data_A1, s1_data_A0)

  assert_that(nrow(s1_data_A1)>0, msg = "No data in S1 A1")
  assert_that(nrow(s1_data_A0)>0, msg = "No data in S1 A0")

  # drop covariate columns with any missingness
  s0_data = s0_data %>% dplyr::select(c(id, S, GID_0, NAME_0, GID_2, NAME_2, GID_3, NAME_3,
                                        GID_4, NAME_4, year), all_of(Xs))
  s1_data = s1_data %>% dplyr::select(c(id, S, arm, numcases, GID_0, NAME_0, GID_2, NAME_2, GID_3, NAME_3,
                                        GID_4, NAME_4, year), all_of(Xs))

  s1_missing_cols = colnames(s1_data)[apply(s1_data, 2, anyNA)]
  s1_data = s1_data %>% dplyr::select(-one_of(s1_missing_cols))

  s0_missing_cols = colnames(s0_data)[apply(s0_data, 2, anyNA)]
  s0_data = s0_data %>% dplyr::select(-one_of(s0_missing_cols))

  # check covariate overlap
  overlapping_covariates <- check_covariate_overlap(s1_data_A1, s1_data_A0, s0_data, Xs)
  non_overlapping_covariates <- paste0(Xs[!Xs %in% overlapping_covariates], collapse = ", ")

  assert_that(!all(overlapping_covariates %in% c(s1_missing_cols, s0_missing_cols)),
              msg = "Overlapping covariates including some covariates with missingness")

  if(length(overlapping_covariates)>0) {

    # subset to complete cases
    s0_data = s0_data[complete.cases(s0_data),]
    n_s0_after = nrow(s0_data)
    assert_that(n_s0_after>0, msg = "After restricting S0 to complete cases, no data remains.")

    s1_data = s1_data[complete.cases(s1_data),]
    n_s1_after = nrow(s1_data)
    assert_that(n_s1_after>0, msg = "After restricting S1 to complete cases, no data remains.")
    s1_data_A0 = s1_data %>% filter(arm=="SMC")
    s1_data_A1 = s1_data %>% filter(arm=="MDA")

    # check for possible positivity violations
    check_pos <- probability_in_trial(s1_data_A1, s1_data_A0, s0_data,
                                      Xs_pos = overlapping_covariates)

    # list non-missing covariates in Xs
    Xs_nonmissing <- intersect(colnames(s0_data)[colnames(s0_data) %in% Xs],
                               colnames(s1_data)[colnames(s1_data) %in% Xs])

    # generate weights
    weights = generate_weights(s1_data_A1, s1_data_A0, s0_data,
                               Xs = Xs_nonmissing, Y = Y)
    data_w = weights$data_w

    # identify months with any pS < 0.75; if so, don't proceed with transport estimation
    if(all(data_w$pS[data_w$S==0] >= 0.75)){

      # covariate screening with likelihood ratio test
      screened_covariates <- cov_prescreen(Y = s1_data$numcases,
                                           Ws = s1_data %>% dplyr::select(all_of(Xs_nonmissing)),
                                           family = "poisson", print = F)

      if(length(screened_covariates)==0){
        print("None passed screening")
        out <- list(
          label = label,
          N = nrow(s0_data) + nrow(s1_data_A1) + nrow(s1_data_A0),
          DR2_1 = NA,
          DR2_0 = NA,
          DR2_diff = NA,
          DR2_reduction = NA
        )
        return(out)
      }

      # generate predicted malaria cases by arm with outcome model
      OM = transport_OM(
        s1_data_A1 = s1_data_A1,
        s1_data_A0 = s1_data_A0,
        s0_data = s0_data,
        Xs = screened_covariates,
        Y = "numcases"
      )

      if(!all(is.na(weights$w))){
        # obtain double robust estimator
        data_w$p1 = OM$p1
        data_w$p0 = OM$p0

        A <- data_w$A
        S <- data_w$S
        Y <- data_w[["Y"]]
        p1 <- data_w$p1
        p0 <- data_w$p0
        w <- data_w$w

        sum1_DR <- sum(S * A * w * (Y - p1), na.rm = T)
        sum0_DR <- sum(S * (1 - A) * w * (Y - p0), na.rm = T)

        norm1 <- (sum(S * A * w, na.rm = T)) ^ (-1)
        norm0 <- (sum(S * (1 - A) * w, na.rm = T)) ^ (-1)

        DR_1 <- norm1 * sum1_DR + (sum(1 - S, na.rm = T) ^ (-1)) * sum((1 - S) * p1, na.rm = T)
        DR_0 <- norm0 * sum0_DR + (sum(1 - S, na.rm = T) ^ (-1)) * sum((1 - S) * p0, na.rm = T)

        DR_diff <- DR_1 - DR_0
        DR_reduction <- 1 - (DR_1 / DR_0)

        out = data.frame(
          label = label,
          DR2_1 = DR_1,
          DR2_0 = DR_0,
          DR2_diff = DR_diff,
          DR2_reduction = DR_reduction)

      }else{
        print("Only one covariate picked for weights; no IOW or DR estimate")
        out = data.frame(
          label = label,
          DR2_1 = NA,
          DR2_0 = NA,
          DR2_diff = NA,
          DR2_reduction = NA
        )

      }

    }else{
      # print("Some months with pS<0.75; no transported estimates")
      out = data.frame(
        label = label,
        DR2_1 = NA,
        DR2_0 = NA,
        DR2_diff = NA,
        DR2_reduction = NA
      )

    }

  } else{
    print("No overlapping covariates")
    out = data.frame(
      label = label,
      DR2_1 = NA,
      DR2_0 = NA,
      DR2_diff = NA,
      DR2_reduction = NA
    )

  }

  rownames(out) = NULL

  return(out)
}




##############################################
##############################################
# Documentation: extract_quasipoisson_metrics
# Usage: extract_quasipoisson_metrics(cv_model, model_name, X_data, y_data)
# Description: Extracts key performance metrics for quasi-Poisson elastic net models.
#              Focuses on MAE, Pseudo R-squared, and variable selection metrics.

# Args/Options:
# cv_model: A cv.glmnet object from a quasi-Poisson elastic net model
# model_name: A character string identifying the model (e.g., "Model A")
# X_data: Matrix or data frame of predictor variables used in the model
# y_data: Vector of count outcomes used in the model

# Returns: A data frame with the following columns:
#   Model: The provided model name
#   Status: "Success" if the model ran successfully, "Failed" otherwise
#   MAE: Mean Absolute Error
#   Pseudo_R2: McFadden's Pseudo R-squared
#   N_Vars_Min: Number of non-zero coefficients at lambda.min
#   N_Vars_1SE: Number of non-zero coefficients at lambda.1se
#   Lambda_Min: The value of lambda that gives minimum mean cross-validated error
#   Lambda_1SE: Largest value of lambda such that error is within 1 SE of the minimum
#   Dispersion: Estimated dispersion parameter

extract_quasipoisson_metrics <- function(cv_model, model_name, X_data, y_data) {
  if(inherits(cv_model, "try-error")) {
    return(data.frame(
      Model = model_name,
      Status = "Failed",
      MAE = NA,
      Pseudo_R2 = NA,
      N_Vars_Min = NA,
      N_Vars_1SE = NA,
      Lambda_Min = NA,
      Lambda_1SE = NA,
      Dispersion = NA
    ))
  }

  coef_min <- coef(cv_model, s = "lambda.min")
  coef_1se <- coef(cv_model, s = "lambda.1se")

  n_vars_min <- sum(coef_min[-1,1] != 0)
  n_vars_1se <- sum(coef_1se[-1,1] != 0)

  pred_min <- predict(cv_model, newx = X_data, s = "lambda.min", type = "response")

  # Calculate MAE
  mae <- mean(abs(y_data - pred_min[,1]), na.rm = TRUE)

  # Calculate deviances
  null_dev <- sum(2 * (y_data * log(pmax(y_data/mean(y_data), 1e-10)) -
                         (y_data - mean(y_data))), na.rm = TRUE)
  model_dev <- sum(2 * (y_data * log(pmax(y_data/pred_min[,1], 1e-10)) -
                          (y_data - pred_min[,1])), na.rm = TRUE)

  # Calculate Pseudo R-squared
  pseudo_r2 <- 1 - (model_dev / null_dev)

  # Estimate dispersion parameter
  pearson_resid <- (y_data - pred_min[,1]) / sqrt(pred_min[,1])
  dispersion <- sum(pearson_resid^2, na.rm = TRUE) / (length(y_data) - n_vars_min)

  return(data.frame(
    Model = model_name,
    Status = "Success",
    MAE = mae,
    Pseudo_R2 = pseudo_r2,
    N_Vars_Min = n_vars_min,
    N_Vars_1SE = n_vars_1se,
    Lambda_Min = cv_model$lambda.min,
    Lambda_1SE = cv_model$lambda.1se,
    Dispersion = dispersion
  ))
}


##############################################
##############################################
# Documentation: extract_binomial_metrics
# Usage: extract_binomial_metrics(cv_model, model_name, X_data, y_data)
# Description: Extracts key performance metrics for binomial elastic net models.
#              Focuses on AUC, Pseudo R-squared, and variable selection metrics.

# Args/Options:
# cv_model: A cv.glmnet object from a binomial elastic net model
# model_name: A character string identifying the model (e.g., "Model A")
# X_data: Matrix or data frame of predictor variables used in the model
# y_data: Vector of binary outcomes used in the model

# Returns: A data frame with the following columns:
#   Model: The provided model name
#   Status: "Success" if the model ran successfully, "Failed" otherwise
#   AUC: Area Under the ROC Curve (if pROC package is available)
#   Pseudo_R2: McFadden's Pseudo R-squared
#   N_Vars_Min: Number of non-zero coefficients at lambda.min
#   N_Vars_1SE: Number of non-zero coefficients at lambda.1se
#   Lambda_Min: The value of lambda that gives minimum mean cross-validated error
#   Lambda_1SE: Largest value of lambda such that error is within 1 SE of the minimum
extract_binomial_metrics <- function(cv_model, model_name, X_data, y_data) {
  if(inherits(cv_model, "try-error")) {
    return(data.frame(
      Model = model_name,
      Status = "Failed",
      AUC = NA,
      Brier = NA,
      N_Vars_Min = NA
    ))
  }

  # Get predictions at lambda.min
  pred_min <- predict(cv_model, newx = X_data, s = "lambda.min", type = "response")

  # Number of variables
  coef_min <- coef(cv_model, s = "lambda.min")
  n_vars_min <- sum(coef_min[-1,1] != 0)

  # AUC
  if(requireNamespace("pROC", quietly = TRUE)) {
    auc <- as.numeric(pROC::auc(y_data, pred_min[,1], quiet = TRUE))
  } else {
    auc <- NA
    warning("pROC package not available. AUC not calculated.")
  }

  # Brier Score (mean squared error of predictions)
  brier <- mean((y_data - pred_min[,1])^2)

  return(data.frame(
    Model = model_name,
    Status = "Success",
    N_Vars = n_vars_min,
    AUC = auc,
    Brier_Score = brier,
    Lambda_Min = cv_model$lambda.min
  ))
}


