########### Functions for generating correlated binary data: get_marginal, check_compatible, gen_corr_binary #####################
# gen_corr_binary is the last function to call the first two functions

get_marginal<-function(x, ps, concordance, correction = NULL){
  
  nps<-length(ps);
  # check arguments
  if (!all(x %in% c(0, 1))) {
    stop("Concordance must be between 0 and 1!")
  }
  if (length(x) != nps) {
    stop("x must have the same lengh as p!")
  }
  
  if (length(concordance) == 1 & nps > 1){
    concordance<-rep(concordance, nps-1);
  }
  
  marginal<-ifelse(x[1]==1, log(ps[1]), log(1-ps[1]));
  for (i in 1:(nps-1)) {
    
    # first check if exact marginals can be calculated with concordance constraint
    # calculate the lower and upper bound of concordance that
    # can give valid p01 and p10
    upper01 <- 1 - ps[i] + ps[i+1];
    lower01 <- ps[i] + ps[i+1] - 1;
    upper10 <- 1 + ps[i] - ps[i+1];
    lower10 <- 1 - ps[i] - ps[i+1];
    
    lower <- max(lower01, lower10);
    upper <- min(upper01, upper10);
    
    # if concordance is outside the range, we correct it a little to make it within the range
    if (concordance[i] > upper) {
      if(is.null(correction)) {
        # stop(sprintf("Given marginals %f and %f, concordance %f exceeds its upper bound %f.", ps[i], ps[i+1], concordance[i], upper))
      }
      c <- max(upper - correction, lower)
      # cat("all marginals", ps, "\n")
      # cat("marginals", ps[i], " ", ps[i+1], "upper", upper, "concordance", concordance[i], "\n")
      # warning("Correction applied to concordance to ensure marginals. Simulated concordance may be different than specified.")
    } else if (concordance[i] < lower) {
      if (is.null(correction)) {
        # stop(sprintf("Given marginals %f and %f, concordance %f is below its lower bound %f.", ps[i], ps[i+1], concordance[i], lower))
      }
      c <- min(lower + correction, upper);
      # cat("all marginals", ps, "\n")
      # cat("marginals", ps[i], " ", ps[i+1], "lower", lower, "concordance", concordance[i], "\n")
      # warning("Correction applied to concordance to ensure marginals. Simulated concordance may be different than specified.")
    } else {
      c<-concordance[i];
    }
    
    # Compute the transition probabilities
    p01 <- (ps[i+1] - ps[i] - c + 1)/2/(1 - ps[i]);
    p10 <- -(ps[i+1] - ps[i] + c - 1)/2/ps[i];
    
    # deal with R double precision issue
    p01 <- ifelse(p01 > 1, 1, ifelse(p01 < 0, 0, p01));
    p10 <- ifelse(p10 > 1, 1, ifelse(p10 < 0, 0, p10));
    
    transition <- rbind(c(1-p01, p01),c(p10, 1-p10));
    
    # Add the marginal probability of the transition.
    marginal<-marginal + log(transition[x[i]+1, x[i+1]+1]);
  }
  
  return(marginal)
}

check_compatible<-function(ps, concordance, echo=TRUE) {
  
  nps<-length(ps);
  if (length(concordance) == 1 & nps > 1) {
    concordance<-rep(concordance, nps-1);
  }
  
  res<-NULL; # to record positions of implausible combos
  
  for (i in 1:(nps-1)) {
    
    #First check if exact marginals can be calculated with concordance constraint
    #Calculate the lower and upper bound of concordance that can give valid p01 and p10
    upper01<-1 - ps[i] + ps[i+1];
    lower01<-ps[i] + ps[i+1] - 1;
    upper10<-1 + ps[i] - ps[i+1];
    lower10<-1 - ps[i] - ps[i+1];
    
    lower<-max(lower01, lower10);
    upper<-min(upper01, upper10);
    
    if (concordance[i] > upper | concordance[i] < lower) {
      # stop(sprintf("Given marginals ps[%i] = %f and ps[%i] = %f, input concordance %f exceeds its upper bound %f.",
      #              i, ps[i], i+1, ps[i+1], concordance[i], upper))
      res<-rbind(res, c(i, i+1, ps[i], ps[i+1], concordance[i], lower, upper));
    }
  }
  
  if (!is.null(res)) {
    res <- as.data.frame(res);
    names(res)<-c("ps_index1", "ps_index2", "p1", "p2", "concordance", "lower_bound", "upper_bound");
    if (echo) {
      cat("Incompatibility found!", "\n");
      print(res);
    }
  }
  
  return(res)
}

gen_corr_binary <- function (nsbj, ps, concordance, correction=NULL) {
  
  m<-length(ps);
  # check arguments
  if (any(ps > 1 | ps < 0)) {
    stop("Invalid probability in argument ps!");
  }
  if (any(concordance > 1 | concordance < 0)) {
    stop("Concordance must be between 0 and 1!");
  }
  if (m < 2) {
    stop("Length of ps must be at least 2.")
  }
  if (!(length(concordance) %in% c(m-1, 1))) {
    stop("Length of concordance must be either 1 or 1 less than length of ps.");
  }
  if (!is.null(correction)) {
    if (correction < 0) {
      stop("Argument correction must be either NULL or a non-negative scalar.");
    }
  }
  
  # check if any implausible marginals and concordance
  check<-check_compatible(ps, concordance, FALSE);
  if (!is.null(check)) {
    print(check)
    if (is.null(correction)) {
      stop("Incompatible marginals and concordance found! See above table for details. To avoid this error, try applying a small correction.")
    } else{
      message("Incompatible marginals and concordance found! See above table for details. Correction applied to concordance to ensure marginals. Simulated concordance may be different than specified.")
    }
  }
  
  
  # Compute the exact marginal distribution of all possible paths
  xs<-map(1:m, ~(c(0,1))) %>% cross() %>% map(unlist);
  probs<-exp(map_dbl(xs, get_marginal, ps, concordance, correction));
  
  probs[is.na(probs)] <- 0
  # Generate random sample of paths
  indx<-sample(1:length(probs), nsbj, replace = T, prob = probs);
  res<-sapply(indx, function(index, x) {x[[index]]}, xs) %>% t();
  
  return(res)
}

rate_pc_w26 = 0.701 # response rate in control at week 26
rate_pt_w26 = 0.723 # response rate in treatment at week 26

rate_pc_w52 = 0.549 # response rate in control at week 52
rate_pt_w52 = 0.657 # response rate in treatment at week 52

concordance_ctl = rate_pc_w52 + (1 - rate_pc_w26) # concordance between week 26 and week 52 in control
concordance_trt = rate_pt_w52 + (1 - rate_pt_w26) # concordance between week 26 and week 52 in treatment

resp_pc_ind <- data.frame(gen_corr_binary(nsbj = 1000000, ps = c(rate_pc_w26, rate_pc_w52), concordance = concordance_ctl)) 
table(resp_pc_ind)/sum(table(resp_pc_ind))



