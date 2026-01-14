
get_simple_mix_p1 <- function(n, r, ai, bi, av, bv, weight){
    fi <- choose(n, r)*beta(a=r+ai, b=n-r+bi)/beta(a=ai,b=bi)
    fv <- choose(n, r)*beta(a=r+av, b=n-r+bv)/beta(a=av,b=bv)
    
    p1 <- (weight*fi)/(weight*fi + (1-weight)*fv)
    #p0 = 1-p1
    
    return(p1)
}

simple_rmixbeta<-function(p1,n, r, ai, bi, av, bv){
    
    p = runif(1)
    #draw posterior sample from mixture of 2 beta distributions
    #https://stats.stackexchange.com/questions/391128/simulate-from-a-mixture-of-two-beta-distribution
    x= ifelse(p<=p1, rbeta(1,r+ai,n-r+bi), rbeta(1,r+av,n-r+bv))
    x
}

#0
all_response <- c(6,12,16)

p1 <- sapply(1:length(all_response), function(s) 
    get_simple_mix_p1(n = 40, r = all_response[s], 
                      ai = 11.6, bi = 28.4, av = 5.6, bv = 34.4, weight=0.5))

res <- c()
for ( i in 1:length(p1)){        
simple_mixture_samps = as.numeric(purrr::rerun(100000, 
                                               simple_rmixbeta(p1=p1[i],n=40,r=all_response[i],ai=11.6,bi=28.4,av=5.6,bv=34.4)) )


mean <- mean( simple_mixture_samps )
quants <- quantile(simple_mixture_samps, 
                   probs = c(0.025,0.25,0.5,0.75,0.975))
sd <- sd(simple_mixture_samps)

res <- rbind(res, c(r=all_response[i], mean=mean, quants=quants,sd=sd))
}