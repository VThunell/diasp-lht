# Biphasic model 1.1.5:
# adding G&Q and cv parmaterized sd for obs error

# Load libraries, install if needed
pkgs <- c("tidyverse", "nimble", "nimbleHMC")

if(length(setdiff(pkgs,rownames(installed.packages()))) > 0){
  install.packages(setdiff(pkgs, rownames(installed.packages())), dependencies = T)
}

invisible(lapply(pkgs, library, character.only = T))

# model code
biph.code <- nimbleCode({
  
  # k & linf values (g and linf from fb)
  l_sd_m <- sqrt(log(1 + 278^2 / 1378^2))
  l_sd_f <- sqrt(log(1 + 21^2 / 250^2))
  l_mean_m <- log(1378) - 0.5 * l_sd_m^2 # sd of the mean based on sd:s of LKJ
  l_mean_f <- log(250) - 0.5 * l_sd_f^2 # sd of the mean based on sd:s of LKJ
  k_sd_m <- sqrt(log(1 + 0.28^2 / 0.43^2))
  k_sd_f <- sqrt(log(1 + 0.3^2 / 0.61^2)) 
  k_mean_m <- log(0.43) - 0.5 * k_sd_m^2
  k_mean_f <- log(0.61) - 0.5 * k_sd_f^2
  o_mean_m <- l_mean_m + k_mean_m # addition as they are on log scale
  o_mean_f <- l_mean_f + k_mean_f

  # https://onlinelibrary.wiley.com/doi/full/10.1111/j.1095-8649.2012.03370.x
  # mean(c(152,167,195,174,154,164,160,215,152,167,195,174,166,211,163,172,207,223,171,171,176,235,173,160,215,187,235,22,146,147,192,304,239,152,198,280,207,223))
  # sd(c(152,167,195,174,154,164,160,215,152,167,195,174,166,211,163,172,207,223,171,171,176,235,173,160,215,187,235,22,146,147,192,304,239,152,198,280,207,223))
  # lbmu / sd DOI: 10.1111/j.1095-8649.2009.02497.x  sd is guesstimate
  
  # mean and sd of freshwater growth parameters
  par_mu_f[1] ~ dnorm(o_mean_f, sd = 0.5)
  par_mu_f[2] ~ dnorm(k_mean_f, sd = 0.5)
  par_sig_f[1] ~ dlnorm(log(0.3), sdlog = 0.5)
  par_sig_f[2] ~ dlnorm(log(k_sd_f), sdlog = 0.5)
  
  # hyperpriors for spatial units by basin (Baltic and Atlantic)
  o_mean_m_bs[1] ~ dnorm(o_mean_m, sd = 0.2)
  o_mean_m_bs[2] ~ dnorm(o_mean_m, sd = 0.2)
  k_mean_m_bs[1] ~ dnorm(k_mean_m, sd = 0.2)
  k_mean_m_bs[2] ~ dnorm(k_mean_m, sd = 0.2)
  o_sd_m_bs[1] <- 0.2 # lower to reduce temporal noisiness
  o_sd_m_bs[2] <- 0.2
  k_sd_m_bs[1] <- k_sd_m*0.5 # lower to reduce temporal noisiness
  k_sd_m_bs[2] <- k_sd_m*0.5 # lower to reduce temporal noisiness
  # o_sd_m_bs[1] ~ dlnorm(log(0.2), sdlog = 0.2)
  # o_sd_m_bs[2] ~ dlnorm(log(0.2), sdlog = 0.2)
  # k_sd_m_bs[1] ~ dlnorm(log(k_sd_m), sdlog = 0.2)
  # k_sd_m_bs[2] ~ dlnorm(log(k_sd_m), sdlog = 0.2)
  
  # Priors for spatial units in Baltic and Atlantic basins
  for(i in 1:nsu){
    par_mu_m[i] ~ dnorm(o_mean_m_bs[subs[i]], sd = 0.1)
    par_mu_m[(nsu+i)] ~ dnorm(k_mean_m_bs[subs[i]], sd = 0.1)
    par_sig_m[i] ~ dlnorm(log(o_sd_m_bs[subs[i]]), sdlog = 0.1)
    par_sig_m[(nsu+i)] ~ dlnorm(log(k_sd_m_bs[subs[i]]), sdlog = 0.1)
  }
  
  for(k in 1:nmpars){
    for(j in 1:nmpars){
      sigma_p_m[k,j] <- Rnew[k,j] * par_sig_m[k] * par_sig_m[j]
    }
  }
  
  for(k in 1:nfpars){
    for(j in 1:nfpars){
      sigma_p_f[k,j] <- Rnew_f[k,j] * par_sig_f[k] * par_sig_f[j]
    }
  }
  
  tau_p_m[1:nmpars,1:nmpars] <- inverse(sigma_p_m[1:nmpars, 1:nmpars])
  tau_p_f[1:nfpars,1:nfpars] <- inverse(sigma_p_f[1:nfpars, 1:nfpars])
  
  # first year of vb-par rw
  for(j in 1:nsu){
    par_m[1,j] ~ dnorm(par_mu_m[j], sd = o_sd_m_bs[subs[j]])
    par_m[1,(nsu+j)] ~ dnorm(par_mu_m[(nsu+j)], sd = k_sd_m_bs[subs[j]])
    
    par_f[j,1:nfpars] ~ dmnorm(par_mu_f[1:nfpars], prec = tau_p_f[1:nfpars,1:nfpars])
  }
  
  # transition of vB pars from year i to i+1
  for(i in 1:(nyear-1)){
    par_m[(i+1),1:nmpars] ~ dmnorm(par_m[i,1:nmpars], prec = tau_p_m[1:nmpars,1:nmpars])
    #par_m[(i+1),(nsu+1):nmpars] <- par_m[i,1:nmpars]# for no temp var in linf
    #par_m[1:nsu,2,(i+1)] ~ dmnorm(par_m[1:nsu,2,i], prec = tau_p[1:nsu,1:nsu]) # for temp var in linf
  }
  
  # estimate smo_age
  for(l in 1:nind){
    smo_age[l] ~ dcat(smp[1:nK,su[l]])
  }
  
  # priors for smolt age, lb.mu
  for(i in 1:nsu){
    #bL[i] ~ dnorm(mean = 0, sd = 1) 
    #bk[i] ~ dnorm(mean = 0, sd = 1) 
    smp[1:nK,i] ~ ddirch(alpha[1:nK])
    #lh_mu[i] ~ dlnorm(lb_mean, sdlog = lb_sd)
    lh_mu[i] ~ dnorm(17, sd = 3) 
  }
  
  #sig_l ~ dexp(1/350)
  cv_l ~ dunif(0.001, 0.3)
  
  # Biphasic model & likelihood
    for(i in 1:nind){
      length_mm[i] ~ dnorm(l_mu[growth_year[i], i], sd = cv_l * l_mu[growth_year[i], i])
      
      # length prediction 0+
      l_mu[1,i] <- lh_mu[su[i]] +
        (1-step(1-(age[i]+0.001)))*(o_f[i]/k_f[i] - lh_mu[su[i]])*(1 - exp(-k_f[i])) +
        step(1-(age[i]+0.001))*(o_f[i]/k_f[i] - lh_mu[su[i]])*(1 - exp(-k_f[i]*doy_dec[i]))
      
      # length prediction 1+ and older
      for(j in 2:(growth_year[i]+1)){
        l_mu[j,i] <- l_mu[(j-1),i] +
          (1-step(j-(age[i]+0.001)))*(step(smo_age[i] - (j-0.999))*((o_f[i]/k_f[i] - l_mu[(j-1),i])*(1 - exp(-k_f[i]))) +
                                        (1-step(smo_age[i] - (j-0.999)))*((o_m[(h_year[i]+(j-1)),i]/k_m[(h_year[i]+(j-1)),i] - l_mu[(j-1),i])*(1 - exp(-(k_m[(h_year[i]+(j-1)),i]))))) +
          
          step(j-(age[i]+0.001))*(step(smo_age[i] - (j-0.999))*((o_f[i]/k_f[i] - l_mu[(j-1),i])*(1 - exp(-k_f[i]*doy_dec[i]))) +
                                    (1-step(smo_age[i] - (j-0.999)))*((o_m[(h_year[i]+(j-1)),i]/k_m[(h_year[i]+(j-1)),i] - l_mu[(j-1),i])*(1 - exp(-(k_m[(h_year[i]+(j-1)),i]*doy_dec[i])))))
        
      }
      
      o_f[i] <- exp(par_f[su[i],1])
      k_f[i] <- exp(par_f[su[i],2]) #+ bT*temp[i]
      o_m[1:nyear,i] <- exp(par_m[1:nyear,su[i]])
      k_m[1:nyear,i] <- exp(par_m[1:nyear,(nsu+su[i])]) #+ bT*temp[i]
     
    }
  
  #Prior for correlation matrices (LKJ prior)
  # freshwater
  phi_f[1]  <- eta_f + (nfpars - 2)/2
  corY_f[1] ~ dbeta(phi_f[1], phi_f[1])
  r12_f   <- 2 * corY_f[1] - 1
  ##
  R_f[1,1]     <- 1
  R_f[1,2]     <- r12_f
  R_f[2,2]     <- sqrt(1 - r12_f^2)
  
  R_f[2,1]   <- 0
  
  Rnew_f[1:nfpars,1:nfpars] <- t(R_f[1:nfpars,1:nfpars]) %*% R_f[1:nfpars,1:nfpars]

  # marine
  phi[1]  <- eta + (nmpars - 2)/2
  corY[1] ~ dbeta(phi[1], phi[1])
  r12   <- 2 * corY[1] - 1
  ##
  R[1,1]     <- 1
  R[1,2]     <- r12
  R[2,2]     <- sqrt(1 - r12^2)
  
  #R[2,1]   <- 0
  
  R[2:nmpars,1]  <- 0
  
  for (m in 2:(nmpars-1)) {
    ## Draw beta random variable
    phi[m] <- phi[(m-1)] - 0.5
    corY[m] ~ dbeta(m / 2, phi[m])
    ## Draw uniformly on a hypersphere
    for (jj in 1:m) {
      corZ[m, jj] ~ dnorm(0, 1)
    }
    scZ[m, 1:m] <- corZ[m, 1:m] / sqrt(inprod(corZ[m, 1:m], corZ[m, 1:m]))
    R[1:m,(m+1)] <- sqrt(corY[m]) * scZ[m,1:m]
    R[(m+1),(m+1)] <- sqrt(1 - corY[m])
    for(jk in (m+1):nmpars){
      R[jk,m] <- 0
    }
  }  #m
  
  Rnew[1:nmpars,1:nmpars] <- t(R[1:nmpars,1:nmpars]) %*% R[1:nmpars,1:nmpars]
  
  })

nK = max(data.biph$smo_age, na.rm = TRUE)
nsu = length(unique(data.biph$spat.unit))
maxyear = max(data.biph$hatch.year.f + data.biph$growth.year)
minyear = min(data.biph$hatch.year.f)
nyear = length(minyear:maxyear)
subs = data.biph %>% distinct(su,bs) %>% arrange(su)

consts = list(nind = nrow(data.biph), # n individuals change when >1 sample per ind.id
              nK = nK,
              eta = 1,
              eta_f = 1,
              alpha = c(1, 2, 3, 2, 1, 1)[1:nK],
              nsu = nsu,
              nfpars = 2,
              nmpars = nsu*2,
              subs = subs$bs,
              age = data.biph$tot.age.dec,
              growth_year = data.biph$growth.year,
              doy_dec = data.biph$doy.dec,
              #ind_id = data.biph$ind.id,
              h_year = data.biph$hatch.year.f,
              #shfa = fec.dpars$shfa,
              #rafa = fec.dpars$rafa,
              #mufb = fec.dpars$mufb,
              #sdfb = fec.dpars$sdfb,
              #sex = data.biph$sex,
              nyear = nyear,            
              su = data.biph$su)

initsmo = data.biph %>%
  mutate(sna = if_else(is.na(smo_age), 2, NA)) %>% pull(sna)
inits <- function(){
  list(cv_l = 0.1,
       lh_mu = rlnorm(consts$nsu,13,19),
       par_sig_m = c(rlnorm(consts$nsu,log(0.2),sdlog = 0.1),
                     rlnorm(consts$nsu,log(0.1),sdlog = 0.1)),
       par_sig_f = c(rlnorm(1,log(0.2),sdlog = 0.1),
                     rlnorm(1,log(0.2),sdlog = 0.1)),
       par_mu_m = c(rnorm(consts$nsu,6,0.2),
                    rnorm(consts$nsu,-1,0.4)),
       par_mu_f = c(rnorm(1,5,0.2),
                    rnorm(1,-1,0.6)),
       o_mean_m_bs = rnorm(2, 5, sd = 1),
       k_mean_m_bs = rnorm(2, -1, sd = 1),
       o_sd_m_bs = rnorm(2,-1, sd = 0.1),
       k_sd_m_bs = rnorm(2,-1, sd = 0.1),
       #par_m = matrix(rlnorm(consts$nmpars,log(0.2),sdlog = 0.1)*rlnorm(consts$nmpars,log(0.6),sdlog = 0.1),
       #               nrow = consts$nyear, ncol = consts$nmpars),
       #par_f = matrix(rlnorm(consts$nsu,log(0.2),sdlog = 0.1)*rlnorm(consts$nsu,log(0.6),sdlog = 0.1),
       #               nrow = consts$nsu, ncol = consts$nfpars),
       corZ = matrix(rnorm((consts$nmpars-1)*(consts$nmpars-1), 0, 0.1),
                      nrow = consts$nmpars-1, ncol = consts$nmpars-1),
       corY = runif((consts$nmpars-1), 0, 0.1),
       corY_f = runif((consts$nfpars-1), 0, 0.1),
       #smp = matrix(rep(rdirch(length(consts$alpha),consts$alpha),13),
      #              nrow = length(consts$alpha), ncol = consts$nsu),
       smo_age = initsmo
       # l_mu = matrix(runif(consts$nind*max(data.biph$tot.age)+2,50,1000), 
       #               nrow= max(data.biph$tot.age)+2, ncol = consts$nind) # 14 is 1 + max age (juv + adult)
       #bL = rnorm(consts$nsu, mean = 0, sd = .1), 
       #bk = rnorm(consts$nsu, mean = 0, sd = .1)
      )
}

# build model
t <- Sys.time()
biph.model <- nimbleModel(biph.code,
                          constants = consts,
                          inits = inits(),
                          data = data.biph %>% select(length_mm, smo_age),
                          buildDerivs = TRUE
                          )
# Sys.time() - t # ~2 hours
biph.model$simulate()
biph.model$calculate() # -5529637
                        
#  NA in l_mu is length post catch, corZ and scZ contains lots of NA in the upper triangle:
biph.model$initializeInfo()

Sys.time() - t 

# identify nodes to sample
dataNodes <- biph.model$getNodeNames(dataOnly = TRUE)
deterNodes <- biph.model$getNodeNames(determOnly = TRUE)
parentNodes <- biph.model$getParents(dataNodes, stochOnly = TRUE) #all of these should be added to monitor below to recreate other model variables...
stnodes <- biph.model$getNodeNames(stochOnly = TRUE, includeData = FALSE)
allvars <- biph.model$getVarNames(nodes = stnodes)
mvars <- allvars[!(grepl("lifted",allvars))]  

# calculate vars
for(i in 1:length(mvars)){
  print(paste0(mvars[i]," ",biph.model$calculate(mvars[i]) ))
}

# compile model
biph.c <- compileNimble(biph.model)

# configure and build mcmc
#monits <- c(mvars, "R")
monits <- parentNodes
biph.confmcmc <- configureHMC(biph.c, monitors = monits, enableWAIC = TRUE,#,"bL","bk"),
                                useConjugacy = FALSE)

t <- Sys.time()
biph.mcmc <- buildMCMC(biph.confmcmc, project = biph.model)
Sys.time() - t

# compile mcmc
t <- Sys.time()
biph.mcmcc <- compileNimble(biph.mcmc, project = biph.model, resetFunctions = TRUE)
Sys.time() - t

# MCMC Samples
t <- Sys.time()
biph.samples <- runMCMC(biph.mcmcc, niter = 2500, nburnin = 2000, nchains = 1, WAIC = TRUE)
Sys.time() - t

biph.samples$code <- biph.code

saveRDS(biph.samples, file = paste0(home,"/data/biph1_1_5_samples_",Sys.Date(),".RData"))
