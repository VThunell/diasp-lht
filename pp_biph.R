

ppSamplerNF <- nimbleFunction(
  setup = function(model, mcmc) {
    dataNodes <- model$getNodeNames(dataOnly = TRUE)
    parentNodes <- model$getParents(dataNodes, stochOnly = TRUE)
    cat("Stochastic parents of data are:", paste(parentNodes, collapse = ','), ".\n")
    simNodes <- model$getDependencies(parentNodes, self = FALSE)
    vars <- mcmc$mvSamples$getVarNames()  # need ordering of variables in mvSamples / samples matrix
    cat("Using posterior samples of:", paste(vars, collapse = ','), ".\n")
    n <- length(model$expandNodeNames(dataNodes, returnScalarComponents = TRUE))
  },
  run = function(samples = double(2)) {
    nSamp <- dim(samples)[1]
    ppSamples <- matrix(nrow = nSamp, ncol = n)   
    for(i in 1:nSamp) {
      values(model, vars) <<- samples[i, ]
      model$simulate(simNodes, includeData = TRUE)
      ppSamples[i, ] <- values(model, dataNodes)
    }
    returnType(double(2))       
    return(ppSamples)
  })

ppSampler <- ppSamplerNF(biph.c, biph.mcmcc)
cppSampler <- compileNimble(ppSampler, project = biph.model)

identical(colnames(laa.samples), 
          biph.model$expandNodeNames(biph.mcmcc$mvSamples$getVarNames(), returnScalarComponents = TRUE))

set.seed(1)
system.time(ppSamples_via_nf <- cppSampler$run(laa.samples))

colnames(ppSamples_via_nf) <- dataNodes

ppSamples_via_nf[, grepl("length", colnames(ppSamples_via_nf)), drop = FALSE][,1:10] %>% 
  as_draws() %>%
  gather_draws(length_mm[ind.id]) %>%
  left_join(data.biph %>% select(length_mm, ind.id)) %>%
  ggplot() +
  geom_vline(aes(xintercept = length_mm), alpha = 0.5) +
  geom_density(aes(.value, color = factor(ind.id))) +
  facet_wrap(~ind.id)
  
ppSamples_via_nf[, grepl("length", colnames(ppSamples_via_nf)), drop = FALSE][,sample(30000)] %>% 
  as_draws() %>%
  gather_draws(length_mm[ind.id]) %>%
  median_qi() %>%
  left_join(data.biph %>% select(length_mm,ind.id,age.type,spat.unit)) %>%
  #filter(age.type == "juve.only") %>%
  filter(age.type == "both") %>%
  ggplot() +
  geom_vline(aes(xintercept = 0), alpha = 0.5) +
  geom_density(aes(.value-length_mm, color = factor(age.type))) +
  facet_wrap(~spat.unit)


# ## subset of data 
# set.seed(3)
# 
# subDat <- data.biph %>%
#   group_by(su,sea.age > 0) |>
#   mutate(.r = sample.int(n())) |> # random permutation within each unit
#   filter(.r <= 500) |> 
#   ungroup() |>
#   arrange(ind.id)
# 
# subIdx <- subDat$ind.id
# all.equal(data.biph$length_mm[subIdx], subDat$length_mm)       # replace `y` with your outcome column name, if applicable
# 
# subNodes <- paste0("length_mm[", subIdx, "]")
# subObs <- data.biph$length_mm[subIdx]
# 