# Chinook Catchability Estimates

Data and code to generate estimates of fine-scale (12 hour, 25 $km^2$) Chinook salmon abundance. Abundance estimates used as inputs for agent-based model to evaluate interactions between southern resident killer whales, Chinook salmon, and recreational fishery.

Analysis reviewed February 2026; revised SAR to be submitted fall 2026; revised res doc publication expected late 2027

General workflow:
 1. Estimate stock composition using mvTweedie model equivalent to version presented in Freshwater et al. 2026 (CSAS on SRKW prey selectivity); estimate size composition using beta GLM; used to generate predicted stock and size composition for each model domain and for (3)
 2. Estimate daily abundance at Area 29 (Fraser River mouth) of Fraser River Chinook SMUs based on run reconstruction
 3. Scale Fraser River abundance to account for non-Fraser River stocks, particularly prior to adult migration period using stock composition model fit in (1)
 4. Estimate catchability of recreational fishery based on south coast creel data in Area 29 paired with estimates of total abundance from (3)
 5. Apply catchability estimates, with uncertainty, to catch data collected in Sooke (Area 20DO) and Nitinat (Area 21A) to generate estimates of local abundance; generate equivalent abundance estimates for Area 29 by scaling total estimate by fishing area

Code

1. Stock composition model
  + data-clean.R - prepare GSI data for fitting to stock composition model
  + mvtweedie-fit.R - estimate stock composition for western and eastern strata using mvTweedie models fit within sdmTMB
  + beta-size-fit.R - estimate proportion of individuals within a stock over 75 cm (threshold associated with positive selectivity by SRKW) accounting for sampling week
  
2. Catchability
  + est-abundance-fr.R - estimate daily Chinook salmon abundance at the Fraser River mouth based on run reconstruction plus an adjustment for stock composition to account for non-Fraser populations present in the area
  + est-catchability.R - estimate catchability for Fraser River based on observed catch/effort data and estimated abundance; apply catchability estimate to Nitinat and Sooke to predict abundance; save outputs for ABM
  + compare-catchability-models.R - script evaluating differences in estimated catchability and abundance between initial submission and revision due to adjusted run reconstruction estimates and changes in yday covariate

3. Misc
  + exploitation-figures.R - generate figures associated with CYER and FMI to provide management context
