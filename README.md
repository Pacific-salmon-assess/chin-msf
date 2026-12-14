# Chinook Salmon Post-Release Survival Rate Estimates

Data and code to estimate post-release mortality rates from southern BC marine recreational fisheries targetting Chinook salmon. Based on acoustic telemetry data collected by UBC (Hinch lab) and DFO. 

Associated with *Survival of Chinook salmon released from marine recreational fisheries: a multi-year, broad spatial scale acoustic telemetry assessment*, submitted to Ecological Applications. 

Scripts located in R directory and stan models in stan directory.

1. General
  + prep_detection_histories_msf.R - cleans raw detections data into detection history matrices to pass to CJS models
  + msf_psl_rec_maps.R - maps of receiver locations
  + msf_psl_tagging_maps.R - maps of tag deployment locations
  + supp_figures.R - supplementary figures showing raw data

2. CJS models
  + cjs_fit_dag.R - script fitting main text CJS model and generating associated figures; also includes sensitivity analyses
  + cjs_fit_dag_no_DI.R - exploratory script fitting main text CJS model, but excluding Discovery Islands tags