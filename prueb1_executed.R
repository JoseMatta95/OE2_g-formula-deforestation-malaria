resultado <- gformula_panel_nb(
  data = malaria_data,
  id_var = "iddist",
  time_var = "year",
  exposure_var = "deforest_cat",
  exposure_lag = "deforest_cat_lag",
  outcome_var = "malaria_cases",
  
  time_varying_confounders = c("lst_dist", "prep_dist", 
                               "lclu_natural_water", "lclu_urban",
                               "lclu_agromosaic", "lclu_agriculture", "lclu_livestock",
                               "prop_migration",
                               "evi_dist", "spei_06_dist"),
  
  time_varying_confounders_lag = c("lst_dist_lag", "prep_dist_lag", 
                                   "lclu_natural_water_lag", "lclu_urban_lag",
                                   "lclu_agromosaic_lag", "lclu_agriculture_lag", 
                                   "lclu_livestock_lag",
                                   "prop_migration_lag",
                                   "evi_dist_lag", "spei_06_dist_lag"),
  
  static_confounders = c("total_miningkm2_lag", "areakm2_logging_cum_lag", 
                         "prop_urbanization_lag"),
  
  baseline_covs = c("prop_area_ethnicity", "edu_prop_lag", "wi_prop_lag",
                    "area_oil_km2", "protected_area_total"),
  
  offset_var = "pop_landscan",
  intervention = c("always_exposed", "never_exposed"),
  n_simulations = 1000,
  use_random_effects = TRUE
)
