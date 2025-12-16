# ==============================================================================
# BOOTSTRAP HÍBRIDA G-FORMULA CON INTERVENCIONES ESTOCÁSTICAS
# ==============================================================================
# Permite evaluar intervenciones con diferentes intensidades:
# - Proporción de unidades tratadas (estocástico)
# - Múltiples niveles de intervención en una sola ejecución
# ==============================================================================

bootstrap_hybrid_gformula_stochastic <- function(iter, 
                                                 intervention_levels = c(0, 0.25, 0.5, 0.75, 1),
                                                 stochastic = TRUE) {
  
  ## PASO 1: BOOTSTRAP POR CLUSTERS (DISTRITOS)  ----
  
  distritos_unicos <- unique(malaria_data$iddist)
  n_distritos <- length(distritos_unicos)
  
  index_boot <- sample(distritos_unicos, size = n_distritos, replace = TRUE)
  
  boot_data <- data.frame()
  for (y in year_seq) {
    sub_year <- malaria_data_full %>% filter(year == y)
    sub_boot <- sub_year %>% filter(iddist %in% index_boot)
    boot_data <- rbind(boot_data, sub_boot)
  }
  
  boot_data$row_id <- 1:nrow(boot_data)
  
  ## PASO 2: MONTE CARLO OVER-SAMPLING ----
  
  n_mc <- min(10000, n_distritos * 200)
  index_mc <- sample(unique(boot_data$iddist), size = n_mc, replace = TRUE)
  
  distritos_faltantes <- setdiff(distritos_con_casos, index_mc)
  if (length(distritos_faltantes) > 0) {
    index_mc <- c(index_mc, distritos_faltantes)
  }
  
  mc_data <- data.frame()
  for (y in year_seq) {
    sub_year <- boot_data %>% filter(year == y)
    sub_mc <- sub_year %>% filter(iddist %in% index_mc)
    mc_data <- rbind(mc_data, sub_mc)
  }
  
  mc_data$mc_id <- 1:nrow(mc_data)
  
  if (nrow(mc_data) < 100) {
    return(rep(NA, length(intervention_levels)))
  }
  
  ## PASO 3: RE-AJUSTAR MODELO OUTCOME ----
  
  mc_data_completo <- mc_data %>% filter(!is.na(malaria_cases))
  
  m_ya_boot <- tryCatch({
    if (inherits(m_ya, "lmerMod") || inherits(m_ya, "glmerMod")) {
      suppressWarnings(
        update(m_ya, 
               data = mc_data_completo,
               control = lmerControl(optCtrl = list(maxfun = 1e6)))
      )
    } else {
      update(m_ya, data = mc_data_completo)
    }
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(m_ya_boot)) {
    return(rep(NA, length(intervention_levels)))
  }
  
  ## PASO 4: G-FORMULA CON INTERVENCIONES ESTOCÁSTICAS ----
  
  results_by_level <- vector("list", length(intervention_levels))
  
  for (lev in seq_along(intervention_levels)) {
    
    intervention_prob <- intervention_levels[lev]
    
    sim_data <- list()
    
    for (i in year_seq) {
      data_year <- mc_data %>% filter(year == i)
      
      if (nrow(data_year) == 0) next
      
      # Unir con año anterior si existe
      if (i > min(year_seq)) {
        data_prev <- sim_data[[as.character(i - 1)]] %>% 
          dplyr::select(dplyr::all_of("iddist"), dplyr::ends_with(paste0("_sim_p", lev)))
        
        data_current <- left_join(data_year, data_prev, by = "iddist")
      } else {
        data_current <- data_year
      }
      
      # -----------------------------------------------------------------------
      # INTERVENCIÓN: Asignación según tipo
      # -----------------------------------------------------------------------
      
      if (stochastic) {
        # ESTOCÁSTICO: Asignación aleatoria según probabilidad
        # Cada unidad tiene "intervention_prob" probabilidad de ser tratada
        data_current <- data_current %>% 
          mutate(
            deforest_cat_lag = rbinom(n(), size = 1, prob = intervention_prob),
            prop_neighbors_deforested = intervention_prob
          )
        
      } else {
        # DETERMINÍSTICO: Todos tienen el mismo valor
        # Útil si intervention_prob representa un nivel continuo
        data_current <- data_current %>% 
          mutate(
            deforest_cat_lag = intervention_prob,  # Si es continua 0-1
            prop_neighbors_deforested = intervention_prob
          )
      }
      
      # -----------------------------------------------------------------------
      # SIMULAR CONFUNDIDORES
      # -----------------------------------------------------------------------
      
      for (f in list_conf) {
        conf_name <- all.vars(f)[1]
        var_name <- paste0(conf_name, "_sim_p", lev)
        
        f_updated <- f
        
        if (i > min(year_seq)) {
          outcome <- all.vars(f_updated)[1]
          predictors <- all.vars(f_updated)[-1]
          
          predictors_updated <- sapply(predictors, function(p) {
            if (p %in% no_update_vars) {
              return(p)
            } else {
              return(gsub("_lag", paste0("_sim_p", lev), p))
            }
          })
          
          f_updated <- as.formula(paste(outcome, "~", 
                                        paste(predictors_updated, collapse = " + ")))
        }
        
        m_conf <- tryCatch({
          glm(f_updated, data = data_current, 
              control = glm.control(maxit = 100, epsilon = 1e-6))
        }, error = function(e) NULL)
        
        if (!is.null(m_conf)) {
          mu <- predict(m_conf, newdata = data_current)
          sigma <- sigma(m_conf)
          data_current[[var_name]] <- suppressWarnings(rnorm(nrow(data_current), mu, sigma))
        }
      }
      
      sim_data[[as.character(i)]] <- data_current
    }
    
    # -----------------------------------------------------------------------
    # POST-PROCESAMIENTO
    # -----------------------------------------------------------------------
    
    if (length(sim_data) == 0) {
      results_by_level[[lev]] <- NA
      next
    }
    
    simulated_data <- bind_rows(sim_data) %>%
      group_by(iddist) %>%
      arrange(year) %>%
      select(year, iddist, pop_landscan, malaria_cases, 
             deforest_cat_lag, prop_neighbors_deforested,
             ends_with(paste0("_sim_p", lev)),
             area_oil_km2, protected_area_total, prop_area_ethnicity,
             total_miningkm2_lag, areakm2_logging_cum_lag, prop_urbanization_lag, 
             edu_prop_lag, wi_prop_lag) %>%
      mutate(
        across(.cols = ends_with(paste0("_sim_p", lev)), 
               .fns = ~coalesce(lag(.x), .x), 
               .names = "{.col}_lagged")
      ) %>%
      ungroup() %>%
      select(-ends_with(paste0("_sim_p", lev))) %>%
      rename_with(~ gsub(paste0("_sim_p", lev, "_lagged"), "_lag", .x), 
                  ends_with(paste0("_sim_p", lev, "_lagged")))
    
    # -----------------------------------------------------------------------
    # PREDECIR OUTCOME
    # -----------------------------------------------------------------------
    
    distritos_en_modelo <- unique(mc_data_completo$iddist)
    simulated_data_pred <- simulated_data %>% 
      filter(iddist %in% distritos_en_modelo)
    
    if (nrow(simulated_data_pred) == 0) {
      results_by_level[[lev]] <- NA
      next
    }
    
    pred_y <- tryCatch({
      predict(m_ya_boot, newdata = simulated_data_pred, type = "response")
    }, error = function(e) NULL)
    
    if (!is.null(pred_y)) {
      # Calcular promedio de casos predichos
      results_by_level[[lev]] <- mean(pred_y, na.rm = TRUE)
    } else {
      results_by_level[[lev]] <- NA
    }
  }
  
  # Retornar vector con resultado para cada nivel
  return(unlist(results_by_level))
}

# ==============================================================================
# FUNCIÓN WRAPPER PARA BOOTSTRAP PARALELO
# ==============================================================================

run_bootstrap_stochastic <- function(n_boot = 1000,
                                     intervention_levels = c(0, 0.25, 0.5, 0.75, 1),
                                     stochastic = TRUE,
                                     n_cores = parallel::detectCores() - 1,
                                     seed = 123) {
  
  require(parallel)
  require(doParallel)
  require(foreach)
  require(dplyr)
  require(lme4)
  
  set.seed(seed)
  
  cat("==================================================\n")
  cat("BOOTSTRAP CON INTERVENCIONES ESTOCÁSTICAS\n")
  cat("==================================================\n")
  cat("Configuración:\n")
  cat("  - Iteraciones:", n_boot, "\n")
  cat("  - Niveles de intervención:", length(intervention_levels), "\n")
  cat("  - Tipo:", ifelse(stochastic, "ESTOCÁSTICO", "DETERMINÍSTICO"), "\n")
  cat("  - Núcleos:", n_cores, "\n")
  cat("==================================================\n\n")
  
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  
  clusterExport(cl, c("malaria_data", "malaria_data_full", "m_ya", 
                      "list_conf", "no_update_vars", "year_seq", 
                      "distritos_con_casos",
                      "bootstrap_hybrid_gformula_stochastic"),
                envir = .GlobalEnv)
  
  clusterEvalQ(cl, {
    library(dplyr)
    library(lme4)
  })
  
  boot_results_list <- foreach(
    i = 1:n_boot,
    .packages = c("dplyr", "lme4"),
    .errorhandling = "pass"
  ) %dopar% {
    bootstrap_hybrid_gformula_stochastic(
      iter = i,
      intervention_levels = intervention_levels,
      stochastic = stochastic
    )
  }
  
  stopCluster(cl)
  
  cat("\n✓ Bootstrap completado\n")
  
  # Filtrar errores
  is_valid <- sapply(boot_results_list, function(x) is.numeric(x) && !all(is.na(x)))
  n_errors <- sum(!is_valid)
  
  if (n_errors > 0) {
    cat("⚠ Advertencia:", n_errors, "de", n_boot, "iteraciones fallaron\n")
  }
  
  if (sum(is_valid) == 0) {
    stop("Error: Todas las iteraciones fallaron.")
  }
  
  # Convertir a matriz
  boot_matrix <- do.call(rbind, boot_results_list[is_valid])
  colnames(boot_matrix) <- paste0("prob_", intervention_levels)
  
  # Calcular resumen
  boot_summary <- data.frame(
    intervention_prob = intervention_levels,
    mean_outcome = colMeans(boot_matrix, na.rm = TRUE),
    median_outcome = apply(boot_matrix, 2, median, na.rm = TRUE),
    sd_outcome = apply(boot_matrix, 2, sd, na.rm = TRUE),
    ci_lower = apply(boot_matrix, 2, quantile, 0.025, na.rm = TRUE),
    ci_upper = apply(boot_matrix, 2, quantile, 0.975, na.rm = TRUE),
    n_valid = colSums(!is.na(boot_matrix))
  )
  
  # Calcular efectos relativos al control (prob=0)
  if (intervention_levels[1] == 0) {
    baseline_mean <- boot_summary$mean_outcome[1]
    baseline_boot <- boot_matrix[, 1]  # Vector de valores bootstrap del control
    
    # Para cada nivel, calcular distribución bootstrap de diferencias y ratios
    diff_matrix <- sweep(boot_matrix, 1, baseline_boot, FUN = "-")
    ratio_matrix <- sweep(boot_matrix, 1, baseline_boot, FUN = "/")
    
    boot_summary <- boot_summary %>%
      mutate(
        # Diferencia vs control
        diff_vs_control = mean_outcome - baseline_mean,
        diff_ci_lower = apply(diff_matrix, 2, quantile, 0.025, na.rm = TRUE),
        diff_ci_upper = apply(diff_matrix, 2, quantile, 0.975, na.rm = TRUE),
        
        # Ratio vs control
        ratio_vs_control = mean_outcome / baseline_mean,
        ratio_median = apply(ratio_matrix, 2, median, na.rm = TRUE),
        ratio_ci_lower = apply(ratio_matrix, 2, quantile, 0.025, na.rm = TRUE),
        ratio_ci_upper = apply(ratio_matrix, 2, quantile, 0.975, na.rm = TRUE),
        
        # Significancia (si IC del ratio no incluye 1)
        ratio_significant = ifelse(ratio_ci_lower > 1 | ratio_ci_upper < 1, "Sí*", "No")
      )
  }
  
  return(list(
    boot_matrix = boot_matrix,
    boot_summary = boot_summary
  ))
}

# ==============================================================================
# EJEMPLOS DE USO
# ==============================================================================

# EJEMPLO 1: Intervenciones estocásticas (asignación aleatoria)
# "¿Qué pasa si tratamos al 0%, 25%, 50%, 75%, 100% de los distritos?"

results_stoc <- run_bootstrap_stochastic(
  n_boot = 500,
  intervention_levels = c(0, 0.25, 0.5, 0.75, 1),
  stochastic = TRUE,  # Asignación aleatoria
  n_cores = 8,
  seed = 123
)

# Ver resultados
print(results_stoc$boot_summary)

# Visualizar
library(ggplot2)

ggplot(results_stoc$boot_summary,
       aes(x = intervention_prob * 100, y = mean_outcome)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.3) +
  geom_line(size = 1, color = "steelblue") +
  geom_point(size = 3, color = "steelblue") +
  scale_x_continuous(breaks = seq(0, 100, 25)) +
  labs(
    x = "Porcentaje de distritos con intervención (%)",
    y = "Incidencia de malaria (casos promedio)",
    title = "Curva de intervención estocástica",
    subtitle = "Efecto de tratar diferentes proporciones de distritos"
  ) +
  theme_minimal()
# 
# # EJEMPLO 2: Intervenciones determinísticas (nivel continuo)
# # "¿Qué pasa si todos tienen 0%, 25%, 50%, 75%, 100% de deforestación?"
# 
# results_det <- run_bootstrap_stochastic(
#   n_boot = 500,
#   intervention_levels = seq(0, 1, by = 0.1),  # Más niveles
#   stochastic = FALSE,  # Todos con mismo nivel
#   n_cores = 8,
#   seed = 123
# )
# 
# # EJEMPLO 3: Comparar con clásico (0 vs 1)
# 
# results_classic <- run_bootstrap_stochastic(
#   n_boot = 1000,
#   intervention_levels = c(0, 1),
#   stochastic = FALSE,
#   n_cores = 8,
#   seed = 123
# )
# 
# # Extraer RR y diferencia
# summary_classic <- results_classic$boot_summary
# cat("Diferencia:", summary_classic$diff_vs_control[2], "\n")
# cat("Risk Ratio:", summary_classic$ratio_vs_control[2], "\n")