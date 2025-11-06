library(MASS)
library(lme4)
library(dplyr)

# ==============================================================================
# G-FORMULA PARA DATOS PANEL CON OUTCOME BINOMIAL NEGATIVA
# Para datos que YA tienen variables lag creadas
# ==============================================================================

gformula_panel_nb <- function(data, 
                              id_var = "district",
                              time_var = "year", 
                              exposure_var = "expo",
                              exposure_lag = "expo_lag",
                              outcome_var = "outcome",
                              time_varying_confounders,
                              time_varying_confounders_lag,
                              static_confounders = NULL,
                              baseline_covs = NULL,
                              offset_var = NULL,
                              intervention = c("always_exposed", "never_exposed"),
                              n_simulations = 1000,
                              use_random_effects = TRUE) {
  
  cat("=================================================================\n")
  cat("G-FORMULA CON BINOMIAL NEGATIVA\n")
  cat("=================================================================\n\n")
  
  # Verificar que los vectores de confusores tengan la misma longitud
  if (length(time_varying_confounders) != length(time_varying_confounders_lag)) {
    stop("Los vectores de confusores en t y t-1 deben tener la misma longitud")
  }
  
  # Ordenar datos
  data <- data %>% arrange(!!sym(id_var), !!sym(time_var))
  
  # Identificar tiempos únicos
  times <- sort(unique(data[[time_var]]))
  n_times <- length(times)
  
  # Combinar todos los confusores
  all_confounders <- c(time_varying_confounders, static_confounders)
  
  cat("Configuración:\n")
  cat("  - Distritos:", length(unique(data[[id_var]])), "\n")
  cat("  - Periodos de tiempo:", n_times, "\n")
  cat("  - Confusores time-varying (con feedback):", length(time_varying_confounders), "\n")
  cat("  - Confusores estáticos (sin feedback):", length(static_confounders), "\n")
  cat("  - Simulaciones Monte Carlo:", n_simulations, "\n")
  cat("  - Efectos aleatorios por distrito:", ifelse(use_random_effects, "SÍ", "NO"), "\n")
  cat("  - Offset (población):", ifelse(!is.null(offset_var), offset_var, "NO"), "\n\n")
  
  # ==============================================================================
  # PASO 1: AJUSTAR MODELOS
  # ==============================================================================
  
  cat("PASO 1: Ajustando modelos...\n")
  
  # Filtrar datos sin NAs en variables lag (quitar primer periodo)
  model_data <- data %>%
    filter(!is.na(!!sym(exposure_lag)))
  
  # 1a. Modelos para confusores time-varying
  confounder_models <- list()
  
  for (i in seq_along(time_varying_confounders)) {
    conf_t <- time_varying_confounders[i]
    conf_lag <- time_varying_confounders_lag[i]
    
    cat("  Modelando:", conf_t, "\n")
    
    # Construir fórmula
    formula_str <- paste0(conf_t, " ~ ", exposure_lag, " + ", 
                          paste(time_varying_confounders_lag, collapse = " + "))
    
    # Agregar confusores estáticos
    if (!is.null(static_confounders)) {
      formula_str <- paste0(formula_str, " + ", paste(static_confounders, collapse = " + "))
    }
    
    # Agregar baseline covariates
    if (!is.null(baseline_covs)) {
      formula_str <- paste0(formula_str, " + ", paste(baseline_covs, collapse = " + "))
    }
    
    # Determinar tipo de modelo
    if (length(unique(model_data[[conf_t]])) == 2) {
      # Binario: regresión logística
      confounder_models[[conf_t]] <- glm(as.formula(formula_str), 
                                         data = model_data, 
                                         family = binomial())
    } else {
      # Continuo: regresión lineal
      confounder_models[[conf_t]] <- lm(as.formula(formula_str), 
                                        data = model_data)
    }
  }
  
  # 1b. Modelo para exposición
  cat("  Modelando: exposición\n")
  
  expo_formula <- paste0(exposure_var, " ~ ", exposure_lag, " + ", 
                         paste(time_varying_confounders_lag, collapse = " + "))
  
  if (!is.null(static_confounders)) {
    expo_formula <- paste0(expo_formula, " + ", paste(static_confounders, collapse = " + "))
  }
  
  if (!is.null(baseline_covs)) {
    expo_formula <- paste0(expo_formula, " + ", paste(baseline_covs, collapse = " + "))
  }
  
  exposure_model <- glm(as.formula(expo_formula), 
                        data = model_data, 
                        family = binomial())
  
  # 1c. Modelo para outcome (Binomial Negativa)
  # Con exposure-confounder feedback: Y_t ~ A_{t-1} + L_{t-1} + baseline
  # NO incluir L_t porque son mediadores del efecto de A_{t-1}
  cat("  Modelando: outcome (Binomial Negativa)\n")
  cat("    Nota: Y_t ~ A_{t-1} + L_{t-1} + baseline (exposure-confounder feedback)\n")
  
  # Usar exposure_lag y confusores LAG
  outcome_formula <- paste0(outcome_var, " ~ ", exposure_lag, " + ",
                            paste(time_varying_confounders_lag, collapse = " + "))
  
  if (!is.null(static_confounders)) {
    outcome_formula <- paste0(outcome_formula, " + ", paste(static_confounders, collapse = " + "))
  }
  
  if (!is.null(baseline_covs)) {
    outcome_formula <- paste0(outcome_formula, " + ", paste(baseline_covs, collapse = " + "))
  }
  
  # Agregar offset si está especificado
  if (!is.null(offset_var)) {
    cat("    Incluyendo offset: log(", offset_var, ")\n")
    outcome_formula <- paste0(outcome_formula, " + offset(log(", offset_var, "))")
  }
  
  # Agregar efectos aleatorios por distrito si se solicita
  if (use_random_effects) {
    outcome_formula <- paste0(outcome_formula, " + (1|", id_var, ")")
    cat("    (Incluyendo efectos aleatorios por distrito)\n")
    outcome_model <- glmer.nb(as.formula(outcome_formula), data = data)
  } else {
    outcome_model <- glm.nb(as.formula(outcome_formula), data = data)
  }
  
  cat("\n  Modelos ajustados exitosamente.\n")
  
  # Obtener theta según tipo de modelo
  if (use_random_effects) {
    theta_val <- getME(outcome_model, "glmer.nb.theta")
    cat("  Theta (dispersión) del modelo Binomial Negativa:", round(theta_val, 4), "\n")
    cat("  SD de efectos aleatorios (distrito):", 
        round(sqrt(as.numeric(VarCorr(outcome_model)[[1]])), 4), "\n\n")
  } else {
    cat("  Theta (dispersión) del modelo Binomial Negativa:", 
        round(outcome_model$theta, 4), "\n\n")
  }
  
  # ==============================================================================
  # PASO 2: SIMULACIÓN MONTE CARLO
  # ==============================================================================
  
  cat("PASO 2: Simulación Monte Carlo...\n")
  
  # Obtener datos del primer tiempo
  initial_data <- data %>%
    filter(!!sym(time_var) == min(!!sym(time_var))) %>%
    select(!!sym(id_var), all_of(time_varying_confounders), 
           all_of(static_confounders), all_of(baseline_covs),
           if (!is.null(offset_var)) all_of(offset_var) else NULL)
  
  n_individuals <- nrow(initial_data)
  
  # Función para simular bajo un régimen
  simulate_regime <- function(regime) {
    
    outcomes_all_sims <- matrix(NA, nrow = n_individuals, ncol = n_simulations)
    
    for (sim in 1:n_simulations) {
      if (sim %% 200 == 0) cat("    Simulación", sim, "de", n_simulations, "\n")
      
      # Inicializar
      sim_data <- initial_data
      sim_data[[exposure_var]] <- if (regime == "always_exposed") 1 else 0
      
      # Iterar sobre tiempos (después del primero)
      for (t in 2:n_times) {
        
        # Preparar datos con valores lag (valores actuales se vuelven lag)
        lag_data <- sim_data
        names(lag_data)[names(lag_data) == exposure_var] <- exposure_lag
        
        for (i in seq_along(time_varying_confounders)) {
          names(lag_data)[names(lag_data) == time_varying_confounders[i]] <- 
            time_varying_confounders_lag[i]
        }
        
        # Simular confusores time-varying
        for (i in seq_along(time_varying_confounders)) {
          conf_t <- time_varying_confounders[i]
          model <- confounder_models[[conf_t]]
          
          if (inherits(model, "glm") && family(model)$family == "binomial") {
            # Binario
            prob <- predict(model, newdata = lag_data, type = "response")
            sim_data[[conf_t]] <- rbinom(n_individuals, 1, prob)
          } else {
            # Continuo
            pred_mean <- predict(model, newdata = lag_data)
            pred_sd <- sigma(model)
            sim_data[[conf_t]] <- rnorm(n_individuals, pred_mean, pred_sd)
          }
        }
        
        # Asignar exposición según régimen
        sim_data[[exposure_var]] <- if (regime == "always_exposed") 1 else 0
      }
      
      # Simular outcome al final
      # Y_t depende de A_{t-1} y L_{t-1}
      # Necesitamos usar los valores LAG de exposición y confusores
      pred_data_outcome <- sim_data
      
      # Crear variables lag para predicción del outcome
      pred_data_outcome[[exposure_lag]] <- sim_data[[exposure_var]]
      
      for (i in seq_along(time_varying_confounders)) {
        pred_data_outcome[[time_varying_confounders_lag[i]]] <- sim_data[[time_varying_confounders[i]]]
      }
      
      # El offset debe estar disponible en pred_data_outcome (ya está en sim_data)
      
      if (use_random_effects) {
        mu <- predict(outcome_model, newdata = pred_data_outcome, type = "response", 
                      re.form = NA)
        theta <- getME(outcome_model, "glmer.nb.theta")
      } else {
        mu <- predict(outcome_model, newdata = pred_data_outcome, type = "response")
        theta <- outcome_model$theta
      }
      
      outcomes_all_sims[, sim] <- rnegbin(n_individuals, mu = mu, theta = theta)
    }
    
    # Promediar sobre simulaciones
    mean_outcome_per_individual <- rowMeans(outcomes_all_sims)
    return(mean(mean_outcome_per_individual))
  }
  
  # Simular bajo cada régimen
  results <- list()
  
  if ("always_exposed" %in% intervention) {
    cat("\n  Régimen: Siempre expuesto\n")
    results$always_exposed <- simulate_regime("always_exposed")
  }
  
  if ("never_exposed" %in% intervention) {
    cat("\n  Régimen: Nunca expuesto\n")
    results$never_exposed <- simulate_regime("never_exposed")
  }
  
  # Calcular efectos causales
  if (all(c("always_exposed", "never_exposed") %in% intervention)) {
    results$risk_difference <- results$always_exposed - results$never_exposed
    results$risk_ratio <- results$always_exposed / results$never_exposed
  }
  
  cat("\n=================================================================\n")
  cat("RESULTADOS\n")
  cat("=================================================================\n")
  cat("E[Y|A=1] (siempre expuesto):", round(results$always_exposed, 4), "\n")
  cat("E[Y|A=0] (nunca expuesto):  ", round(results$never_exposed, 4), "\n")
  cat("Diferencia de Riesgos (RD): ", round(results$risk_difference, 4), "\n")
  cat("Razón de Riesgos (RR):      ", round(results$risk_ratio, 4), "\n")
  cat("=================================================================\n\n")
  
  return(list(
    results = results,
    models = list(
      confounders = confounder_models,
      exposure = exposure_model,
      outcome = outcome_model
    )
  ))
}

# ==============================================================================
# FUNCIÓN PARA BOOTSTRAP (INTERVALOS DE CONFIANZA)
# ==============================================================================

gformula_bootstrap <- function(data, n_boots = 500, ...) {
  
  cat("\n=================================================================\n")
  cat("BOOTSTRAP PARA INTERVALOS DE CONFIANZA\n")
  cat("=================================================================\n")
  cat("Número de bootstrap replicates:", n_boots, "\n\n")
  
  args <- list(...)
  n_districts <- length(unique(data[[args$id_var]]))
  boot_results <- matrix(NA, nrow = n_boots, ncol = 4)
  colnames(boot_results) <- c("E[Y|A=1]", "E[Y|A=0]", "RD", "RR")
  
  for (b in 1:n_boots) {
    if (b %% 50 == 0) cat("Bootstrap replicate", b, "de", n_boots, "\n")
    
    # Remuestrear distritos
    sampled_districts <- sample(unique(data[[args$id_var]]), 
                                n_districts, 
                                replace = TRUE)
    
    boot_data <- data.frame()
    for (i in seq_along(sampled_districts)) {
      dist_data <- data[data[[args$id_var]] == sampled_districts[i], ]
      dist_data[[args$id_var]] <- i
      boot_data <- rbind(boot_data, dist_data)
    }
    
    # Ejecutar g-formula
    tryCatch({
      result <- gformula_panel_nb(boot_data, ...)
      boot_results[b, 1] <- result$results$always_exposed
      boot_results[b, 2] <- result$results$never_exposed
      boot_results[b, 3] <- result$results$risk_difference
      boot_results[b, 4] <- result$results$risk_ratio
    }, error = function(e) {
      cat("  Error en bootstrap", b, "- saltando\n")
    })
  }
  
  # Calcular percentiles
  ci_results <- apply(boot_results, 2, function(x) {
    c(
      estimate = mean(x, na.rm = TRUE),
      lower_ci = quantile(x, probs = 0.025, na.rm = TRUE),
      upper_ci = quantile(x, probs = 0.975, na.rm = TRUE)
    )
  })
  
  cat("\n=================================================================\n")
  cat("INTERVALOS DE CONFIANZA (95%)\n")
  cat("=================================================================\n")
  print(round(t(ci_results), 4))
  cat("=================================================================\n\n")
  
  return(list(
    boot_samples = boot_results,
    ci = ci_results
  ))
}