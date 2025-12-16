# Funciones

# 1 . SPILLOVERS  ========== 

# Función de spillover (la misma del script) - categorical
calc_spillover_optimized <- function(data_sf, radio_km = 5) {
  
  cat("Calculando spillover con radio de", radio_km, "km usando buffers de polígonos...\n")
  
  if (st_is_longlat(data_sf)) {
    cat("Proyectando de coordenadas geográficas a UTM Zone 18S...\n")
    data_sf <- st_transform(data_sf, crs = 32718)
  }
  
  result <- data_sf %>%
    group_by(year) %>%
    group_modify(~ {
      buffers <- st_buffer(.x, dist = radio_km * 1000)
      vecindad <- st_intersects(buffers, .x, sparse = FALSE)
      diag(vecindad) <- FALSE
      
      cat("  Año", unique(.x$year), "- Vecinos encontrados:", 
          round(mean(rowSums(vecindad)), 1), "por distrito (promedio)\n")
      
      .x$prop_neighbors_deforested <- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) == 0) return(0)
        mean(.x$deforest_cat_lag[vecinos], na.rm = TRUE)
      })
      
      st_drop_geometry(.x)
    }) %>%
    ungroup()
  
  return(result)
}

  # Función de spillover (la misma del script) - continuous
  
calc_spillover_continuous <- function(data_sf, radio_km = 5, deforest_var = "deforest_km2_lag") {  # Variable SIN log
    
    cat("Calculando spillover CONTINUO con radio de", radio_km, "km...\n")
    cat("Variable de deforestación:", deforest_var, "\n")
    
    if (!deforest_var %in% names(data_sf)) {
      stop("Error: La variable '", deforest_var, "' no existe en los datos.")
    }
    
    if (st_is_longlat(data_sf)) {
      cat("Proyectando de coordenadas geográficas a UTM Zone 18S...\n")
      data_sf <- st_transform(data_sf, crs = 32718)
    }
    
    result <- data_sf %>%
      group_by(year) %>%
      group_modify(~ {
        buffers <- st_buffer(.x, dist = radio_km * 1000)
        vecindad <- st_intersects(buffers, .x, sparse = FALSE)
        diag(vecindad) <- FALSE
        
        cat("  Año", unique(.x$year), "- Vecinos encontrados:", 
            round(mean(rowSums(vecindad)), 1), "por distrito (promedio)\n")
        
        # Calcular PROMEDIO en escala NORMAL (km²)
        .x$mean_neighbors_km2 <- apply(vecindad, 1, function(vecinos) {
          if (sum(vecinos) == 0) {
            return(.x[[deforest_var]][which(!vecinos)[1]])
          }
          mean(.x[[deforest_var]][vecinos], na.rm = TRUE)
        })
        
        # Transformar a log para usar en el modelo
        .x$log_mean_neighbors_deforest <- log(.x$mean_neighbors_km2 + 1)
        
        # Estadísticas adicionales (en escala km²)
        .x$sd_neighbors_km2 <- apply(vecindad, 1, function(vecinos) {
          if (sum(vecinos) <= 1) return(0)
          sd(.x[[deforest_var]][vecinos], na.rm = TRUE)
        })
        
        .x$max_neighbors_km2 <- apply(vecindad, 1, function(vecinos) {
          if (sum(vecinos) == 0) return(NA)
          max(.x[[deforest_var]][vecinos], na.rm = TRUE)
        })
        
        .x$n_neighbors <- rowSums(vecindad)
        
        st_drop_geometry(.x)
      }) %>%
      ungroup()
    
    # Reportar estadísticas
    cat("\n=== RESUMEN DE SPILLOVER ===\n")
    cat("Promedio de vecinos por distrito:", mean(result$n_neighbors, na.rm = TRUE), "\n")
    cat("Rango de mean_neighbors_km2:", 
        round(min(result$mean_neighbors_km2, na.rm = TRUE), 2), "a",
        round(max(result$mean_neighbors_km2, na.rm = TRUE), 2), "km²\n")
    cat("Rango de log_mean_neighbors_deforest:", 
        round(min(result$log_mean_neighbors_deforest, na.rm = TRUE), 3), "a",
        round(max(result$log_mean_neighbors_deforest, na.rm = TRUE), 3), "\n")
    
    return(result)
  }


# 2. FUNCIÓN BOOTSTRAP HÍBRIDA ==========

bootstrap_hybrid_gformula <- function(data, iter, seed = NULL) {
    
    # Si el usuario proporciona una semilla, usarla para reproducibilidad
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    # Guardar copia de datos completos
    data_full <- data
    
    # Filtrar a filas usadas por m_ya (sin NAs en las variables del modelo)
    rows_used <- as.numeric(rownames(model.frame(m_ya)))
    data_filtered <- data[rows_used, ]
    
    # Crear secuencia de años a partir de los datos completos
    year_seq <- sort(unique(data_full$year))
    
    ## PASO 1: BOOTSTRAP POR CLUSTERS (DISTRITOS)  ----
    
    # Usar datos FILTRADOS para obtener distritos únicos (los que tienen datos válidos en m_ya)
    distritos_unicos <- unique(data_filtered$iddist)
    n_distritos <- length(distritos_unicos)
    
    # Resamplear DISTRITOS con reemplazo
    index_boot <- sample(distritos_unicos, size = n_distritos, replace = TRUE)
    
    # Crear dataset bootstrap PRESERVANDO ESTRUCTURA TEMPORAL
    # Usar datos COMPLETOS para tener todos los años
    boot_data <- data.frame()
    for (y in year_seq) {
      sub_year <- data_full %>% filter(year == y)
      # Tomar solo los distritos seleccionados
      sub_boot <- sub_year %>% filter(iddist %in% index_boot)
      boot_data <- rbind(boot_data, sub_boot)
    }
    
    # Asignar ID único a cada fila para tracking
    boot_data$row_id <- 1:nrow(boot_data)
    
    # ========== PASO 2: MONTE CARLO OVER-SAMPLING ==========
    
    # Sobre-muestrear a 10,000 distritos (o el máximo posible)
    n_mc <- min(10000, n_distritos * 200)  # No exceder un límite razonable
    
    # Sample distritos para MC
    index_mc <- sample(unique(boot_data$iddist), size = n_mc, replace = TRUE)
    
    # FORZAR inclusión de distritos con casos (usar datos completos)
    distritos_con_casos <- unique(data_full$iddist[data_full$malaria_cases > 0])
    distritos_faltantes <- setdiff(distritos_con_casos, index_mc)
    if (length(distritos_faltantes) > 0) {
      index_mc <- c(index_mc, distritos_faltantes)
    }
    
    # Crear dataset MC
    mc_data <- data.frame()
    for (y in year_seq) {
      sub_year <- boot_data %>% filter(year == y)
      sub_mc <- sub_year %>% filter(iddist %in% index_mc)
      mc_data <- rbind(mc_data, sub_mc)
    }
    
    mc_data$mc_id <- 1:nrow(mc_data)
    
    if (nrow(mc_data) < 100) {
      return(c(NA, NA))
    }
    
    # ========== PASO 3: RE-AJUSTAR MODELO OUTCOME ==========
    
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
      return(c(NA, NA))
    }
    
    # ========== PASO 4: G-FORMULA CON SPILLOVER ==========
    
    sim_data_a1 <- list()
    sim_data_a0 <- list()
    
    for (i in year_seq) {
      data_year <- mc_data %>% filter(year == i)
      
      if (nrow(data_year) == 0) next
      
      if (i > min(year_seq)) {
        data_prev_a1 <- sim_data_a1[[as.character(i - 1)]] %>% 
          select(iddist, ends_with("_sim_a1"))
        data_prev_a0 <- sim_data_a0[[as.character(i - 1)]] %>% 
          select(iddist, ends_with("_sim_a0"))
        
        data_a1 <- left_join(data_year, data_prev_a1, by = "iddist")
        data_a0 <- left_join(data_year, data_prev_a0, by = "iddist")
      } else {
        data_a1 <- data_year
        data_a0 <- data_year
      }
      
      # Fijar tratamiento Y SPILLOVER
      # Escenario A=1: Todos deforestados + vecinos deforestados
      data_a1 <- data_a1 %>% 
        mutate(
          deforest_cat_lag = 1,
          prop_neighbors_deforested = 1
        )
      
      # Escenario A=0: Nadie deforestado + vecinos no deforestados
      data_a0 <- data_a0 %>% 
        mutate(
          deforest_cat_lag = 0,
          prop_neighbors_deforested = 0
        )
      
      # Simular confundidores
      for (f in list_conf) {
        conf_name <- all.vars(f)[1]
        
        # Escenario A=1
        var_name_a1 <- paste0(conf_name, "_sim_a1")
        f_a1 <- f
        if (i > min(year_seq)) {
          outcome <- all.vars(f_a1)[1]
          predictors <- all.vars(f_a1)[-1]
          predictors_updated <- ifelse(predictors %in% no_update_vars,
                                       predictors,
                                       gsub("_lag", "_sim_a1", predictors))
          f_a1 <- as.formula(paste(outcome, "~", paste(predictors_updated, collapse = " + ")))
        }
        
        m_a1 <- tryCatch({
          glm(f_a1, data = data_a1, control = glm.control(maxit = 100, epsilon = 1e-6))
        }, error = function(e) NULL)
        
        if (!is.null(m_a1)) {
          mu_a1 <- predict(m_a1, newdata = data_a1)
          sigma_a1 <- sigma(m_a1)
          data_a1[[var_name_a1]] <- suppressWarnings(rnorm(nrow(data_a1), mu_a1, sigma_a1))
        }
        
        # Escenario A=0
        var_name_a0 <- paste0(conf_name, "_sim_a0")
        f_a0 <- f
        if (i > min(year_seq)) {
          outcome <- all.vars(f_a0)[1]
          predictors <- all.vars(f_a0)[-1]
          predictors_updated <- ifelse(predictors %in% no_update_vars,
                                       predictors,
                                       gsub("_lag", "_sim_a0", predictors))
          f_a0 <- as.formula(paste(outcome, "~", paste(predictors_updated, collapse = " + ")))
        }
        
        m_a0 <- tryCatch({
          glm(f_a0, data = data_a0, control = glm.control(maxit = 100, epsilon = 1e-6))
        }, error = function(e) NULL)
        
        if (!is.null(m_a0)) {
          mu_a0 <- predict(m_a0, newdata = data_a0)
          sigma_a0 <- sigma(m_a0)
          data_a0[[var_name_a0]] <- suppressWarnings(rnorm(nrow(data_a0), mu_a0, sigma_a0))
        }
      }
      
      sim_data_a1[[as.character(i)]] <- data_a1
      sim_data_a0[[as.character(i)]] <- data_a0
    }
    
    # ========== PASO 5: POST-PROCESAMIENTO ==========
    
    if (length(sim_data_a1) == 0) return(c(NA, NA))
    
    simulated_data_a1_boot <- bind_rows(sim_data_a1) %>%
      group_by(iddist) %>%
      arrange(year) %>%
      select(year, iddist, pop_landscan, malaria_cases, 
             deforest_cat_lag, prop_neighbors_deforested,
             ends_with("_sim_a1"),
             area_oil_km2, protected_area_total, prop_area_ethnicity,
             total_miningkm2_lag, areakm2_logging_cum_lag, prop_urbanization_lag, 
             edu_prop_lag, wi_prop_lag) %>%
      mutate(
        across(.cols = ends_with("_sim_a1"), 
               .fns = ~coalesce(lag(.x), .x), 
               .names = "{.col}_lagged")
      ) %>%
      ungroup() %>%
      select(-ends_with("_sim_a1")) %>%
      rename_with(~ gsub("_sim_a1_lagged", "_lag", .x), ends_with("_sim_a1_lagged")) %>%
      
      # CREAR TÉRMINOS CUADRÁTICOS
      mutate(
        edu_prop_lag_sq = edu_prop_lag^2,
        wi_prop_lag_sq = wi_prop_lag^2,
        evi_dist_lag_sq = evi_dist_lag^2,
        spei_24_dist_lag_sq = spei_24_dist_lag^2
      )
    
    simulated_data_a0_boot <- bind_rows(sim_data_a0) %>%
      group_by(iddist) %>%
      arrange(year) %>%
      select(year, iddist, pop_landscan, malaria_cases, 
             deforest_cat_lag, prop_neighbors_deforested,
             ends_with("_sim_a0"),
             area_oil_km2, protected_area_total, prop_area_ethnicity,
             total_miningkm2_lag, areakm2_logging_cum_lag, prop_urbanization_lag, 
             edu_prop_lag, wi_prop_lag) %>%
      mutate(
        across(.cols = ends_with("_sim_a0"), 
               .fns = ~coalesce(lag(.x), .x), 
               .names = "{.col}_lagged")
      ) %>%
      ungroup() %>%
      select(-ends_with("_sim_a0")) %>%
      rename_with(~ gsub("_sim_a0_lagged", "_lag", .x), ends_with("_sim_a0_lagged")) %>%
      
      # CREAR TÉRMINOS CUADRÁTICOS
      mutate(
        edu_prop_lag_sq = edu_prop_lag^2,
        wi_prop_lag_sq = wi_prop_lag^2,
        evi_dist_lag_sq = evi_dist_lag^2,
        spei_24_dist_lag_sq = spei_24_dist_lag^2
      )
    
    # ========== PASO 6: PREDECIR Y CALCULAR EFECTO ==========
    
    distritos_en_modelo <- unique(mc_data_completo$iddist)
    
    simulated_data_a1_boot_pred <- simulated_data_a1_boot %>% 
      filter(iddist %in% distritos_en_modelo)
    simulated_data_a0_boot_pred <- simulated_data_a0_boot %>% 
      filter(iddist %in% distritos_en_modelo)
    
    if (nrow(simulated_data_a1_boot_pred) == 0) return(c(NA, NA))
    
    pred_y_a1_boot <- tryCatch({
      predict(m_ya_boot, newdata = simulated_data_a1_boot_pred, type = "response")
    }, error = function(e) NULL)
    
    pred_y_a0_boot <- tryCatch({
      predict(m_ya_boot, newdata = simulated_data_a0_boot_pred, type = "response")
    }, error = function(e) NULL)
    
    if (is.null(pred_y_a1_boot) || is.null(pred_y_a0_boot)) return(c(NA, NA))
    
    effect_diff <- mean(pred_y_a1_boot, na.rm = TRUE) - mean(pred_y_a0_boot, na.rm = TRUE)
    effect_ratio <- mean(pred_y_a1_boot, na.rm = TRUE) / mean(pred_y_a0_boot, na.rm = TRUE)
    
    return(c(effect_diff, effect_ratio))
  }
  
bootstrap_hybrid_gformula_continuous <- function(data, model, deforest_values, 
                                       list_conf, no_update_vars,
                                       iter, seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed + iter)
  }
  
  data_full <- data
  rows_used <- as.numeric(rownames(model.frame(model)))
  data_filtered <- data[rows_used, ]
  year_seq <- sort(unique(data_full$year))
  
  ## ============================================================================
  ## PASO 1-2-3: BOOTSTRAP + MC + RE-AJUSTE (igual que antes)
  ## ============================================================================
  
  distritos_unicos <- unique(data_filtered$iddist)
  n_distritos <- length(distritos_unicos)
  index_boot <- sample(distritos_unicos, size = n_distritos, replace = TRUE)
  
  boot_data <- data.frame()
  for (y in year_seq) {
    sub_year <- data_full %>% filter(year == y)
    sub_boot <- sub_year %>% filter(iddist %in% index_boot)
    boot_data <- rbind(boot_data, sub_boot)
  }
  
  n_mc <- min(10000, n_distritos * 200)
  index_mc <- sample(unique(boot_data$iddist), size = n_mc, replace = TRUE)
  
  distritos_con_casos <- unique(data_full$iddist[data_full$malaria_cases > 0])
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
  
  if (nrow(mc_data) < 100) {
    return(rep(NA, length(deforest_values)))
  }
  
  mc_data_completo <- mc_data %>% filter(!is.na(malaria_cases))
  
  model_boot <- tryCatch({
    if (inherits(model, "lmerMod") || inherits(model, "glmerMod")) {
      suppressWarnings(
        update(model, 
               data = mc_data_completo,
               control = lmerControl(optCtrl = list(maxfun = 1e6)))
      )
    } else {
      update(model, data = mc_data_completo)
    }
  }, error = function(e) NULL)
  
  if (is.null(model_boot)) {
    return(rep(NA, length(deforest_values)))
  }
  
  ## ============================================================================
  ## PASO 4: COPIAR EXACTAMENTE EL CÓDIGO DEL DOCUMENTO 6
  ## ============================================================================
  
  sim_data_list <- list()
  
  # Loop por años
  for (i in year_seq) {
    
    data_year <- mc_data %>% filter(year == i)
    
    # Inicializar lista para este año
    sim_data_list[[as.character(i)]] <- list()
    
    # Loop por niveles de deforestación
    for (idx in seq_along(deforest_values)) {
      
      deforest_val <- deforest_values[idx]
      
      # Si no es el primer año, unir simulaciones del año anterior
      if (i > min(as.numeric(as.character(year_seq)))) {
        
        data_prev <- sim_data_list[[as.character(i - 1)]][[idx]] %>% 
          dplyr::select(iddist, ends_with(paste0("_sim_d", idx)))
        
        data_scenario <- left_join(data_year, data_prev, by = "iddist")
        
      } else {
        data_scenario <- data_year
      }
      
      # INTERVENCIÓN: FIJAR EXPOSICIÓN
      data_scenario <- data_scenario %>% 
        mutate(
          log_deforest_km2_lag = deforest_val,
          log_mean_neighbors_deforest = deforest_val
        )
      
      # SIMULAR CONFUNDIDORES
      for (f in list_conf) {
        
        conf_name <- all.vars(f)[1]
        var_name_sim <- paste0(conf_name, "_sim_d", idx)
        
        f_scenario <- f
        
        if (i > min(as.numeric(as.character(year_seq)))) {
          outcome <- all.vars(f_scenario)[1]
          predictors <- all.vars(f_scenario)[-1]
          
          predictors_updated <- sapply(predictors, function(p) {
            if (p %in% no_update_vars) {
              return(p)
            } else {
              return(gsub("_lag", paste0("_sim_d", idx), p))
            }
          })
          
          f_scenario <- as.formula(paste(outcome, "~", 
                                         paste(predictors_updated, collapse = " + ")))
        }
        
        # Ajustar modelo y simular
        m_scenario <- tryCatch({
          glm(formula = f_scenario, data = data_scenario,
              control = glm.control(maxit = 100, epsilon = 1e-6))
        }, error = function(e) NULL)
        
        if (!is.null(m_scenario)) {
          mu_scenario <- predict(m_scenario, newdata = data_scenario)
          sigma_scenario <- sigma(m_scenario)
          
          data_scenario[[var_name_sim]] <- rnorm(nrow(data_scenario), 
                                                 mu_scenario, 
                                                 sigma_scenario)
        }
      }
      
      # Guardar este escenario
      sim_data_list[[as.character(i)]][[idx]] <- data_scenario
    }
  }
  
  ## ============================================================================
  ## PASO 5: COMBINAR Y PREDECIR (IGUAL QUE DOCUMENTO 6)
  ## ============================================================================
  
  # Combinar todos los años y escenarios
  sim_data_all <- bind_rows(
    lapply(year_seq, function(yr) {
      bind_rows(
        lapply(seq_along(deforest_values), function(idx) {
          sim_data_list[[as.character(yr)]][[idx]] %>%
            mutate(
              deforest_level = deforest_values[idx],
              deforest_km2 = exp(deforest_values[idx]) - 1,
              scenario_id = idx
            )
        })
      )
    })
  )
  
  # Vector para guardar resultados por nivel
  mean_cases_by_level <- rep(NA, length(deforest_values))
  
  # Para cada nivel, predecir
  for (idx in seq_along(deforest_values)) {
    
    data_scenario <- sim_data_all %>% filter(scenario_id == idx)
    
    # Renombrar variables simuladas: _sim_d{idx} -> _lag
    data_for_prediction <- data_scenario
    sim_vars <- grep(paste0("_sim_d", idx, "$"), names(data_scenario), value = TRUE)
    
    for (var in sim_vars) {
      original_name <- gsub(paste0("_sim_d", idx, "$"), "_lag", var)
      data_for_prediction[[original_name]] <- data_scenario[[var]]
    }
    
    # Predecir
    lambda <- tryCatch({
      predict(model_boot, newdata = data_for_prediction, type = "response", 
              allow.new.levels = TRUE)
    }, error = function(e) NULL)
    
    if (!is.null(lambda)) {
      mean_cases_by_level[idx] <- mean(lambda, na.rm = TRUE)
    }
  }
  
  return(mean_cases_by_level)
}

# ==============================================================================
# WRAPPER PARA EJECUTAR EN PARALELO
# ==============================================================================

run_bootstrap_v2 <- function(data, model, deforest_values,
                             list_conf, no_update_vars,
                             n_boot = 1000,
                             n_cores = parallel::detectCores() - 1,
                             seed = 123) {
  
  require(parallel)
  require(doParallel)
  require(foreach)
  
  set.seed(seed)
  
  cat("==================================================\n")
  cat("BOOTSTRAP DOSIS-RESPUESTA V2\n")
  cat("==================================================\n")
  cat("Configuración:\n")
  cat("  - Iteraciones:", n_boot, "\n")
  cat("  - Niveles:", length(deforest_values), "\n")
  cat("  - Núcleos:", n_cores, "\n")
  cat("==================================================\n\n")
  
  cat("Ejecutando prueba (1 iteración)...\n")
  test_result <- tryCatch({
    bootstrap_dose_response_v2(
      data = data,
      model = model,
      deforest_values = deforest_values,
      list_conf = list_conf,
      no_update_vars = no_update_vars,
      iter = 1,
      seed = seed
    )
  }, error = function(e) {
    cat("\n❌ ERROR:\n")
    print(e)
    return(NULL)
  })
  
  if (is.null(test_result) || all(is.na(test_result))) {
    stop("La prueba falló.")
  }
  
  cat("✓ Prueba exitosa!\n\n")
  
  cat("Iniciando", n_boot, "iteraciones bootstrap...\n")
  cat("Esto puede tomar varias horas. Por favor espere.\n\n")
  
  # Iniciar contador de tiempo
  tiempo_inicio <- Sys.time()
  
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  
  clusterExport(cl, c("data", "model", "deforest_values", 
                      "list_conf", "no_update_vars",
                      "bootstrap_dose_response_v2"),
                envir = environment())
  
  clusterEvalQ(cl, {
    library(dplyr)
    library(lme4)
  })
  
  boot_results_list <- foreach(
    i = 1:n_boot,
    .packages = c("dplyr", "lme4"),
    .errorhandling = "pass"
  ) %dopar% {
    
    result <- bootstrap_dose_response_v2(
      data = data,
      model = model,
      deforest_values = deforest_values,
      list_conf = list_conf,
      no_update_vars = no_update_vars,
      iter = i,
      seed = seed
    )
    
    # Progreso cada 10% de las iteraciones
    if (i %% max(1, floor(n_boot / 10)) == 0) {
      pct <- round((i / n_boot) * 100, 1)
      message(sprintf("✓ Completado: %d/%d (%.1f%%)", i, n_boot, pct))
    }
    
    return(result)
  }
  
  stopCluster(cl)
  
  # Calcular tiempo total
  tiempo_total <- as.numeric(difftime(Sys.time(), tiempo_inicio, units = "mins"))
  
  cat("\n\n✓ Bootstrap completado\n")
  cat(sprintf("Tiempo total: %.1f minutos (%.2f horas)\n", 
              tiempo_total, tiempo_total / 60))
  
  is_valid <- sapply(boot_results_list, function(x) is.numeric(x) && !all(is.na(x)))
  n_valid <- sum(is_valid)
  n_failed <- sum(!is_valid)
  success_rate <- (n_valid / n_boot) * 100
  
  if (n_failed > 0) {
    cat(sprintf("⚠ Advertencia: %d de %d iteraciones fallaron (%.1f%% éxito)\n", 
                n_failed, n_boot, success_rate))
  } else {
    cat(sprintf("✓ Todas las iteraciones exitosas (100%% éxito)\n"))
  }
  
  if (sum(is_valid) == 0) {
    stop("Todas las iteraciones fallaron.")
  }
  
  boot_matrix <- do.call(rbind, boot_results_list[is_valid])
  
  boot_summary <- data.frame(
    deforest_level_log = deforest_values,
    deforest_km2 = exp(deforest_values) - 1,
    mean_cases = colMeans(boot_matrix, na.rm = TRUE),
    ci_lower = apply(boot_matrix, 2, quantile, 0.025, na.rm = TRUE),
    ci_upper = apply(boot_matrix, 2, quantile, 0.975, na.rm = TRUE)
  )
  
  cat("Iteraciones válidas:", sum(is_valid), "/", n_boot, "\n\n")
  
  # Estadísticas de tiempo
  tiempo_por_iter <- tiempo_total / n_boot
  cat(sprintf("Tiempo promedio por iteración: %.2f segundos\n", tiempo_por_iter * 60))
  cat("==================================================\n\n")
  
  return(list(
    boot_matrix = boot_matrix,
    boot_summary = boot_summary,
    n_boot = n_boot,
    n_valid = n_valid,
    success_rate = success_rate,
    tiempo_minutos = tiempo_total,
    tiempo_por_iter_segundos = tiempo_por_iter * 60
  ))
}
# 3. FUNCIÓN DE NATURAL COURSE ==========

validation_natural_course <- function(data, seed = NULL) {
    
    # Si el usuario proporciona una semilla, usarla para reproducibilidad
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    # Usar datos completos para validación del curso natural
    data_natural <- data
    
    # Crear secuencia de años a partir de los datos
    year_seq <- sort(unique(data$year))
    
    # Lista para almacenar simulaciones por año
    sim_data_natural <- list()
    
    # Loop por años
    for (i in year_seq) {
      
      #cat("Procesando año", i, "...\n")
      
      # Filtrar datos del año actual
      data_year <- data_natural %>% filter(year == i)
      
      # Si NO es el primer año, unir con simulaciones del año anterior
      if (i > min(year_seq)) {
        data_prev <- sim_data_natural[[as.character(i - 1)]] %>% 
          select(iddist, ends_with("_sim_nat"))
        
        data_year <- left_join(data_year, data_prev, by = "iddist")
      }
      
      # ========== CRÍTICO: NO FIJAR TRATAMIENTO ==========
      # A diferencia de la intervención, aquí usamos valores OBSERVADOS
      # deforest_cat_lag = data_year$deforest_cat_lag (no se modifica)
      # prop_neighbors_deforested = data_year$prop_neighbors_deforested (no se modifica)
      
      # Simular confundidores usando valores OBSERVADOS de A
      for (f in list_conf) {
        conf_name <- all.vars(f)[1]
        var_name_nat <- paste0(conf_name, "_sim_nat")
        
        # Fórmula del confundidor
        f_nat <- f
        
        # Si no es el primer año, actualizar predictores
        if (i > min(year_seq)) {
          outcome <- all.vars(f_nat)[1]
          predictors <- all.vars(f_nat)[-1]
          
          # Reemplazar _lag con _sim_nat para usar valores simulados del año anterior
          predictors_updated <- ifelse(predictors %in% no_update_vars,
                                       predictors,
                                       gsub("_lag", "_sim_nat", predictors))
          
          f_nat <- as.formula(paste(outcome, "~", paste(predictors_updated, collapse = " + ")))
        }
        
        # Ajustar modelo del confundidor
        m_nat <- tryCatch({
          glm(f_nat, data = data_year, control = glm.control(maxit = 100, epsilon = 1e-6))
        }, error = function(e) {
          cat("  Warning: No se pudo ajustar modelo para", conf_name, "en año", i, "\n")
          return(NULL)
        })
        
        # Predecir y simular
        if (!is.null(m_nat)) {
          mu_nat <- predict(m_nat, newdata = data_year)
          sigma_nat <- sigma(m_nat)
          data_year[[var_name_nat]] <- suppressWarnings(rnorm(nrow(data_year), mu_nat, sigma_nat))
        }
      }
      
      # Guardar datos simulados del año
      sim_data_natural[[as.character(i)]] <- data_year
    }
    
    cat("\nSimulación completada. Procesando resultados...\n")
    
    # ========== POST-PROCESAMIENTO ==========
    
    simulated_data_natural <- bind_rows(sim_data_natural) %>%
      group_by(iddist) %>%
      arrange(year) %>%
      select(year, iddist, malaria_cases, deforest_cat_lag, prop_neighbors_deforested,
             ends_with("_sim_nat"),
             pop_landscan, area_oil_km2, protected_area_total, prop_area_ethnicity,
             total_miningkm2_lag, areakm2_logging_cum_lag, prop_urbanization_lag, 
             edu_prop_lag, wi_prop_lag) %>%
      mutate(
        across(.cols = ends_with("_sim_nat"), 
               .fns = ~coalesce(lag(.x), .x), 
               .names = "{.col}_lagged")
      ) %>%
      ungroup() %>%
      select(-ends_with("_sim_nat")) %>%
      rename_with(~ gsub("_sim_nat_lagged", "_lag", .x), ends_with("_sim_nat_lagged")) %>%
      
      # CREAR VARIABLES CUADRÁTICAS (después del renombrado)
      mutate(
        edu_prop_lag_sq = edu_prop_lag^2,
        wi_prop_lag_sq = wi_prop_lag^2,
        evi_dist_lag_sq = evi_dist_lag^2,
        spei_24_dist_lag_sq = spei_24_dist_lag^2
      )
    
    # ========== PREDECIR OUTCOME ==========
    
    cat("Prediciendo outcome con m_ya...\n")
    
    pred_y_natural <- tryCatch({
      predict(m_ya, newdata = simulated_data_natural, type = "response")
    }, error = function(e) {
      cat("Error al predecir:", e$message, "\n")
      return(NULL)
    })
    
    if (is.null(pred_y_natural)) {
      stop("No se pudo predecir outcome. Verifica tu modelo m_ya.")
    }
    
    # ========== COMPARAR CON OBSERVADO ==========
    
    comparison <- data.frame(
      year = simulated_data_natural$year,
      iddist = simulated_data_natural$iddist,
      observed = simulated_data_natural$malaria_cases,
      predicted = pred_y_natural
    )
    
    return(comparison)
  }


validation_natural_course_continuous <- function(data, seed = NULL) {
  
  # Si el usuario proporciona una semilla, usarla para reproducibilidad
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Usar datos completos para validación del curso natural
  data_natural <- data
  
  # Crear secuencia de años a partir de los datos
  year_seq <- sort(unique(data$year))
  
  # Lista para almacenar simulaciones por año
  sim_data_natural <- list()
  
  # Loop por años
  for (i in year_seq) {
    
    # Filtrar datos del año actual
    data_year <- data_natural %>% filter(year == i)
    
    # Si NO es el primer año, unir con simulaciones del año anterior
    if (i > min(year_seq)) {
      data_prev <- sim_data_natural[[as.character(i - 1)]] %>% 
        select(iddist, ends_with("_sim_nat"))
      
      data_year <- left_join(data_year, data_prev, by = "iddist")
    }
    
    # ========== CRÍTICO: NO FIJAR TRATAMIENTO (CURSO NATURAL) ==========
    # A diferencia de la intervención, aquí usamos valores OBSERVADOS
    # Variables de exposición continua:
    #   - log_deforest_km2_lag = data_year$log_deforest_km2_lag (no se modifica)
    #   - mean_neighbors_km2 = data_year$mean_neighbors_km2 (no se modifica)
    
    # Simular confundidores usando valores OBSERVADOS de A
    for (f in list_conf) {
      conf_name <- all.vars(f)[1]
      var_name_nat <- paste0(conf_name, "_sim_nat")
      
      # Fórmula del confundidor
      f_nat <- f
      
      # Si no es el primer año, actualizar predictores
      if (i > min(year_seq)) {
        outcome <- all.vars(f_nat)[1]
        predictors <- all.vars(f_nat)[-1]
        
        # Reemplazar _lag con _sim_nat para usar valores simulados del año anterior
        predictors_updated <- ifelse(predictors %in% no_update_vars,
                                     predictors,
                                     gsub("_lag", "_sim_nat", predictors))
        
        f_nat <- as.formula(paste(outcome, "~", paste(predictors_updated, collapse = " + ")))
      }
      
      # Ajustar modelo del confundidor
      m_nat <- tryCatch({
        glm(f_nat, data = data_year, control = glm.control(maxit = 100, epsilon = 1e-6))
      }, error = function(e) {
        cat("  Warning: No se pudo ajustar modelo para", conf_name, "en año", i, "\n")
        return(NULL)
      })
      
      # Predecir y simular
      if (!is.null(m_nat)) {
        mu_nat <- predict(m_nat, newdata = data_year)
        sigma_nat <- sigma(m_nat)
        data_year[[var_name_nat]] <- suppressWarnings(rnorm(nrow(data_year), mu_nat, sigma_nat))
      }
    }
    
    # Guardar datos simulados del año
    sim_data_natural[[as.character(i)]] <- data_year
  }
  
  cat("\nSimulación completada. Procesando resultados...\n")
  
  # ========== POST-PROCESAMIENTO ==========
  
  simulated_data_natural <- bind_rows(sim_data_natural) %>%
    group_by(iddist) %>%
    arrange(year) %>%
    # ACTUALIZADO: Incluir variables de exposición continua y spillover continuo
    select(year, iddist, malaria_cases, 
           log_deforest_km2_lag,      # Exposición continua (log)
           mean_neighbors_km2,        # Spillover continuo
           ends_with("_sim_nat"),
           pop_landscan, area_oil_km2, protected_area_total, prop_area_ethnicity,
           total_miningkm2_lag, areakm2_logging_cum_lag, prop_urbanization_lag, 
           edu_prop_lag, wi_prop_lag) %>%
    mutate(
      across(.cols = ends_with("_sim_nat"), 
             .fns = ~coalesce(lag(.x), .x), 
             .names = "{.col}_lagged")
    ) %>%
    ungroup() %>%
    select(-ends_with("_sim_nat")) %>%
    rename_with(~ gsub("_sim_nat_lagged", "_lag", .x), ends_with("_sim_nat_lagged")) %>%
    
    # CREAR VARIABLES CUADRÁTICAS (después del renombrado)
    mutate(
      edu_prop_lag_sq = edu_prop_lag^2,
      wi_prop_lag_sq = wi_prop_lag^2,
      evi_dist_lag_sq = evi_dist_lag^2,
      spei_24_dist_lag_sq = spei_24_dist_lag^2
    )
  
  # ========== PREDECIR OUTCOME CON MODELO CONTINUO ==========
  
  cat("Prediciendo outcome con m_yc (modelo continuo)...\n")
  
  pred_y_natural <- tryCatch({
    predict(m_yc, newdata = simulated_data_natural, type = "response")
  }, error = function(e) {
    cat("Error al predecir:", e$message, "\n")
    return(NULL)
  })
  
  if (is.null(pred_y_natural)) {
    stop("No se pudo predecir outcome. Verifica tu modelo m_yc.")
  }
  
  # ========== COMPARAR CON OBSERVADO ==========
  
  comparison <- data.frame(
    year = simulated_data_natural$year,
    iddist = simulated_data_natural$iddist,
    observed = simulated_data_natural$malaria_cases,
    predicted = pred_y_natural
  )
  
  return(comparison)
}
