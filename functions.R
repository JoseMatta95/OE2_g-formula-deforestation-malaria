# Funciones

# 1 . SPILLOVERS  ========== 

# Función de spillover (la misma del script)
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


# 2. FUNCIÓN BOOTSTRAP HÍBRIDA ==========

bootstrap_hybrid_gformula <- function(iter) {
  
  ## PASO 1: BOOTSTRAP POR CLUSTERS (DISTRITOS)  ----
  
  distritos_unicos <- unique(malaria_data$iddist)
  n_distritos <- length(distritos_unicos)
  
  # Resamplear DISTRITOS con reemplazo
  index_boot <- sample(distritos_unicos, size = n_distritos, replace = TRUE)
  
  # Crear dataset bootstrap PRESERVANDO ESTRUCTURA TEMPORAL
  boot_data <- data.frame()
  for (y in year_seq) {
    sub_year <- malaria_data_full %>% filter(year == y)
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
  
  # FORZAR inclusión de distritos con casos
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
    rename_with(~ gsub("_sim_a1_lagged", "_lag", .x), ends_with("_sim_a1_lagged"))
  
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
    rename_with(~ gsub("_sim_a0_lagged", "_lag", .x), ends_with("_sim_a0_lagged"))
  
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



# 3. FUNCIÓN DE NATURAL COURSE ==========

validation_natural_course <- function() {
  
  cat("Ejecutando G-formula en curso natural (SIN intervención)...\n\n")
  
  # Usar datos ORIGINALES (no bootstrap)
  data_natural <- malaria_data_full
  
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
    rename_with(~ gsub("_sim_nat_lagged", "_lag", .x), ends_with("_sim_nat_lagged"))
  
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

