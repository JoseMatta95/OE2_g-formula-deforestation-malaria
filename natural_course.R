# ========== VALIDACIÓN: CURSO NATURAL (NATURAL COURSE) ==========
# Este script valida si el modelo puede reproducir los datos observados
# SIN intervenir (dejar que A tome sus valores reales)

library(dplyr)
library(lme4)

cat("=== INICIANDO VALIDACIÓN: CURSO NATURAL ===\n\n")

# ========== VERIFICACIONES PREVIAS ==========

cat("Verificando que existen los objetos necesarios...\n")
stopifnot(exists("m_ya"), 
          exists("malaria_data_full"),
          exists("list_conf"),
          exists("no_update_vars"))

cat("✓ Todos los objetos necesarios están disponibles\n\n")

# ========== PARÁMETROS ==========

malaria_data_full<- malaria_data_full %>% filter(year%in%c(2010:2018))


year_seq <- sort(unique(malaria_data_full$year))

cat("Años a validar:", paste(year_seq, collapse = ", "), "\n")
cat("Distritos:", length(unique(malaria_data_full$iddist)), "\n")
cat("Observaciones totales:", nrow(malaria_data_full), "\n\n")

# ========== FUNCIÓN DE VALIDACIÓN ==========

validation_natural_course <- function() {
  
  cat("Ejecutando G-formula en curso natural (SIN intervención)...\n\n")
  
  # Usar datos ORIGINALES (no bootstrap)
  data_natural <- malaria_data_full
  
  # Lista para almacenar simulaciones por año
  sim_data_natural <- list()
  
  # Loop por años
  for (i in year_seq) {
    
    cat("Procesando año", i, "...\n")
    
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

# ========== EJECUTAR VALIDACIÓN ==========

validation_results <- validation_natural_course()

# ========== ANÁLISIS DE RESULTADOS ==========

cat("\n=== RESULTADOS DE VALIDACIÓN ===\n\n")

# 1. Estadísticas generales
cat("1. ESTADÍSTICAS GENERALES:\n")
cat("   Observaciones totales:", nrow(validation_results), "\n")
cat("   Casos observados (promedio):", round(mean(validation_results$observed, na.rm = TRUE), 2), "\n")
cat("   Casos predichos (promedio):", round(mean(validation_results$predicted, na.rm = TRUE), 2), "\n")
cat("   Diferencia promedio:", round(mean(validation_results$observed - validation_results$predicted, na.rm = TRUE), 2), "\n\n")

# 2. Correlación general
cor_general <- cor(validation_results$observed, validation_results$predicted, use = "complete.obs")
cat("2. CORRELACIÓN GENERAL:\n")
cat("   Correlación observado vs predicho:", round(cor_general, 4), "\n")
if (cor_general > 0.80) {
  cat("   ✓ EXCELENTE: Correlación > 0.80\n")
} else if (cor_general > 0.60) {
  cat("   ⚠ ACEPTABLE: Correlación entre 0.60-0.80\n")
} else {
  cat("   ✗ PROBLEMA: Correlación < 0.60 - Modelo mal especificado\n")
}
cat("\n")

# 3. RMSE
rmse_general <- sqrt(mean((validation_results$observed - validation_results$predicted)^2, na.rm = TRUE))
cat("3. ERROR CUADRÁTICO MEDIO (RMSE):\n")
cat("   RMSE:", round(rmse_general, 4), "\n")
cat("   RMSE relativo:", round(rmse_general / mean(validation_results$observed, na.rm = TRUE), 4), "\n\n")

# 4. Análisis por año
cat("4. ANÁLISIS POR AÑO:\n")
validation_by_year <- validation_results %>%
  group_by(year) %>%
  summarize(
    n_obs = n(),
    mean_observed = mean(observed, na.rm = TRUE),
    mean_predicted = mean(predicted, na.rm = TRUE),
    diff = mean(observed - predicted, na.rm = TRUE),
    correlation = cor(observed, predicted, use = "complete.obs"),
    rmse = sqrt(mean((observed - predicted)^2, na.rm = TRUE)),
    .groups = "drop"
  )

print(validation_by_year)
cat("\n")

# 5. Análisis por distrito (primeros 10)
cat("5. ANÁLISIS POR DISTRITO (primeros 10):\n")
validation_by_district <- validation_results %>%
  group_by(iddist) %>%
  summarize(
    n_years = n(),
    mean_observed = mean(observed, na.rm = TRUE),
    mean_predicted = mean(predicted, na.rm = TRUE),
    correlation = cor(observed, predicted, use = "complete.obs"),
    .groups = "drop"
  ) %>%
  arrange(desc(abs(mean_observed - mean_predicted))) %>%
  head(10)

print(validation_by_district)
cat("\n")

# 6. Resumen final
cat("=== RESUMEN FINAL ===\n\n")
cat("Modelo m_ya", ifelse(cor_general > 0.80, "APROBADO", "NECESITA REVISIÓN"), "\n")
cat("El modelo", ifelse(cor_general > 0.80, "SÍ", "NO"), 
    "reproduce adecuadamente el curso natural de los datos.\n")

if (cor_general > 0.80) {
  cat("\n✓ Puedes confiar en las predicciones contrafactuales del bootstrap.\n")
} else {
  cat("\n⚠ Considera revisar la especificación del modelo antes de interpretar\n")
  cat("  los resultados del bootstrap.\n")
}

