# ========== BOOTSTRAP NO PARAMÉTRICO POR CLUSTERS ==========

library(boot)
library(dplyr)
library(lme4)
library(sf)

# ========== CALCULAR VARIABLE DE SPILLOVER ==========

cat("=== CALCULANDO SPILLOVER ESPACIAL ===\n")

# Unir geometrías con datos de malaria
malaria_sf <- malaria_data %>%
  left_join(distritos %>% select(iddist, geometry), by = "iddist") %>%
  st_as_sf()

# Función para calcular spillover (proporción de vecinos deforestados)
calc_spillover_optimized <- function(data_sf, radio_km = 5) {
  
  cat("Calculando spillover con radio de", radio_km, "km usando buffers de polígonos...\n")
  
  # IMPORTANTE: Proyectar a UTM si está en grados
  original_crs <- st_crs(data_sf)
  
  # Verificar si está en coordenadas geográficas (grados)
  if (st_is_longlat(data_sf)) {
    cat("Proyectando de coordenadas geográficas a UTM Zone 18S...\n")
    data_sf <- st_transform(data_sf, crs = 32718)  # UTM Zone 18S para Perú
  }
  
  # Por cada año
  result <- data_sf %>%
    group_by(year) %>%
    group_modify(~ {
      
      # Crear buffers alrededor de cada polígono (radio en metros)
      buffers <- st_buffer(.x, dist = radio_km * 1000)
      
      # Matriz de vecindad: ¿el buffer de i intersecta con el polígono de j?
      vecindad <- st_intersects(buffers, .x, sparse = FALSE)
      diag(vecindad) <- FALSE  # Excluir cada distrito de sí mismo
      
      cat("  Año", unique(.x$year), "- Vecinos encontrados:", 
          round(mean(rowSums(vecindad)), 1), "por distrito (promedio)\n")
      
      # Calcular proporción para cada distrito
      .x$prop_neighbors_deforested <- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) == 0) return(0)
        mean(.x$deforest_cat_lag[vecinos], na.rm = TRUE)
      })
      
      # Remover geometría antes de devolver
      st_drop_geometry(.x)
    }) %>%
    ungroup()
  
  return(result)
}

# Calcular spillover en los datos originales
malaria_data <- calc_spillover_optimized(malaria_sf, radio_km = 5)

cat("Spillover calculado exitosamente\n")
cat("Rango de prop_neighbors_deforested:", 
    round(min(malaria_data$prop_neighbors_deforested, na.rm=TRUE), 3), "-",
    round(max(malaria_data$prop_neighbors_deforested, na.rm=TRUE), 3), "\n\n")

# ========== ALINEAR malaria_data CON m_ya ==========

# Guardar la data original completa ANTES de filtrar
malaria_data_full <- malaria_data

# Extraer exactamente las filas que usó m_ya en su ajuste
rows_used <- as.numeric(rownames(model.frame(m_ya)))

# Filtrar malaria_data a esas filas
malaria_data <- malaria_data[rows_used, ]

# Verificar alineación
cat("=== ALINEACIÓN ===\n")
cat("Filas en malaria_data:", nrow(malaria_data), "\n")
cat("Observaciones en m_ya:", nobs(m_ya), "\n")
cat("¿Coinciden?:", nrow(malaria_data) == nobs(m_ya), "\n\n")

# Variables que NO se actualizan
no_update_vars <- c("deforest_cat_lag", "prop_neighbors_deforested", 
                    "pop_landscan", "malaria_cases", 
                    "total_miningkm2_lag", "area_oil_km2",
                    "protected_area_total", "prop_area_ethnicity",
                    "areakm2_logging_cum_lag", "prop_urbanization_lag", 
                    "edu_prop_lag", "wi_prop_lag")

# Lista de fórmulas de confundidores
list_conf <- c(f_river, f_evi, f_temp, f_dr, f_prep,
               f_human, f_agromosaic, f_livestock,
               f_agriculture, f_migration)

# Secuencia de años (usar data completa)
year_seq <- sort(unique(malaria_data_full$year))

# ========== FUNCIÓN BOOTSTRAP NO PARAMÉTRICO ==========

bootstrap_nonparametric_gformula <- function(iter) {
  
  # ========== PASO 1: Resamplear clusters (distritos) con reemplazo ==========
  distritos_unicos <- unique(malaria_data$iddist)
  index <- sample(distritos_unicos, size = length(distritos_unicos), replace = TRUE)
  
  # Crear dataset bootstrap preservando estructura temporal
  boot_data <- data.frame()
  for (y in year_seq) {
    sub <- malaria_data_full %>% filter(year == y)
    # Tomar solo los distritos seleccionados en el bootstrap
    sub_boot <- sub %>% filter(iddist %in% index)
    boot_data <- rbind(boot_data, sub_boot)
  }
  
  # Si no hay suficientes datos, retornar NA
  if (nrow(boot_data) < 50) {
    return(c(NA, NA))
  }
  
  # ========== PASO 2: Re-ajustar modelo outcome ==========
  
  # Filtrar observaciones válidas
  boot_data_completo <- boot_data %>%
    filter(!is.na(malaria_cases))
  
  # Intentar ajustar el modelo con manejo de errores
  m_ya_boot <- tryCatch({
    if (inherits(m_ya, "lmerMod") || inherits(m_ya, "glmerMod")) {
      suppressWarnings(
        update(m_ya, 
               data = boot_data_completo,
               control = lmerControl(optCtrl = list(maxfun = 1e6)))
      )
    } else {
      update(m_ya, data = boot_data_completo)
    }
  }, error = function(e) {
    return(NULL)
  })
  
  # Si el modelo no convergió, retornar NAs
  if (is.null(m_ya_boot)) {
    return(c(NA, NA))
  }
  
  # ========== PASO 3: G-formula ==========
  
  sim_data_a1 <- list()
  sim_data_a0 <- list()
  
  for (i in year_seq) {
    data_year <- boot_data %>% filter(year == i)
    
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
    data_a1 <- data_a1 %>% 
      mutate(
        deforest_cat_lag = 1,
        prop_neighbors_deforested = 1
      )
    
    data_a0 <- data_a0 %>% 
      mutate(
        deforest_cat_lag = 0,
        prop_neighbors_deforested = 0
      )
    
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
  
  # ========== PASO 4: Post-procesamiento ==========
  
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
  
  # ========== PASO 5: Predecir y calcular efecto ==========
  
  # Extraer los distritos que SÍ están en el modelo bootstrap
  distritos_en_modelo <- unique(boot_data_completo$iddist)
  
  # Filtrar datos simulados para predecir solo esos distritos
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

# ========== EJECUTAR BOOTSTRAP ==========

set.seed(123)
R <- 999  # Número de iteraciones bootstrap (prueba inicial)

cat("\n=== INICIANDO BOOTSTRAP NO PARAMÉTRICO ===\n")
cat("Iteraciones:", R, "\n")
cat("Esto puede tomar varios minutos...\n\n")

# Ejecutar bootstrap en paralelo (opcional)
boot_results <- lapply(1:R, function(i) {
  if (i %% 50 == 0) cat("Iteración:", i, "\n")
  bootstrap_nonparametric_gformula(i)
})

# Convertir a matriz
boot_matrix <- do.call(rbind, boot_results)

# ========== RESULTADOS ==========

cat("\n=== RESULTADOS BOOTSTRAP NO PARAMÉTRICO ===\n\n")

# Filtrar NAs
valid_results <- !is.na(boot_matrix[, 1])
cat("Iteraciones exitosas:", sum(valid_results), "de", R, "\n\n")

# Intervalos de confianza (percentil)
ci_diff <- quantile(boot_matrix[, 1], c(0.025, 0.975), na.rm = TRUE)
ci_ratio <- quantile(boot_matrix[, 2], c(0.025, 0.975), na.rm = TRUE)

cat("Diferencia de riesgos:\n")
cat("  Mediana:", round(median(boot_matrix[, 1], na.rm = TRUE), 4), "\n")
cat("  IC 95%: [", round(ci_diff[1], 4), ",", round(ci_diff[2], 4), "]\n\n")

cat("Razón de riesgos:\n")
cat("  Mediana:", round(median(boot_matrix[, 2], na.rm = TRUE), 4), "\n")
cat("  IC 95%: [", round(ci_ratio[1], 4), ",", round(ci_ratio[2], 4), "]\n\n")

# Guardar resultados
boot_results_df <- tibble(
  iteration = 1:R,
  effect_diff = boot_matrix[, 1],
  effect_ratio = boot_matrix[, 2],
  successful = valid_results
)
