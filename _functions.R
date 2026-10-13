# =============================================================================
# functions.R
# G-formula para deforestación y malaria — Loreto, Perú
#
# Secciones:
#   1. Spillover (categórico y continuo)
#   2. Bootstrap g-formula — exposición categórica
#   3. Bootstrap g-formula — exposición continua (dosis-respuesta)
#   4. Validación del curso natural
# =============================================================================


# =============================================================================
# 1. SPILLOVER
# =============================================================================

# Spillover categórico: proporción de distritos vecinos con deforestación -----
calc_spillover_optimized <- function(data_sf, radio_km = 5) {

  cat("Calculando spillover con radio de", radio_km, "km usando buffers de polígonos...\n")

  if (st_is_longlat(data_sf)) {
    cat("Proyectando de coordenadas geográficas a UTM Zone 18S...\n")
    data_sf <- st_transform(data_sf, crs = 32718)
  }

  result <- data_sf %>%
    group_by(year) %>%
    group_modify(~ {
      buffers  <- st_buffer(.x, dist = radio_km * 1000)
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


# Spillover continuo: promedio (km²) de deforestación en distritos vecinos ----
calc_spillover_continuous <- function(data_sf, radio_km = 5,
                                      deforest_var = "deforest_km2_lag") {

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
      buffers  <- st_buffer(.x, dist = radio_km * 1000)
      vecindad <- st_intersects(buffers, .x, sparse = FALSE)
      diag(vecindad) <- FALSE

      cat("  Año", unique(.x$year), "- Vecinos encontrados:",
          round(mean(rowSums(vecindad)), 1), "por distrito (promedio)\n")

      # Promedio en escala km²
      .x$mean_neighbors_km2 <- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) == 0) return(.x[[deforest_var]][which(!vecinos)[1]])
        mean(.x[[deforest_var]][vecinos], na.rm = TRUE)
      })

      # log simple: misma escala que la exposición (log_mapbiomas_*_km2_lag),
      # necesario porque el bucle de la g-formula asigna el mismo a_val a ambas
      .x$log_mean_neighbors_deforest <- log(.x$mean_neighbors_km2)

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


# =============================================================================
# 4. CURSO NATURAL — VALIDACIÓN DEL MODELO
# =============================================================================
#
# Simula el curso natural (exposición observada) propagando confusores forward
# y predice el outcome con los modelos por año pre-ajustados.
# Devuelve un tibble con columnas: id, year, pred_y.

run_natural_course <- function(base_data, conf_models_by_year,
                               outcome_models_by_year, year_seq, t0,
                               id_col = "iddist") {

  replace_lags_with_sim <- function(df, suffix) {
    sim_cols <- grep(paste0(suffix, "$"), names(df), value = TRUE)
    for (sv in sim_cols) {
      lag_col <- sub(paste0(suffix, "$"), "_lag", sv)
      if (lag_col %in% names(df)) df[[lag_col]] <- df[[sv]]
    }
    df
  }

  sim_nat   <- list()
  pred_list <- list()

  for (i in year_seq) {

    dat_i <- base_data %>% filter(year == i)

    if (i == t0) {
      dat_nat <- dat_i
    } else {
      prev_sim <- sim_nat[[as.character(i - 1)]] %>%
        dplyr::select(any_of(id_col), ends_with("_sim_nat"))
      dat_nat <- left_join(dat_i, prev_sim, by = id_col)
    }

    dat_for_outcome <- dat_nat

    nd_nat_base <- if (i > t0) replace_lags_with_sim(dat_nat, "_sim_nat") else dat_nat
    for (m_conf in conf_models_by_year[[as.character(i)]]) {
      conf_name  <- all.vars(formula(m_conf))[1]
      sigma_conf <- sigma(m_conf)
      var_nat    <- paste0(conf_name, "_sim_nat")
      mu_nat     <- predict(m_conf, newdata = nd_nat_base)
      dat_nat[[var_nat]] <- rnorm(nrow(dat_nat), mu_nat, sigma_conf)
    }

    sim_nat[[as.character(i)]] <- dat_nat

    if (i > t0) {
      m_y_i <- outcome_models_by_year[[as.character(i)]]
      nd_y  <- replace_lags_with_sim(dat_for_outcome, "_sim_nat")

      pred_list[[as.character(i)]] <- tibble(
        id     = dat_nat[[id_col]],
        year   = i,
        pred_y = predict(m_y_i, newdata = nd_y, type = "response")
      )
    }
  }

  bind_rows(pred_list)
}


# =============================================================================
# 5. BOOTSTRAP G-FORMULA — PER-YEAR MODELS (EXPOSICIÓN CONTINUA)
# =============================================================================
#
# one_boot_iter: una iteración del bootstrap para la curva dosis-respuesta.
# Re-ajusta TODOS los modelos (confusores + outcome) por año en datos bootstrap
# y simula el forward loop para cada punto de la grilla a_grid.
# Devuelve un vector numérico de longitud length(a_grid).

one_boot_iter <- function(b, a_grid,
                          list_conf_formulas, f_y_year,
                          year_seq, t0, district_ids, n_mc, malaria_data,
                          exposure_var  = "log_deforest_km2_lag",
                          spillover_var = "log_mean_neighbors_deforest") {

  replace_lags_with_sim <- function(df, suffix) {
    sim_cols <- grep(paste0(suffix, "$"), names(df), value = TRUE)
    for (sv in sim_cols) {
      lag_col <- sub(paste0(suffix, "$"), "_lag", sv)
      if (lag_col %in% names(df)) df[[lag_col]] <- df[[sv]]
    }
    df
  }

  boot_ids <- sample(district_ids, size = n_mc, replace = TRUE)

  boot_mc <- bind_rows(
    lapply(seq_along(boot_ids), function(j) {
      malaria_data %>%
        filter(iddist == boot_ids[j]) %>%
        mutate(mc_id = j)
    })
  )

  boot_conf_models    <- list()
  boot_outcome_models <- list()

  for (i in year_seq) {
    data_boot_i <- boot_mc %>% filter(year == i)

    boot_conf_models[[as.character(i)]] <- lapply(list_conf_formulas, function(f) glm(f, data = data_boot_i))

    if (i > t0) {
      boot_outcome_models[[as.character(i)]] <- glmmTMB::glmmTMB(f_y_year, data = data_boot_i, family = nbinom1())
    }
  }

  mean_cases_vec <- numeric(length(a_grid))

  for (k in seq_along(a_grid)) {

    a_val     <- a_grid[k]
    mc_sim_a  <- list()
    pred_list <- list()

    for (i in year_seq) {

      mc_i <- boot_mc %>% filter(year == i)

      if (i == t0) {
        mc_a <- mc_i
      } else {
        prev_sim <- mc_sim_a[[as.character(i - 1)]] %>%
          dplyr::select(mc_id, ends_with("_sim_a"))
        mc_a <- left_join(mc_i, prev_sim, by = "mc_id")
      }

      mc_a <- mc_a %>% mutate(
        !!sym(exposure_var)  := a_val,
        !!sym(spillover_var) := a_val
      )

      mc_for_outcome <- mc_a

      nd_a_base <- if (i > t0) replace_lags_with_sim(mc_a, "_sim_a") else mc_a
      for (m_conf in boot_conf_models[[as.character(i)]]) {
        conf_name  <- all.vars(formula(m_conf))[1]
        sigma_conf <- sigma(m_conf)
        var_a      <- paste0(conf_name, "_sim_a")
        mu_a       <- predict(m_conf, newdata = nd_a_base)
        mc_a[[var_a]] <- rnorm(nrow(mc_a), mu_a, sigma_conf)
      }

      mc_sim_a[[as.character(i)]] <- mc_a

      if (i > t0) {
        m_y_i <- boot_outcome_models[[as.character(i)]]
        nd_y <- replace_lags_with_sim(mc_for_outcome, "_sim_a")

        pred_list[[as.character(i)]] <- tibble(
          mc_id  = mc_a$mc_id,
          year   = i,
          pred_y = predict(m_y_i, newdata = nd_y, type = "response")
        )
      }
    }

    all_preds <- bind_rows(pred_list)
    mean_cases_vec[k] <- mean(all_preds$pred_y, na.rm = TRUE)
  }

  mean_cases_vec
}


# =============================================================================
# 6. CURSO NATURAL — SUBANALYSES (year_seq arbitrario)
# =============================================================================

run_natural_course_sub <- function(base_data, conf_models_by_year,
                                   outcome_models_by_year, year_seq, t0,
                                   id_col = "iddist") {

  replace_lags_with_sim <- function(df, suffix) {
    sim_cols <- grep(paste0(suffix, "$"), names(df), value = TRUE)
    for (sv in sim_cols) {
      lag_col <- sub(paste0(suffix, "$"), "_lag", sv)
      if (lag_col %in% names(df)) df[[lag_col]] <- df[[sv]]
    }
    df
  }

  sim_nat   <- list()
  pred_list <- list()

  for (idx in seq_along(year_seq)) {
    i      <- year_seq[idx]
    i_prev <- if (idx == 1) NULL else year_seq[idx - 1]

    dat_i <- base_data %>% filter(year == i)

    if (idx == 1) {
      dat_nat <- dat_i
    } else {
      prev_sim <- sim_nat[[as.character(i_prev)]] %>%
        dplyr::select(any_of(id_col), ends_with("_sim_nat"))
      dat_nat <- left_join(dat_i, prev_sim, by = id_col)
    }

    dat_for_outcome <- dat_nat

    nd_nat_base <- if (idx > 1) replace_lags_with_sim(dat_nat, "_sim_nat") else dat_nat
    for (m_conf in conf_models_by_year[[as.character(i)]]) {
      conf_name  <- all.vars(formula(m_conf))[1]
      sigma_conf <- sigma(m_conf)
      var_nat    <- paste0(conf_name, "_sim_nat")
      mu_nat     <- predict(m_conf, newdata = nd_nat_base)
      dat_nat[[var_nat]] <- rnorm(nrow(dat_nat), mu_nat, sigma_conf)
    }

    sim_nat[[as.character(i)]] <- dat_nat

    if (i > t0) {
      m_y_i <- outcome_models_by_year[[as.character(i)]]
      nd_y  <- replace_lags_with_sim(dat_for_outcome, "_sim_nat")
      pred_list[[as.character(i)]] <- tibble(
        id     = dat_nat[[id_col]],
        year   = i,
        pred_y = predict(m_y_i, newdata = nd_y, type = "response")
      )
    }
  }

  bind_rows(pred_list)
}


# =============================================================================
# 7. DOSIS-RESPUESTA — FUNCIÓN REUTILIZABLE (con years_exclude)
# =============================================================================

run_dose_response <- function(mc_data, conf_models_by_year, outcome_models_by_year,
                              a_grid, year_seq, t0,
                              id_col        = "mc_id",
                              exposure_var  = "log_deforest_km2_lag",
                              spillover_var = "log_mean_neighbors_deforest",
                              years_exclude = NULL) {

  replace_lags_with_sim <- function(df, suffix) {
    sim_cols <- grep(paste0(suffix, "$"), names(df), value = TRUE)
    for (sv in sim_cols) {
      lag_col <- sub(paste0(suffix, "$"), "_lag", sv)
      if (lag_col %in% names(df)) df[[lag_col]] <- df[[sv]]
    }
    df
  }

  mean_cases_vec <- numeric(length(a_grid))

  for (k in seq_along(a_grid)) {
    a_val     <- a_grid[k]
    mc_sim_a  <- list()
    pred_list <- list()

    for (idx in seq_along(year_seq)) {
      i      <- year_seq[idx]
      i_prev <- if (idx == 1) NULL else year_seq[idx - 1]

      mc_i <- mc_data %>% filter(year == i)

      if (idx == 1) {
        mc_a <- mc_i
      } else {
        prev_sim <- mc_sim_a[[as.character(i_prev)]] %>%
          dplyr::select(any_of(id_col), ends_with("_sim_a"))
        mc_a <- left_join(mc_i, prev_sim, by = id_col)
      }

      mc_a <- mc_a %>% mutate(
        !!sym(exposure_var)  := a_val,
        !!sym(spillover_var) := a_val
      )

      mc_for_outcome <- mc_a

      nd_a_base <- if (idx > 1) replace_lags_with_sim(mc_a, "_sim_a") else mc_a
      for (m_conf in conf_models_by_year[[as.character(i)]]) {
        conf_name  <- all.vars(formula(m_conf))[1]
        sigma_conf <- sigma(m_conf)
        var_a      <- paste0(conf_name, "_sim_a")
        mu_a       <- predict(m_conf, newdata = nd_a_base)
        mc_a[[var_a]] <- rnorm(nrow(mc_a), mu_a, sigma_conf)
      }

      mc_sim_a[[as.character(i)]] <- mc_a

      if (i > t0) {
        m_y_i <- outcome_models_by_year[[as.character(i)]]
        nd_y  <- replace_lags_with_sim(mc_for_outcome, "_sim_a")
        pred_list[[as.character(i)]] <- predict(m_y_i, newdata = nd_y, type = "response")
      }
    }

    preds_to_avg <- if (!is.null(years_exclude)) {
      pred_list[!names(pred_list) %in% as.character(years_exclude)]
    } else {
      pred_list
    }
    mean_cases_vec[k] <- mean(unlist(preds_to_avg), na.rm = TRUE)
  }

  tibble(a_grid = a_grid, mean_cases = mean_cases_vec)
}


# get_legend2 FUNCTION ----

get_legend2 <- function(plot, legend = NULL) {
  gt <- if (inherits(plot, "ggplot")) ggplotGrob(plot)
  else if (inherits(plot, "grob")) plot
  else stop("No es ggplot ni grob")
  pattern <- "guide-box"
  if (!is.null(legend)) pattern <- paste0(pattern, "-", legend)
  idx <- grep(pattern, gt$layout$name)
  nonz <- which(!vapply(gt$grobs[idx], inherits, logical(1), "zeroGrob"))
  if (length(nonz)) return(gt$grobs[[idx[nonz[1]]]])
  return(NULL)
}


# coefs_conf FUNCTION ----

coefs_conf <- function(conf_models_by_year) {
  imap_dfr(conf_models_by_year, function(mods, yr) {
    map_dfr(mods, function(m) {
      cs <- coef(summary(m))
      tibble(
        year     = as.integer(yr),
        mediator = all.vars(formula(m))[1],
        term     = rownames(cs),
        estimate = cs[, "Estimate"],
        se       = cs[, "Std. Error"],
        p        = cs[, "Pr(>|t|)"]
      )
    })
  })
}


# coefs_outcome FUNCTION ----

coefs_outcome <- function(outcome_models_by_year) {
  imap_dfr(outcome_models_by_year, function(m, yr) {
    cs <- summary(m)$coefficients$cond
    tibble(
      year     = as.integer(yr),
      term     = rownames(cs),
      estimate = cs[, "Estimate"],
      se       = cs[, "Std. Error"],
      p        = cs[, "Pr(>|z|)"]
    )
  })
}
