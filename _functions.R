# Spillover

calc_spillover_continuous<- function(data_sf, radio_km = 5,
                                      deforest_var = "deforest_km2_lag") {

  if (st_is_longlat(data_sf)) {
    data_sf<- st_transform(data_sf, crs = 32718)
  }

  result<- data_sf %>%
    group_by(year) %>%
    group_modify(~ {
      buffers<- st_buffer(.x, dist = radio_km * 1000)
      vecindad<- st_intersects(buffers, .x, sparse = FALSE)
      diag(vecindad)<- FALSE

      .x$mean_neighbors_km2<- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) == 0) return(.x[[deforest_var]][which(!vecinos)[1]])
        mean(.x[[deforest_var]][vecinos], na.rm = TRUE)
      })

      .x$log_mean_neighbors_deforest<- log(.x$mean_neighbors_km2)

      .x$sd_neighbors_km2<- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) <= 1) return(0)
        sd(.x[[deforest_var]][vecinos], na.rm = TRUE)
      })

      .x$max_neighbors_km2<- apply(vecindad, 1, function(vecinos) {
        if (sum(vecinos) == 0) return(NA)
        max(.x[[deforest_var]][vecinos], na.rm = TRUE)
      })

      .x$n_neighbors<- rowSums(vecindad)

      st_drop_geometry(.x)
    }) %>%
    ungroup()

  return(result)
}

# Natural course

run_natural_course<- function(base_data, conf_models_by_year,
                               outcome_models_by_year, year_seq, t0,
                               id_col = "iddist") {

  replace_lags_with_sim<- function(df, suffix) {
    sim_cols<- grep(paste0(suffix, "$"), names(df), value = TRUE)
    for (sv in sim_cols) {
      lag_col<- sub(paste0(suffix, "$"), "_lag", sv)
      if (lag_col %in% names(df)) df[[lag_col]]<- df[[sv]]
    }
    df
  }

  sim_nat<- list()
  pred_list<- list()

  for (i in year_seq) {

    dat_i<- base_data %>% filter(year == i)

    if (i == t0) {
      dat_nat<- dat_i
    } else {
      prev_sim<- sim_nat[[as.character(i - 1)]] %>%
        dplyr::select(any_of(id_col), ends_with("_sim_nat"))
      dat_nat<- left_join(dat_i, prev_sim, by = id_col)
    }

    dat_for_outcome<- dat_nat

    nd_nat_base<- if (i > t0) replace_lags_with_sim(dat_nat, "_sim_nat") else dat_nat
    for (m_conf in conf_models_by_year[[as.character(i)]]) {
      conf_name<- all.vars(formula(m_conf))[1]
      sigma_conf<- sigma(m_conf)
      var_nat<- paste0(conf_name, "_sim_nat")
      mu_nat<- predict(m_conf, newdata = nd_nat_base)
      dat_nat[[var_nat]]<- rnorm(nrow(dat_nat), mu_nat, sigma_conf)
    }

    sim_nat[[as.character(i)]]<- dat_nat

    if (i > t0) {
      m_y_i<- outcome_models_by_year[[as.character(i)]]
      nd_y<- replace_lags_with_sim(dat_for_outcome, "_sim_nat")

      pred_list[[as.character(i)]]<- tibble(
        id = dat_nat[[id_col]],
        year = i,
        pred_y = predict(m_y_i, newdata = nd_y, type = "response")
      )
    }
  }

  bind_rows(pred_list)
}

# G-formula: district shift

run_shift<- function(mc_data, conf_models_by_year, outcome_models_by_year, year_seq, t0,
                     exposure_var, spillover_var = NULL, mults, seed) {
  sapply(setNames(mults, paste0("x", mults)), function(k) {
    d<- mc_data
    d[[exposure_var]]<- d[[exposure_var]] + log(k)
    if (!is.null(spillover_var)) d[[spillover_var]]<- d[[spillover_var]] + log(k)
    set.seed(seed)
    run_natural_course(d, conf_models_by_year, outcome_models_by_year, year_seq, t0, id_col = "mc_id") %>%
      group_by(year) %>%
      summarise(m = mean(pred_y, na.rm = TRUE), .groups = "drop") %>%
      { setNames(.$m, .$year) }
  })
}

one_boot_shift<- function(b, data, list_conf_formulas, f_y, year_seq, t0, n_mc,
                          exposure_var, spillover_var = NULL, mults) {
  ids<- sample(unique(data$iddist), replace = TRUE)
  boot<- bind_rows(lapply(seq_along(ids), function(j) data %>% filter(iddist == ids[j]) %>% mutate(boot_id = j)))
  conf<- list()
  for (i in year_seq) conf[[as.character(i)]]<- lapply(list_conf_formulas, function(f) glm(f, data = boot %>% filter(year == i)))
  out<- list()
  for (i in year_seq[year_seq > t0]) out[[as.character(i)]]<- glmmTMB::glmmTMB(f_y, data = boot %>% filter(year == i), family = glmmTMB::nbinom1())
  mc_ids<- sample(seq_along(ids), size = n_mc, replace = TRUE)
  mc_data<- bind_rows(lapply(seq_along(mc_ids), function(j) boot %>% filter(boot_id == mc_ids[j]) %>% mutate(mc_id = j)))
  run_shift(mc_data, conf, out, year_seq, t0, exposure_var, spillover_var, mults,
            seed = sample.int(.Machine$integer.max, 1))
}

# Deforestation from GEE

get_deforestation_geobosques<- function(periodo, geometry, source = "geobosques", id_column = "iddist") {

  if (source == "geobosques") {

    if (length(periodo) == 1) {

      if (periodo <= 2009) {
        year_number<- as.numeric(str_sub(as.character(periodo), -1))
      } else {
        year_number<- as.numeric(str_sub(as.character(periodo), -2))
      }

      ee_deforestation<- ee$Image("projects/ee-josematta2/assets/Perdida_2001_2023")$select('b1')$eq(year_number)$
        multiply(ee$Image$pixelArea())$divide(1000000)

      deforestation<-
        ee_extract(
          ee_deforestation,
          geometry,
          fun = ee$Reducer$sum(),
          scale = 30
        ) %>%
        as_tibble()

    } else if (length(periodo) > 1) {

      periodo<- periodo %>% as.list()

      periodo2<- map(.x = periodo,
                      .f = ~ if (.x <= 2009) {
                        year_number<- as.numeric(str_sub(as.character(.x), -1))
                      } else {
                        year_number<- as.numeric(str_sub(as.character(.x), -2))
                      })

      img_list<-
        map(.x = periodo2,
            .f = ~ ee$Image("projects/ee-josematta2/assets/Perdida_2001_2023")$select('b1')$eq(.x)$
              multiply(ee$Image$pixelArea())$divide(1000000))

      deforestation<-
        map_df(.x = img_list,
               .f = ~ ee_extract(
                 .x,
                 geometry,
                 fun = ee$Reducer$sum(),
                 scale = 30
               )) %>%
        as_tibble()

      deforestation<- deforestation %>%
        mutate(
          year = as.numeric(rep(periodo, each = nrow(deforestation) / length(periodo))),
          deforest_km2 = b1
        ) %>%
        select(-b1, year, everything())
    }

  } else if (source == "mapbiomas") {

    band_names<- paste0("classification_", periodo)

    mapbiomas_img<- ee$Image("projects/mapbiomas-public/assets/peru/collection3/mapbiomas_peru_collection3_deforestation_secondary_vegetation_v4")$
      select(band_names)$clip(geometry)

    img_primary<- mapbiomas_img$eq(4)$multiply(ee$Image$pixelArea())$divide(1000000)
    img_secondary<- mapbiomas_img$eq(6)$multiply(ee$Image$pixelArea())$divide(1000000)

    extract_and_pivot<- function(img, value_col) {
      ee_extract(
        x = img,
        y = geometry,
        fun = ee$Reducer$sum(),
        scale = 30
      ) %>%
        as_tibble() %>%
        pivot_longer(cols = starts_with("classification_"), values_to = value_col) %>%
        mutate(year = str_extract(name, "\\d{4}")) %>%
        select(-name)
    }

    df_primary<- extract_and_pivot(img_primary, "mapbiomas_def_primary_km2")
    df_secondary<- extract_and_pivot(img_secondary, "mapbiomas_def_secondary_km2")

    deforestation<- left_join(df_primary, df_secondary, by = c(id_column, "year")) %>%
      select(year, all_of(id_column), mapbiomas_def_primary_km2, mapbiomas_def_secondary_km2)

  }

  return(deforestation)
}
