library(tidyverse)
library(sf)
library(innovar)
library(spdep)
library(INLA)

# Data

data("Peru")
distritos<- Peru %>%
  filter(dep == "LORETO") %>%
  rename(iddist = ubigeo) %>%
  mutate(iddist = as.integer(iddist))

malaria_data<- read.csv("./Data/final_data/malaria_data.csv") %>%
  filter(year > 2010) %>%
  mutate(id.sp = match(iddist, distritos$iddist), year_re = year - 2010)

malaria_data_v<- read.csv("./Data/final_data/malaria_data_v.csv") %>%
  filter(year > 2010) %>%
  mutate(id.sp = match(iddist, distritos$iddist), year_re = year - 2010)

malaria_data_f<- read.csv("./Data/final_data/malaria_data_f.csv") %>%
  filter(year > 2010) %>%
  mutate(id.sp = match(iddist, distritos$iddist), year_re = year - 2010)

w.loreto<- nb2mat(poly2nb(distritos), style = "W")

pc_bym2<- list(
  prec = list(prior = "pc.prec", param = c(1, 0.01)),
  phi = list(prior = "pc", param = c(0.5, 0.5))
)
pc_ar1<- list(model = "ar1", hyper = list(rho = list(prior = "pc.cor1", param = c(0.7, 0.7))))

# Primary forest deforestation

formula_primary<- malaria_cases ~ 1 + factor(year) + log(mapbiomas_def_primary_km2_lag) + log(mapbiomas_def_secondary_km2_lag) +
  trange_lag + prep_dist_lag + spei_24_dist_lag + evi_dist_lag + cambio_antropico_notala_lag +
  protected_area_total + area_oil_km2 + prop_migration_lag + wi_prop_lag + edu_prop_lag +
  f(id.sp, model = "bym2", graph = w.loreto, group = year_re, hyper = pc_bym2, control.group = pc_ar1)

m_primary_total<- inla(
  formula_primary,
  data = malaria_data,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

m_primary_vivax<- inla(
  formula_primary,
  data = malaria_data_v,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

m_primary_falciparum<- inla(
  formula_primary,
  data = malaria_data_f,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

# Secondary forest deforestation

formula_secondary<- malaria_cases ~ 1 + factor(year) + log(mapbiomas_def_secondary_km2_lag) + log(mapbiomas_def_primary_km2_lag) +
  trange_lag + prep_dist_lag + spei_24_dist_lag + evi_dist_lag + cambio_antropico_notala_lag +
  protected_area_total + area_oil_km2 + prop_migration_lag + wi_prop_lag + edu_prop_lag +
  f(id.sp, model = "bym2", graph = w.loreto, group = year_re, hyper = pc_bym2, control.group = pc_ar1)

m_secondary_total<- inla(
  formula_secondary,
  data = malaria_data,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

m_secondary_vivax<- inla(
  formula_secondary,
  data = malaria_data_v,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

m_secondary_falciparum<- inla(
  formula_secondary,
  data = malaria_data_f,
  family = "nbinomial",
  offset = log(pop_worldp),
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE)
)

# IRR

bym2_rr<- bind_rows(
  m_primary_total$summary.fixed["log(mapbiomas_def_primary_km2_lag)", ] %>% mutate(type = "primary", species = "total"),
  m_primary_vivax$summary.fixed["log(mapbiomas_def_primary_km2_lag)", ] %>% mutate(type = "primary", species = "vivax"),
  m_primary_falciparum$summary.fixed["log(mapbiomas_def_primary_km2_lag)", ] %>% mutate(type = "primary", species = "falciparum"),
  m_secondary_total$summary.fixed["log(mapbiomas_def_secondary_km2_lag)", ] %>% mutate(type = "secondary", species = "total"),
  m_secondary_vivax$summary.fixed["log(mapbiomas_def_secondary_km2_lag)", ] %>% mutate(type = "secondary", species = "vivax"),
  m_secondary_falciparum$summary.fixed["log(mapbiomas_def_secondary_km2_lag)", ] %>% mutate(type = "secondary", species = "falciparum")
) %>%
  as_tibble() %>%
  cross_join(tibble(mult = c(1.5, 1.75, 2, 2.5))) %>%
  mutate(
  RR = exp(mean * log(mult)),
  RR_lower = exp(`0.025quant` * log(mult)),
  RR_upper = exp(`0.975quant` * log(mult))
  ) %>%
  select(type, species, mult, RR, RR_lower, RR_upper)

bym2_rr %>%
  mutate(across(starts_with("RR"), ~ round(.x, 2))) %>%
  print(n = Inf)

write.csv(bym2_rr, "./Data/final_data/bym2_rr.csv", row.names = FALSE)
