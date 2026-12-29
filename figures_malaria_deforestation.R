library(tidyverse)
library(sf)
library(innovar)
library(cowplot)

data(Peru)

data_malaria<- read.csv("./Data/final_data/malaria_data.csv")

distritos<- Peru %>% filter(dep.code == 16) %>% rename(iddist = ubigeo) %>% mutate(iddist = as.numeric(iddist))

provinces<- distritos %>% group_by(prov.code) %>% summarise(geometry = st_union(geometry))

# Figure 2: study area

sud<- sf::read_sf("./Data/raw_data/Paises_America_del_Sur_GEOGPSPERU_SuyoPomalia/Paises_America_del_Sur_GEOGPSPERU_SuyoPomalia.shp")

bb<- st_bbox(distritos) + c(-.3, -.3, .3, .3)

b<-
  ggplot() +
  geom_sf(
    data = sud %>% filter(NOMBRE != "Oceano Pacifico"),
    fill = "grey90"
  ) +
  geom_sf(
    data = sud %>% filter(NOMBRE == "Perú"),
    fill = NA,
    col = "black",
    linewidth = .2
  ) +
  geom_sf(
    data = distritos %>% st_union(), fill = "green4", alpha = .5
  ) +
  geom_sf(
    data = st_as_sfc(bb), fill = NA, color = "black", linewidth = .6
  ) +
  coord_sf(datum = NA) +

  ggspatial::annotation_north_arrow(location = "br") +
  ggspatial::annotation_scale(location = "bl") +

  theme_classic()

rivers<- st_read("./Data/raw_data/rios-ana/Rios.shp")
rivers<- st_transform(rivers,st_crs(distritos))
rivers_loreto<- st_intersection(rivers,st_buffer(st_union(distritos),1500))

a<-
  ggplot() +
  geom_sf(data = distritos,
          aes(fill = "Distritos"),
          color = "black", show.legend = F) +

  geom_sf(data = provinces, linewidth = .4, fill = NA, col = "black") +

  geom_sf(data = rivers_loreto,
          aes(color = "Other rivers"),
          size = 0.2,
          key_glyph = "path") +

  geom_sf(data = rivers_loreto %>% filter(NOMBRE_CA %in% c("Río Marañón", "Río Ucayali", "Río Amazonas")),
          aes(color = NOMBRE_CA),
          linewidth = .8,
          key_glyph = "path") +

  scale_fill_manual(name = "", values = c("Distritos" = "white")) +
  scale_color_manual(name = "",
                     breaks = c("Río Amazonas", "Río Marañón", "Río Ucayali", "Other rivers"),
                     labels = c("Amazon River", "Marañón River", "Ucayali River", "Other rivers"),
                     values = c("Río Amazonas" = "blue4",
                                "Río Marañón" = "#D55E00",
                                "Río Ucayali" = "#009E73",
                                "Other rivers" = "#9ECAE1")) +
  coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE) +
  theme_void() +
  theme(legend.position = "bottom",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

c<-ggdraw() +
  draw_plot(b, x = 0, y = 0, width = .47, height = 1) +
  draw_plot(a, x = .51, y = .03, width = .48, height = .94) +
  draw_line(x = c(.1808, .5125), y = c(.76, .97), color = "black", linewidth = .4) +
  draw_line(x = c(.1808, .5125), y = c(.649, .0762), color = "black", linewidth = .4)

ggsave("./figures/figure0.png", bg = "white", width = 12, height = 7)

# Figure 4: malaria

malaria_year<- data_malaria %>%
  select(year, ubigeo = iddist, pop_worldp, cases = malaria_cases) %>%
  mutate(
    prov.code = str_sub(ubigeo, 3, 4),
    cases = replace_na(cases, 0),
    incidence = (cases / pop_worldp) * 10000,
    date_y = make_date(year, 1, 1)
  )

pal<- c("#d1c4e9", "#b39ddb", "#7e57c2", "#673ab7", "#311b92")

plot_prov<- function(prov, titulo) {
  malaria_year %>%
    filter(prov.code == prov) %>%
    ggplot() +
    geom_tile(aes(x = date_y, y = factor(ubigeo),
                  fill = incidence, color = incidence)) +
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y",
      limits = c(as.Date("2009-06-15"), as.Date("2020-07-15")),
      expand = c(0, 0)
    ) +
    scale_fill_gradientn(
      colours = pal,
      trans = "log1p",
      limits = c(0, max(malaria_year$incidence, na.rm = TRUE)),
      na.value = "white",
      guide = "none"
    ) +
    scale_color_gradientn(
      colours = pal,
      trans = "log1p",
      limits = c(0, max(malaria_year$incidence, na.rm = TRUE)),
      guide = "none"
    ) +
    ggtitle(titulo) +
    theme_classic(base_size = 20) +
    theme(
      axis.title = element_blank(),
      axis.text.y = element_text(size = 11),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5),
      axis.ticks.x = element_line(linewidth = 0.3),
      axis.line = element_blank(),
      plot.title = element_text(size = 13, hjust = 0.5, face = "bold"),
      plot.margin = margin(10, 4, 1, 4),

    )
}

p01<- plot_prov("01", "Maynas")
p02<- plot_prov("02", "Alto Amazonas")
p03<- plot_prov("03", "Loreto")
p04<- plot_prov("04", "Mariscal R. Castilla")
p05<- plot_prov("05", "Requena")
p06<- plot_prov("06", "Ucayali")
p07<- plot_prov("07", "Datem del Marañón")
p08<- plot_prov("08", "Putumayo")

inc_max<- max(malaria_year$incidence, na.rm = TRUE)
brks<- c(0, 100, 1000, 5000, 9000)

p_legend<- ggplot(data.frame(x = 1, y = 1, z = c(0, inc_max)),
                   aes(x, y, fill = z)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = pal,
    trans = "log1p",
    breaks = brks,
    labels = scales::comma(round(brks)),
    limits = c(0, inc_max),
    name = "Malaria incidence rate\n(per 10,000 inhabitants)",
    na.value = "white",
    guide = guide_colorbar(
        frame.colour = "black"
      )
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 11),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(1.5, "cm")
  )

legend<- get_legend(p_legend)

dist_malaria<-
  ggdraw() +
  draw_plot(p08, x = 0.38, y = 0.75, width = 0.25, height = 0.25) +
  draw_plot(p07, x = 0.00, y = 0.50, width = 0.25, height = 0.25) +
  draw_plot(p03, x = 0.24, y = 0.50, width = 0.25, height = 0.25) +
  draw_plot(p01, x = 0.50, y = 0.50, width = 0.25, height = 0.25) +
  draw_plot(p04, x = 0.75, y = 0.50, width = 0.25, height = 0.25) +
  draw_plot(p02, x = 0.15, y = 0.25, width = 0.25, height = 0.25) +
  draw_plot(p05, x = 0.40, y = 0.25, width = 0.25, height = 0.25) +
  draw_plot(p06, x = 0.30, y = 0.00, width = 0.25, height = 0.25) +
  draw_plot(legend, x = 0.81, y = 0.3, width = 0.002, height = 0.002)

cum_data<-
  distritos %>%
  left_join(

data_malaria %>%
  select(year,iddist,pop_worldp,malaria_cases,deforest_cum) %>%
  filter(year %in% c(2010:2020))
) %>%

  group_by(iddist) %>%
  summarise(
    total_cases = sum(malaria_cases, na.rm = T),
    mean_pop = mean(pop_worldp, na.rm = T)
  ) %>%
  mutate(
    incidence_cum = (total_cases/mean_pop) * 10000
  )

cum_max<- max(cum_data$incidence_cum, na.rm = TRUE)
cum_brks<- c(0, 100, 1000, 10000, 50000)

cum_malaria<-
  cum_data %>%
  ggplot() +
  geom_sf(aes( fill = incidence_cum),col = "white", alpha = .9) +
  geom_sf(data = provinces, linewidth = .8, fill = NA, col = "black") +

  scale_fill_gradientn(
  colours = c("#F3E8FF", "#D9AFFF", "#B876F5", "#9333EA", "#6B1FB8", "#3E0F70"),
  trans = "log1p",
  breaks = cum_brks,
  labels = scales::comma(round(cum_brks)),
  limits = c(0, cum_max),
  na.value = "white",
  guide = guide_colorbar(
    frame.colour = "black",
    frame.linewidth = 0.3
  )
)+
  labs(
    fill = "2010-2020 Cumulative\nMalaria Incidence\n(per 10,000 inhabitants)"
  ) +
  theme_void(base_size = 14) +
  theme(
    legend.title = element_text(face = "bold", size = 16),
    legend.position = c(0.8,0.29),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(1.5, "cm")
  )

  plot_grid(
  cum_malaria,
  dist_malaria,

  rel_widths = c(.9,1),

  labels = c("a","b"),
  label_size = 45
)

ggsave("./figures/figure3.pdf", dpi = 300, width = 25, height = 12)

ggsave("./figures/figure3.png", dpi = 300, width = 25, height = 12, bg = "white")

# Figure 5: deforestation

deforest_primary<-
  distritos %>%
  left_join(

data_malaria %>%
  select(year,iddist,pop_worldp,mapbiomas_def_primary_km2) %>%
  filter(year %in% c(2010:2020)) %>%

  mutate(
    log_deforest = log(mapbiomas_def_primary_km2)
  ) ) %>%

  group_by(iddist) %>%
  summarise(
    totaldef_log = sum(mapbiomas_def_primary_km2)
  ) %>%

  ggplot() +
  geom_sf(aes( fill = totaldef_log),col = "white") +
  geom_sf(data = provinces, linewidth = .4, fill = NA, col = "black") +

  scale_fill_gradientn(
  colours = c("#DCE4F5", "#A8BCE8", "#6E86D1", "#4F5B95", "#2C3568", "#141A3D"),
  trans = "log1p",
  na.value = "white",
  guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "black",
      frame.linewidth = 0.3,
      barwidth = unit(8, "cm"),
      barheight = unit(0.4, "cm"),
      direction = "horizontal",
      reverse = TRUE
    )
) +
  labs(
    fill = "2010-2020 Cumulative area of\nprimary forest deforestation (km²)"
  ) +
  theme_void() +
  theme(
    legend.title = element_text(face = "bold"),
    legend.key.height = unit(1.2, "cm"),
  legend.key.width = unit(0.4, "cm"),
  legend.margin = margin(5, 5, 5, 5),
  legend.position = "bottom"
  )
deforest_primary

deforest_secondary<-
  distritos %>%
  left_join(

data_malaria %>%
  select(year,iddist,pop_worldp,mapbiomas_def_secondary_km2) %>%
  filter(year %in% c(2010:2020)) %>%

  mutate(
    log_deforest = log(mapbiomas_def_secondary_km2)
  ) ) %>%

  group_by(iddist) %>%
  summarise(
    totaldef_log = sum(mapbiomas_def_secondary_km2)
  ) %>%

  ggplot() +
  geom_sf(aes( fill = totaldef_log),col = "white") +
  geom_sf(data = provinces, linewidth = .4, fill = NA, col = "black") +

  scale_fill_gradientn(
  colours = c("#DCEBDF", "#A9CBB0", "#71A87D", "#497A53", "#2C4A32", "#142117"),
  trans = "log1p",
  na.value = "white",
  guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "black",
      frame.linewidth = 0.3,
      barwidth = unit(8, "cm"),
      barheight = unit(0.4, "cm"),
      direction = "horizontal",
      reverse = TRUE
    )
) +
  labs(
    fill = "2010-2020 Cumulative area of\nsecondary forest deforestation (km²)"
  ) +
  theme_void() +
  theme(
    legend.title = element_text(face = "bold"),
    legend.key.height = unit(1.2, "cm"),
  legend.key.width = unit(0.4, "cm"),
  legend.margin = margin(5, 5, 5, 5),
  legend.position = "bottom"
  )
deforest_secondary

def_trends<-
  data_malaria %>%
  select(year,iddist,pop_worldp,
         mapbiomas_def_secondary_km2,
         mapbiomas_def_primary_km2) %>%
  filter(year %in% c(2010:2020)) %>%

  mutate(
    log_deforest_prim = log(mapbiomas_def_primary_km2),
    log_deforest_sec = log(mapbiomas_def_secondary_km2)
  ) %>%
  group_by(year) %>%
  summarise(
    log_deforest_prim = log(sum(mapbiomas_def_primary_km2)),
    log_deforest_sec = log(sum(mapbiomas_def_secondary_km2))
  ) %>%
  mutate(
    year = as.factor(year)
  ) %>%

  ggplot() +
  geom_point(
    aes(x = year, y = log_deforest_prim, color = "Primary forest"),
    size = 2, shape = 5
  ) +
  geom_line(
    aes(x = year, y = log_deforest_prim, color = "Primary forest", group = 1),
    linewidth = 1, alpha = .8
  ) +
  geom_point(
    aes(x = year, y = log_deforest_sec, color = "Secondary forest"),
    size = 2, shape = 5
  ) +
  geom_line(
    aes(x = year, y = log_deforest_sec, color = "Secondary forest", group = 1),
    linewidth = 1, alpha = .8
  ) +
  scale_color_manual(
    name = "Deforestation type",
    values = c(
      "Primary forest" = "#2C3568",
      "Secondary forest" = "#2C4A32"
    )
  ) +

  theme_classic() +
  labs(
    x = "Year", y = "log-transformed deforestation"
  ) +
  theme(
    legend.position = "bottom"
  )

plot_grid(
plot_grid(deforest_primary,
          deforest_secondary,
          labels = c("a","b")),

def_trends,

labels = c("","c"),

nrow = 2)

ggsave("./figures/figure4.png",
       dpi = 300, bg = "white",

       height = 9, width = 7)
