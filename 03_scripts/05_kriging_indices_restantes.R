#############################
# 1. CARGAR PAQUETES Y DATOS
#############################

library(here)
library(dplyr)
library(sf)
library(gstat)
library(ggplot2)
library(purrr)
library(tibble)

datos_utm <- readRDS(here("04_resultados", "datos_limpios", "datos_utm.rds"))
provincias_utm <- readRDS(here("04_resultados", "datos_limpios", "provincias_utm.rds"))
limite_puno <- st_union(provincias_utm)

malla <- st_make_grid(
  limite_puno,
  cellsize = 5000,
  what = "centers"
)

malla_sf <- st_sf(geometry = malla)

malla_sf <- malla_sf[
  lengths(st_intersects(malla_sf, limite_puno)) > 0,
]

nrow(datos_utm)
nrow(malla_sf)

##################################################
# 2. FUNCIÓN AUTOMÁTICA PARA VARIOGRAMA Y KRIGING
##################################################

procesar_indice <- function(nombre_indice) {
  
  formula_indice <- as.formula(
    paste(nombre_indice, "~ 1")
  )
  
  datos_indice <- datos_utm %>%
    filter(
      !is.na(.data[[nombre_indice]]),
      is.finite(.data[[nombre_indice]])
    )
  
  variograma_exp <- variogram(
    formula_indice,
    data = datos_indice,
    cutoff = 300000,
    width = 15000
  )
  
  modelo_inicial <- vgm(
    psill = var(datos_indice[[nombre_indice]], na.rm = TRUE),
    model = "Gau",
    range = 180000,
    nugget = 0.01
  )
  
  modelo_ajustado <- fit.variogram(
    variograma_exp,
    modelo_inicial,
    fit.method = 6
  )
  
  resultado_kriging <- krige(
    formula = formula_indice,
    locations = datos_indice,
    newdata = malla_sf,
    model = modelo_ajustado
  )
  
  validacion <- krige.cv(
    formula = formula_indice,
    locations = datos_indice,
    model = modelo_ajustado,
    nfold = 10
  )
  
  metricas <- tibble(
    indice = toupper(nombre_indice),
    ME = mean(validacion$residual, na.rm = TRUE),
    MAE = mean(abs(validacion$residual), na.rm = TRUE),
    RMSE = sqrt(mean(validacion$residual^2, na.rm = TRUE)),
    correlacion = cor(
      validacion$observed,
      validacion$var1.pred,
      use = "complete.obs"
    ),
    nugget = modelo_ajustado$psill[1],
    meseta_parcial = modelo_ajustado$psill[2],
    rango_m = modelo_ajustado$range[2],
    sse = attr(modelo_ajustado, "SSErr")
  )
  
  resultado_kriging <- resultado_kriging %>%
    rename(
      estimado = var1.pred,
      varianza = var1.var
    )
  
  list(
    indice = nombre_indice,
    variograma = variograma_exp,
    modelo = modelo_ajustado,
    kriging = resultado_kriging,
    validacion = validacion,
    metricas = metricas
  )
}

############################################
# 3. EJECUTAR KRIGING PARA SAVI, EVI Y NDMI
############################################

resultado_savi <- procesar_indice("savi")
resultado_evi  <- procesar_indice("evi")
resultado_ndmi <- procesar_indice("ndmi")

resultado_savi$metricas
resultado_evi$metricas
resultado_ndmi$metricas

#################################################
# 4. UNIR Y COMPARAR LAS MÉTRICAS DE LOS ÍNDICES
#################################################

metricas_indices <- bind_rows(
  resultado_savi$metricas,
  resultado_evi$metricas,
  resultado_ndmi$metricas
) %>%
  arrange(RMSE)

metricas_indices

mejor_indice <- metricas_indices %>%
  slice_min(RMSE, n = 1)

mejor_indice

#############################################
# 5. CREAR MAPAS KRIGING DE SAVI, EVI Y NDMI
#############################################

mapa_savi <- ggplot() +
  geom_sf(
    data = resultado_savi$kriging,
    aes(color = estimado),
    size = 2
  ) +
  geom_sf(
    data = provincias_utm,
    fill = NA,
    color = "black",
    linewidth = 0.35
  ) +
  scale_color_viridis_c(
    option = "C",
    name = "SAVI estimado"
  ) +
  labs(
    title = "Interpolación espacial del SAVI",
    subtitle = "Kriging ordinario, región Puno"
  ) +
  theme_minimal()

mapa_evi <- ggplot() +
  geom_sf(
    data = resultado_evi$kriging,
    aes(color = estimado),
    size = 2
  ) +
  geom_sf(
    data = provincias_utm,
    fill = NA,
    color = "black",
    linewidth = 0.35
  ) +
  scale_color_viridis_c(
    option = "C",
    name = "EVI estimado"
  ) +
  labs(
    title = "Interpolación espacial del EVI",
    subtitle = "Kriging ordinario, región Puno"
  ) +
  theme_minimal()

mapa_ndmi <- ggplot() +
  geom_sf(
    data = resultado_ndmi$kriging,
    aes(color = estimado),
    size = 2
  ) +
  geom_sf(
    data = provincias_utm,
    fill = NA,
    color = "black",
    linewidth = 0.35
  ) +
  scale_color_viridis_c(
    option = "C",
    name = "NDMI estimado"
  ) +
  labs(
    title = "Interpolación espacial del NDMI",
    subtitle = "Kriging ordinario, región Puno"
  ) +
  theme_minimal()

print(mapa_savi)
print(mapa_evi)
print(mapa_ndmi)

# ============================================================
# BLOQUE 6: GUARDAR RESULTADOS DE SAVI, EVI Y NDMI
# ============================================================

dir.create(
  here("04_resultados", "kriging_indices"),
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. GUARDAR MÉTRICAS
# ------------------------------------------------------------

write.csv(
  metricas_indices,
  here("04_resultados", "kriging_indices", "metricas_kriging_indices.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. GUARDAR RESULTADOS ESPACIALES
# ------------------------------------------------------------

st_write(
  resultado_savi$kriging,
  here("04_resultados", "kriging_indices", "kriging_savi.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)

st_write(
  resultado_evi$kriging,
  here("04_resultados", "kriging_indices", "kriging_evi.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)

st_write(
  resultado_ndmi$kriging,
  here("04_resultados", "kriging_indices", "kriging_ndmi.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)

# ------------------------------------------------------------
# 3. GUARDAR OBJETOS RDS
# ------------------------------------------------------------

saveRDS(
  resultado_savi,
  here("04_resultados", "kriging_indices", "resultado_savi.rds")
)

saveRDS(
  resultado_evi,
  here("04_resultados", "kriging_indices", "resultado_evi.rds")
)

saveRDS(
  resultado_ndmi,
  here("04_resultados", "kriging_indices", "resultado_ndmi.rds")
)

# ------------------------------------------------------------
# 4. GUARDAR MAPAS
# ------------------------------------------------------------

ggsave(
  here("04_resultados", "kriging_indices", "mapa_kriging_savi.png"),
  mapa_savi,
  width = 9,
  height = 8,
  dpi = 300
)

ggsave(
  here("04_resultados", "kriging_indices", "mapa_kriging_evi.png"),
  mapa_evi,
  width = 9,
  height = 8,
  dpi = 300
)

ggsave(
  here("04_resultados", "kriging_indices", "mapa_kriging_ndmi.png"),
  mapa_ndmi,
  width = 9,
  height = 8,
  dpi = 300
)

# ------------------------------------------------------------
# 5. GUARDAR SEMIVARIOGRAMAS
# ------------------------------------------------------------

png(
  here("04_resultados", "kriging_indices", "semivariograma_savi.png"),
  width = 1800,
  height = 1300,
  res = 200
)
plot(
  resultado_savi$variograma,
  resultado_savi$modelo,
  main = "Semivariograma experimental y modelo SAVI"
)
dev.off()

png(
  here("04_resultados", "kriging_indices", "semivariograma_evi.png"),
  width = 1800,
  height = 1300,
  res = 200
)
plot(
  resultado_evi$variograma,
  resultado_evi$modelo,
  main = "Semivariograma experimental y modelo EVI"
)
dev.off()

png(
  here("04_resultados", "kriging_indices", "semivariograma_ndmi.png"),
  width = 1800,
  height = 1300,
  res = 200
)
plot(
  resultado_ndmi$variograma,
  resultado_ndmi$modelo,
  main = "Semivariograma experimental y modelo NDMI"
)
dev.off()

