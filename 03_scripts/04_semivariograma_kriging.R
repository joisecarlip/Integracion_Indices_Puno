#####################
# 1. CARGAR PAQUETES
#####################

install.packages(c("gstat", "terra"))
library(here)
library(dplyr)
library(sf)
library(gstat)
library(ggplot2)
library(terra)

############################################
# 2. CARGAR Y PREPARAR LOS DATOS ESPACIALES
############################################

datos_utm <- readRDS(here("04_resultados", "datos_limpios", "datos_utm.rds"))
provincias_utm <- readRDS(here("04_resultados", "datos_limpios", "provincias_utm.rds"))

datos_kriging <- datos_utm %>%
  filter(
    !is.na(ndvi),
    is.finite(ndvi)
  )

nrow(datos_kriging)
summary(datos_kriging$ndvi)
st_crs(datos_kriging)

######################################################
# 3. CALCULAR EL SEMIVARIOGRAMA EXPERIMENTAL DEL NDVI
######################################################

variograma_exp <- variogram(ndvi ~ 1, data = datos_kriging, cutoff = 300000, width = 15000)
variograma_exp

grafico_variograma_exp <- ggplot(
  variograma_exp,
  aes(x = dist, y = gamma)
) +
  geom_point(size = 2) +
  geom_line() +
  labs(
    title = "Semivariograma experimental del NDVI",
    x = "Distancia (m)",
    y = "Semivarianza"
  ) +
  theme_minimal()

print(grafico_variograma_exp)

##################################################
# 4. AJUSTAR Y COMPARAR MODELOS DE SEMIVARIOGRAMA
##################################################

modelo_esferico <- fit.variogram(
  variograma_exp,
  vgm(
    psill = 0.15,
    model = "Sph",
    range = 400000,
    nugget = 0.001
  ),
  fit.method = 6
)

modelo_esferico
attr(modelo_esferico, "SSErr")

modelo_exponencial <- fit.variogram(
  variograma_exp,
  vgm(
    psill = 0.12,
    model = "Exp",
    range = 250000,
    nugget = 0.005
  )
)

modelo_gaussiano <- fit.variogram(
  variograma_exp,
  vgm(
    psill = 0.12,
    model = "Gau",
    range = 250000,
    nugget = 0.005
  )
)

# Mostrar parámetros ajustados
modelo_esferico
modelo_exponencial
modelo_gaussiano

# Comparar errores de ajuste
errores_modelos <- tibble(
  modelo = c("Esférico", "Exponencial", "Gaussiano"),
  sse = c(
    attr(modelo_esferico, "SSErr"),
    attr(modelo_exponencial, "SSErr"),
    attr(modelo_gaussiano, "SSErr")
  )
) %>%
  arrange(sse)

errores_modelos

###########################################
# 4A. AJUSTE DE MODELOS DEL SEMIVARIOGRAMA
###########################################

modelo_gaussiano <- fit.variogram(
  variograma_exp,
  vgm(
    psill = 0.08,
    model = "Gau",
    range = 125000,
    nugget = 0.009
  ),
  fit.method = 6
)

modelo_gaussiano
attr(modelo_gaussiano, "SSErr")
modelo_seleccionado <- modelo_gaussiano

tabla_modelo <- tibble(
  modelo = "Gaussiano",
  nugget = modelo_seleccionado$psill[1],
  meseta_parcial = modelo_seleccionado$psill[2],
  meseta_total = sum(modelo_seleccionado$psill),
  rango_m = modelo_seleccionado$range[2],
  sse = attr(modelo_seleccionado, "SSErr")
)

tabla_modelo

###########################################
# 5. GRAFICAR EL MODELO GAUSSIANO AJUSTADO
###########################################

grafico_variograma_ajustado <- plot(
  variograma_exp,
  modelo_seleccionado,
  main = "Semivariograma experimental y modelo gaussiano"
)

print(grafico_variograma_ajustado)

############################################
# 6. CREAR MALLA DE PREDICCIÓN PARA KRIGING
############################################

limite_puno <- st_union(provincias_utm)
malla <- st_make_grid(
  limite_puno,
  cellsize = 5000,
  what = "centers"
)

malla_sf <- st_sf(
  geometry = malla
)

dentro_puno <- lengths(
  st_intersects(malla_sf, limite_puno)
) > 0

malla_sf <- malla_sf[dentro_puno, ]

nrow(malla_sf)
st_crs(malla_sf)

mapa_malla <- ggplot() +
  geom_sf(
    data = provincias_utm,
    fill = "gray95",
    color = "gray40"
  ) +
  geom_sf(
    data = malla_sf,
    size = 0.3
  ) +
  labs(
    title = "Malla de predicción para Kriging",
    subtitle = "Resolución espacial aproximada de 5 km"
  ) +
  theme_minimal()

print(mapa_malla)

#########################################
# 7. EJECUTAR KRIGING ORDINARIO DEL NDVI
#########################################

kriging_ndvi <- krige(
  formula = ndvi ~ 1,
  locations = datos_kriging,
  newdata = malla_sf,
  model = modelo_seleccionado
)

kriging_ndvi
summary(kriging_ndvi$var1.pred)
summary(kriging_ndvi$var1.var)

kriging_ndvi <- kriging_ndvi %>%
  rename(
    ndvi_estimado = var1.pred,
    varianza_kriging = var1.var
  )

mapa_kriging_ndvi <- ggplot() +
  geom_sf(
    data = kriging_ndvi,
    aes(color = ndvi_estimado),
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
    name = "NDVI estimado"
  ) +
  labs(
    title = "Interpolación espacial del NDVI mediante Kriging",
    subtitle = "Región Puno, resolución aproximada de 5 km"
  ) +
  theme_minimal()

print(mapa_kriging_ndvi)

##########################################
# 8. INCERTIDUMBRE, VALIDACIÓN Y GUARDADO
##########################################

dir.create(
  here("04_resultados", "kriging"),
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. MAPA DE VARIANZA DEL KRIGING
# ------------------------------------------------------------

mapa_varianza <- ggplot() +
  geom_sf(
    data = kriging_ndvi,
    aes(color = varianza_kriging),
    size = 2
  ) +
  geom_sf(
    data = provincias_utm,
    fill = NA,
    color = "black",
    linewidth = 0.35
  ) +
  scale_color_viridis_c(
    option = "B",
    name = "Varianza"
  ) +
  labs(
    title = "Incertidumbre de la interpolación Kriging",
    subtitle = "Varianza de predicción del NDVI"
  ) +
  theme_minimal()

print(mapa_varianza)

# ------------------------------------------------------------
# 2. VALIDACIÓN CRUZADA
# ------------------------------------------------------------

validacion_ndvi <- krige.cv(
  formula = ndvi ~ 1,
  locations = datos_kriging,
  model = modelo_seleccionado,
  nfold = 10
)

# Métricas de validación
metricas_validacion <- tibble(
  ME = mean(validacion_ndvi$residual, na.rm = TRUE),
  MAE = mean(abs(validacion_ndvi$residual), na.rm = TRUE),
  RMSE = sqrt(mean(validacion_ndvi$residual^2, na.rm = TRUE)),
  correlacion = cor(
    validacion_ndvi$observed,
    validacion_ndvi$var1.pred,
    use = "complete.obs"
  )
)

metricas_validacion

# ------------------------------------------------------------
# 3. GUARDAR TABLAS
# ------------------------------------------------------------

write.csv(
  tabla_modelo,
  here("04_resultados", "kriging", "modelo_variograma_ndvi.csv"),
  row.names = FALSE
)

write.csv(
  metricas_validacion,
  here("04_resultados", "kriging", "validacion_kriging_ndvi.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. GUARDAR DATOS ESPACIALES
# ------------------------------------------------------------

st_write(
  kriging_ndvi,
  here("04_resultados", "kriging", "kriging_ndvi.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)

saveRDS(
  kriging_ndvi,
  here("04_resultados", "kriging", "kriging_ndvi.rds")
)

# ------------------------------------------------------------
# 5. GUARDAR GRÁFICOS
# ------------------------------------------------------------

ggsave(
  here("04_resultados", "kriging", "mapa_kriging_ndvi.png"),
  mapa_kriging_ndvi,
  width = 9,
  height = 8,
  dpi = 300
)

ggsave(
  here("04_resultados", "kriging", "mapa_varianza_kriging.png"),
  mapa_varianza,
  width = 9,
  height = 8,
  dpi = 300
)

png(
  here("04_resultados", "kriging", "semivariograma_ajustado.png"),
  width = 1800,
  height = 1300,
  res = 200
)

plot(
  variograma_exp,
  modelo_seleccionado,
  main = "Semivariograma experimental y modelo gaussiano"
)

dev.off()

