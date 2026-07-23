#####################
# 1. CARGAR PAQUETES
#####################
install.packages("spdep")
library(here)
library(dplyr)
library(sf)
library(spdep)
library(ggplot2)

#########################################
# 2.IMPORTAR PUNTOS Y LÍMITES PROCESADOS
#########################################

datos_utm <- readRDS(here("04_resultados", "datos_limpios", "datos_utm.rds"))
provincias_utm <- readRDS(here("04_resultados", "datos_limpios", "provincias_utm.rds"))

nrow(datos_utm)
nrow(provincias_utm)
st_crs(datos_utm)

#######################################
# 3. CREAR VECINOS ESPACIALES K-NN
# Se usarán los 8 vecinos más cercanos
#######################################

coordenadas <- st_coordinates(datos_utm)

vecinos_knn <- knearneigh(
  coordenadas,
  k = 8
)

vecinos <- knn2nb(vecinos_knn)

pesos <- nb2listw(
  vecinos,
  style = "W",
  zero.policy = TRUE
)

summary(vecinos)

##############################################
# 4. MORAN GLOBAL PARA NDVI, SAVI, EVI Y NDMI
##############################################

moran_ndvi <- moran.test(
  datos_utm$ndvi,
  pesos,
  zero.policy = TRUE
)

moran_savi <- moran.test(
  datos_utm$savi,
  pesos,
  zero.policy = TRUE
)

moran_evi <- moran.test(
  datos_utm$evi,
  pesos,
  zero.policy = TRUE
)

moran_ndmi <- moran.test(
  datos_utm$ndmi,
  pesos,
  zero.policy = TRUE
)

moran_ndvi
moran_savi
moran_evi
moran_ndmi

#########################################
# 5. CREAR TABLA RESUMEN DE MORAN GLOBAL
#########################################

tabla_moran <- tibble(
  indice = c("NDVI", "SAVI", "EVI", "NDMI"),
  moran_i = c(
    unname(moran_ndvi$estimate[1]),
    unname(moran_savi$estimate[1]),
    unname(moran_evi$estimate[1]),
    unname(moran_ndmi$estimate[1])
  ),
  esperado = c(
    unname(moran_ndvi$estimate[2]),
    unname(moran_savi$estimate[2]),
    unname(moran_evi$estimate[2]),
    unname(moran_ndmi$estimate[2])
  ),
  p_valor = c(
    moran_ndvi$p.value,
    moran_savi$p.value,
    moran_evi$p.value,
    moran_ndmi$p.value
  )
)

tabla_moran

##################################
# 6. MORAN LOCAL (LISA) PARA NDVI
##################################

lisa_ndvi <- localmoran(
  datos_utm$ndvi,
  pesos,
  zero.policy = TRUE
)

datos_utm$lisa_i <- lisa_ndvi[, 1]
datos_utm$lisa_p <- lisa_ndvi[, 5]

z_ndvi <- as.numeric(scale(datos_utm$ndvi))
rezago_ndvi <- lag.listw(
  pesos,
  z_ndvi,
  zero.policy = TRUE
)

datos_utm$cluster_lisa <- case_when(
  datos_utm$lisa_p >= 0.05 ~ "No significativo",
  z_ndvi > 0 & rezago_ndvi > 0 ~ "Alto-Alto",
  z_ndvi < 0 & rezago_ndvi < 0 ~ "Bajo-Bajo",
  z_ndvi > 0 & rezago_ndvi < 0 ~ "Alto-Bajo",
  z_ndvi < 0 & rezago_ndvi > 0 ~ "Bajo-Alto"
)

table(datos_utm$cluster_lisa)

#########################################
# 7. MAPA LISA Y GUARDADO DE RESULTADOS
#########################################

dir.create(here("04_resultados", "autocorrelacion"), recursive = TRUE, showWarnings = FALSE)

# Crear mapa LISA
mapa_lisa <- ggplot() +
  geom_sf(
    data = provincias_utm,
    fill = "gray95",
    color = "gray40",
    linewidth = 0.3
  ) +
  geom_sf(
    data = datos_utm,
    aes(color = cluster_lisa),
    size = 1.4,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = c(
      "Alto-Alto" = "red",
      "Bajo-Bajo" = "blue",
      "Alto-Bajo" = "orange",
      "Bajo-Alto" = "lightblue",
      "No significativo" = "gray70"
    )
  ) +
  labs(
    title = "Clusters espaciales LISA del NDVI en Puno",
    subtitle = "Moran local con 8 vecinos más cercanos",
    color = "Tipo de cluster"
  ) +
  theme_minimal()

print(mapa_lisa)

# Guardar tabla de Moran global
write.csv(
  tabla_moran,
  here("04_resultados", "autocorrelacion", "moran_global_indices.csv"),
  row.names = FALSE
)

# Guardar puntos con resultados LISA
st_write(
  datos_utm,
  here("04_resultados", "autocorrelacion", "lisa_ndvi.gpkg"),
  delete_dsn = TRUE,
  quiet = TRUE
)

# Guardar mapa
ggsave(
  here("04_resultados", "autocorrelacion", "mapa_lisa_ndvi.png"),
  mapa_lisa,
  width = 10,
  height = 8,
  dpi = 300
)

# Guardar objeto procesado
saveRDS(
  datos_utm,
  here("04_resultados", "autocorrelacion", "datos_lisa_ndvi.rds")
)

