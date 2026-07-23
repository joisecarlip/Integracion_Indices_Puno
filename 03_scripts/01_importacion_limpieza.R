############################
# 1. INSTALACIÓN DE PAQUETES
############################

install.packages(c("here", "readr", "dplyr", "tidyr","janitor", "sf", "ggplot2"))

#######################################
# 2. LIMPIAR ENTORNO Y CARGAR PAQUETES
#######################################

rm(list = ls())
graphics.off()
cat("\014")

library(here)
library(readr)
library(dplyr)
library(tidyr)
library(janitor)
library(sf)
library(ggplot2)

#################################################
# 3. VERIFICAR LA CARPETA PRINCIPAL DEL PROYECTO
#################################################

here()

###################################################
# 4. DEFINIR Y COMPROBAR LAS RUTAS DE LOS ARCHIVOS
###################################################

ruta_csv <- here("01_datos", "Base_Puno_2025.csv")
ruta_limites <- here("02_limites", "Provincias_Puno.shp")

file.exists(ruta_csv)
file.exists(ruta_limites)

#############################################
# 5. IMPORTAR EL CSV Y REVISAR SU ESTRUCTURA
#############################################

datos <- read_csv(ruta_csv, show_col_types = FALSE,
  na = c("", "NA", "N/A", "NULL", "-9999")
)

dim(datos)
names(datos)
head(datos)

#################################################
# 6. NORMALIZAR COLUMNAS Y NOMBRES DE PROVINCIAS
#################################################

datos <- datos %>%
  clean_names() %>%
  mutate(
    provincia = toupper(trimws(provincia)),
    provincia = iconv(provincia, from = "UTF-8", to = "ASCII//TRANSLIT")
  )

names(datos)
sort(unique(datos$provincia))

############################################
# 7. REVISAR VALORES FALTANTES Y DUPLICADOS
############################################

colSums(is.na(datos))

sum(duplicated(datos))

datos %>%
  count(longitud, latitud) %>%
  filter(n > 1)

# ============================================================
# 8. FILTRAR RANGOS VÁLIDOS DE LAS VARIABLES
# ============================================================

datos_limpios <- datos %>%
  filter(
    between(longitud, -72, -68),
    between(latitud, -18, -13),
    between(ndvi, -1, 1),
    between(savi, -1.5, 1.5),
    between(evi, -1, 1),
    between(ndmi, -1, 1),
    precipitacion_mm >= 0,
    between(temperatura_c, -20, 40),
    between(altitud_m, 0, 7000),
    between(pendiente_grados, 0, 90)
  )

nrow(datos)
nrow(datos_limpios)
summary(datos_limpios)

##########################################################################
# 9. CONVERTIR LOS DATOS EN PUNTOS ESPACIALES Y PROYECTARLOS A UTM 19 SUR
##########################################################################

datos_sf <- st_as_sf(datos_limpios, coords = c("longitud", "latitud"), crs = 4326, remove = FALSE)
datos_utm <- st_transform(datos_sf, 32719)

st_crs(datos_sf)
st_crs(datos_utm)

####################################################################
# 10. IMPORTAR LOS LÍMITES PROVINCIALES Y PROYECTARLOS A UTM 19 SUR
####################################################################

provincias <- st_read(ruta_limites, quiet = TRUE)
provincias_utm <- st_transform(provincias, 32719)

nrow(provincias)
st_crs(provincias_utm)
sum(!st_is_valid(provincias_utm))

###################################################
# 11. IDENTIFICAR Y FILTRAR LAS PROVINCIAS DE PUNO
###################################################

names(provincias)
provincias_utm <- provincias_utm %>%
  mutate(
    nombdep = toupper(trimws(nombdep)),
    nombdep = iconv(nombdep, from = "UTF-8", to = "ASCII//TRANSLIT")
  ) %>%
  filter(nombdep == "PUNO")

nrow(provincias_utm)
sort(provincias_utm$nombprov)

################################################
# 12. VALIDAR PUNTOS Y EXCLUIR SUPERFICIES ACUÁTICAS
################################################

# Unir los límites terrestres de las provincias de Puno
limite_puno <- st_union(provincias_utm)

# Identificar puntos dentro y fuera de los polígonos terrestres
dentro <- lengths(st_intersects(datos_utm, limite_puno)) > 0

cat("Puntos terrestres:", sum(dentro), "\n")
cat("Puntos en superficie acuática o fuera del polígono terrestre:", sum(!dentro), "\n")

# Guardar los puntos del lago o superficie acuática
puntos_lago <- datos_utm[!dentro, ]

# Base final para el análisis de vegetación terrestre
datos_utm <- datos_utm[dentro, ]
datos_limpios <- datos_limpios[dentro, ]

cat("Registros finales para el análisis:", nrow(datos_limpios), "\n")

################################################
# CREAR CARPETAS DE SALIDA
################################################

dir.create(
  here("04_resultados", "datos_limpios"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  here("04_resultados", "graficos"),
  recursive = TRUE,
  showWarnings = FALSE
)

################################################
# GUARDAR BASES Y OBJETOS ESPACIALES
################################################

write_csv(
  datos_limpios,
  here(
    "04_resultados",
    "datos_limpios",
    "Base_Puno_2025_limpia.csv"
  )
)

saveRDS(
  datos_utm,
  here(
    "04_resultados",
    "datos_limpios",
    "datos_utm.rds"
  )
)

saveRDS(
  provincias_utm,
  here(
    "04_resultados",
    "datos_limpios",
    "provincias_utm.rds"
  )
)

saveRDS(
  puntos_lago,
  here(
    "04_resultados",
    "datos_limpios",
    "puntos_lago_excluidos.rds"
  )
)

################################################
# MAPA 1: PUNTOS TERRESTRES FINALES
################################################

mapa_control <- ggplot() +
  geom_sf(
    data = provincias_utm,
    fill = "white",
    color = "black",
    linewidth = 0.4
  ) +
  geom_sf(
    data = datos_utm,
    aes(color = ndvi),
    size = 1
  ) +
  scale_color_viridis_c(name = "NDVI") +
  labs(
    title = "Puntos terrestres de muestreo",
    subtitle = "Provincias del departamento de Puno, 2025",
    x = "Coordenada Este",
    y = "Coordenada Norte"
  ) +
  theme_minimal()

print(mapa_control)

ggsave(
  filename = here(
    "04_resultados",
    "graficos",
    "mapa_control_ndvi.png"
  ),
  plot = mapa_control,
  width = 9,
  height = 7,
  dpi = 300
)

################################################
# MAPA 2: PUNTOS EXCLUIDOS EN SUPERFICIE ACUÁTICA
################################################

mapa_puntos_lago <- ggplot() +
  geom_sf(
    data = provincias_utm,
    fill = "white",
    color = "black",
    linewidth = 0.4
  ) +
  geom_sf(
    data = puntos_lago,
    color = "red",
    size = 1.5,
    alpha = 0.8
  ) +
  labs(
    title = "Puntos excluidos por superficie acuática",
    subtitle = "Observaciones ubicadas principalmente sobre el lago Titicaca",
    x = "Coordenada Este",
    y = "Coordenada Norte"
  ) +
  theme_minimal()

print(mapa_puntos_lago)

ggsave(
  filename = here(
    "04_resultados",
    "graficos",
    "mapa_puntos_excluidos_lago.png"
  ),
  plot = mapa_puntos_lago,
  width = 9,
  height = 7,
  dpi = 300
)

################################################
# MAPA 3: COMPARACIÓN GENERAL (TIERRA VS AGUA)
################################################

mapa_comparacion <- ggplot() +
  geom_sf(
    data = provincias_utm,
    fill = "white",
    color = "black",
    linewidth = 0.4
  ) +
  geom_sf(
    data = datos_utm,
    color = "darkgreen",
    size = 0.7,
    alpha = 0.8
  ) +
  geom_sf(
    data = puntos_lago,
    color = "red",
    size = 1.2,
    alpha = 0.9
  ) +
  labs(
    title = "Clasificación de puntos del estudio",
    subtitle = "Verde: puntos terrestres | Rojo: puntos excluidos por agua",
    x = "Coordenada Este",
    y = "Coordenada Norte"
  ) +
  theme_minimal()

print(mapa_comparacion)

ggsave(
  filename = here(
    "04_resultados",
    "graficos",
    "mapa_comparacion_tierra_agua.png"
  ),
  plot = mapa_comparacion,
  width = 9,
  height = 7,
  dpi = 300
)
