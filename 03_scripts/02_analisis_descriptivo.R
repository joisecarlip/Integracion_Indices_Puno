#####################
# 1. CARGAR PAQUETES
#####################

library(here)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)

########################################################
# 2. IMPORTAR LA BASE LIMPIA Y LOS LÍMITES PROVINCIALES
########################################################

datos_limpios <- read_csv(
  here("04_resultados", "datos_limpios", "Base_Puno_2025_limpia.csv"),
  show_col_types = FALSE
)

datos_utm <- readRDS(
  here("04_resultados", "datos_limpios", "datos_utm.rds")
)

provincias_utm <- readRDS(
  here("04_resultados", "datos_limpios", "provincias_utm.rds")
)

nrow(datos_limpios)
nrow(datos_utm)
nrow(provincias_utm)

#####################################
# 3. ESTADÍSTICA DESCRIPTIVA GENERAL
#####################################

resumen_general <- datos_limpios %>%
  summarise(
    across(
      c(
        ndvi, savi, evi, ndmi,
        precipitacion_mm, temperatura_c,
        altitud_m, pendiente_grados
      ),
      list(
        media = ~ mean(.x, na.rm = TRUE),
        mediana = ~ median(.x, na.rm = TRUE),
        sd = ~ sd(.x, na.rm = TRUE),
        min = ~ min(.x, na.rm = TRUE),
        max = ~ max(.x, na.rm = TRUE)
      )
    )
  )

resumen_general

#######################################
# 4: RESUMEN DESCRIPTIVO POR PROVINCIA
#######################################

resumen_provincial <- datos_limpios %>%
  group_by(provincia) %>%
  summarise(
    n = n(),
    ndvi = mean(ndvi),
    savi = mean(savi),
    evi = mean(evi),
    ndmi = mean(ndmi),
    precipitacion_mm = mean(precipitacion_mm),
    temperatura_c = mean(temperatura_c),
    altitud_m = mean(altitud_m),
    pendiente_grados = mean(pendiente_grados),
    .groups = "drop"
  ) %>%
  arrange(desc(ndvi))

resumen_provincial

##################################################
# 5. GRÁFICO COMPARATIVO DE ÍNDICES POR PROVINCIA
##################################################

indices_prov <- resumen_provincial %>%
  select(provincia, ndvi, savi, evi, ndmi) %>%
  pivot_longer(cols = ndvi:ndmi, names_to = "indice", values_to = "valor")

grafico_indices <- ggplot(
  indices_prov,
  aes(
    x = reorder(provincia, valor),
    y = valor,
    fill = indice
  )
) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(
    title = "Promedio de índices de vegetación por provincia",
    x = "Provincia",
    y = "Valor promedio",
    fill = "Índice"
  ) +
  theme_minimal()

print(grafico_indices)

###########################################
# 6. BOXPLOTS DE LOS ÍNDICES POR PROVINCIA
###########################################

datos_indices <- datos_limpios %>%
  select(provincia, ndvi, savi, evi, ndmi) %>%
  pivot_longer(cols = ndvi:ndmi, names_to = "indice", values_to = "valor")

grafico_boxplot <- ggplot(
  datos_indices,
  aes(
    x = provincia,
    y = valor,
    fill = indice
  )
) +
  geom_boxplot(outlier.alpha = 0.4) +
  coord_flip() +
  facet_wrap(~ indice, scales = "free_x") +
  labs(
    title = "Distribución de índices de vegetación por provincia",
    x = "Provincia",
    y = "Valor del índice"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none"
  )

print(grafico_boxplot)

###################################################
# 7. CORRELACIÓN ENTRE ÍNDICES Y VARIABLES LOCALES
###################################################

install.packages("corrplot")
library(corrplot)

variables_cor <- datos_limpios %>%
  select(ndvi, savi, evi, ndmi, precipitacion_mm, temperatura_c, altitud_m, pendiente_grados)

matriz_cor <- cor(variables_cor, use = "complete.obs", method = "spearman")

round(matriz_cor, 3)

corrplot(
  matriz_cor,
  method = "color",
  type = "upper",
  tl.col = "black",
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.7
)

########################################################
# 8. GUARDAR TABLAS Y GRÁFICOS DEL ANÁLISIS DESCRIPTIVO
########################################################

dir.create(
  here("04_resultados", "tablas"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  here("04_resultados", "graficos"),
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  resumen_provincial,
  here("04_resultados", "tablas", "resumen_provincial.csv")
)

write_csv(
  as.data.frame(matriz_cor),
  here("04_resultados", "tablas", "matriz_correlacion.csv")
)

ggsave(
  here("04_resultados", "graficos", "indices_por_provincia.png"),
  grafico_indices,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  here("04_resultados", "graficos", "boxplots_indices_provincia.png"),
  grafico_boxplot,
  width = 11,
  height = 8,
  dpi = 300
)

png(
  here("04_resultados", "graficos", "matriz_correlacion.png"),
  width = 1800,
  height = 1400,
  res = 200
)

corrplot(
  matriz_cor,
  method = "color",
  type = "upper",
  tl.col = "black",
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.7
)

dev.off()

saveRDS(
  resumen_provincial,
  here("04_resultados", "tablas", "resumen_provincial.rds")
)

