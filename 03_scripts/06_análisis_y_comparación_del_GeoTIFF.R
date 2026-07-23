###################################
# 1. IMPORTAR Y REVISAR EL GEOTIFF
###################################

library(here)
library(terra)

ruta_tif <- here(
  "01_datos",
  "Indices_Clima_Topografia_Puno_2025.tif"
)

raster_puno <- rast(ruta_tif)

raster_puno
names(raster_puno)
nlyr(raster_puno)
res(raster_puno)
ext(raster_puno)
crs(raster_puno)

###################################
# 2. CONFIGURAR ESPACIO TEMPORAL DE TERRA
###################################

terra::tmpFiles(remove = TRUE)

ruta_temp <- here(
  "04_resultados",
  "temp_terra"
)

dir.create(
  ruta_temp,
  recursive = TRUE,
  showWarnings = FALSE
)

terraOptions(
  tempdir = ruta_temp,
  memfrac = 0.6,
  progress = 1
)

gc()

terraOptions()

###################################
# 3. RECORTAR Y ENMASCARAR EL GEOTIFF
###################################

provincias_utm <- readRDS(
  here("04_resultados", "datos_limpios", "provincias_utm.rds")
)

provincias_vect <- vect(provincias_utm)

dir.create(
  here("04_resultados", "raster"),
  recursive = TRUE,
  showWarnings = FALSE
)

raster_puno_mask <- crop(
  raster_puno,
  provincias_vect,
  mask = TRUE,
  filename = here(
    "04_resultados",
    "raster",
    "indices_puno_recortados.tif"
  ),
  overwrite = TRUE,
  wopt = list(
    gdal = c(
      "COMPRESS=DEFLATE",
      "BIGTIFF=YES"
    )
  )
)

raster_puno_mask

###################################
# 4. VISUALIZAR EL NDVI DEL GEOTIFF
###################################

plot(
  raster_puno_mask[["NDVI"]],
  main = "NDVI original del GeoTIFF - Región Puno"
)

plot(
  provincias_vect,
  add = TRUE,
  border = "black",
  lwd = 0.6
)

###################################
# 5. CALCULAR ESTADISTICAS DEL GEOTIFF
###################################

estadisticas_raster <- global(
  raster_puno_mask,
  fun = c("mean", "sd", "min", "max"),
  na.rm = TRUE
)

estadisticas_raster

###################################
# 6. ORDENAR LAS ESTADISTICAS DEL GEOTIFF
###################################

tabla_estadisticas_raster <- data.frame(
  variable = names(raster_puno_mask),
  media = estadisticas_raster$mean,
  desviacion_estandar = estadisticas_raster$sd,
  minimo = estadisticas_raster$min,
  maximo = estadisticas_raster$max
)

tabla_estadisticas_raster

###################################
# 7. DEPURAR VALORES EXTREMOS DEL EVI
###################################

raster_puno_mask[["EVI"]] <- ifel(
  raster_puno_mask[["EVI"]] < -1 |
    raster_puno_mask[["EVI"]] > 1,
  NA,
  raster_puno_mask[["EVI"]]
)

estadisticas_raster <- global(
  raster_puno_mask,
  fun = c("mean", "sd", "min", "max"),
  na.rm = TRUE
)

tabla_estadisticas_raster <- data.frame(
  variable = names(raster_puno_mask),
  media = estadisticas_raster$mean,
  desviacion_estandar = estadisticas_raster$sd,
  minimo = estadisticas_raster$min,
  maximo = estadisticas_raster$max
)

tabla_estadisticas_raster

###################################
# 8. VERIFICAR PIXELES VALIDOS DEL EVI
###################################

frecuencia_evi <- global(
  !is.na(raster_puno_mask[["EVI"]]),
  fun = "sum",
  na.rm = TRUE
)

frecuencia_evi

###################################
# 9. REDUCIR EL RASTER PARA ESTADISTICAS PROVINCIALES
###################################

terraOptions(
  tempdir = ruta_temp,
  memfrac = 0.3,
  todisk = TRUE,
  progress = 1
)

gc()

raster_500m <- aggregate(
  raster_puno_mask,
  fact = 5,
  fun = mean,
  na.rm = TRUE,
  filename = here(
    "04_resultados",
    "raster",
    "indices_puno_500m.tif"
  ),
  overwrite = TRUE,
  wopt = list(
    gdal = c(
      "COMPRESS=DEFLATE",
      "BIGTIFF=YES"
    )
  )
)

raster_500m
res(raster_500m)

###################################
# 10. CALCULAR PROMEDIOS POR PROVINCIA
###################################

estadisticas_provincia <- data.frame(
  ID = seq_len(nrow(provincias_vect))
)

for (variable in names(raster_500m)) {
  
  resultado <- terra::extract(
    raster_500m[[variable]],
    provincias_vect,
    fun = mean,
    na.rm = TRUE
  )
  
  estadisticas_provincia[[variable]] <- resultado[[2]]
  
  gc()
}

estadisticas_provincia$provincia <- provincias_utm$nombprov

estadisticas_provincia <- estadisticas_provincia |>
  dplyr::select(
    provincia,
    NDVI,
    SAVI,
    EVI,
    NDMI,
    precipitacion_mm,
    temperatura_c,
    altitud_m,
    pendiente_grados
  ) |>
  dplyr::arrange(desc(NDVI))

estadisticas_provincia

###################################
# 11. COMPARAR RASTER Y CSV POR PROVINCIA
###################################

resumen_csv <- datos_limpios |>
  dplyr::group_by(provincia) |>
  dplyr::summarise(
    ndvi_csv = mean(ndvi, na.rm = TRUE),
    savi_csv = mean(savi, na.rm = TRUE),
    evi_csv = mean(evi, na.rm = TRUE),
    ndmi_csv = mean(ndmi, na.rm = TRUE),
    .groups = "drop"
  )

comparacion_raster_csv <- estadisticas_provincia |>
  dplyr::select(
    provincia,
    NDVI,
    SAVI,
    EVI,
    NDMI
  ) |>
  dplyr::rename(
    ndvi_raster = NDVI,
    savi_raster = SAVI,
    evi_raster = EVI,
    ndmi_raster = NDMI
  ) |>
  dplyr::left_join(
    resumen_csv,
    by = "provincia"
  ) |>
  dplyr::mutate(
    diferencia_ndvi = ndvi_raster - ndvi_csv,
    diferencia_savi = savi_raster - savi_csv,
    diferencia_evi = evi_raster - evi_csv,
    diferencia_ndmi = ndmi_raster - ndmi_csv
  )

comparacion_raster_csv

###################################
# 12. CALCULAR CORRELACION RASTER Y CSV
###################################

correlacion_raster_csv <- data.frame(
  indice = c("NDVI", "SAVI", "EVI", "NDMI"),
  correlacion = c(
    cor(
      comparacion_raster_csv$ndvi_raster,
      comparacion_raster_csv$ndvi_csv
    ),
    cor(
      comparacion_raster_csv$savi_raster,
      comparacion_raster_csv$savi_csv
    ),
    cor(
      comparacion_raster_csv$evi_raster,
      comparacion_raster_csv$evi_csv
    ),
    cor(
      comparacion_raster_csv$ndmi_raster,
      comparacion_raster_csv$ndmi_csv
    )
  )
)

correlacion_raster_csv

###################################
# 13. GUARDAR RESULTADOS DEL GEOTIFF
###################################

dir.create(
  here("04_resultados", "raster"),
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  tabla_estadisticas_raster,
  here(
    "04_resultados",
    "raster",
    "estadisticas_generales_geotiff.csv"
  ),
  row.names = FALSE
)

write.csv(
  estadisticas_provincia,
  here(
    "04_resultados",
    "raster",
    "estadisticas_geotiff_por_provincia.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparacion_raster_csv,
  here(
    "04_resultados",
    "raster",
    "comparacion_raster_csv.csv"
  ),
  row.names = FALSE
)

write.csv(
  correlacion_raster_csv,
  here(
    "04_resultados",
    "raster",
    "correlacion_raster_csv.csv"
  ),
  row.names = FALSE
)

saveRDS(
  raster_500m,
  here(
    "04_resultados",
    "raster",
    "raster_puno_500m.rds"
  )
)

