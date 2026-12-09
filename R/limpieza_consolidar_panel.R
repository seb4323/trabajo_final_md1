#data, limpieza y consolidacion del panel financiero ASFI

rm(list = ls())
library(tidyverse)
library(readxl)

dir.create("outputs", showWarnings = FALSE)

#leer y limpiar cada archivo de Indicadores Financieros (ASFI)
leer_asfi_indicadores <- function(ruta) {
  nombre <- basename(ruta)
  partes <- str_split(nombre, "_", simplify = TRUE)
  periodo <- partes[1]
  subsistema <- partes[2]
  
  raw <- read_excel(
    ruta,
    sheet = 1,
    col_names = FALSE,
    col_types = "text",
    .name_repair = "minimal"
  )
  
  es_encabezado <- map_lgl(seq_len(nrow(raw)), \(i) {
    c1 <- raw[[1]][i]
    resto <- unlist(raw[i, -1], use.names = FALSE)
    (is.na(c1) || str_squish(c1) == "") &&
      any(str_detect(toupper(replace_na(resto, "")), "TOTAL")) &&
      sum(!is.na(resto) & str_squish(resto) != "") >= 2
  })
  
  h0 <- which(es_encabezado)[1]
  fila_h0 <- unlist(raw[h0, ], use.names = FALSE)
  
  cols_ent <- which(
    seq_along(fila_h0) >= 2 &
      !is.na(fila_h0) &
      str_squish(fila_h0) != "" &
      !str_detect(toupper(replace_na(fila_h0, "")), "TOTAL")
  )
  entidades <- str_squish(fila_h0[cols_ent])
  
  es_indicador <- map_lgl(seq_len(nrow(raw)), \(i) {
    if (i <= h0 || es_encabezado[i]) return(FALSE)
    c1 <- raw[[1]][i]
    if (is.na(c1) || str_squish(c1) == "") return(FALSE)
    vals <- unlist(raw[i, cols_ent], use.names = FALSE)
    any(!is.na(vals) & str_squish(vals) != "")
  })
  
  filas_ind <- which(es_indicador)
  stopifnot(length(filas_ind) == 87)
  
#conversión numerica e indexacion posicional (ind_01 a ind_87)
#nota: se indexa por posicion porque 202410_BPY tiene 35 variantes tipograficas
#en las etiquetas de texto, pero conserva exactamente el mismo orden de 87 ratios
  datos_ind <- raw[filas_ind, cols_ent, drop = FALSE]
  colnames(datos_ind) <- entidades
  datos_ind <- datos_ind |>
    mutate(across(everything(), as.numeric))
  
  datos_ind |>
    mutate(ind_id = sprintf("ind_%02d", seq_len(n()))) |>
    pivot_longer(-ind_id, names_to = "entidad", values_to = "valor") |>
    pivot_wider(names_from = ind_id, values_from = valor) |>
    mutate(
      periodo = periodo,
      anio = as.integer(substr(periodo, 1, 4)),
      subsistema = subsistema,
      .before = 1
    )
}

#diccionario canonico de indicadores (referencia: 202610_BMU)
extraer_diccionario <- function(ruta) {
  raw <- read_excel(
    ruta,
    sheet = 1,
    col_names = FALSE,
    col_types = "text",
    .name_repair = "minimal"
  )
  
  es_encabezado <- map_lgl(seq_len(nrow(raw)), \(i) {
    c1 <- raw[[1]][i]
    resto <- unlist(raw[i, -1], use.names = FALSE)
    (is.na(c1) || str_squish(c1) == "") &&
      any(str_detect(toupper(replace_na(resto, "")), "TOTAL")) &&
      sum(!is.na(resto) & str_squish(resto) != "") >= 2
  })
  
  h0 <- which(es_encabezado)[1]
  fila_h0 <- unlist(raw[h0, ], use.names = FALSE)
  cols_ent <- which(
    seq_along(fila_h0) >= 2 &
      !is.na(fila_h0) &
      str_squish(fila_h0) != "" &
      !str_detect(toupper(replace_na(fila_h0, "")), "TOTAL")
  )
  
  tibble(
    fila = seq_len(nrow(raw)),
    texto = str_squish(raw[[1]]),
    es_enc = es_encabezado,
    tiene_datos = map_lgl(seq_len(nrow(raw)), \(i) {
      vals <- unlist(raw[i, cols_ent], use.names = FALSE)
      any(!is.na(vals) & str_squish(vals) != "")
    })
  ) |>
    filter(fila > h0, !es_enc, !is.na(texto), texto != "") |>
    mutate(
      seccion = if_else(!tiene_datos & !str_starts(texto, "\\("), texto, NA_character_)
    ) |>
    fill(seccion, .direction = "down") |>
    filter(tiene_datos) |>
    mutate(
      ind_id = sprintf("ind_%02d", row_number()),
      incluido_pca = !(ind_id %in% c("ind_51", "ind_81")),
      motivo_exclusion = case_when(
        ind_id == "ind_51" ~ "Duplicado exacto con signo opuesto de ind_66 (r = -1.000)",
        ind_id == "ind_81" ~ "Duplicado exacto de ind_74 SPREAD EFECTIVO (r = +1.000)",
        TRUE ~ NA_character_
      )
    ) |>
    select(ind_id, seccion, indicador = texto, incluido_pca, motivo_exclusion)
}

#consolidar los 15 archivos y unir con el catalogo oficial de entidades
archivos <- sort(list.files(
  "Data/Indicadores Financieros",
  pattern = "\\.xlsx?$",
  full.names = TRUE
))
stopifnot(length(archivos) == 15)

diccionario <- extraer_diccionario(
  "Data/Indicadores Financieros/202610_BMU_IndicadoresFinancieros.xlsx"
)
catalogo <- read_csv("Data/catalogo_entidades.csv", show_col_types = FALSE)

panel_bruto <- map_dfr(archivos, leer_asfi_indicadores) |>
  left_join(catalogo, by = c("entidad", "subsistema")) |>
  mutate(subsistema = if_else(subsistema == "COO", "CAC", subsistema)) |>
  relocate(
    periodo, anio, subsistema, subsistema_nombre,
    entidad, nombre_corto, nombre_oficial
  ) |>
  arrange(anio, subsistema, entidad)

stopifnot(nrow(panel_bruto) == 198, sum(is.na(panel_bruto$nombre_oficial)) == 0)

#auditoria de NA, imputación justificada y eliminación de duplicados exactos
cols_87 <- sprintf("ind_%02d", 1:87)

na_antes <- sum(is.na(panel_bruto[cols_87]))
filas_con_na <- panel_bruto |>
  filter(if_any(all_of(cols_87), is.na)) |>
  select(periodo, subsistema, entidad, ind_56, ind_58, ind_60)

cat("=== RESUMEN DE LIMPIEZA ===\n")
cat("Archivos leídos:", length(archivos), "\n")
cat("Observaciones en el panel:", nrow(panel_bruto),
    "(", n_distinct(panel_bruto$entidad), "entidades x",
    n_distinct(panel_bruto$periodo), "cortes )\n")
cat("Total de NA antes de imputación:", na_antes, "\n")
print(filas_con_na)

#imputación estructural con 0:
#en 202510, COO CMR registra ind_56 = 0 (sin productos por cartera vencida),
#lo que produce indeterminación 0/0 en ind_58 e ind_60 (0 en 202410 y 202610).
panel_limpio <- panel_bruto |>
  mutate(across(c(ind_58, ind_60), \(x) replace_na(x, 0))) |>
  select(-ind_51, -ind_81)

cols_85 <- setdiff(cols_87, c("ind_51", "ind_81"))

stopifnot(
  sum(is.na(panel_limpio[cols_85])) == 0,
  sum(map_dbl(panel_limpio[cols_85], sd) == 0) == 0
)

cat("Total de NA después de imputación:", sum(is.na(panel_limpio[cols_85])), "\n")
cat("Indicadores únicos listos para PCA:", length(cols_85), "\n")
cat("Columnas con varianza cero:", sum(map_dbl(panel_limpio[cols_85], sd) == 0), "\n\n")

cat("Conteo de observaciones por subsistema y periodo:\n")
print(table(panel_limpio$subsistema, panel_limpio$periodo))

saveRDS(panel_limpio, "outputs/panel_limpio.rds")
write_excel_csv(panel_limpio, "outputs/panel_limpio.csv")
write_excel_csv(diccionario, "outputs/diccionario_indicadores.csv")

cat("\nArchivos guardados en outputs/: panel_limpio.rds, panel_limpio.csv y diccionario_indicadores.csv\n")

