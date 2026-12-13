#reduccion dimensional (PCA estandarizado) y detección de atipicos

rm(list = ls())
library(tidyverse)
library(factoextra)

dir.create("outputs/figuras", recursive = TRUE, showWarnings = FALSE)

#cargar panel limpio y diccionario de indicadores
panel <- readRDS("outputs/panel_limpio.rds")
diccionario <- read_csv("outputs/diccionario_indicadores.csv", show_col_types = FALSE)

cols_pca <- diccionario |>
  filter(incluido_pca) |>
  pull(ind_id)

X_raw <- panel |> select(all_of(cols_pca))

#diagnostico de escalas: matriz de covarianzas vs correlaciones
#al igual que en clase, revisamos diag(cov(X)) antes de ajustar el PCA
#como la varianza maxima supera en >1.9e10 veces a la
#minima hay que estandarizar
varianzas <- diag(cov(X_raw))

cat("=== DIAGNÓSTICO DE VARIANZAS (diag(cov(X))) ===\n")
cat(sprintf("Varianza máxima: %.2f (%s)\n", max(varianzas), names(which.max(varianzas))))
cat(sprintf("Varianza mínima: %.6f (%s)\n", min(varianzas), names(which.min(varianzas))))
cat(sprintf("Razón max/min: %.0f veces -> se adopta PCA estandarizado (scale. = TRUE)\n\n",
            max(varianzas) / min(varianzas)))

#ajuste del PCA estandarizado en espacio comun
pca_mod <- prcomp(X_raw, center = TRUE, scale. = TRUE)

#orientacion canonica de signos (los signos de SVD son arbitrarios, fijarlos
#garantiza interpretacion financiera estable):
#PC1(+) = mayor ingreso/margen operativo
#PC2(+) = mayor ROA
#PC3(+) = mayor CAP (solvencia)
orientar_pc <- function(pca_obj, pc_idx, var_ref) {
  if (pca_obj$rotation[var_ref, pc_idx] < 0) {
    pca_obj$rotation[, pc_idx] <- -pca_obj$rotation[, pc_idx]
    pca_obj$x[, pc_idx] <- -pca_obj$x[, pc_idx]
  }
  pca_obj
}

pca_mod <- orientar_pc(pca_mod, 1, "ind_45")
pca_mod <- orientar_pc(pca_mod, 2, "ind_43")
pca_mod <- orientar_pc(pca_mod, 3, "ind_33")

#criterios de retencion de componentes (Kaiser, >= 80% y codo del Scree Plot)
autovalores <- pca_mod$sdev^2
var_pct <- (autovalores / sum(autovalores)) * 100
var_acum  <- cumsum(var_pct)

tabla_varianza <- tibble(
  componente = paste0("PC", seq_along(autovalores)),
  orden = seq_along(autovalores),
  autovalor = autovalores,
  var_pct = var_pct,
  var_acum = var_acum
)

n_kaiser <- sum(autovalores > 1)
n_80  <- which(var_acum >= 80)[1]

cat("=== VARIANZA EXPLICADA (PRIMEROS 15 DE 85 COMPONENTES) ===\n")
print(tabla_varianza |> slice_head(n = 15) |> mutate(across(autovalor:var_acum, ~ round(.x, 2))))
cat(sprintf("\nCriterio de Kaiser (lambda > 1): %d componentes (%.2f%% varianza)\n",
            n_kaiser, var_acum[n_kaiser]))
cat(sprintf("Umbral >= 80%% de varianza: %d componentes (%.2f%% varianza)\n\n",
            n_80, var_acum[n_80]))

#scree plot para evaluar visualmente el quiebre antes de elegir m
g_scree <- fviz_screeplot(
  pca_mod, ncp = 15, addlabels = TRUE,
  barfill = "#1B4F72", barcolor = "#1B4F72", linecolor = "#C0392B",
  main = "Scree Plot del PCA Estandarizado (primeros 15 de 85 componentes)",
  xlab = "Componente Principal",
  ylab = "Porcentaje de varianza explicada (%)"
) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "#1E8449") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(10, 22, 10, 10))

print(g_scree)
ggsave("outputs/figuras/pca_screeplot.png", g_scree, width = 8, height = 4.5, dpi = 300)

#decision tras inspeccionar la tabla y el scree plot:
#entre PC5 (5.99%, lambda = 5.09) y PC6 (4.11%, lambda = 3.50) se observa el
#quiebre más claro antes de la meseta. se elige m = 5 componentes.
m_ret <- 5
cat(sprintf("Decisión de retención (codo): m = %d componentes (%.2f%% varianza)\n\n",
            m_ret, var_acum[m_ret]))

#interpretacion económica de los ejes (cargas y círculo de correlaciones)
cargas_pca <- as_tibble(pca_mod$rotation[, 1:m_ret], rownames = "ind_id") |>
  left_join(diccionario |> select(ind_id, seccion, indicador), by = "ind_id") |>
  relocate(ind_id, seccion, indicador)

cat("=== TOP 5 CARGAS ABSOLUTAS EN PC1, PC2 Y PC3 ===\n")
for (pc in c("PC1", "PC2", "PC3")) {
  cat(paste0("\n-- ", pc, " --\n"))
  cargas_pca |>
    arrange(desc(abs(.data[[pc]]))) |>
    slice_head(n = 5) |>
    transmute(ind_id, carga = round(.data[[pc]], 3), indicador = str_trunc(indicador, 55)) |>
    print(n = 5)
}

#circulo de correlaciones con etiquetas financieras legibles (Top 12)
pca_etq <- pca_mod
stopifnot(identical(rownames(pca_etq$rotation), cols_pca))

nombres_cortos <- diccionario |>
  filter(incluido_pca) |>
  mutate(
    etq = case_when(
      ind_id == "ind_43" ~ "ROA",
      ind_id == "ind_44" ~ "ROE",
      ind_id == "ind_87" ~ "Utilidad Neta",
      ind_id == "ind_42" ~ "Res. Op. Neto A.I.",
      ind_id == "ind_45" ~ "Ingresos Fin./Act.",
      ind_id == "ind_38" ~ "Res. Fin. Bruto/Act.",
      ind_id == "ind_39" ~ "Res. Op. Bruto/Act.",
      ind_id == "ind_40" ~ "Res. Op. desp. Incob.",
      ind_id == "ind_66" ~ "Gasto Admin./Act.",
      ind_id == "ind_67" ~ "Gasto Admin./Act. Prod.",
      ind_id == "ind_83" ~ "Gastos Admin. (Spread)",
      ind_id == "ind_74" ~ "Spread Efectivo",
      ind_id == "ind_75" ~ "Margen Financiero",
      ind_id == "ind_76" ~ "Margen Fin. Act. Prod.",
      ind_id == "ind_77" ~ "Ing. Fin. Act. Prod.",
      ind_id == "ind_54" ~ "Prod. Cartera Vigente",
      TRUE ~ str_trunc(str_remove_all(indicador, "\\s*\\(\\d+\\)"), 28)
    ),
    etq = make.unique(etq)
  ) |>
  pull(etq)

rownames(pca_etq$rotation) <- nombres_cortos

g_var <- fviz_pca_var(
  pca_etq, select.var = list(contrib = 12),
  col.var = "contrib", gradient.cols = c("#AED6F1", "#2E86C1", "#922B21"),
  repel = TRUE,
  title = "Top 12 indicadores con mayor contribución (PC1 vs. PC2)"
) +
  labs(
    x = "PC1 (19.9%): Margen financiero e intensidad operativa",
    y = "PC2 (15.0%): Rentabilidad neta vs. deterioro de cartera",
    color = "Contrib."
  )

print(g_var)
ggsave("outputs/figuras/pca_variables.png", g_var, width = 8.5, height = 5.8, dpi = 300)

#deteccion multivariante de outliers via PCA (T2 estructural y Q residual)
scores_todos <- pca_mod$x

#distancia estructural T2 de Hotelling en los primeros 5 componentes
t2_pca  <- rowSums(sweep(scores_todos[, 1:m_ret]^2, 2, autovalores[1:m_ret], "/"))
umbral_t2 <- qchisq(0.975, df = m_ret)

#error cuadratico residual Q (SPE) en los componentes descartados (PC6:85)
q_res <- rowSums(scores_todos[, (m_ret + 1):ncol(scores_todos)]^2)
umbral_q <- quantile(q_res, 0.95)

diag_outliers <- panel |>
  transmute(
    periodo, anio, subsistema, entidad, nombre_corto,
    T2_pca = round(t2_pca, 2),
    Q_res  = round(q_res, 2),
    es_outlier_T2 = t2_pca > umbral_t2,
    es_outlier_Q  = q_res > umbral_q
  ) |>
  filter(es_outlier_T2 | es_outlier_Q) |>
  arrange(desc(T2_pca / max(t2_pca) + Q_res / max(q_res)))

cat("\n=== DETECCIÓN DE ATÍPICOS MULTIVARIANTES (T2 EN PC1:5 Y Q EN PC6:85) ===\n")
cat(sprintf("Umbral T2 (chi2, 97.5%%, gl=%d): %.2f | Observaciones > umbral: %d\n",
            m_ret, umbral_t2, sum(t2_pca > umbral_t2)))
cat(sprintf("Umbral Q  (percentil 95)      : %.2f | Observaciones > umbral: %d\n",
            umbral_q, sum(q_res > umbral_q)))
print(as.data.frame(diag_outliers |> slice_head(n = 10)), row.names = FALSE)

#prueba de sensibilidad sin BNA (atipico estructural principal)
idx_sin_bna <- panel$entidad != "BNA"
pca_sin_bna <- prcomp(X_raw[idx_sin_bna, ], center = TRUE, scale. = TRUE)
var_acum_sin_bna <- cumsum((pca_sin_bna$sdev^2) / sum(pca_sin_bna$sdev^2) * 100)

cat(sprintf("\nPrueba de sensibilidad sin BNA (PC1:%d): %.2f%% vs %.2f%% con BNA\n",
            m_ret, var_acum_sin_bna[m_ret], var_acum[m_ret]))

#guardar insumos del PCA para clustering y trayectorias
pca_resultados <- list(
  panel = panel,
  diccionario = diccionario,
  cols_pca = cols_pca,
  X_raw = X_raw,
  pca_mod = pca_mod,
  autovalores = autovalores,
  tabla_varianza  = tabla_varianza,
  cargas_pca  = cargas_pca,
  m_ret  = m_ret,
  n_kaiser  = n_kaiser,
  n_80  = n_80,
  scores_todos = scores_todos,
  t2_pca  = t2_pca,
  umbral_t2 = umbral_t2,
  q_res = q_res,
  umbral_q  = umbral_q,
  var_acum_sin_bna = var_acum_sin_bna
)

saveRDS(pca_resultados, "outputs/pca_resultados.rds")
cat("\n¡guardado outputs/pca_resultados.rds y figuras PCA en outputs/figuras/.\n")

