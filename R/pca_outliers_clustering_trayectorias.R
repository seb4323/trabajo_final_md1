#PCA estandarizado, deteccion de outliers, Clustering y Trayectorias

rm(list = ls())
library(tidyverse)
library(cluster)
library(factoextra)

set.seed(4323)

#cargar panel limpio y diccionario de indicadores
panel <- readRDS("outputs/panel_limpio.rds")
diccionario <- read_csv("outputs/diccionario_indicadores.csv", show_col_types = FALSE)

cols_pca <- diccionario |>
  filter(incluido_pca) |>
  pull(ind_id)

X_raw <- panel |> select(all_of(cols_pca))

#diagnostico de varianzas originales
varianzas <- diag(cov(X_raw))
cat("=== DIAGNÓSTICO DE ESCALA (diag(cov(X))) ===\n")
cat(sprintf("Varianza máxima: %.2f (%s)\n", max(varianzas), names(which.max(varianzas))))
cat(sprintf("Varianza mínima: %.6f (%s)\n", min(varianzas), names(which.min(varianzas))))
cat(sprintf("Razón max/min  : %.0f veces -> se estandariza con matriz R (scale. = TRUE)\n\n",
            max(varianzas) / min(varianzas)))

#PCA sobre matriz de correlaciones (center = TRUE, scale. = TRUE)
pca_mod <- prcomp(X_raw, center = TRUE, scale. = TRUE)

#orientacion canonica de signos (evita inversiones arbitrarias de SVD entre equipos):
#PC1(+) = mayor ingreso/margen operativo | PC2(+) = mayor ROA | PC3(+) = mayor CAP
orientar_pc <- function(pca_obj, pc_idx, var_ref) {
  if (pca_obj$rotation[var_ref, pc_idx] < 0) {
    pca_obj$rotation[, pc_idx] <- -pca_obj$rotation[, pc_idx]
    pca_obj$x[, pc_idx] <- -pca_obj$x[, pc_idx]
  }
  pca_obj
}
pca_mod <- orientar_pc(pca_mod, 1, "ind_45") # Ingresos Financieros / Activo+Contingente
pca_mod <- orientar_pc(pca_mod, 2, "ind_43") # ROA
pca_mod <- orientar_pc(pca_mod, 3, "ind_33") # CAP

autovalores <- pca_mod$sdev^2
var_pct <- (autovalores / sum(autovalores)) * 100
var_acum <- cumsum(var_pct)

tabla_varianza <- tibble(
  componente = paste0("PC", seq_along(autovalores)),
  orden = seq_along(autovalores),
  autovalor = autovalores,
  var_pct = var_pct,
  var_acum = var_acum
)

n_kaiser <- sum(autovalores > 1)
n_80 <- which(var_acum >= 80)[1]
m_ret <- 5 # Codo del scree plot: PC5=5.99% (eig=5.11) -> PC6 cae a 4.11% (eig=3.51)

cat("=== RESUMEN PCA (198 obs x 85 indicadores estandarizados) ===\n")
print(tabla_varianza |> slice_head(n = 15) |> mutate(across(autovalor:var_acum, ~ round(.x, 2))))
cat(sprintf("\nCriterio Kaiser (lambda > 1): %d componentes (%.2f%% varianza)\n",
            n_kaiser, var_acum[n_kaiser]))
cat(sprintf("Umbral >= 80%% varianza      : %d componentes (%.2f%% varianza)\n",
            n_80, var_acum[n_80]))
cat(sprintf("Codo retenido para cluster  : %d componentes (%.2f%% varianza)\n\n",
            m_ret, var_acum[m_ret]))

#cargas (loadings / autovectores) unidas con el diccionario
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

#deteccion de outliers multivariantes vía PCA (T2 estructural y Q residual)
scores_todos <- pca_mod$x
#T2 de Hotelling en los primeros m_ret componentes (outliers estructurales)
t2_pca <- rowSums(sweep(scores_todos[, 1:m_ret]^2, 2, autovalores[1:m_ret], "/"))
umbral_t2 <- qchisq(0.975, df = m_ret)

#estadistico Q / SPE en los últimos componentes (violaciones de correlación)
q_res <- rowSums(scores_todos[, (m_ret + 1):ncol(scores_todos)]^2)
umbral_q <- quantile(q_res, 0.95)

#prueba de sensibilidad sin BNA (outlier estructural principal)
idx_sin_bna <- panel$entidad != "BNA"
pca_sin_bna <- prcomp(X_raw[idx_sin_bna, ], center = TRUE, scale. = TRUE)
var_acum_sin_bna <- cumsum((pca_sin_bna$sdev^2) / sum(pca_sin_bna$sdev^2) * 100)
cat(sprintf("\nSensibilidad PCA sin BNA (PC1:5): %.2f%% vs %.2f%% con BNA\n\n",
            var_acum_sin_bna[m_ret], var_acum[m_ret]))

#clustering sobre PC1:5 (flujo completo: Hopkins, comparación, validación)
X_pc5 <- scores_todos[, 1:m_ret]
X_pc14 <- scores_todos[, 1:n_80]
X_z85 <- scale(X_raw)

#tendencia al agrupamiento (Estadístico de Hopkins)
set.seed(4323)
hopkins_pc5 <- get_clust_tendency(X_pc5, n = 50, graph = FALSE)$hopkins_stat
cat(sprintf("=== AGRUPABILIDAD ===\nEstadístico de Hopkins (PC1:5, n=50): %.4f (H > 0.75 indica alta agrupabilidad)\n\n",
            hopkins_pc5))

#funcion auxiliar para evaluar 7 metodos en cualquier espacio
evaluar_clustering <- function(mat, ks = 2:7, seed = 123) {
  D_euc <- dist(mat, method = "euclidean")
  D_man <- dist(mat, method = "manhattan")
  
  hc_s <- hclust(D_euc, method = "single")
  hc_c <- hclust(D_euc, method = "complete")
  hc_a <- hclust(D_euc, method = "average")
  hc_w <- hclust(D_euc, method = "ward.D2")
  
  cofenetica <- tibble(
    metodo = c("simple", "completo", "promedio", "ward.D2"),
    corr_cofenetica = c(
      cor(cophenetic(hc_s), D_euc),
      cor(cophenetic(hc_c), D_euc),
      cor(cophenetic(hc_a), D_euc),
      cor(cophenetic(hc_w), D_euc)
    )
  )
  
  set.seed(seed)
  sil_tabla <- tibble(
    k = ks,
    kmeans   = map_dbl(ks, \(k) mean(silhouette(kmeans(mat, centers = k, nstart = 50)$cluster, D_euc)[, 3])),
    pam_euc  = map_dbl(ks, \(k) pam(D_euc, k = k, diss = TRUE)$silinfo$avg.width),
    pam_man  = map_dbl(ks, \(k) pam(D_man, k = k, diss = TRUE)$silinfo$avg.width),
    simple   = map_dbl(ks, \(k) mean(silhouette(cutree(hc_s, k), D_euc)[, 3])),
    completo = map_dbl(ks, \(k) mean(silhouette(cutree(hc_c, k), D_euc)[, 3])),
    promedio = map_dbl(ks, \(k) mean(silhouette(cutree(hc_a, k), D_euc)[, 3])),
    ward.D2  = map_dbl(ks, \(k) mean(silhouette(cutree(hc_w, k), D_euc)[, 3]))
  )
  
  list(
    D_euc = D_euc, D_man = D_man,
    hc_w = hc_w, hc_a = hc_a,
    cofenetica = cofenetica,
    sil_tabla = sil_tabla
  )
}

ev_pc5  <- evaluar_clustering(X_pc5)
ev_pc14 <- evaluar_clustering(X_pc14)
ev_z85  <- evaluar_clustering(X_z85)

cat("=== CORRELACIÓN COFENÉTICA (PC1:5) ===\n")
print(ev_pc5$cofenetica |> mutate(corr_cofenetica = round(corr_cofenetica, 4)))

cat("\n=== SILUETA PROMEDIO POR MÉTODO Y K (PC1:5) ===\n")
print(as.data.frame(ev_pc5$sil_tabla), digits = 4, row.names = FALSE)

#comparacion entre espacios (justifica usar PC1:5 frente a PC1:14 y Z85)
comp_espacios <- tibble(
  espacio = c("PC1:5 (56.3%)", "PC1:14 (81.1%)", "85 variables Z"),
  kmeans_k5 = c(
    ev_pc5$sil_tabla$kmeans[ev_pc5$sil_tabla$k == 5],
    ev_pc14$sil_tabla$kmeans[ev_pc14$sil_tabla$k == 5],
    ev_z85$sil_tabla$kmeans[ev_z85$sil_tabla$k == 5]
  ),
  ward_k5 = c(
    ev_pc5$sil_tabla$ward.D2[ev_pc5$sil_tabla$k == 5],
    ev_pc14$sil_tabla$ward.D2[ev_pc14$sil_tabla$k == 5],
    ev_z85$sil_tabla$ward.D2[ev_z85$sil_tabla$k == 5]
  ),
  pam_man_k5 = c(
    ev_pc5$sil_tabla$pam_man[ev_pc5$sil_tabla$k == 5],
    ev_pc14$sil_tabla$pam_man[ev_pc14$sil_tabla$k == 5],
    ev_z85$sil_tabla$pam_man[ev_z85$sil_tabla$k == 5]
  )
)
cat("\n=== COMPARACIÓN DE ESPACIOS (k = 5) ===\n")
print(as.data.frame(comp_espacios), digits = 4, row.names = FALSE)

# Nota analítica sobre enlace promedio: verificar por qué su silueta es alta en k=2
cat("\nTamaños de grupo en Enlace Promedio (k=2) -> aisla solo a BNA (3 obs):\n")
print(table(cutree(ev_pc5$hc_a, 2)))

#modelo final elegido: k-means (k = 5) sobre PC1:5, contrastado con Ward.D2
set.seed(4323)
km_final <- kmeans(X_pc5, centers = 5, nstart = 50)
cl_ward5 <- cutree(ev_pc5$hc_w, k = 5)
cl_pam5  <- pam(ev_pc5$D_man, k = 5, diss = TRUE)$clustering

#indice de Rand Ajustado (ARI) en R base
calc_ari <- function(c1, c2) {
  tab <- table(c1, c2)
  comb2 <- function(x) sum(choose(x, 2))
  index <- comb2(tab)
  a <- comb2(rowSums(tab))
  b <- comb2(colSums(tab))
  n_tot <- choose(sum(tab), 2)
  esperado <- a * b / n_tot
  (index - esperado) / (0.5 * (a + b) - esperado)
}

ari_km_ward <- calc_ari(km_final$cluster, cl_ward5)
ari_km_pam  <- calc_ari(km_final$cluster, cl_pam5)

sil_final <- silhouette(km_final$cluster, ev_pc5$D_euc)
cat(sprintf("\n=== VALIDACIÓN DEL MODELO FINAL (k-means, k=5 en PC1:5) ===\n"))
cat(sprintf("Silueta promedio : %.4f\n", mean(sil_final[, 3])))
cat(sprintf("R2 (BSS / TSS)   : %.2f%%\n", (km_final$betweenss / km_final$totss) * 100))
cat(sprintf("ARI k-means vs Ward.D2 (k=5): %.4f\n", ari_km_ward))
cat(sprintf("ARI k-means vs PAM Man (k=5): %.4f\n\n", ari_km_pam))

#etiquetado deterministico de los 5 clusters según sus medianas reales
resumen_raw_cl <- panel |>
  mutate(cl_raw = km_final$cluster) |>
  group_by(cl_raw) |>
  summarise(
    med_cap = median(ind_33),
    med_roa = median(ind_43),
    med_roe = median(ind_44),
    med_spread = median(ind_74),
    .groups = "drop"
  )

id_solvencia   <- resumen_raw_cl$cl_raw[which.max(resumen_raw_cl$med_cap)]
id_riesgo      <- resumen_raw_cl$cl_raw[which.min(resumen_raw_cl$med_roa)]
id_microfin    <- resumen_raw_cl$cl_raw[which.max(resumen_raw_cl$med_spread)]
id_tradicional <- resumen_raw_cl$cl_raw[which.max(resumen_raw_cl$med_roe)]
id_nucleo      <- setdiff(resumen_raw_cl$cl_raw, c(id_solvencia, id_riesgo, id_microfin, id_tradicional))
stopifnot(length(id_nucleo) == 1)

mapa_clusters <- tibble(
  cl_raw = c(id_tradicional, id_microfin, id_solvencia, id_riesgo, id_nucleo),
  cluster_id = 1:5,
  cluster_nombre = factor(
    c(
      "C1: Banca Tradicional",
      "C2: Microfinanzas Especializadas",
      "C3: Alta Solvencia",
      "C4: Entidades en Tensión",
      "C5: Núcleo Coop. y Microfin."
    ),
    levels = c(
      "C1: Banca Tradicional",
      "C2: Microfinanzas Especializadas",
      "C3: Alta Solvencia",
      "C4: Entidades en Tensión",
      "C5: Núcleo Coop. y Microfin."
    )
  )
)

#consolidar panel enriquecido, perfiles y trayectorias 2024 - 2026
panel_modelo <- panel |>
  mutate(
    PC1 = scores_todos[, 1],
    PC2 = scores_todos[, 2],
    PC3 = scores_todos[, 3],
    PC4 = scores_todos[, 4],
    PC5 = scores_todos[, 5],
    T2_pca = t2_pca,
    Q_res = q_res,
    es_outlier_T2 = t2_pca > umbral_t2,
    es_outlier_Q = q_res > umbral_q,
    cl_raw = km_final$cluster,
    cl_ward5 = cl_ward5,
    silueta_obs = sil_final[, 3]
  ) |>
  left_join(mapa_clusters, by = "cl_raw") |>
  select(-cl_raw) |>
  relocate(
    periodo, anio, subsistema, subsistema_nombre, entidad, nombre_corto, nombre_oficial,
    cluster_id, cluster_nombre, silueta_obs, PC1:PC5, T2_pca, Q_res, es_outlier_T2, es_outlier_Q
  )

#perfilamiento en escala original (medianas en %)
perfiles_clusters <- panel_modelo |>
  group_by(cluster_id, cluster_nombre) |>
  summarise(
    n_obs = n(),
    entidades_unicas = n_distinct(entidad),
    silueta_media = mean(silueta_obs),
    mora_pct = median(ind_12) * 100,
    reprog_pct = median(ind_11) * 100,
    liquidez_cp_pct = median(ind_27) * 100,
    cap_pct = median(ind_33) * 100,
    roa_pct = median(ind_43) * 100,
    roe_pct = median(ind_44) * 100,
    gasto_admin_pct = median(ind_66) * 100,
    spread_pct = median(ind_74) * 100,
    .groups = "drop"
  )

cat("=== PERFILES DE CLUSTERS (MEDIANAS EN ESCALA ORIGINAL, %) ===\n")
print(as.data.frame(perfiles_clusters |> mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)

cat("\n=== VALIDACIÓN EXTERNA: CLUSTER VS. SUBSISTEMA LEGAL ===\n")
print(table(panel_modelo$cluster_nombre, panel_modelo$subsistema))

# Evolución temporal 2024 -> 2025 -> 2026 y migraciones de cluster
trayectorias <- panel_modelo |>
  select(entidad, nombre_corto, subsistema, anio, cluster_nombre, PC1:PC5,
         mora = ind_12, roa = ind_43, cap = ind_33) |>
  pivot_wider(
    names_from = anio,
    values_from = c(cluster_nombre, PC1, PC2, PC3, PC4, PC5, mora, roa, cap)
  ) |>
  mutate(
    desplaz_pc1_5 = sqrt(
      (PC1_2026 - PC1_2024)^2 + (PC2_2026 - PC2_2024)^2 +
        (PC3_2026 - PC3_2024)^2 + (PC4_2026 - PC4_2024)^2 +
        (PC5_2026 - PC5_2024)^2
    ),
    desplaz_pc1_2 = sqrt((PC1_2026 - PC1_2024)^2 + (PC2_2026 - PC2_2024)^2),
    cambio_cluster = (cluster_nombre_2024 != cluster_nombre_2025) |
      (cluster_nombre_2025 != cluster_nombre_2026),
    delta_mora_pp = (mora_2026 - mora_2024) * 100,
    delta_roa_pp  = (roa_2026 - roa_2024) * 100
  ) |>
  arrange(desc(desplaz_pc1_5))

migraciones <- trayectorias |>
  filter(cambio_cluster) |>
  select(subsistema, entidad, nombre_corto,
         c2024 = cluster_nombre_2024, c2025 = cluster_nombre_2025, c2026 = cluster_nombre_2026,
         delta_mora_pp, delta_roa_pp, desplaz_pc1_5)

cat(sprintf("\n=== ENTIDADES QUE MIGRARON DE CLUSTER (2024 -> 2026): %d de 66 ===\n",
            nrow(migraciones)))
print(as.data.frame(migraciones |> mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)

cat("\n=== TOP 10 MAYOR DESPLAZAMIENTO MULTIVARIANTE (2024 -> 2026 en PC1:5) ===\n")
print(as.data.frame(
  trayectorias |>
    slice_head(n = 10) |>
    select(subsistema, entidad, nombre_corto, desplaz_pc1_5, delta_mora_pp, delta_roa_pp, cambio_cluster) |>
    mutate(across(where(is.numeric), ~ round(.x, 2)))
), row.names = FALSE)


resultados_modelo <- list(
  panel_modelo = panel_modelo,
  diccionario = diccionario,
  pca_mod = pca_mod,
  tabla_varianza = tabla_varianza,
  cargas_pca = cargas_pca,
  hopkins_pc5 = hopkins_pc5,
  cofenetica_pc5 = ev_pc5$cofenetica,
  sil_pc5 = ev_pc5$sil_tabla,
  comp_espacios = comp_espacios,
  km_final = km_final,
  hc_ward = ev_pc5$hc_w,
  ari_km_ward = ari_km_ward,
  ari_km_pam = ari_km_pam,
  perfiles_clusters = perfiles_clusters,
  trayectorias = trayectorias,
  migraciones = migraciones,
  umbral_t2 = umbral_t2,
  umbral_q = umbral_q,
  var_acum_sin_bna = var_acum_sin_bna
)

saveRDS(resultados_modelo, "outputs/resultados_modelo.rds")
write_excel_csv(panel_modelo, "outputs/panel_con_clusters.csv")
write_excel_csv(perfiles_clusters, "outputs/perfiles_clusters.csv")
write_excel_csv(migraciones, "outputs/migraciones_2024_2026.csv")
write_excel_csv(ev_pc5$sil_tabla, "outputs/comparacion_clustering.csv")

cat("\n¡Modelado completo! Objetos guardados en outputs/resultados_modelo.rds y tablas CSV.\n")


