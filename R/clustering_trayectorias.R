#clustering validado y trayectorias 2024 - 2026

rm(list = ls())
library(tidyverse)
library(cluster)     # pam, silhouette
library(factoextra)  # get_clust_tendency, fviz_dist, fviz_nbclust, fviz_silhouette, fviz_dend

set.seed(4323)
dir.create("outputs/figuras", recursive = TRUE, showWarnings = FALSE)

#preparacion: cargar insumos del PCA
pca_res <- readRDS("outputs/pca_resultados.rds")

panel        <- pca_res$panel
diccionario  <- pca_res$diccionario
X_raw        <- pca_res$X_raw
scores_todos <- pca_res$scores_todos
m_ret        <- pca_res$m_ret
n_80         <- pca_res$n_80

#espacio principal seleccionado por el codo del scree plot: PC1:5
X_pc5  <- scores_todos[, 1:m_ret]
rownames(X_pc5) <- paste0(panel$entidad, "_", substr(panel$anio, 3, 4))

#espacios alternativos para verificar empíricamente el beneficio de reducir ruido
X_pc14 <- scores_todos[, 1:n_80]
X_z85  <- scale(X_raw)

#agrupabilidad: estadistico de Hopkins y matriz de distancias ordenada
set.seed(4323)
hopkins_pc5 <- get_clust_tendency(X_pc5, n = 50, graph = FALSE)$hopkins_stat

cat("=== AGRUPABILIDAD (PC1:5) ===\n")
cat(sprintf("Estadístico de Hopkins (n = 50): %.4f (H > 0.75 indica alta agrupabilidad)\n\n",
            hopkins_pc5))

#distancias: Euclidiana (L2, principal) y Manhattan (L1, contraste robusto)
D_euc <- dist(X_pc5, method = "euclidean")
D_man <- dist(X_pc5, method = "manhattan")

g_dist <- fviz_dist(D_euc, show_labels = FALSE) +
  labs(title = "Matriz de distancias euclidianas ordenadas (PC1:5)")
print(g_dist)
ggsave("outputs/figuras/matriz_distancias.png", g_dist, width = 6.5, height = 5.5, dpi = 300)

#ajuste jerarquico y evaluacion de la jerarquia (4 criterios de enlace)
hc_s <- hclust(D_euc, method = "single")
hc_c <- hclust(D_euc, method = "complete")
hc_a <- hclust(D_euc, method = "average")
hc_w <- hclust(D_euc, method = "ward.D2")

cofenetica_pc5 <- tibble(
  metodo = c("simple", "completo", "promedio", "ward.D2"),
  corr_cofenetica = c(
    cor(cophenetic(hc_s), D_euc),
    cor(cophenetic(hc_c), D_euc),
    cor(cophenetic(hc_a), D_euc),
    cor(cophenetic(hc_w), D_euc)
  )
)

cat("=== CORRELACIÓN COFENÉTICA (PC1:5) ===\n")
print(cofenetica_pc5 |> mutate(corr_cofenetica = round(corr_cofenetica, 4)))

#eleccion de K, algoritmo y espacio
#graficos de diagnostico para decidir K (WSS, silueta y alturas de fusion)
set.seed(4323)
g_wss <- fviz_nbclust(X_pc5, kmeans, method = "wss", k.max = 8, nstart = 50) +
  geom_vline(xintercept = 5, linetype = "dashed", color = "#C0392B") +
  labs(
    title = "Método del codo (WSS) — k-means sobre PC1:5",
    x = "Número de clusters (k)",
    y = "Suma de cuadrados intra-cluster (WSS)"
  )
print(g_wss)
ggsave("outputs/figuras/eleccion_k_wss.png", g_wss, width = 7, height = 4.5, dpi = 300)

set.seed(4323)
g_sil_km <- fviz_nbclust(X_pc5, kmeans, method = "silhouette", k.max = 8, nstart = 50) +
  labs(
    title = "Silueta promedio por k — k-means (PC1:5)",
    x = "Número de clusters (k)",
    y = "Ancho promedio de silueta"
  )
g_sil_ward <- fviz_nbclust(X_pc5, hcut, method = "silhouette", hc_method = "ward.D2", k.max = 8) +
  labs(
    title = "Silueta promedio por k — Jerárquico Ward.D2 (PC1:5)",
    x = "Número de clusters (k)",
    y = "Ancho promedio de silueta"
  )
print(g_sil_km)
print(g_sil_ward)
ggsave("outputs/figuras/eleccion_k_silueta_kmeans.png", g_sil_km, width = 7, height = 4.5, dpi = 300)
ggsave("outputs/figuras/eleccion_k_silueta_ward.png", g_sil_ward, width = 7, height = 4.5, dpi = 300)

alturas <- rev(hc_w$height)[1:10]
df_alt  <- tibble(k_grupos = 1:10, altura = alturas)
g_alt <- ggplot(df_alt, aes(x = k_grupos, y = altura)) +
  geom_line(color = "#1B4F72", linewidth = 0.9) +
  geom_point(size = 2.5, color = "#1B4F72") +
  geom_vline(xintercept = 5, linetype = "dashed", color = "#C0392B") +
  scale_x_continuous(breaks = 1:10) +
  labs(
    title = "Alturas de fusión en Ward.D2 (salto marcado al pasar de 5 a 4 grupos)",
    x = "Número de grupos tras la fusión",
    y = "Altura de fusión"
  ) +
  theme_minimal()
print(g_alt)
ggsave("outputs/figuras/ward_alturas_fusion.png", g_alt, width = 7, height = 4.5, dpi = 300)

#comparacion cuantitativa de 7 algoritmos en PC1:5, PC1:14 y 85 variables Z
evaluar_siluetas <- function(mat, ks = 2:7, seed = 4323) {
  d_e <- dist(mat, method = "euclidean")
  d_m <- dist(mat, method = "manhattan")
  h_s <- hclust(d_e, method = "single")
  h_c <- hclust(d_e, method = "complete")
  h_a <- hclust(d_e, method = "average")
  h_w <- hclust(d_e, method = "ward.D2")
  
  set.seed(seed)
  tibble(
    k        = ks,
    kmeans   = map_dbl(ks, \(k) mean(silhouette(kmeans(mat, centers = k, nstart = 50)$cluster, d_e)[, 3])),
    pam_euc  = map_dbl(ks, \(k) pam(d_e, k = k, diss = TRUE)$silinfo$avg.width),
    pam_man  = map_dbl(ks, \(k) pam(d_m, k = k, diss = TRUE)$silinfo$avg.width),
    simple   = map_dbl(ks, \(k) mean(silhouette(cutree(h_s, k), d_e)[, 3])),
    completo = map_dbl(ks, \(k) mean(silhouette(cutree(h_c, k), d_e)[, 3])),
    promedio = map_dbl(ks, \(k) mean(silhouette(cutree(h_a, k), d_e)[, 3])),
    ward.D2  = map_dbl(ks, \(k) mean(silhouette(cutree(h_w, k), d_e)[, 3]))
  )
}

sil_pc5  <- evaluar_siluetas(X_pc5)
sil_pc14 <- evaluar_siluetas(X_pc14)
sil_z85  <- evaluar_siluetas(X_z85)

cat("\n=== SILUETA PROMEDIO POR MÉTODO Y K (PC1:5) ===\n")
print(as.data.frame(sil_pc5), digits = 4, row.names = FALSE)

#comprobacion del porque se descarta enlace promedio en k = 2 pese a su silueta
cat("\nTamaños de grupo en Enlace Promedio (k = 2) -> solo aísla los 3 registros de BNA:\n")
print(table(cutree(hc_a, 2)))

#contraste entre espacios (demuestra por qué PC1:5 supera a PC1:14 y a 85 variables Z)
comp_espacios <- tibble(
  espacio    = c("PC1:5 (56.3%)", "PC1:14 (81.1%)", "85 variables Z"),
  kmeans_k5  = c(sil_pc5$kmeans[sil_pc5$k == 5],  sil_pc14$kmeans[sil_pc14$k == 5],  sil_z85$kmeans[sil_z85$k == 5]),
  ward_k5    = c(sil_pc5$ward.D2[sil_pc5$k == 5], sil_pc14$ward.D2[sil_pc14$k == 5], sil_z85$ward.D2[sil_z85$k == 5]),
  pam_man_k5 = c(sil_pc5$pam_man[sil_pc5$k == 5], sil_pc14$pam_man[sil_pc14$k == 5], sil_z85$pam_man[sil_z85$k == 5])
)

cat("\n=== COMPARACIÓN DE ESPACIOS EN k = 5 ===\n")
print(as.data.frame(comp_espacios), digits = 4, row.names = FALSE)

#decision fundada tras inspeccionar graficos y metricas:
#tanto k-means (0.3469) como Ward.D2 (0.3458) alcanzan su máximo exacto en k = 5,
#respaldado por el salto de fusión de Ward (31.16 - 38.14) y superando a PAM.
k_optimo <- 5

# ajuste definitivo (k = 5) y validacion interna
set.seed(4323)
km_final <- kmeans(X_pc5, centers = k_optimo, nstart = 50)
cl_ward5 <- cutree(hc_w, k = k_optimo)
cl_pam5  <- pam(D_man, k = k_optimo, diss = TRUE)$clustering

#indice de Rand Ajustado (ARI) en R base para comparar familias de algoritmos
calc_ari <- function(c1, c2) {
  tab   <- table(c1, c2)
  comb2 <- function(x) sum(choose(x, 2))
  index <- comb2(tab)
  a     <- comb2(rowSums(tab))
  b     <- comb2(colSums(tab))
  n_tot <- choose(sum(tab), 2)
  esp   <- a * b / n_tot
  (index - esp) / (0.5 * (a + b) - esp)
}

ari_km_ward <- calc_ari(km_final$cluster, cl_ward5)
ari_km_pam  <- calc_ari(km_final$cluster, cl_pam5)

#ordenamiento canonico de las etiquetas arbitrarias 1..5 según perfil financiero
resumen_raw_cl <- panel |>
  mutate(cl_raw = km_final$cluster) |>
  group_by(cl_raw) |>
  summarise(
    med_cap    = median(ind_33),
    med_roa    = median(ind_43),
    med_roe    = median(ind_44),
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
  cl_raw     = c(id_tradicional, id_microfin, id_solvencia, id_riesgo, id_nucleo),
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

#consolidacion del panel con puntajes PCA, atipicos y pertenencia canonica C1..C5
panel_modelo <- panel |>
  mutate(
    PC1           = scores_todos[, 1],
    PC2           = scores_todos[, 2],
    PC3           = scores_todos[, 3],
    PC4           = scores_todos[, 4],
    PC5           = scores_todos[, 5],
    T2_pca        = pca_res$t2_pca,
    Q_res         = pca_res$q_res,
    es_outlier_T2 = T2_pca > pca_res$umbral_t2,
    es_outlier_Q  = Q_res > pca_res$umbral_q,
    cl_raw        = km_final$cluster,
    cl_ward5      = cl_ward5
  ) |>
  left_join(mapa_clusters, by = "cl_raw") |>
  select(-cl_raw)

#validacion por observacion: gráfico de silueta de k-means (k = 5)
sil_final <- silhouette(panel_modelo$cluster_id, D_euc)
panel_modelo <- panel_modelo |>
  mutate(silueta_obs = sil_final[, 3]) |>
  relocate(
    periodo, anio, subsistema, subsistema_nombre, entidad, nombre_corto, nombre_oficial,
    cluster_id, cluster_nombre, silueta_obs, PC1:PC5, T2_pca, Q_res, es_outlier_T2, es_outlier_Q
  )

cat("\n=== VALIDACIÓN DEL MODELO FINAL (k-means, k = 5 en PC1:5) ===\n")
cat(sprintf("Silueta promedio             : %.4f\n", mean(sil_final[, 3])))
cat(sprintf("R2 (BSS / TSS)               : %.2f%%\n", (km_final$betweenss / km_final$totss) * 100))
cat(sprintf("ARI k-means vs Ward.D2 (k=5) : %.4f\n", ari_km_ward))
cat(sprintf("ARI k-means vs PAM Man (k=5) : %.4f\n\n", ari_km_pam))

g_sil_obs <- fviz_silhouette(sil_final, print.summary = TRUE) +
  labs(
    title = "Validación por observación: Silueta de k-means (k = 5)",
    y = "Ancho de silueta (Si)"
  )
print(g_sil_obs)
ggsave("outputs/figuras/validacion_silueta_obs.png", g_sil_obs, width = 8, height = 4.8, dpi = 300)

#perfilamiento en escala original (medianas) y validacion externa
perfiles_clusters <- panel_modelo |>
  group_by(cluster_id, cluster_nombre) |>
  summarise(
    n_obs            = n(),
    entidades_unicas = n_distinct(entidad),
    silueta_media    = mean(silueta_obs),
    mora_pct         = median(ind_12) * 100,
    reprog_pct       = median(ind_11) * 100,
    liquidez_cp_pct  = median(ind_27) * 100,
    cap_pct          = median(ind_33) * 100,
    roa_pct          = median(ind_43) * 100,
    roe_pct          = median(ind_44) * 100,
    gasto_admin_pct  = median(ind_66) * 100,
    spread_pct       = median(ind_74) * 100,
    .groups = "drop"
  )

cat("=== PERFILES DE CLUSTERS (MEDIANAS EN ESCALA ORIGINAL, %) ===\n")
print(as.data.frame(perfiles_clusters |> mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)

cat("\n=== VALIDACIÓN EXTERNA: CLUSTER VS. SUBSISTEMA LEGAL (LEY N.° 393) ===\n")
print(table(panel_modelo$cluster_nombre, panel_modelo$subsistema))

#visualizacion final (dendrograma y proyección PC1-PC2) y trayectorias
g_dend <- fviz_dend(
  hc_w, k = k_optimo, show_labels = FALSE, rect = TRUE,
  main = "Dendrograma Jerárquico Ward.D2 cortado en k = 5 (PC1:5)",
  ylab = "Altura de fusión"
)
print(g_dend)
ggsave("outputs/figuras/dendrograma_ward.png", g_dend, width = 8, height = 4.8, dpi = 300)

colores_cl <- c(
  "C1: Banca Tradicional"            = "#1B4F72",
  "C2: Microfinanzas Especializadas" = "#7D3C98",
  "C3: Alta Solvencia"               = "#1E8449",
  "C4: Entidades en Tensión"         = "#C0392B",
  "C5: Núcleo Coop. y Microfin."     = "#D68910"
)

hulls <- panel_modelo |>
  group_by(cluster_nombre) |>
  slice(chull(PC1, PC2)) |>
  ungroup()

g_cl <- ggplot(panel_modelo, aes(x = PC1, y = PC2, color = cluster_nombre, fill = cluster_nombre)) +
  geom_polygon(data = hulls, alpha = 0.16, linewidth = 0.7) +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#BDC3C7") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#BDC3C7") +
  scale_color_manual(values = colores_cl) +
  scale_fill_manual(values = colores_cl) +
  labs(
    title = "Segmentación k-means (k = 5) en el plano real PC1 vs. PC2",
    x = "PC1 (19.9%): Margen financiero e intensidad operativa",
    y = "PC2 (15.0%): Rentabilidad neta vs. deterioro de cartera",
    color = "Cluster", fill = "Cluster"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

print(g_cl)
ggsave("outputs/figuras/clusters_pc1_pc2.png", g_cl, width = 8.5, height = 5.8, dpi = 300)

#trayectorias 2024 -> 2025 -> 2026 y migraciones de perfil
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

cat(sprintf("\n=== ENTIDADES QUE MIGRARON DE PERFIL (2024 -> 2026): %d de 66 ===\n",
            nrow(migraciones)))
print(as.data.frame(migraciones |> mutate(across(where(is.numeric), ~ round(.x, 2)))),
      row.names = FALSE)

#guardar resultados consolidados para dashboard e informe
resultados_modelo <- list(
  panel_modelo      = panel_modelo,
  diccionario       = diccionario,
  pca_mod           = pca_res$pca_mod,
  tabla_varianza    = pca_res$tabla_varianza,
  cargas_pca        = pca_res$cargas_pca,
  hopkins_pc5       = hopkins_pc5,
  cofenetica_pc5    = cofenetica_pc5,
  sil_pc5           = sil_pc5,
  comp_espacios     = comp_espacios,
  km_final          = km_final,
  hc_ward           = hc_w,
  ari_km_ward       = ari_km_ward,
  ari_km_pam        = ari_km_pam,
  perfiles_clusters = perfiles_clusters,
  trayectorias      = trayectorias,
  migraciones       = migraciones,
  umbral_t2         = pca_res$umbral_t2,
  umbral_q          = pca_res$umbral_q,
  var_acum_sin_bna  = pca_res$var_acum_sin_bna
)

saveRDS(resultados_modelo, "outputs/resultados_modelo.rds")
write_excel_csv(panel_modelo, "outputs/panel_con_clusters.csv")
write_excel_csv(perfiles_clusters, "outputs/perfiles_clusters.csv")
write_excel_csv(migraciones, "outputs/migraciones_2024_2026.csv")
write_excel_csv(sil_pc5, "outputs/comparacion_clustering.csv")

cat("\nguardado outputs/resultados_modelo.rds, tablas CSV y figuras en outputs/figuras/.\n")


