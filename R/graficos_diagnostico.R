#graficos de diagnostico visual para PCA y Clustering

rm(list = ls())
library(tidyverse)
library(cluster)
library(factoextra)

res   <- readRDS("outputs/resultados_modelo.rds")
panel <- res$panel_modelo
X_pc5 <- res$pca_mod$x[, 1:5]
rownames(X_pc5) <- paste0(panel$entidad, "_", substr(panel$anio, 3, 4))
D_euc <- dist(X_pc5, method = "euclidean")

dir.create("outputs/figuras", recursive = TRUE, showWarnings = FALSE)

#PCA: Scree plot (codo en PC5)
g_scree <- fviz_screeplot(
  res$pca_mod, ncp = 15, addlabels = TRUE,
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

#PCA: circulo de correlaciones con etiquetas legibles
pca_etq <- res$pca_mod
nombres_cortos <- res$diccionario |>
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

#agrupabilidad visual: matriz de distancias ordenada
g_dist <- fviz_dist(D_euc, show_labels = FALSE) +
  labs(title = "Matriz de distancias euclidianas ordenadas (PC1:5)")
print(g_dist)
ggsave("outputs/figuras/matriz_distancias.png", g_dist, width = 6.5, height = 5.5, dpi = 300)

#eleccion de K: Metodo del codo (WSS) para k-means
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

#eleccion de K: Silueta promedio (k-means y Ward.D2)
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

#eleccion de K: Saltos en alturas de fusion (Ward.D2)
alturas <- rev(res$hc_ward$height)[1:10]
df_alt <- tibble(k_grupos = 1:10, altura = alturas)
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

#validacion por observacion: Silueta de k-means (k = 5)
sil_obj <- silhouette(panel$cluster_id, D_euc)
g_sil_obs <- fviz_silhouette(sil_obj, print.summary = TRUE) +
  labs(
    title = "Validación por observación: Silueta de k-means (k = 5)",
    y = "Ancho de silueta (Si)"
  )
print(g_sil_obs)
ggsave("outputs/figuras/validacion_silueta_obs.png", g_sil_obs, width = 8, height = 4.8, dpi = 300)

#dendrograma Ward.D2 cortado en k = 5
g_dend <- fviz_dend(
  res$hc_ward, k = 5, show_labels = FALSE, rect = TRUE,
  main = "Dendrograma Jerárquico Ward.D2 cortado en k = 5 (PC1:5)",
  ylab = "Altura de fusión"
)
print(g_dend)
ggsave("outputs/figuras/dendrograma_ward.png", g_dend, width = 8, height = 4.8, dpi = 300)

#proyeccion real de los 5 clusters en PC1 vs. PC2 (sin re-estandarizar)
colores_cl <- c(
  "C1: Banca Tradicional"            = "#1B4F72",
  "C2: Microfinanzas Especializadas" = "#7D3C98",
  "C3: Alta Solvencia"               = "#1E8449",
  "C4: Entidades en Tensión"         = "#C0392B",
  "C5: Núcleo Coop. y Microfin."     = "#D68910"
)

hulls <- panel |>
  group_by(cluster_nombre) |>
  slice(chull(PC1, PC2)) |>
  ungroup()

g_cl <- ggplot(panel, aes(x = PC1, y = PC2, color = cluster_nombre, fill = cluster_nombre)) +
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

cat("Listo: los 10 gráficos corregidos se guardaron en outputs/figuras/.\n")

