# Análisis Evolutivo del Sistema Financiero Boliviano (2024–2026)

Proyecto final de **Minería de Datos I** (Carrera de Economía e Inteligencia de Negocios, Universidad Católica Boliviana "San Pablo" – Unidad Académica La Paz).

El estudio sintetiza los **85 indicadores financieros oficiales** publicados por la **ASFI** para las **66 entidades de intermediación financiera** bolivianas (cinco subsistemas de la Ley N.° 393) en tres cortes interanuales homogéneos (**octubre 2024, octubre 2025 y octubre 2026**), aplicando **PCA estandarizado** en un espacio común, detección multivariante de atípicos ($T^2$ y $Q$) y **agrupamiento validado** bajo la metodología **CRISP-DM**.

## Entregables principales

* **Dashboard interactivo (GitHub Pages):** [https://seb4323.github.io/trabajo_final_md1/](https://seb4323.github.io/trabajo_final_md1/)
* **Informe técnico (PDF):** [`informe/informe.pdf`](informe/informe.pdf) (fuente reproducible en [`informe/informe.Rmd`](informe/informe.Rmd) y bibliografía en [`informe/referencias.bib`](informe/referencias.bib))

## Hallazgos resumidos

* **Reducción dimensional:** 5 componentes principales resumen el **56.30%** de la variabilidad total de 85 ratios estandarizados (`PC1`: margen e intensidad operativa, `PC2`: rentabilidad neta vs. deterioro de cartera, `PC3`: solvencia y cobertura).
* **Segmentación validada:** `k-means` ($k = 5$, semilla `4323`) sobre `PC1:5` alcanza la mejor cohesión (**silueta = 0.3469**, $R^2 = 57.56\%$, **Hopkins = 0.9993**), con alta concordancia frente al agrupamiento jerárquico `ward.D2` (**ARI = 0.8325**).
* **Validación externa:** La categoría legal no coincide completamente con el comportamiento financiero real (`BSO` y `BPR` operan junto al núcleo cooperativo y microfinanciero `C5`, mientras `BNA` se ubica en `C3: Alta Solvencia`).
* **Dinámica 2024–2026:** 58 entidades se mantuvieron estables y **8 entidades (12.1%) migraron de perfil**, destacando recuperaciones (`CJO`, `CPX`) y señales de deterioro (`CHO`, `CSA`, `CLO`).

## Estructura del repositorio

```text
trabajo_final_md1/
├── Data/
│   ├── Indicadores Financieros/          # 15 archivos Excel oficiales de la ASFI (2024–2026)
│   └── catalogo_entidades.csv            # Catálogo oficial de siglas, nombres y subsistemas
├── R/
│   ├── limpieza_consolidar_panel.R    # 1. Ingesta, limpieza, imputación y panel balanceado
│   ├── pca_outliers.R                 # 2. Diagnóstico de varianzas, PCA, scree plot y outliers (T2/Q)
│   └── clustering_trayectorias.R      # 3. Flujo de 8 pasos de clustering, validación y trayectorias
├── outputs/
│   ├── panel_limpio.rds / .csv           # Panel consolidado (198 obs. × 85 indicadores)
│   ├── diccionario_indicadores.csv       # Diccionario y trazabilidad de variables
│   ├── pca_resultados.rds                # Salida del PCA e insumo para clustering
│   ├── resultados_modelo.rds             # Objeto central para el dashboard y el informe
│   ├── *.csv                             # Tablas de perfiles, comparación y migraciones
│   └── figuras/                          # 10 gráficos de diagnóstico y validación (PNG)
├── dashboard/
│   └── dashboard.Rmd                     # Fuente del tablero interactivo (flexdashboard + plotly + DT)
├── docs/
│   ├── index.html                        # Dashboard compilado y publicado en GitHub Pages
│   └── .nojekyll                         # Desactiva Jekyll en GitHub Pages
├── informe/
│   ├── informe.Rmd                       # Informe técnico en R Markdown
│   ├── informe.pdf                       # Informe compilado
│   ├── referencias.bib                   # Referencias en formato BibTeX
│   └── logo_ucb.png                      # Escudo institucional para la carátula
├── trabajo_final_md1.Rproj               # Proyecto de RStudio
└── README.md
```

## Requisitos y reproducción

Abrir el proyecto **`trabajo_final_md1.Rproj`** en RStudio para asegurar el uso de rutas relativas.

### Paquetes de R utilizados

```r
install.packages(c(
  "tidyverse", "readxl", "cluster", "factoextra",
  "flexdashboard", "plotly", "DT", "rmarkdown", "knitr", "tinytex"
))
```

*(Para compilar el informe a PDF se requiere una distribución LaTeX como TinyTeX: `tinytex::install_tinytex()`).*

### Orden exacto de ejecución

Ejecutar desde la raíz del proyecto en la siguiente secuencia:

```r
# 1. Consolidación y limpieza de los 15 boletines de la ASFI
source("R/limpieza_consolidar_panel.R")

# 2. PCA estandarizado, scree plot, cargas y detección multivariante de outliers (T2 y Q)
source("R/pca_outliers.R")

# 3. Clustering validado (8 pasos), perfiles en escala original y trayectorias 2024–2026
source("R/clustering_trayectorias.R")

# 4. Compilación del dashboard interactivo hacia docs/index.html
rmarkdown::render(
  input = "dashboard/dashboard.Rmd",
  output_dir = "docs",
  output_file = "index.html"
)

# 5. Compilación del informe técnico a PDF
rmarkdown::render("informe/informe.Rmd")
```

## Fuente de datos

* **Autoridad de Supervisión del Sistema Financiero (ASFI):** Boletines mensuales de *Indicadores Financieros* (cortes octubre 2024, octubre 2025 y octubre 2026) para los subsistemas BMU, BPY, CAC, EFV e IFD. Disponible en [https://www.asfi.gob.bo/](https://www.asfi.gob.bo/).

## Declaración de uso transparente de IA generativa

Durante el desarrollo de este proyecto se utilizó **Google Gemini** como herramienta de apoyo técnico para la generación y depuración de scripts en R, la optimización visual del dashboard interactivo (`flexdashboard` / `plotly`) y la revisión de estructura y redacción del informe. La obtención de los datos oficiales de la ASFI, la ejecución reproducible del flujo de trabajo y la interpretación de los resultados fueron realizados por mi.

## Autor y créditos académicos

* **Estudiante:** Juan Sebastian Carrasco Carrasco
* **Docente:** Alvaro Limber Chirino Gutiérrez
* **Materia:** Minería de Datos I — Universidad Católica Boliviana "San Pablo" (La Paz, Bolivia, 2026)

