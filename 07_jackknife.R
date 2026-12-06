# ============================================================
#  07 - ESTABILIDAD DE LAS REDES (respuesta al revisor 1)
#  1. Jackknife: se rearma cada red dejando afuera un individuo
#     por vez y se registra:
#     - nodos de la red completa presentes en la réplica (un nodo
#       está presente si hay un nodo de la réplica a menos de d)
#     - si el nodo más central de cada criterio se mantiene
#     - el R50 dirigido y si sigue por debajo del intervalo
#       aleatorio de la red completa
#  2. Sensibilidad del umbral de ocupación (25, 40, 50 y 60%)
#
#  Requiere 01, 02 y 05 en la misma sesión.
# ============================================================

library(sf)
library(igraph)
library(dplyr)

if (!exists("robustez_red") || !exists("resultados")) stop("Correr primero 01, 02 y 05")

redes_jk <- list(
  PM_OI_premolt  = list(datos = PM_OI_premolt,  d = 30000,  completa = redes_premolt$PM_OI),
  PM_BF_premolt  = list(datos = PM_BF_premolt,  d = 30000,  completa = redes_premolt$PM_BF),
  PM_OI_winter   = list(datos = PM_OI_winter,   d = 100000, completa = redes_winter$PM_OI),
  PM_BF_winter   = list(datos = PM_BF_winter,   d = 100000, completa = redes_winter$PM_BF),
  PPA_BF_premolt = list(datos = PPA_BF_premolt, d = 100000, completa = redes_premolt$PPA_BF),
  PPA_SJ_premolt = list(datos = PPA_SJ_premolt, d = 100000, completa = redes_premolt$PPA_SJ),
  PPA_BF_winter  = list(datos = PPA_BF_winter,  d = 100000, completa = redes_winter$PPA_BF),
  PPA_SJ_winter  = list(datos = PPA_SJ_winter,  d = 100000, completa = redes_winter$PPA_SJ))

criterios <- c("In-degree", "Out-degree", "Betweenness", "NII")

# ------------------------------------------------------------
#  Funciones auxiliares
# ------------------------------------------------------------
# id del nodo más central para cada criterio
top_nodos <- function(g) sapply(criterios_red(g), function(m) names(m)[which.max(m)])

# ¿el nodo más central de la réplica está a menos de d del de la red completa?
top_estable <- function(completa, red, d) {
  tf <- top_nodos(completa$g)
  tr <- top_nodos(red$g)
  sapply(criterios, function(cr) {
    a <- completa$nodes[completa$nodes$id == tf[cr], ]
    b <- red$nodes[red$nodes$id == tr[cr], ]
    as.numeric(st_distance(a, b)) <= d
  })
}

# proporción de nodos de la red completa presentes en la réplica
nodos_presentes <- function(completa, red, d) {
  D <- matrix(as.numeric(st_distance(completa$nodes, red$nodes)), nrow = nrow(completa$nodes))
  mean(apply(D, 1, min) <= d)
}

# ------------------------------------------------------------
#  1. Jackknife
# ------------------------------------------------------------
jackknife_red <- function(nm) {
  r   <- redes_jk[[nm]]
  ids <- unique(r$datos$id)

  bind_rows(lapply(ids, function(i) {
    red <- tryCatch(construir_red(r$datos[r$datos$id != i, ], r$d), error = function(e) NULL)
    vacia <- is.null(red) || vcount(red$g) < 2 || ecount(red$g) == 0
    rob <- if (vacia) NULL else
      tryCatch(robustez_red(red$g, aleatoria = FALSE)$dirigida, error = function(e) NULL)

    data.frame(
      red = nm, sin_id = i, criterio = criterios,
      n_nodos     = if (is.null(red)) NA else vcount(red$g),
      presentes   = if (vacia) NA else nodos_presentes(r$completa, red, r$d),
      top_estable = if (vacia) NA else top_estable(r$completa, red, r$d),
      R50         = if (is.null(rob)) NA else rob$R50[match(criterios, rob$criterio)])
  }))
}

jk <- bind_rows(lapply(names(redes_jk), jackknife_red))

# límite inferior del intervalo aleatorio de cada red completa
lim_random <- data.frame(
  red = names(resultados),
  lim_inf = sapply(resultados, function(x) x$random_R50 - x$random_CI))

# estabilidad de nodos por red
tabla_jk_nodos <- jk %>%
  distinct(red, sin_id, n_nodos, presentes) %>%
  group_by(red) %>%
  summarise(individuos     = n(),
            nodos_completa = vcount(redes_jk[[cur_group()$red]]$completa$g),
            nodos_min      = min(n_nodos, na.rm = TRUE),
            nodos_max      = max(n_nodos, na.rm = TRUE),
            pct_presentes  = round(100 * mean(presentes, na.rm = TRUE)))

# estabilidad del nodo más central y del R50 por red y criterio
tabla_jk_R50 <- jk %>%
  left_join(lim_random, by = "red") %>%
  left_join(df_dir %>% select(red, criterio, R50_completa = R50), by = c("red", "criterio")) %>%
  group_by(red, criterio) %>%
  summarise(R50_completa      = first(R50_completa),
            R50_min           = min(R50, na.rm = TRUE),
            R50_max           = max(R50, na.rm = TRUE),
            pct_mas_eficiente = round(100 * mean(R50 < lim_inf, na.rm = TRUE)),
            pct_top_estable   = round(100 * mean(top_estable, na.rm = TRUE)),
            .groups = "drop")

tabla_jk_nodos
tabla_jk_R50

# ------------------------------------------------------------
#  2. Sensibilidad del umbral de ocupación
# ------------------------------------------------------------
umbrales <- c(0.25, 0.40, 0.50, 0.60)

tabla_umbral <- bind_rows(lapply(names(redes_jk), function(nm) {
  r <- redes_jk[[nm]]
  bind_rows(lapply(umbrales, function(p) {
    red <- construir_red(r$datos, r$d, prop_individuos = p)
    est <- top_estable(r$completa, red, r$d)
    data.frame(red = nm, umbral = p,
               n_nodos   = vcount(red$g),
               n_aristas = ecount(red$g),
               top_in    = est[["In-degree"]],
               top_out   = est[["Out-degree"]],
               top_betw  = est[["Betweenness"]],
               top_NII   = est[["NII"]])
  }))
}))

tabla_umbral

# write.csv(tabla_jk_nodos, "tabla_S_jackknife_nodos.csv", row.names = FALSE)
# write.csv(tabla_jk_R50,   "tabla_S_jackknife_R50.csv",   row.names = FALSE)
# write.csv(tabla_umbral,   "tabla_S_umbral_ocupacion.csv", row.names = FALSE)

print(tabla_jk_nodos, width = Inf)
print(tabla_jk_R50, n = Inf, width = Inf)
