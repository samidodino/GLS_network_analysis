# ============================================================
#  05 - ROBUSTEZ DE LAS REDES (R50)
#  Para cada red se remueven nodos en cuatro órdenes dirigidos
#  (in-degree, out-degree, betweenness, NII) y se compara el R50
#  con el de la extinción aleatoria (100 réplicas). Los empates
#  se resuelven por el orden de los nodos (etiqueta del cluster).
#
#  R50 (NetworkExtinction): proporción de nodos removidos
#  directamente cuando la pérdida total (primarias + secundarias)
#  llega al 50% de la red. Extinción secundaria (NetworkType =
#  "Mutualistic", IS = 0.5, igual en la remoción dirigida y en la
#  aleatoria): un nodo se pierde cuando conserva menos del 50% de
#  sus conexiones (entrantes y salientes).
#
#  La red 'network' se arma desde la matriz de adyacencia de
#  igraph, así el orden de remoción corresponde a los nodos de
#  cada criterio. Define criterios_red() y robustez_red(), que
#  también usa 07_jackknife.R.
#
#  Requiere 01 y 02 en la misma sesión.
# ============================================================

library(igraph)
library(network)
library(NetworkExtinction)
library(dplyr)
library(ggplot2)
library(ggh4x)

if (!exists("g_PM_OI_a_winter")) stop("Correr primero 01_redes_premolt.R y 02_redes_invierno.R")

# normalización min-max (devuelve 0 si todos los valores son iguales)
norm01 <- function(x) {
  r <- max(x, na.rm = TRUE) - min(x, na.rm = TRUE)
  if (r == 0) return(x * 0)
  (x - min(x, na.rm = TRUE)) / r
}

# ------------------------------------------------------------
#  Métricas que definen cada criterio de extinción
# ------------------------------------------------------------
criterios_red <- function(g) {
  in_deg  <- igraph::degree(g, mode = "in")
  out_deg <- igraph::degree(g, mode = "out")
  betw    <- igraph::betweenness(g, directed = TRUE, weights = NA)  # sin ponderar
  list(`In-degree`  = in_deg,
       `Out-degree` = out_deg,
       Betweenness  = betw,
       NII          = (norm01(in_deg) + norm01(out_deg) + norm01(betw)) / 3)
}

# ------------------------------------------------------------
#  Función: robustez de una red
#   - aleatoria = FALSE omite la extinción aleatoria (más rápido)
# ------------------------------------------------------------
robustez_red <- function(g, nsim = 100, semilla = 707, aleatoria = TRUE) {

  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  N <- vcount(g)

  # red 'network' desde la matriz de adyacencia de igraph
  M    <- as_adjacency_matrix(g, sparse = FALSE)
  Mnet <- network::as.network(unname(M), matrix.type = "adjacency", directed = TRUE)
  stopifnot(all(unname(as.matrix(Mnet)) == unname(M)))  # nodo i = nodo i de igraph

  # extinción dirigida: de mayor a menor valor de cada criterio
  res <- lapply(criterios_red(g), function(m) {
    ExtinctionOrder(Network = Mnet, Order = order(m, decreasing = TRUE),
                    NetworkType = "Mutualistic", IS = 0.5)
  })

  salida <- list(
    dirigida = data.frame(criterio = names(res),
                          R50  = sapply(res, `[[`, "R50"),
                          R100 = sapply(res, `[[`, "R100"),
                          row.names = NULL),
    # curvas: proporción removida directamente vs proporción total perdida
    curvas = bind_rows(lapply(names(res), function(cr) {
      data.frame(criterio = cr,
                 removidos = res[[cr]]$sims$NumExt / N,
                 perdidos  = res[[cr]]$sims$TotalExt / N)
    })))

  if (aleatoria) {
    set.seed(semilla)
    al <- RandomExtinctions(Network = Mnet, nsim = nsim, SimNum = N,
                            NetworkType = "Mutualistic", IS = 0.5)
    salida$random_R50 <- unname(al$R50result["Mean"])
    salida$random_CI  <- unname(al$R50result["CI"])
    salida$curva_random <- data.frame(
      criterio  = "Random",
      removidos = al$sims$NumExt / N,
      perdidos  = (al$sims$NumExt + al$sims$AccSecExt_mean) / N)
  }
  salida
}

# ------------------------------------------------------------
#  Aplicar a las 8 redes
# ------------------------------------------------------------
redes <- list(
  PM_OI_premolt  = list(g = g_PM_OI_a,         especie = "Magellanic",  colonia = "Observatorio", etapa = "premolt"),
  PM_BF_premolt  = list(g = g_PM_BF_a,         especie = "Magellanic",  colonia = "Franklin",     etapa = "premolt"),
  PM_OI_winter   = list(g = g_PM_OI_a_winter,  especie = "Magellanic",  colonia = "Observatorio", etapa = "winter"),
  PM_BF_winter   = list(g = g_PM_BF_a_winter,  especie = "Magellanic",  colonia = "Franklin",     etapa = "winter"),
  PPA_BF_premolt = list(g = g_PPA_BF_a,        especie = "Rockhoppers", colonia = "Franklin",     etapa = "premolt"),
  PPA_SJ_premolt = list(g = g_PPA_SJ_a,        especie = "Rockhoppers", colonia = "San Juan",     etapa = "premolt"),
  PPA_BF_winter  = list(g = g_PPA_BF_a_winter, especie = "Rockhoppers", colonia = "Franklin",     etapa = "winter"),
  PPA_SJ_winter  = list(g = g_PPA_SJ_a_winter, especie = "Rockhoppers", colonia = "San Juan",     etapa = "winter"))

resultados <- lapply(redes, function(r) robustez_red(r$g))

# ------------------------------------------------------------
#  Tabla de R50: más eficiente que el azar si el R50 dirigido
#  queda por debajo del intervalo aleatorio (media - CI)
# ------------------------------------------------------------
info <- function(nm) data.frame(red = nm, especie = redes[[nm]]$especie,
                                colonia = redes[[nm]]$colonia, etapa = redes[[nm]]$etapa)

df_dir <- bind_rows(lapply(names(redes), function(nm) {
  data.frame(info(nm), resultados[[nm]]$dirigida,
             R50_random = resultados[[nm]]$random_R50,
             CI_random  = resultados[[nm]]$random_CI)
})) %>%
  mutate(mas_eficiente = R50 < R50_random - CI_random)

df_rand <- df_dir %>%
  distinct(red, especie, colonia, etapa, R50_random, CI_random) %>%
  rename(R50 = R50_random)

print(df_dir %>% select(red, criterio, R50, R50_random, CI_random, mas_eficiente))

# en cuántas redes cada criterio supera al azar
df_dir %>%
  group_by(criterio) %>%
  summarise(n_redes = n(), n_mas_eficiente = sum(mas_eficiente))

# ------------------------------------------------------------
#  Figura principal: R50 por criterio; banda gris = intervalo
#  aleatorio, línea punteada = su media
# ------------------------------------------------------------
orden_niveles <- function(df) {
  df %>% mutate(etapa   = factor(etapa,   levels = c("premolt", "winter")),
                especie = factor(especie, levels = c("Magellanic", "Rockhoppers")))
}
df_dir_fig  <- orden_niveles(df_dir) %>%
  mutate(criterio = factor(criterio, levels = c("NII", "Betweenness", "Out-degree", "In-degree")))
df_rand_fig <- orden_niveles(df_rand)

fig_R50 <- ggplot() +
  geom_rect(data = df_rand_fig,
            aes(xmin = R50 - CI_random, xmax = R50 + CI_random, ymin = -Inf, ymax = Inf),
            fill = "gray70", alpha = 0.3, inherit.aes = FALSE) +
  geom_vline(data = df_rand_fig, aes(xintercept = R50),
             linetype = "dashed", linewidth = 0.7) +
  geom_point(data = df_dir_fig, aes(x = R50, y = criterio, color = mas_eficiente), size = 2.8) +
  facet_nested(etapa ~ especie + colonia) +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "gray70"),
                     name = "More efficient than random",
                     labels = c(`TRUE` = "Yes", `FALSE` = "No")) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1), minor_breaks = NULL,
                     labels = function(x) sprintf("%.2f", x)) +
  coord_cartesian(xlim = c(0.1, 0.65)) +
  labs(x = "R50", y = "Extinction criterion") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "top", panel.spacing = unit(0.6, "lines"))
fig_R50
ggsave("R50_27nov26.pdf", fig_R50,
       width = 716/72, height = 581/72, units = "in")

# ------------------------------------------------------------
#  Figura suplementaria: curvas de extinción
#  (proporción removida directamente vs proporción total perdida)
# ------------------------------------------------------------
curvas <- bind_rows(lapply(names(redes), function(nm) {
  bind_rows(data.frame(info(nm), resultados[[nm]]$curvas),
            data.frame(info(nm), resultados[[nm]]$curva_random))
})) %>% orden_niveles()

fig_curvas <- ggplot(curvas, aes(x = removidos, y = perdidos, color = criterio,
                                 linetype = criterio == "Random")) +
  geom_abline(intercept = 0, slope = 1, color = "gray60", linewidth = 0.4) +  # solo primarias
  geom_step() +
  geom_hline(yintercept = 0.5, linetype = "dotted") +
  facet_nested(etapa ~ especie + colonia) +
  scale_color_manual(values = c(`In-degree` = "#E69F00", `Out-degree` = "#56B4E9",
                                Betweenness = "#009E73", NII = "#CC79A7", Random = "black"),
                     name = "Extinction criterion") +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Proportion of nodes removed (primary extinctions)",
       y = "Proportion of nodes lost (primary + secondary)") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(face = "bold"), legend.position = "top")
fig_curvas
ggsave("Fig_curvas_01dic26.pdf", fig_curvas,
       width = 716/72, height = 581/72, units = "in")
