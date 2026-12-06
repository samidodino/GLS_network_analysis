# ============================================================
#  08 - ANÁLISIS ADICIONALES
#  1. Cobertura por AMP: centroide, posiciones GLS (footprint)
#     y buffer de radio d; protección del nodo más central
#  2. Distribución de pesos de las aristas
#  3. Redes de Rockhopper en invierno con peso mínimo 2
#  4. Simetría de in-degree y out-degree (Tabla 3)
#
#  Requiere 01 a 06 en la misma sesión (01 y 02 con la versión
#  de construir_red() que devuelve las posiciones de cada nodo).
# ============================================================

library(sf)
library(igraph)
library(dplyr)

if (!exists("res_amp") || !exists("robustez_red")) stop("Correr primero 01 a 06")

d_red <- c(PM_OI_premolt  = 30000,  PM_BF_premolt  = 30000,
           PPA_BF_premolt = 100000, PPA_SJ_premolt = 100000,
           PM_OI_winter   = 100000, PM_BF_winter   = 100000,
           PPA_BF_winter  = 100000, PPA_SJ_winter  = 100000)

redes_todas <- c(setNames(redes_premolt, paste0(names(redes_premolt), "_premolt")),
                 setNames(redes_winter,  paste0(names(redes_winter),  "_winter")))

# todas las redes tienen que incluir las posiciones de cada nodo
sin_pos <- names(redes_todas)[sapply(redes_todas, function(r) is.null(r$posiciones))]
if (length(sin_pos) > 0) {
  stop("Faltan las posiciones en: ", paste(sin_pos, collapse = ", "),
       ". Volver a correr 01 y 02 con la versión nueva.")
}

# ------------------------------------------------------------
#  1. Cobertura por AMP (en UTM 19S, cerca de todas las AMP)
#   - centroide: el centroide del nodo cae en una AMP
#   - posiciones: % de las posiciones GLS del nodo dentro de AMP
#   - buffer: el círculo de radio d toca una AMP (límite superior:
#     con complete linkage todas las posiciones de un cluster
#     están a menos de d de su centroide)
# ------------------------------------------------------------
amps_m <- st_transform(amps_union, 32719)

# % de posiciones de cada nodo dentro de alguna AMP
pos_en_amp <- function(red) {
  pos <- st_transform(red$posiciones, 32719)
  pos$en_amp <- lengths(st_intersects(pos, amps_m)) > 0
  pos %>% st_drop_geometry() %>%
    group_by(nodo) %>% summarise(pct_pos = 100 * mean(en_amp))
}

cobertura_nodos <- lapply(names(res_amp), function(nm) {
  nodos <- res_amp[[nm]]$nodes_sf                        # UTM 19S, con 'protegido'
  pp    <- pos_en_amp(redes_todas[[nm]])
  data.frame(red = nm, nodo = nodos$id,
             centroide = nodos$protegido,
             pct_pos   = pp$pct_pos[match(nodos$id, pp$nodo)],
             buffer    = lengths(st_intersects(st_buffer(nodos, d_red[[nm]]), amps_m)) > 0)
})
names(cobertura_nodos) <- names(res_amp)

tabla_cobertura <- bind_rows(cobertura_nodos) %>%
  group_by(red) %>%
  summarise(n_nodos       = n(),
            pct_centroide = round(100 * mean(centroide)),
            pct_mayoria   = round(100 * mean(pct_pos >= 50)),  # >= 50% de posiciones en AMP
            pct_alguna    = round(100 * mean(pct_pos > 0)),    # al menos una posición en AMP
            pos_media     = round(mean(pct_pos)),              # % medio de posiciones en AMP
            pct_buffer    = round(100 * mean(buffer)))
tabla_cobertura

# protección del nodo más central de cada criterio
tabla_top <- bind_rows(lapply(names(res_amp), function(nm) {
  top <- sapply(criterios_red(redes_todas[[nm]]$g), function(m) names(m)[which.max(m)])
  cn  <- cobertura_nodos[[nm]]
  data.frame(red = nm, criterio = names(top), nodo = top,
             cn[match(top, cn$nodo), c("centroide", "pct_pos", "buffer")],
             row.names = NULL) %>%
    mutate(pct_pos = round(pct_pos))
}))
tabla_top

# ------------------------------------------------------------
#  2. Distribución de pesos (individuos por arista)
# ------------------------------------------------------------
tabla_pesos <- bind_rows(lapply(names(redes_todas), function(nm) {
  w <- E(redes_todas[[nm]]$g)$weight
  data.frame(red = nm, aristas = length(w),
             pct_w1    = round(100 * mean(w == 1)),
             pct_w2    = round(100 * mean(w == 2)),
             pct_w3mas = round(100 * mean(w >= 3)),
             mediana   = median(w), maximo = max(w))
}))
tabla_pesos

# ------------------------------------------------------------
#  3. Rockhopper en invierno con peso mínimo 2 (se quitan las
#     aristas de un solo individuo y los nodos sin conexiones)
# ------------------------------------------------------------
prueba_w2 <- function(g, nombre) {
  g2 <- delete_edges(g, E(g)[weight < 2])
  g2 <- delete_vertices(g2, which(igraph::degree(g2) == 0))
  rob <- robustez_red(g2)
  data.frame(red = nombre, nodos = vcount(g2), aristas = ecount(g2), rob$dirigida,
             R50_random = rob$random_R50, CI_random = rob$random_CI) %>%
    mutate(mas_eficiente = R50 < R50_random - CI_random)
}

tabla_w2 <- bind_rows(prueba_w2(g_PPA_BF_a_winter, "PPA_BF_winter"),
                      prueba_w2(g_PPA_SJ_a_winter, "PPA_SJ_winter"))
tabla_w2

# ------------------------------------------------------------
#  4. Simetría de grados: % de nodos con in-degree = out-degree
#     y reciprocidad (proporción de aristas con su inversa)
# ------------------------------------------------------------
tabla_simetria <- bind_rows(lapply(names(redes_todas), function(nm) {
  g <- redes_todas[[nm]]$g
  data.frame(red = nm,
             pct_in_igual_out = round(100 * mean(igraph::degree(g, mode = "in") ==
                                                 igraph::degree(g, mode = "out"))),
             reciprocidad = round(reciprocity(g), 2))
}))
tabla_simetria
