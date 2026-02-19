rm(list=ls())

library(here)
library(sf)
library(tmap)
install.packages("viridis")
library(ggplot2)
library(viridis)
library(scales)



# Chargement de la base de données 
setwd("C:/Users/zineb/OneDrive/Bureau/Support cours/Evaluation")

load("dat.RData")

# Chargement du fonds de carte
com <- st_read("commune.shp")

# Procédure pour choisir les départements de la région IDF
datIDF <- subset(dat,dat$REG %in% c("11"))  # Identifiant région (IDF = 11 dans la plupart des bases INSEE)

comIDF <- subset(com, com$CODE_DEP %in% c("75","77","78","91","92","93","94","95"))  # Départements IDF

plot(comIDF)

# Appariement du fonds de carte et de la base de données
comIDF <- merge(comIDF, datIDF, by.x = "INSEE_COM", by.y = "CODGEO", all.x = TRUE)

rm(dat, com, datIDF)

# ============================================================
# 3) MATRICES DE POIDS SPATIAUX (IDF) : contiguïté, kNN=5, +1 au choix
# ============================================================

library(spdep)
library(units)

# --- 0) Nettoyage : on garde uniquement les communes avec données (pas de NA sur une variable clé)

comIDF_clean <- comIDF[!is.na(comIDF$INSEE_COM), ]

# Vérification rapide
cat("Communes IDF avant nettoyage :", nrow(comIDF), "\n")
cat("Communes IDF après nettoyage :", nrow(comIDF_clean), "\n")

# --- 1) S'assurer que la géométrie est valide
comIDF_clean <- st_make_valid(comIDF_clean)

# enlever d'éventuelles géométries vides
comIDF_clean <- comIDF_clean[!st_is_empty(comIDF_clean), ]

# --- 2) Projeter en métrique (UTM/ Lambert) pour les distances
comIDF_clean <- st_transform(comIDF_clean, 2154)

# ============================================================
# A) Matrice de contiguïté d'ordre 1 (Queen) + variante Rook
# ============================================================

# Voisinage Queen (coin ou frontière)
nb_queen <- poly2nb(comIDF_clean, queen = TRUE)

# Variante Rook (frontière seulement)
nb_rook  <- poly2nb(comIDF_clean, queen = FALSE)

# Diagnostic : îles (unités sans voisins)
no_neigh_queen <- which(card(nb_queen) == 0)
no_neigh_rook  <- which(card(nb_rook)  == 0)

cat("Iles (Queen) :", length(no_neigh_queen), "\n")
cat("Iles (Rook)  :", length(no_neigh_rook), "\n")

# Conversion en matrice de poids standardisée en ligne (W-coding)
lw_queen_W <- nb2listw(nb_queen, style = "W", zero.policy = TRUE)
lw_rook_W  <- nb2listw(nb_rook,  style = "W", zero.policy = TRUE)

# Matrices binaires (non standardisées)
lw_queen_B <- nb2listw(nb_queen, style = "B", zero.policy = TRUE)
lw_rook_B  <- nb2listw(nb_rook,  style = "B", zero.policy = TRUE)

# ============================================================
# B) Matrice des 5 plus proches voisins (kNN = 5)
# ============================================================

# Coordonnées des centroïdes (sur projection métrique)
centroids <- st_centroid(comIDF_clean)
coords    <- st_coordinates(centroids)

# kNN : 5 plus proches voisins
k <- 5
knn_obj <- knearneigh(coords, k = k)
nb_knn  <- knn2nb(knn_obj)

# Standardisation en ligne
lw_knn_W <- nb2listw(nb_knn, style = "W", zero.policy = TRUE)

# Diagnostic : nombre moyen de voisins (kNN peut être asymétrique, mais pas d’îles)
cat("Min voisins kNN :", min(card(nb_knn)), "\n")
cat("Max voisins kNN :", max(card(nb_knn)), "\n")
cat("Moy voisins kNN :", mean(card(nb_knn)), "\n")

# ============================================================
# C) 3e matrice au choix : matrice de distance à seuil (d-near)
# ============================================================

# Distances au k-ième voisin (pour chaque i)
dlist_knn <- nbdists(nb_knn, coords)
dk <- sapply(dlist_knn, function(x) max(x))
dmax <- max(dk)

cat("Seuil de distance (m) basé sur kNN =", round(dmax, 0), "\n")

# Voisinage distance : voisins si 0 < dij <= dmax
nb_dist <- dnearneigh(coords, d1 = 0, d2 = dmax, longlat = FALSE)

# Vérif îles
no_neigh_dist <- which(card(nb_dist) == 0)
cat("Iles (distance seuil) :", length(no_neigh_dist), "\n")


lw_dist_W <- nb2listw(nb_dist, style = "W", zero.policy = TRUE)

# ============================================================
# D) Export / objets utiles : matrice sparse / matrice dense
# ============================================================

# Matrices sparse
W_queen <- listw2dgCMatrix(lw_queen_W)
W_knn   <- listw2dgCMatrix(lw_knn_W)
W_dist  <- listw2dgCMatrix(lw_dist_W)

# Matrices denses
# W_queen_dense <- listw2mat(lw_queen_W)

# ============================================================
# E) Résumé des matrices
# ============================================================

summary_weights <- data.frame(
  Matrice = c("Contiguïté Queen (W)", "kNN=5 (W)", "Distance seuil (W)"),
  Nb_unites = nrow(comIDF_clean),
  Nb_liens  = c(sum(card(nb_queen)), sum(card(nb_knn)), sum(card(nb_dist))),
  Voisins_moy = c(mean(card(nb_queen)), mean(card(nb_knn)), mean(card(nb_dist))),
  Iles = c(length(no_neigh_queen), 0, length(no_neigh_dist))
)

print(summary_weights)

# ============================================================
# F) Visualiser le voisinage sur une carte
# ============================================================

plot(st_geometry(comIDF_clean), border = "grey60", main = "Liens kNN (k=5) - Île-de-France")
plot(nb_knn, coords, add = TRUE, col = "steelblue", lwd = 0.6)
points(coords, pch = 16, cex = 0.3)

hist(card(nb_queen), breaks = 20, main = "Distribution du nb de voisins (Queen)", xlab = "Nb de voisins")


## ============================================================
# CARTO (tmap) — Dépenses de fonctionnement
# ============================================================

tm_shape(comIDF) +
  tm_polygons(
    col = "lCFT_COM",
    style = "quantile",
    n = 5,
    palette = "Blues",
    title = "Dépenses de fonctionnement"
  ) +
  tm_layout(
    title = "Île-de-France – Dépenses de fonctionnement communales",
    legend.outside = TRUE,
    frame = FALSE
  )


# ============================================================
# CARTO (ggplot2) — Carte 1 : Dépenses de fonctionnement
# ============================================================

ggplot(comIDF) +
  geom_sf(aes(fill = lCFT_COM), color = NA) +
  scale_fill_viridis_c(
    option = "plasma",
    name = "Dépenses (log)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 1 : Dépenses de fonctionnement des com par hbt (en log)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )


# ============================================================
#  CARTO (ggplot2) — Carte 2 : Dépenses d’investissement
# ============================================================

ggplot(comIDF) +
  geom_sf(aes(fill = lDIT_COM), color = NA) +
  scale_fill_viridis_c(
    option = "plasma",
    name = "Dépenses (log)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 2 : Dépenses d'investissement des com par hbt(en log)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )


# ============================================================
#  CARTO (ggplot2) — Carte 3 : Dépenses totales
# ============================================================

ggplot(comIDF) +
  geom_sf(aes(fill = lDEPTOT_COM), color = NA) +
  scale_fill_viridis_c(
    option = "plasma",
    name = "Dépenses (log)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 3 : Dépenses totales des communes par habitant (en log)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )


# ============================================================
#  STAT DESCRIPTIVES — Résumés + describe()
# ============================================================

summary(dat_desc$lCFT_COM)
summary(dat_desc$lDIT_COM)
describe(dat_desc[, c("lCFT_COM", "lDIT_COM")])


# ============================================================
#  HISTOGRAMMES  — Version simple
# ============================================================

par(mar = c(4, 4, 2, 1))

hist(dat_desc$lCFT_COM,
     main = "Dépenses de fonctionnement (log)",
     xlab = "ln(dépenses de fonctionnement)",
     col = "lightblue",
     border = "white")

hist(dat_desc$lDIT_COM,
     main = "Dépenses d’investissement (log)",
     xlab = "lDIT_COM (ln)",
     col = "lightgreen")


# ============================================================
#  HISTOGRAMMES  — Reset + fenêtre Windows + numeric
# ============================================================

windows(width = 8, height = 6)
par(mar = c(4,4,2,1))

hist(as.numeric(dat_desc$lCFT_COM),
     main = "Dépenses de fonctionnement (log)",
     xlab = "ln(dépenses de fonctionnement)")

hist(as.numeric(dat_desc$lDIT_COM),
     main = "Dépenses d’investissement (log)",
     xlab = "ln(dépenses d’investissement)")


# ============================================================
# EXPORT PNG — Histogramme fonctionnement
# ============================================================

png("hist_fonc.png", width = 1200, height = 800, res = 150)
par(mar = c(4,4,2,1))
hist(as.numeric(dat_desc$lCFT_COM),
     main = "Dépenses de fonctionnement (log)",
     xlab = "ln(dépenses de fonctionnement)")
dev.off()


# ============================================================
#  EXPORT PNG — Histogramme investissement
# ============================================================

png("hist_inv.png", width = 1200, height = 800, res = 150)
par(mar = c(4,4,2,1))
hist(as.numeric(dat_desc$lDIT_COM),
     main = "Dépenses d’investissement (log)",
     xlab = "ln(dépenses d’investissement)")
dev.off()


# ============================================================
#  SETUP SPATIAL (sf + spdep) — Numérique + voisins + listw
# ============================================================

library(sf)
library(spdep)

comIDF$lCFT_COM <- as.numeric(comIDF$lCFT_COM)
comIDF$lDIT_COM <- as.numeric(comIDF$lDIT_COM)

nb <- poly2nb(comIDF, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)


# ============================================================
# MORAN I — Tests globaux (fonctionnement / investissement)
# ============================================================

moran_fonc <- moran.test(comIDF$lCFT_COM, lw, zero.policy = TRUE)
moran_fonc

moran_inv <- moran.test(comIDF$lDIT_COM, lw, zero.policy = TRUE)
moran_inv


# ============================================================
# MORAN PLOT — Export PNG (fonctionnement)
# ============================================================

png(
  filename = "moran_fonctionnement.png",
  width = 1600,
  height = 1200,
  res = 200
)

par(mar = c(5, 5, 4, 2))

moran.plot(
  comIDF$lCFT_COM,
  lw,
  zero.policy = TRUE,
  main = "Diagramme de Moran – Dépenses de fonctionnement (log)",
  xlab = "Dépenses de fonctionnement (log, centrées-réduites)",
  ylab = "Moyenne spatiale des voisines"
)

dev.off()


# ============================================================
#  MORAN SCATTER (ggplot) — Investissement (quadrants)
# ============================================================

library(dplyr)
library(spdep)
library(ggplot2)

graphics.off()
while (!is.null(dev.list())) dev.off()

comIDF$lDIT_COM <- as.numeric(comIDF$lDIT_COM)

x <- as.numeric(scale(comIDF$lDIT_COM))
lag_x <- lag.listw(lw, x, zero.policy = TRUE)

moran_df <- data.frame(x = x, lag_x = lag_x) %>%
  mutate(
    quadrant = case_when(
      x >= 0 & lag_x >= 0 ~ "HH (High-High)",
      x <  0 & lag_x <  0 ~ "LL (Low-Low)",
      x >= 0 & lag_x <  0 ~ "HL (High-Low)",
      x <  0 & lag_x >= 0 ~ "LH (Low-High)"
    )
  )

p <- ggplot(moran_df, aes(x = x, y = lag_x, color = quadrant)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  scale_color_manual(values = c(
    "HH (High-High)" = "red",
    "LL (Low-Low)"   = "blue",
    "HL (High-Low)"  = "orange",
    "LH (Low-High)"  = "purple"
  )) +
  labs(
    title = "Diagramme de Moran – Dépenses d’investissement (log)",
    x = "Valeurs standardisées",
    y = "Moyenne pondérée des voisins",
    color = "Quadrants de Moran"
  ) +
  theme_minimal()

print(p)


# ============================================================
#  MORAN SCATTER (ggplot) — Fonctionnement (quadrants)
# ============================================================

graphics.off()
while (!is.null(dev.list())) dev.off()

comIDF$lCFT_COM <- as.numeric(comIDF$lCFT_COM)

x <- as.numeric(scale(comIDF$lCFT_COM))
lag_x <- lag.listw(lw, x, zero.policy = TRUE)

moran_df <- data.frame(x = x, lag_x = lag_x) %>%
  mutate(
    quadrant = case_when(
      x >= 0 & lag_x >= 0 ~ "HH (High-High)",
      x <  0 & lag_x <  0 ~ "LL (Low-Low)",
      x >= 0 & lag_x <  0 ~ "HL (High-Low)",
      x <  0 & lag_x >= 0 ~ "LH (Low-High)"
    )
  )

l <- ggplot(moran_df, aes(x = x, y = lag_x, color = quadrant)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  scale_color_manual(values = c(
    "HH (High-High)" = "red",
    "LL (Low-Low)"   = "blue",
    "HL (High-Low)"  = "orange",
    "LH (Low-High)"  = "purple"
  )) +
  labs(
    title = "Diagramme de Moran – Dépenses de fonctionnemnet (log)",
    x = "Valeurs standardisées",
    y = "Moyenne pondérée des voisins",
    color = "Quadrants de Moran"
  ) +
  theme_minimal()

print(l)


# ============================================================
#  LISA (localmoran) — Version 1 (investissement)
# ============================================================

library(spdep)
library(dplyr)

comIDF$lDIT_COM <- as.numeric(comIDF$lDIT_COM)

x <- comIDF$lDIT_COM
lisa <- localmoran(x, lw, zero.policy = TRUE)

comIDF$lisa_I  <- lisa[, "Ii"]
comIDF$lisa_p  <- lisa[, "Pr(z > 0)"]
comIDF$lisa_z  <- lisa[, "Z.Ii"]

lag_x <- lag.listw(lw, x, zero.policy = TRUE)

comIDF$lisa_cluster <- "Non significatif"

comIDF$lisa_cluster[
  x >= mean(x, na.rm = TRUE) &
    lag_x >= mean(lag_x, na.rm = TRUE) &
    comIDF$lisa_p <= 0.05
] <- "HH (High-High)"

comIDF$lisa_cluster[
  x < mean(x, na.rm = TRUE) &
    lag_x < mean(lag_x, na.rm = TRUE) &
    comIDF$lisa_p <= 0.05
] <- "LL (Low-Low)"

comIDF$lisa_cluster[
  x >= mean(x, na.rm = TRUE) &
    lag_x < mean(lag_x, na.rm = TRUE) &
    comIDF$lisa_p <= 0.05
] <- "HL (High-Low)"

comIDF$lisa_cluster[
  x < mean(x, na.rm = TRUE) &
    lag_x >= mean(lag_x, na.rm = TRUE) &
    comIDF$lisa_p <= 0.05
] <- "LH (Low-High)"

library(ggplot2)

ggplot(comIDF) +
  geom_sf(aes(fill = lisa_cluster), color = "yellow", size = 0.1) +
  scale_fill_manual(
    values = c(
      "HH (High-High)" = "red",
      "LL (Low-Low)"   = "blue",
      "HL (High-Low)"  = "orange",
      "LH (Low-High)"  = "purple",
      "Non significatif" = "grey80"
    ),
    name = "Clusters LISA"
  ) +
  labs(
    title = "Statistiques locales LISA – Dépenses d’investissement (log)"
  ) +
  theme_minimal()


# ============================================================
#  LISA — Version 2 (investissement) + p-value bilatérale
# ============================================================

library(spdep)
library(dplyr)
library(sf)

xvar <- as.numeric(comIDF$lDIT_COM)
xvar <- ifelse(is.finite(xvar), xvar, NA)

zx <- as.numeric(scale(xvar))
wz <- lag.listw(lw, zx, zero.policy = TRUE)

lm <- localmoran(zx, lw, zero.policy = TRUE, na.action = na.exclude)

p_two <- 2 * pnorm(abs(lm[, "Z.Ii"]), lower.tail = FALSE)

comIDF$lisa_I <- lm[, "Ii"]
comIDF$lisa_z <- lm[, "Z.Ii"]
comIDF$lisa_p <- p_two

comIDF$lisa_cluster <- "Non significatif"
comIDF$lisa_cluster[ zx >= 0 & wz >= 0 & p_two <= 0.05 ] <- "HH (High-High)"
comIDF$lisa_cluster[ zx <  0 & wz <  0 & p_two <= 0.05 ] <- "LL (Low-Low)"
comIDF$lisa_cluster[ zx >= 0 & wz <  0 & p_two <= 0.05 ] <- "HL (High-Low)"
comIDF$lisa_cluster[ zx <  0 & wz >= 0 & p_two <= 0.05 ] <- "LH (Low-High)"

table(comIDF$lisa_cluster, useNA = "ifany")
summary(p_two)

library(ggplot2)

ggplot(comIDF) +
  geom_sf(aes(fill = lisa_cluster), color = "white", size = 0.05) +
  scale_fill_manual(values = c(
    "HH (High-High)" = "red",
    "LL (Low-Low)"   = "blue",
    "HL (High-Low)"  = "orange",
    "LH (Low-High)"  = "purple",
    "Non significatif" = "grey85"
  )) +
  labs(
    title = "Clusters Locaux de Moran – Dépenses d’investissement (log)",
    fill = "Clusters LISA"
  ) +
  theme_minimal()


# ============================================================
#  LISA — Version 2 (fonctionnement) + p-value bilatérale
# ============================================================

xvar <- as.numeric(comIDF$lCFT_COM)
xvar <- ifelse(is.finite(xvar), xvar, NA)

zx <- as.numeric(scale(xvar))
wz <- lag.listw(lw, zx, zero.policy = TRUE)

lm <- localmoran(zx, lw, zero.policy = TRUE, na.action = na.exclude)

p_two <- 2 * pnorm(abs(lm[, "Z.Ii"]), lower.tail = FALSE)

comIDF$lisa_I <- lm[, "Ii"]
comIDF$lisa_z <- lm[, "Z.Ii"]
comIDF$lisa_p <- p_two

comIDF$lisa_cluster <- "Non significatif"
comIDF$lisa_cluster[ zx >= 0 & wz >= 0 & p_two <= 0.05 ] <- "HH (High-High)"
comIDF$lisa_cluster[ zx <  0 & wz <  0 & p_two <= 0.05 ] <- "LL (Low-Low)"
comIDF$lisa_cluster[ zx >= 0 & wz <  0 & p_two <= 0.05 ] <- "HL (High-Low)"
comIDF$lisa_cluster[ zx <  0 & wz >= 0 & p_two <= 0.05 ] <- "LH (Low-High)"

table(comIDF$lisa_cluster, useNA = "ifany")
summary(p_two)

library(ggplot2)

ggplot(comIDF) +
  geom_sf(aes(fill = lisa_cluster), color = "white", size = 0.05) +
  scale_fill_manual(values = c(
    "HH (High-High)" = "red",
    "LL (Low-Low)"   = "blue",
    "HL (High-Low)"  = "orange",
    "LH (Low-High)"  = "purple",
    "Non significatif" = "grey85"
  )) +
  labs(
    title = "Clusters Locaux de Moran – Dépenses de fonctionnement (log)",
    fill = "Clusters LISA"
  ) +
  theme_minimal()


# ============================================================
#  CARTO — Variables explicatives (3 cartes)
# ============================================================

# Population
ggplot(comIDF) +
  geom_sf(aes(fill = lPMUN), color = NA) +
  scale_fill_viridis_c(
    option = "cividis",
    name = "population (log)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 1 : population(en log)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )

# Chômage
ggplot(comIDF) +
  geom_sf(aes(fill = TXX_CHOM1564), color = NA) +
  scale_fill_viridis_c(
    option =  "cividis",
    name = "Chomage 15-64(%)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 1 : chomage 15-64 (en %)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )

# Surface urbanisée dédiée aux activités économiques
ggplot(comIDF) +
  geom_sf(aes(fill = lsurftot), color = NA) +
  scale_fill_viridis_c(
    option =  "cividis",
    name = "surface urbanisée act.éco(%)",
    labels = number_format(accuracy = 1)
  ) +
  labs(
    title = "Carte 1 : Surface urbanisée dédiée aux activités éco(en %)",
    subtitle = "Région Île-de-France",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_line(linewidth = 3),
    panel.grid.minor = element_blank()
  )


# ============================================================
#  STAT DESCRIPTIVES — Table (uni/multi) + dictionnaire
# ============================================================

library(dplyr)
library(sf)
library(e1071)
library(tidyr)

desc_table <- comIDF %>%
  st_drop_geometry() %>%
  select(where(is.numeric)) %>%
  summarise(
    across(
      everything(),
      list(
        Moyenne = ~mean(.x, na.rm = TRUE),
        EC      = ~sd(.x, na.rm = TRUE),
        CV      = ~sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) * 100,
        Skew    = ~skewness(.x, na.rm = TRUE),
        Kurt    = ~kurtosis(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    )
  )

labels_vars <- c(
  lCFT_COM         = "Dépenses de fonctionnement des communes",
  lDIT_COM         = "Dépenses d'investissement des communes",
  lDEPTOT_COM      = "Dépenses totales des communes",
  lPMUN            = "Population municipale",
  lEMPLT           = "Emplois au lieu de travail",
  lSUPERF          = "Superficie de la commune",
  lsurfres         = "Surface urbanisée résidentielle",
  lsurftot         = "Surface urbanisée dédiée aux activités économiques",
  TXX_CHOM1564     = "Taux de chômage des 15–64 ans (%)",
  TXX_SEUL65P      = "Personnes de 65 ans ou plus vivant seules (%)",
  TXX_RP_LOCHLMV   = "Logements sociaux dans les résidences principales (%)",
  TXX_RSECOCC      = "Résidences secondaires (%)",
  TXX_LOGVAC       = "Logements vacants (%)",
  TXX_APPART       = "Appartements dans le parc de logements (%)",
  lENS_1DEG        = "Équipements d’enseignement du 1er degré",
  ANNUIDET_COM     = "Annuité de la dette",
  prod_3_taxes_com = "Produit des trois taxes ménages",
  TXX_ENDET        = "Taux d’endettement (%)"
)

desc_final <- desc_table %>%
  pivot_longer(
    cols = everything(),
    names_to = c("Variable", "Stat"),
    names_pattern = "^(.*)_(Moyenne|EC|CV|Skew|Kurt)$"
  ) %>%
  pivot_wider(
    names_from = Stat,
    values_from = value
  ) %>%
  mutate(
    Variable = dplyr::recode(Variable, !!!as.list(labels_vars), .default = Variable)
  ) %>%
  mutate(across(-Variable, ~round(.x, 2)))

desc_final


# ============================================================
#  CORRPLOT — Export PNG
# ============================================================

graphics.off()

png("Graphique_1_matrice_correlation.png", width = 2600, height = 1800, res = 250)

corrplot(
  R,
  method = "color",
  type = "full",
  col = colorRampPalette(c("white", "palegreen3", "green4"))(200),
  
  addCoef.col   = "black",
  number.cex    = 0.75,
  number.digits = 1,
  number.font   = 2,
  
  tl.col = "black",
  tl.srt = 45,
  tl.cex = 0.55,
  
  diag = TRUE,
  
  p.mat     = P,
  sig.level = 0.05,
  insig     = "pch",
  pch       = 4,
  pch.cex   = 1.0,
  pch.col   = "black",
  
  mar = c(2, 2, 4, 8),
  title = "Graphique 1 : matrice de corrélation"
)

mtext("Var1", side = 1, line = 6, cex = 1.0)
mtext("Var2", side = 2, line = 6, cex = 1.0)

dev.off()


# ============================================================
# MCO — Modèles + SE robustes + stargazer (LaTeX)
# ============================================================

library(sf)
library(dplyr)
library(lmtest)
library(sandwich)
library(stargazer)

df <- comIDF %>% st_drop_geometry()

names(df)

m_fonct <- lm(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV + TXX_RSECOCC +
    TXX_LOGVAC + TXX_APPART + lENS_1DEG + prod_3_taxe_com + TXX_ENDET + ANNUIDET_COM,
  data = df
)

m_invest <- lm(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV + TXX_RSECOCC +
    TXX_LOGVAC + TXX_APPART + lENS_1DEG +
    prod_3_taxe_com+ TXX_ENDET + ANNUIDET_COM,
  data = df
)

se_fonct  <- sqrt(diag(vcovHC(m_fonct,  type = "HC1")))
se_invest <- sqrt(diag(vcovHC(m_invest, type = "HC1")))

stargazer(
  m_fonct, m_invest,
  type = "latex",
  title = "Résultats des régressions MCO",
  column.labels = c("Fonctionnement", "Investissement"),
  dep.var.labels.include = FALSE,
  
  se = list(se_fonct, se_invest),
  digits = 3,
  star.cutoffs = c(0.1, 0.05, 0.01),
  
  covariate.labels = c(
    "Population (log)",
    "Emplois au lieu de travail (log)",
    "Superficie de la commune (log)",
    "Surface urbanisée résidentielle (log)",
    "Surface urbanisée dédiée aux activités économiques (log)",
    "Taux de chômage des 15--64 ans (\\%)",
    "Personnes de 65 ans ou plus vivant seules (\\%)",
    "Logements sociaux dans les résidences principales (\\%)",
    "Résidences secondaires (\\%)",
    "Logements vacants (\\%)",
    "Appartements (\\%)",
    "Équipements d’enseignement du 1er degré (log)",
    "Produit des trois taxes communales (/hab)",
    "Taux d’endettement (\\%)",
    "Annuité de la dette (/hab)"
  ),
  
  omit.stat = c("ser"),
  notes = "Note : * p<0.1 ; ** p<0.05 ; *** p<0.01",
  out = "Table_MCO.tex"
)

summary(m_fonct)
summary(m_invest)
# ============================================================
# MODELE SAR (Spatial Lag) — ML (Maximum Likelihood)
# MATRICE : CONTIGUÏTÉ
# ============================================================

# ----------------------------
# SAR — ML — Contiguïté — lCFT_COM
# ----------------------------
sar1 <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot + 
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV + 
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART + 
    lENS_1DEG + prod_3_taxe_com + 
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_contiguity,
  type  = "lag"
)

summary(sar1)

impacts_sar1 <- impacts(sar1, listw = listw_contiguity, R = 250)
summary(impacts_sar1, zstats = TRUE)


# ----------------------------
# SAR — ML — Contiguïté — lDIT_COM
# ----------------------------
sar2 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot + 
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV + 
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART + 
    lENS_1DEG + prod_3_taxe_com + 
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_contiguity,
  type  = "lag"
)

summary(sar2)

impacts_sar2 <- impacts(sar2, listw = listw_contiguity, R = 200)
summary(impacts_sar2)


# ============================================================
# MODELE SAR — 2SLS (stsls)
# MATRICE : CONTIGUÏTÉ
# ============================================================

# ----------------------------
# SAR — 2SLS — Contiguïté — lCFT_COM
# ----------------------------
sar1_2sls <- stsls(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_contiguity
)

summary(sar1_2sls)

impacts_sar1_2sls <- impacts(sar1_2sls, listw = listw_contiguity, R = 200)
summary(impacts_sar1_2sls)


# ----------------------------
# SAR — 2SLS — Contiguïté — lDIT_COM
# ----------------------------
sar2_2sls <- stsls(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_contiguity
)

summary(sar2_2sls)

impacts_sar2_2sls <- impacts(sar2_2sls, listw = listw_contiguity, R = 200)
summary(impacts_sar2_2sls)


# ============================================================
# TESTS DE ROBUSTESSE — SAR (ML)
# MATRICES : DISTANCE INVERSE / KNN
# ============================================================

# ----------------------------
# SAR — ML — Distance inverse — lCFT_COM
# ----------------------------
sar10 <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_inv_dist,
  type  = "lag"
)

summary(sar10)

imp_sar10 <- impacts(sar10, listw = listw_inv_dist, R = 200)
summary(imp_sar10, zstats = TRUE)


# ----------------------------
# SAR — ML — Distance inverse — lDIT_COM
# ----------------------------
sar20 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_inv_dist,
  type  = "lag"
)

summary(sar20)

imp_sar20 <- impacts(sar20, listw = listw_inv_dist, R = 200)
summary(imp_sar20, zstats = TRUE)


# ----------------------------
# SAR — ML — KNN (plus proches voisins) — lCFT_COM
# ----------------------------
sar100 <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_knn,
  type  = "lag"
)

summary(sar100)

imp_sar100 <- impacts(sar100, listw = listw_knn, R = 200)
summary(imp_sar100, zstats = TRUE)


# ----------------------------
# SAR — ML — KNN (plus proches voisins) — lDIT_COM
# ----------------------------
sar200 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_knn,
  type  = "lag"
)

summary(sar200)

imp_sar200 <- impacts(sar200, listw = listw_knn, R = 200)
summary(imp_sar200, zstats = TRUE)


# ============================================================
# TESTS DE ROBUSTESSE — SAR (2SLS / stsls)
# MATRICES : DISTANCE INVERSE / KNN
# ============================================================

# ----------------------------
# SAR — 2SLS — Distance inverse — lCFT_COM
# ----------------------------
sar10_2sls <- stsls(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_inv_dist
)

summary(sar10_2sls)

imp_sar10_2sls <- impacts(sar10_2sls, listw = listw_inv_dist, R = 200)
summary(imp_sar10_2sls, zstats = TRUE)


# ----------------------------
# SAR — 2SLS — Distance inverse — lDIT_COM
# ----------------------------
sar20_2sls <- stsls(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_inv_dist
)

summary(sar20_2sls)

imp_sar20_2sls <- impacts(sar20_2sls, listw = listw_inv_dist, R = 200)
summary(imp_sar20_2sls, zstats = TRUE)


# ----------------------------
# SAR — 2SLS — KNN (plus proches voisins) — lCFT_COM
# ----------------------------
sar100_2sls <- stsls(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_knn
)

summary(sar100_2sls)

imp_sar100_2sls <- impacts(sar100_2sls, listw = listw_knn, R = 200)
summary(imp_sar100_2sls, zstats = TRUE)


# ----------------------------
# SAR — 2SLS — KNN (plus proches voisins) — lDIT_COM
# ----------------------------
sar200_2sls <- stsls(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_knn
)

summary(sar200_2sls)

imp_sar200_2sls <- impacts(sar200_2sls, listw = listw_knn, R = 200)
summary(imp_sar200_2sls, zstats = TRUE)


# ============================================================
# HÉTÉROGÉNÉITÉ SPATIALE — SAR PAR DÉPARTEMENT
# (estimation séparée sur sous-échantillons)
# ============================================================

# ----------------------------
# SAR par département — lCFT_COM
# ----------------------------
departements <- unique(comIDF$CODE_DEP)
sar_dep <- list()

for (dep in departements) {
  
  data_sub <- subset(comIDF, CODE_DEP == dep)
  
  # Sécurité : taille minimale
  if (nrow(data_sub) < 25) next
  
  # Voisinage interne au département
  nb_sub <- poly2nb(data_sub)
  lw_sub <- nb2listw(nb_sub, style = "W", zero.policy = TRUE)
  
  sar_dep[[as.character(dep)]] <- lagsarlm(
    lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
      TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
      TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
      lENS_1DEG + prod_3_taxe_com +
      TXX_ENDET + ANNUIDET_COM,
    data  = data_sub,
    listw = lw_sub,
    type  = "lag",
    zero.policy = TRUE
  )
}


# ----------------------------
# SAR par département — lDIT_COM
# ----------------------------
sar_dep_dit <- list()

for (dep in departements) {
  
  data_sub <- subset(comIDF, CODE_DEP == dep)
  if (nrow(data_sub) < 25) next
  
  nb_sub <- poly2nb(data_sub)
  lw_sub <- nb2listw(nb_sub, style = "W", zero.policy = TRUE)
  
  sar_dep_dit[[as.character(dep)]] <- lagsarlm(
    lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
      TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
      TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
      lENS_1DEG + prod_3_taxe_com +
      TXX_ENDET + ANNUIDET_COM,
    data  = data_sub,
    listw = lw_sub,
    type  = "lag",
    zero.policy = TRUE
  )
}


# ----------------------------
# Résultats : rho et AIC par département (lCFT_COM)
# ----------------------------
data.frame(
  DEP = names(sar_dep),
  rho = sapply(sar_dep, function(m) m$rho),
  AIC = sapply(sar_dep, AIC)
)







# ============================================================
#  TESTS D’HYPOTHÈSES — VIF / BP / Shapiro
# ============================================================

install.packages("car")
library(car)
library(lmtest)

vif(m_fonct)
bptest(m_fonct)
shapiro.test(residuals(m_fonct))

vif(m_invest)
bptest(m_invest)
shapiro.test(residuals(m_invest))

# tous les hypothèses sont violés




library(pacman)

# ============================================================
# A) MATRICES DE POIDS SPATIAUX (W)
# ============================================================

# ----------------------------
# A1) Coordonnées (centroïdes)
# ----------------------------
coords <- st_centroid(st_geometry(comIDF))

# ----------------------------
# A2) Contiguïté (Queen)
# ----------------------------
nb_contiguity <- poly2nb(comIDF, queen = TRUE)  # Contiguïté de type "reine"
listw_contiguity <- nb2listw(nb_contiguity, style = "W")  # Normalisation en "W"

# ----------------------------
# A3) K plus proches voisins
# ----------------------------
nb_knn <- knn2nb(knearneigh(coords, k = 6))  # K-nearest neighbors (k=5)
listw_knn <- nb2listw(nb_knn, style = "W")  # Normalisation "W"

# ----------------------------
# A4) Distance inverse (seuil)
# ----------------------------
coords_matrix <- st_coordinates(coords)  # Conversion des coordonnées
max_dist <- 50000  # Seuil de distance (50 km)
dist_matrix <- as.matrix(dist(coords_matrix))  # Calcul des distances entre communes
dist_matrix[dist_matrix > max_dist] <- Inf  # Distances supérieures au seuil ignorées
inv_dist_matrix <- 1 / dist_matrix  # Inverse des distances
diag(inv_dist_matrix) <- 0  # Suppression des auto-connections
listw_inv_dist <- mat2listw(inv_dist_matrix, style = "W")  # Matrice spatiale normalisée


# ============================================================
# B) ECONOMETRIE SPATIALE — SDM (Durbin spatial) / ML (EIGEN)
# ============================================================

# ----------------------------
# B1) Lags des X (W*X) — contiguïté
# ----------------------------
comIDF$W_lPMUN  <- lag.listw(listw_contiguity, comIDF$lPMUN)
comIDF$W_lEMPLT <- lag.listw(listw_contiguity, comIDF$lEMPLT)


# ----------------------------
# B2) SDM (ML) — lCFT_COM
# ----------------------------
sdm_partial <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + W_lPMUN + W_lEMPLT +
    lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com + TXX_ENDET + ANNUIDET_COM +
    as.factor(CODE_DEP),
  data = comIDF,
  listw = listw_contiguity,
  type="mixed",
  method="eigen"
)

summary(sdm_partial)

# ----------------------------
# B3) Impacts + tableau LaTeX — lCFT_COM (SDM ML)
# ----------------------------
impacts_sdm1 <- impacts(sdm_partial, listw = listw_contiguity, R = 250)
impacts_sum  <- summary(impacts_sdm1, zstats=TRUE)

direct_mat   <- impacts_sum$direct$statistics
indirect_mat <- impacts_sum$indirect$statistics
total_mat    <- impacts_sum$total$statistics

vars <- rownames(direct_mat)

get_stars <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) return("***")
  else if (p < 0.05) return("**")
  else if (p < 0.1) return("*")
  else return("")
}

latex_table <- data.frame(
  Variable = vars,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars(m, s)),
                    direct_mat[, "Mean"], direct_mat[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars(m, s)),
                    indirect_mat[, "Mean"], indirect_mat[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars(m, s)),
                    total_mat[, "Mean"], total_mat[, "SD"])
)

latex_table$Variable <- gsub(" dy/dx", "", latex_table$Variable)

print(
  xtable(latex_table,
         caption = "Effets directs, indirects et totaux (modèle Durbin partiel)",
         label   = "tab:impacts_sdm",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# B4) SDM (ML) — lDIT_COM
# ----------------------------
sdm2 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + W_lPMUN + W_lEMPLT +
    lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com + TXX_ENDET + ANNUIDET_COM +
    as.factor(CODE_DEP),
  data = comIDF,
  listw = listw_contiguity,
  type="mixed",
  method="eigen"
)

summary(sdm2)

# ----------------------------
# B5) Impacts + tableau LaTeX — lDIT_COM (SDM ML)
# ----------------------------
impacts_sdm2  <- impacts(sdm2, listw = listw_contiguity, R = 200)
impacts_sum2  <- summary(impacts_sdm2, zstats=TRUE)

direct_mat_2   <- impacts_sum2$direct$statistics
indirect_mat_2 <- impacts_sum2$indirect$statistics
total_mat_2    <- impacts_sum2$total$statistics

vars_2 <- rownames(direct_mat_2)

get_stars_2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) return("***")
  else if (p < 0.05) return("**")
  else if (p < 0.1) return("*")
  else return("")
}

latex_table_2 <- data.frame(
  Variable = vars_2,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_2(m, s)),
                    direct_mat_2[, "Mean"], direct_mat_2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_2(m, s)),
                    indirect_mat_2[, "Mean"], indirect_mat_2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_2(m, s)),
                    total_mat_2[, "Mean"], total_mat_2[, "SD"])
)

latex_table_2$Variable <- gsub(" dy/dx", "", latex_table_2$Variable)

print(
  xtable(latex_table_2,
         caption = "Effets directs, indirects et totaux (modèle Durbin partiel)",
         label   = "tab:impacts_sdm",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ============================================================
# C) ROBUSTESSE — SDM (ML) AVEC AUTRES MATRICES W
# ============================================================

# ----------------------------
# C1) Distance inverse — SDM (ML) lCFT_COM
# ----------------------------
sdm_inv1 <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + W_lPMUN + W_lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data  = comIDF,
  listw = listw_inv_dist,
  type  = "mixed"
)
summary(sdm_inv1)

impacts_sdm_inv1 <- impacts(sdm_inv1, listw = listw_inv_dist, R = 300)
impacts_sum_inv1 <- summary(impacts_sdm_inv1, zstats=TRUE)

direct_mat_inv1   <- impacts_sum_inv1$direct$statistics
indirect_mat_inv1 <- impacts_sum_inv1$indirect$statistics
total_mat_inv1    <- impacts_sum_inv1$total$statistics

vars_inv1 <- rownames(direct_mat_inv1)

get_stars_inv1 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) return("***")
  else if (p < 0.05) return("**")
  else if (p < 0.1) return("*")
  else return("")
}

latex_table_inv1 <- data.frame(
  Variable_inv = vars_inv1,
  Direct_inv1  = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv1(m, s)),
                        direct_mat_inv1[, "Mean"], direct_mat_inv1[, "SD"]),
  Indirect_inv1 = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv1(m, s)),
                         indirect_mat_inv1[, "Mean"], indirect_mat_inv1[, "SD"]),
  Total_inv1    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv1(m, s)),
                         total_mat_inv1[, "Mean"], total_mat_inv1[, "SD"])
)

latex_table_inv1$Variable_inv <- gsub(" dy/dx", "", latex_table_inv1$Variable_inv)

print(
  xtable(latex_table_inv1,
         caption = "Effets directs, indirects et totaux (modèle Durbin partiel)",
         label   = "tab:impacts_sdm",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# C2) Distance inverse — SDM (ML) lDIT_COM
# ----------------------------
sdm_inv2 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM,
  data  = comIDF,
  listw = listw_inv_dist,
  type  = "mixed"
)
summary(sdm_inv2)

impacts_sdm_inv2 <- impacts(sdm_inv2, listw = listw_inv_dist, R = 300)
impacts_sum_inv2 <- summary(impacts_sdm_inv2, zstats=TRUE)

direct_mat_inv2   <- impacts_sum_inv2$direct$statistics
indirect_mat_inv2 <- impacts_sum_inv2$indirect$statistics
total_mat_inv2    <- impacts_sum_inv2$total$statistics

vars_inv2 <- rownames(direct_mat_inv2)

get_stars_inv2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) return("***")
  else if (p < 0.05) return("**")
  else if (p < 0.1) return("*")
  else return("")
}

latex_table_inv2 <- data.frame(
  Variable = vars_inv2,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    direct_mat_inv2[, "Mean"], direct_mat_inv2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    indirect_mat_inv2[, "Mean"], indirect_mat_inv2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    total_mat_inv2[, "Mean"], total_mat_inv2[, "SD"])
)

latex_table_inv2$Variable <- gsub(" dy/dx", "", latex_table_inv2$Variable)

print(
  xtable(latex_table_inv2,
         caption = "Effets directs, indirects et totaux (modèle Durbin partiel)",
         label   = "tab:impacts_sdm",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# C3) Plus proches voisins (KNN) — SDM (ML) lCFT_COM
# ----------------------------
sdm_nn1 <- lagsarlm(
  lCFT_COM ~ lPMUN + lEMPLT + W_lPMUN + W_lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM,
  data  = comIDF,
  listw = listw_knn,
  type  = "mixed"
)

summary(sdm_nn1)

impacts_sdm_nn1 <- impacts(sdm_nn1, listw = listw_knn, R = 300)
summary(impacts_sdm_nn1, zstats=TRUE)


# ----------------------------
# C4) Plus proches voisins (KNN) — SDM (ML) lDIT_COM
# ----------------------------
sdm_nn2 <- lagsarlm(
  lDIT_COM ~ lPMUN + lEMPLT + W_lPMUN + W_lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM,
  data  = comIDF,
  listw = listw_knn,
  type  = "mixed"
)
summary(sdm_nn2)

imp_nn2 <- impacts(sdm_nn2, listw = listw_contiguity, R = 300)
imp_sum_nn2 <- summary(imp_nn2, zstats = TRUE, short = TRUE)

direct_mat_nn2   <- imp_sum_nn2$direct$statistics
indirect_mat_nn2 <- imp_sum_nn2$indirect$statistics
total_mat_nn2    <- imp_sum_nn2$total$statistics

vars_nn2 <- gsub(" dy/dx", "", rownames(direct_mat_nn2))

get_stars_nn2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_nn2 <- data.frame(
  Variable = vars_nn2,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    direct_mat_nn2[, "Mean"], direct_mat_nn2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    indirect_mat_nn2[, "Mean"], indirect_mat_nn2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    total_mat_nn2[, "Mean"], total_mat_nn2[, "SD"])
)

print(
  xtable(latex_table_nn2,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux",
         label   = "tab:impacts_stsls",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ============================================================
# D) SDM (2SLS/GS2SLS via spreg) — CONTIGUÏTÉ
# ============================================================

# ----------------------------
# D1) 2SLS — lCFT_COM
# ----------------------------
sdm_2sls <- spreg(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data   = comIDF,
  listw  = listw_contiguity,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)

summary(sdm_2sls)

imp <- impacts(sdm_2sls, listw = listw_contiguity, R = 300)
imp_sum <- summary(imp, zstats = TRUE, short = TRUE)

direct_mat_st1   <- imp_sum$direct$statistics
indirect_mat_st1 <- imp_sum$indirect$statistics
total_mat_st1    <- imp_sum$total$statistics

vars_st1 <- gsub(" dy/dx", "", rownames(direct_mat_st1))

get_stars_st1 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_st1 <- data.frame(
  Variable = vars_st1,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st1(m, s)),
                    direct_mat_st1[, "Mean"], direct_mat_st1[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st1(m, s)),
                    indirect_mat_st1[, "Mean"], indirect_mat_st1[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st1(m, s)),
                    total_mat_st1[, "Mean"], total_mat_st1[, "SD"])
)

print(
  xtable(latex_table_st1,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux",
         label   = "tab:impacts_stsls",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# D2) 2SLS — lDIT_COM
# ----------------------------
sdm_2sls_2 <- spreg(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data   = comIDF,
  listw  = listw_contiguity,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)

summary(sdm_2sls_2)

imp_2 <- impacts(sdm_2sls_2, listw = listw_contiguity, R = 300)
imp_sum_2 <- summary(imp_2, zstats = TRUE, short = TRUE)

direct_mat_st2   <- imp_sum_2$direct$statistics
indirect_mat_st2 <- imp_sum_2$indirect$statistics
total_mat_st2    <- imp_sum_2$total$statistics

vars_st2 <- gsub(" dy/dx", "", rownames(direct_mat_st2))

get_stars_st2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_st2 <- data.frame(
  Variable = vars_st2,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st2(m, s)),
                    direct_mat_st2[, "Mean"], direct_mat_st2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st2(m, s)),
                    indirect_mat_st2[, "Mean"], indirect_mat_st2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_st2(m, s)),
                    total_mat_st2[, "Mean"], total_mat_st2[, "SD"])
)

print(
  xtable(latex_table_st2,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux (SDM-Durbin, 2SLS/GS2SLS)",
         label   = "tab:impacts_sdm_2sls_dit",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ============================================================
# E) ROBUSTESSE — SDM (2SLS) AVEC AUTRES MATRICES W
# ============================================================

# ----------------------------
# E1) Distance inverse — 2SLS lCFT_COM
# ----------------------------
sdm_2sls_inv1 <- spreg(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM,
  data   = comIDF,
  listw  = listw_inv_dist,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)
summary(sdm_2sls_inv1)

imp_inv2 <- impacts(sdm_2sls_inv1, listw = listw_inv_dist, R = 300)
imp_sum_inv2 <- summary(imp_inv2, zstats = TRUE, short = TRUE)

direct_mat_inv2   <- imp_sum_inv2$direct$statistics
indirect_mat_inv2 <- imp_sum_inv2$indirect$statistics
total_mat_inv2    <- imp_sum_inv2$total$statistics

vars_inv2 <- gsub(" dy/dx", "", rownames(direct_mat_inv2))

get_stars_inv2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_inv2 <- data.frame(
  Variable = vars_inv2,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    direct_mat_inv2[, "Mean"], direct_mat_inv2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    indirect_mat_inv2[, "Mean"], indirect_mat_inv2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv2(m, s)),
                    total_mat_inv2[, "Mean"], total_mat_inv2[, "SD"])
)

print(
  xtable(latex_table_inv2,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux (SDM-Durbin, 2SLS/GS2SLS)",
         label   = "tab:impacts_sdm_2sls_inv",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# E2) Distance inverse — 2SLS lDIT_COM
# ----------------------------
sdm_2sls_inv3 <- spreg(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM,
  data   = comIDF,
  listw  = listw_inv_dist,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)
summary(sdm_2sls_inv3)

imp_inv3 <- impacts(sdm_2sls_inv3, listw = listw_inv_dist, R = 300)
imp_sum_inv3 <- summary(imp_inv3, zstats = TRUE, short = TRUE)

direct_mat_inv3   <- imp_sum_inv3$direct$statistics
indirect_mat_inv3 <- imp_sum_inv3$indirect$statistics
total_mat_inv3    <- imp_sum_inv3$total$statistics

vars_inv3 <- gsub(" dy/dx", "", rownames(direct_mat_inv3))

get_stars_inv3 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_inv3 <- data.frame(
  Variable = vars_inv3,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv3(m, s)),
                    direct_mat_inv3[, "Mean"], direct_mat_inv3[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv3(m, s)),
                    indirect_mat_inv3[, "Mean"], indirect_mat_inv3[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_inv3(m, s)),
                    total_mat_inv3[, "Mean"], total_mat_inv3[, "SD"])
)

print(
  xtable(latex_table_inv3,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux (SDM-Durbin, 2SLS/GS2SLS)",
         label   = "tab:impacts_sdm_2sls_inv",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# E3) KNN — 2SLS lCFT_COM
# ----------------------------
sdm_2sls_nn1 <- spreg(
  lCFT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data   = comIDF,
  listw  = listw_knn,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)
summary(sdm_2sls_nn1)

imp_nn1 <- impacts(sdm_2sls_nn1, listw= listw_knn, R = 300)
imp_sum_nn1 <- summary(imp_nn1, zstats = TRUE, short = TRUE)

direct_mat_nn1   <- imp_sum_nn1$direct$statistics
indirect_mat_nn1 <- imp_sum_nn1$indirect$statistics
total_mat_nn1    <- imp_sum_nn1$total$statistics

vars_nn1 <- gsub(" dy/dx", "", rownames(direct_mat_nn1))

get_stars_nn1 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_nn1 <- data.frame(
  Variable = vars_nn1,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn1(m, s)),
                    direct_mat_nn1[, "Mean"], direct_mat_nn1[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn1(m, s)),
                    indirect_mat_nn1[, "Mean"], indirect_mat_nn1[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn1(m, s)),
                    total_mat_nn1[, "Mean"], total_mat_nn1[, "SD"])
)

print(
  xtable(latex_table_nn1,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux (SDM-Durbin, 2SLS/GS2SLS)",
         label   = "tab:impacts_sdm_2sls_nn",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# ----------------------------
# E4) KNN — 2SLS lDIT_COM
# ----------------------------
sdm_2sls_nn2 <- spreg(
  lDIT_COM ~ lPMUN + lEMPLT + lSUPERF + lsurfres + lsurftot +
    TXX_CHOM1564 + TXX_SEUL65P + TXX_RP_LOCHLMV +
    TXX_RSECOCC + TXX_LOGVAC + TXX_APPART +
    lENS_1DEG + prod_3_taxe_com +
    TXX_ENDET + ANNUIDET_COM + as.factor(CODE_DEP),
  data   = comIDF,
  listw  = listw_knn,
  model  = "lag",
  Durbin = ~ lPMUN + lEMPLT
)
summary(sdm_2sls_nn2)

imp_nn2 <- impacts(sdm_2sls_nn2, listw= listw_knn, R = 300)
imp_sum_nn2 <- summary(imp_nn2, zstats = TRUE, short = TRUE)

direct_mat_nn2   <- imp_sum_nn2$direct$statistics
indirect_mat_nn2 <- imp_sum_nn2$indirect$statistics
total_mat_nn2    <- imp_sum_nn2$total$statistics

vars_nn2 <- gsub(" dy/dx", "", rownames(direct_mat_nn2))

get_stars_nn2 <- function(mean, sd) {
  z <- abs(mean / sd)
  p <- 2 * (1 - pnorm(z))
  if (p < 0.01) "***"
  else if (p < 0.05) "**"
  else if (p < 0.10) "*"
  else ""
}

latex_table_nn2 <- data.frame(
  Variable = vars_nn1,
  Direct   = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    direct_mat_nn2[, "Mean"], direct_mat_nn2[, "SD"]),
  Indirect = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    indirect_mat_nn2[, "Mean"], indirect_mat_nn2[, "SD"]),
  Total    = mapply(function(m, s) sprintf("%.5f%s", m, get_stars_nn2(m, s)),
                    total_mat_nn2[, "Mean"], total_mat_nn2[, "SD"])
)

print(
  xtable(latex_table_nn2,
         caption = "Impacts spatiaux moyens : effets directs, indirects et totaux (SDM-Durbin, 2SLS/GS2SLS)",
         label   = "tab:impacts_sdm_2sls_nn",
         align   = c("l", "l", "c", "c", "c")),
  include.rownames = FALSE,
  sanitize.text.function = identity
)

