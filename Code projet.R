################################################################################
# ANALYSE PHARMACOCINETIQUE COMPLETE - STAT141
# Projet de modélisation de population
################################################################################
#Installation des packages necéssaires 

install.packages(c("nlmixr2", "ggplot2", "dplyr", "tidyr", "gridExtra"))
library(dplyr)
library(ggplot2)
library(nlmixr2)
library(gridExtra)

# Charger les données
data <- read_excel("~/Projet_data.xlsx")
#Modification sur la database 
data$SX <- ifelse(data$SX == "M", 1, 0)
#Création de la variable EVID
data <- data %>%
  mutate(
    DV   = as.numeric(Y),
    TIME = as.numeric(TIME),
    DOSE = as.numeric(DOSE),
    ID   = as.factor(ID),
    WT   = as.numeric(WT),
    SX   = as.numeric(SX),  # Garder en numérique pour les covariables
    EVID = ifelse(TIME == 0, 1, 0),
    AMT  = ifelse(TIME == 0, DOSE, 0),
    CMT  = 1
  ) %>%
  filter(!is.na(DV) | EVID == 1)

# Visualisation graphique: concentration en fonction du temps
ggplot(data %>% filter(EVID == 0), 
       aes(x = TIME, y = DV, group = ID, color = factor(ID))) +
  geom_line() +
  geom_point() +
  labs(title = "Profils pharmacocinétiques individuels",
       x = "Temps (heures)", y = "Concentration (mg/L)") +
  theme_minimal()

################################################################################
# ETAPE 1 : COMPARAISON DES MODELES STRUCTURAUX
################################################################################

cat("\n=== ETAPE 1 : SELECTION DU MODELE STRUCTURAL ===\n")

# Modèle compartiment monocompartimental
pk_1cpt <- function() {
  ini({
    tka  <- log(1)
    tcl  <- log(5)
    tv   <- log(50)
    
    eta.ka ~ 0.2
    eta.cl ~ 0.2
    eta.v  ~ 0.2
    
    prop.err <- 0.2
  })
  
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v  <- exp(tv  + eta.v)
    
    d/dt(depot) = -ka * depot
    d/dt(centr) =  ka * depot - cl/v * centr
    
    cp = centr / v
    cp ~ prop(prop.err)
  })
}

fit_1cpt <- nlmixr2(pk_1cpt, data, est = "saem", 
                    control = saemControl(print = 0))

# Modèle compartiment bicompartimental
pk_2cpt <- function() {
  ini({
    tka <- log(1)
    tcl <- log(5)
    tv1 <- log(30)
    tq  <- log(3)
    tv2 <- log(20)
    
    eta.ka ~ 0.2
    eta.cl ~ 0.2
    eta.v1 ~ 0.2
    
    prop.err <- 0.2
  })
  
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v1 <- exp(tv1 + eta.v1)
    q  <- exp(tq)
    v2 <- exp(tv2)
    
    d/dt(depot) = -ka * depot
    d/dt(centr) = ka * depot - (cl/v1)*centr - (q/v1)*centr + (q/v2)*peri
    d/dt(peri)  = (q/v1)*centr - (q/v2)*peri
    
    cp = centr / v1
    cp ~ prop(prop.err)
  })
}

fit_2cpt <- nlmixr2(pk_2cpt, data, est = "saem",
                    control = saemControl(print = 0))

# Comparaison
comp_struct <- AIC(fit_1cpt, fit_2cpt)
print(comp_struct)

cat("\nMeilleur modèle structural:", 
    ifelse(comp_struct$AIC[1] < comp_struct$AIC[2], "1-COMPARTIMENT", "2-COMPARTIMENTS"), "\n")

# Sélection du meilleur
if (comp_struct$AIC[1] < comp_struct$AIC[2]) {
  best_struct <- "1cpt"
  fit_base <- fit_1cpt
} else {
  best_struct <- "2cpt"
  fit_base <- fit_2cpt
}

################################################################################
# ETAPE 2 : SELECTION DU MODELE D'ERREUR RESIDUELLE
################################################################################

cat("\n=== ETAPE 2 : SELECTION DU MODELE D'ERREUR RESIDUELLE ===\n")

# Modèle avec erreur PROPORTIONNELLE (déjà fait ci-dessus)
# Testons maintenant ADDITIVE et COMBINEE

# Erreur ADDITIVE
if (best_struct == "1cpt") {
  pk_add <- function() {
    ini({
      tka  <- log(1)
      tcl  <- log(5)
      tv   <- log(50)
      
      eta.ka ~ 0.2
      eta.cl ~ 0.2
      eta.v  ~ 0.2
      
      add.err <- 0.5
    })
    
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv  + eta.v)
      
      d/dt(depot) = -ka * depot
      d/dt(centr) =  ka * depot - cl/v * centr
      
      cp = centr / v
      cp ~ add(add.err)
    })
  }
  
  # Erreur COMBINEE (proportionnelle + additive)
  pk_comb <- function() {
    ini({
      tka  <- log(1)
      tcl  <- log(5)
      tv   <- log(50)
      
      eta.ka ~ 0.2
      eta.cl ~ 0.2
      eta.v  ~ 0.2
      
      prop.err <- 0.2
      add.err <- 0.5
    })
    
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv  + eta.v)
      
      d/dt(depot) = -ka * depot
      d/dt(centr) =  ka * depot - cl/v * centr
      
      cp = centr / v
      cp ~ prop(prop.err) + add(add.err)
    })
  }
}

fit_add <- nlmixr2(pk_add, data, est = "saem",
                   control = saemControl(print = 0))
fit_comb <- nlmixr2(pk_comb, data, est = "saem",
                    control = saemControl(print = 0))

# Comparaison des modèles d'erreur
comp_error <- AIC(fit_base, fit_add, fit_comb)
rownames(comp_error) <- c("Proportionnel", "Additif", "Combiné")
print(comp_error)

cat("\nMeilleur modèle d'erreur:", 
    rownames(comp_error)[which.min(comp_error$AIC)], "\n")

# Sélection
if (which.min(comp_error$AIC) == 1) {
  fit_base_final <- fit_base
  error_type <- "proportionnel"
} else if (which.min(comp_error$AIC) == 2) {
  fit_base_final <- fit_add
  error_type <- "additif"
} else {
  fit_base_final <- fit_comb
  error_type <- "combiné"
}

################################################################################
# ETAPE 3 : AJOUT DES COVARIABLES
################################################################################

cat("\n=== ETAPE 3 : INTEGRATION DES COVARIABLES ===\n")

# Modèle avec covariables (basé sur le meilleur modèle structural + erreur)
if (error_type == "proportionnel") {
  pk_cov <- function() {
    ini({
      tka <- log(1)
      tcl <- log(5)
      tv  <- log(50)
      
      beta_cl_wt <- 0.75   # Effet du poids sur CL (allométrique)
      beta_v_wt  <- 1.0    # Effet du poids sur V
      beta_cl_sx <- 0      # Effet du sexe sur CL
      beta_v_sx  <- 0      # Effet du sexe sur V
      
      eta.ka ~ 0.2
      eta.cl ~ 0.2
      eta.v  ~ 0.2
      
      prop.err <- 0.2
    })
    
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^beta_cl_wt * exp(beta_cl_sx * SX)
      v  <- exp(tv  + eta.v)  * (WT / 70)^beta_v_wt  * exp(beta_v_sx  * SX)
      
      d/dt(depot) = -ka * depot
      d/dt(centr) =  ka * depot - (cl / v) * centr
      
      cp = centr / v
      cp ~ prop(prop.err)
    })
  }
} else if (error_type == "combiné") {
  pk_cov <- function() {
    ini({
      tka <- log(1)
      tcl <- log(5)
      tv  <- log(50)
      
      beta_cl_wt <- 0.75
      beta_v_wt  <- 1.0
      beta_cl_sx <- 0
      beta_v_sx  <- 0
      
      eta.ka ~ 0.2
      eta.cl ~ 0.2
      eta.v  ~ 0.2
      
      prop.err <- 0.2
      add.err <- 0.5
    })
    
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl) * (WT / 70)^beta_cl_wt * exp(beta_cl_sx * SX)
      v  <- exp(tv  + eta.v)  * (WT / 70)^beta_v_wt  * exp(beta_v_sx  * SX)
      
      d/dt(depot) = -ka * depot
      d/dt(centr) =  ka * depot - (cl / v) * centr
      
      cp = centr / v
      cp ~ prop(prop.err) + add(add.err)
    })
  }
}

fit_cov <- nlmixr2(pk_cov, data, est = "saem",
                   control = saemControl(print = 0))

# Comparaison modèle sans vs avec covariables
comp_cov <- AIC(fit_base_final, fit_cov)
rownames(comp_cov) <- c("Sans covariables", "Avec covariables")
print(comp_cov)

cat("\nLes covariables améliorent-elles le modèle?", 
    ifelse(comp_cov$AIC[2] < comp_cov$AIC[1], "OUI", "NON"), "\n")

# Modèle final
fit_final <- fit_cov

################################################################################
# ETAPE 4 : DIAGNOSTICS GRAPHIQUES COMPLETS
################################################################################

cat("\n=== GENERATION DES GRAPHIQUES DIAGNOSTIQUES ===\n")

# Extraire les données
df <- as.data.frame(fit_final) %>%
  filter(!is.na(DV))

# Renommer si nécessaire
if ("dv" %in% colnames(df)) {
  df <- df %>%
    rename(DV = dv, PRED = pred, IPRED = ipred, RES = res, IWRES = iwres)
}

# 1. DV vs PRED (prédictions population)
p1 <- ggplot(df, aes(x = PRED, y = DV)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(title = "Observations vs Prédictions Populationnelles",
       x = "PRED (mg/L)", y = "DV (mg/L)") +
  theme_minimal()
p1
# 2. DV vs IPRED (prédictions individuelles)
p2 <- ggplot(df, aes(x = IPRED, y = DV)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(title = "Observations vs Prédictions Individuelles",
       x = "IPRED (mg/L)", y = "DV (mg/L)") +
  theme_minimal()
p2
# 3. IWRES vs PRED
p3 <- ggplot(df, aes(x = PRED, y = IWRES)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  geom_hline(yintercept = c(-2, 2), color = "blue", linetype = "dotted") +
  labs(title = "Résidus Pondérés vs PRED",
       x = "PRED (mg/L)", y = "IWRES") +
  theme_minimal()
p3
# 4. IWRES vs TIME
p4 <- ggplot(df, aes(x = TIME, y = IWRES)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  geom_hline(yintercept = c(-2, 2), color = "blue", linetype = "dotted") +
  labs(title = "Résidus Pondérés vs Temps",
       x = "Temps (h)", y = "IWRES") +
  theme_minimal()
p4
# 5. Histogramme des résidus
p5 <- ggplot(df, aes(x = IWRES)) +
  geom_histogram(bins = 15, fill = "steelblue", alpha = 0.7, color = "black") +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  labs(title = "Distribution des Résidus",
       x = "IWRES", y = "Fréquence") +
  theme_minimal()
p5
# 6. QQ-plot
p6 <- ggplot(df, aes(sample = IWRES)) +
  stat_qq() +
  stat_qq_line(color = "red") +
  labs(title = "QQ-Plot des Résidus",
       x = "Quantiles théoriques", y = "IWRES") +
  theme_minimal()
p6
# Afficher tous les graphiques
grid.arrange(p1, p2, p3, p4, p5, p6, ncol = 2)

# 7. Profils individuels avec prédictions
ggplot() +
  geom_line(data = df, aes(x = TIME, y = IPRED, group = ID, color = factor(ID)), 
            size = 1) +
  geom_point(data = df, aes(x = TIME, y = DV, color = factor(ID)), size = 2) +
  facet_wrap(~ ID, scales = "free_y") +
  labs(title = "Profils Concentration-Temps par Individu",
       x = "Temps (h)", y = "Concentration (mg/L)") +
  theme_minimal() +
  theme(legend.position = "none")

