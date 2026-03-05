# ============================================================
# CÓDIGO PARA TRES ECUACIONES
# ============================================================

library(dplyr)
library(tidyr)
library(Matrix)
library(nlme)

# ============================================================
# -------------------- CON PROMEDIO ---------------------------
# ============================================================

# --- DATOS ---
datos1 <- AnchoEstandDef   # formato ancho
datos  <- LargoEstandDef  # formato largo

# --- IDENTIFICACIÓN DE ECUACIÓN ---
datos <- datos %>%
  mutate(
    ecuacion = case_when(
      vname == "FR"  ~ 1,
      vname == "BIS" ~ 2,
      vname == "PAS" ~ 3
    )
  ) %>%
  arrange(ecuacion, id, Tiempo)

datos1 <- datos1 %>%
  mutate(
    id = factor(id),
    tiempo = case_when(
      Tiempo == 0  ~ 1,
      Tiempo == 5  ~ 2,
      Tiempo == 10 ~ 3,
      Tiempo == 15 ~ 4,
      Tiempo == 30 ~ 5,
      Tiempo == 45 ~ 6,
      Tiempo == 60 ~ 7
    )
  )

# --- NÚMERO DE SUJETOS Y TIEMPOS ---
N  <- length(unique(datos$id))
T_ <- length(unique(datos$Tiempo))

# --- AJUSTE DEL MODELO ---

# Paso 1: Ajuste por separado
modelo_y1 <- gls(
  FR ~ Edad + Tiempo + Tiempo2FR,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

modelo_y2 <- gls(
  BIS ~ Tiempo + Tiempo2BIS,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

modelo_y3 <- gls(
  PAS ~ Tiempo + ASA + Tiempo2PAS,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

datos1$resid_y1 <- residuals(modelo_y1)
datos1$resid_y2 <- residuals(modelo_y2)
datos1$resid_y3 <- residuals(modelo_y3)

# Paso 2: Estimar Sigma_hat
Sigma_data_prom <- datos1 %>%
  group_by(id) %>%
  summarise(
    mean_resid_y1 = mean(resid_y1),
    mean_resid_y2 = mean(resid_y2),
    mean_resid_y3 = mean(resid_y3)
  )

Sigma_data_prom <- Sigma_data_prom[, -1]
Sigma_hat_prom <- as.matrix(Sigma_data_prom)

Sigma_hat <- (t(Sigma_hat_prom) %*% Sigma_hat_prom) / N

Sigma_hat_cor <- cor(Sigma_data_prom)

# Paso 3: Estimar Gamma_hat
make_resid_matrix <- function(colname) {
  
  mat <- datos1 %>%
    dplyr::select(id, Tiempo, !!sym(colname)) %>%
    distinct() %>%
    pivot_wider(
      names_from  = Tiempo,
      values_from = !!sym(colname),
      values_fn   = mean
    ) %>%
    dplyr::select(-id)
  
  mat <- as.data.frame(lapply(mat, as.numeric))
  as.matrix(mat)
}

T1 <-  make_resid_matrix("resid_y1")
T2 <-  make_resid_matrix("resid_y2")
T3 <-  make_resid_matrix("resid_y3")

Gamma_hat1 <- (t(T1) %*% T1) / N
Gamma_hat2 <- (t(T2) %*% T2) / N
Gamma_hat3 <- (t(T3) %*% T3) / N


Gamma_hat <- (
  Gamma_hat1 +
    Gamma_hat2 +
    Gamma_hat3
) / 3

Gamma_hat_cor <- (
  cor(make_resid_matrix("resid_y1")) +
    cor(make_resid_matrix("resid_y2")) +
    cor(make_resid_matrix("resid_y3"))
) / 3

# Paso 4: Construir matriz de covarianza total
Omega_hat <- kronecker(Sigma_hat, kronecker(diag(N), Gamma_hat))
Omega_inv <- solve(Omega_hat)

Omega_hat_cor <- kronecker(
  Sigma_hat_cor,
  kronecker(diag(N), Gamma_hat_cor)
)

# Paso 5: Construir X y y
X_blocks <- list()

for (eq in 1:3) {
  
  datos_eq <- datos %>%
    filter(ecuacion == eq) %>%
    mutate(intercepto = 1)
  
  if (eq == 1) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, Edad, Tiempo, Tiempo2) %>%
      as.matrix()
  } else if (eq == 2) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, Tiempo, Tiempo2) %>%
      as.matrix()
  } else if (eq == 3) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, ASA, Tiempo, Tiempo2) %>%
      as.matrix()
  }
  
  X_blocks[[eq]] <- X_eq
}

X <- bdiag(X_blocks)

y <- c(
  datos %>% filter(ecuacion == 1) %>% pull(val),
  datos %>% filter(ecuacion == 2) %>% pull(val),
  datos %>% filter(ecuacion == 3) %>% pull(val)
)

# Paso 6: Estimación GLS
beta_gls <- solve(t(X) %*% Omega_inv %*% X) %*%
  t(X) %*% Omega_inv %*% y


# ============================================================
# ===================== RESULTADOS FINALES ===================
# ============================================================

cat("\n============================================================\n")
cat("        RESULTADOS FINALES DEL MODELO GLS CON PROMEDIO       \n")
cat("============================================================\n\n")

cat("Estimaciones finales de los coeficientes beta (GLS)\n\n")

# ------------------------------------------------------------
# 1. Estimaciones de beta por ecuación
# ------------------------------------------------------------

beta1 <- beta_gls[1:4]
beta2 <- beta_gls[5:7]
beta3 <- beta_gls[8:11]

beta_gls_matrix <- rbind(
  c(beta1[1], beta1[2], beta1[3], beta1[4]),
  c(beta2[1], NA,       beta2[2], beta2[3]),
  c(beta3[1], beta3[2], beta3[3], beta3[4])
)

colnames(beta_gls_matrix) <- c(
  "Intercepto",
  "Edad/ASA",
  "Tiempo1",
  "Tiempo2"
)

rownames(beta_gls_matrix) <- c(
  "Ecuacion1_FR",
  "Ecuacion2_BIS",
  "Ecuacion3_PAS"
)

print(beta_gls_matrix)

# ------------------------------------------------------------
# 2. Residuos GLS y errores cuadráticos
# ------------------------------------------------------------

X1 <- X_blocks[[1]]
X2 <- X_blocks[[2]]
X3 <- X_blocks[[3]]

y1 <- datos %>% filter(ecuacion == 1) %>% pull(val)
y2 <- datos %>% filter(ecuacion == 2) %>% pull(val)
y3 <- datos %>% filter(ecuacion == 3) %>% pull(val)

res_gls_1 <- y1 - as.numeric(X1 %*% beta1)
res_gls_2 <- y2 - as.numeric(X2 %*% beta2)
res_gls_3 <- y3 - as.numeric(X3 %*% beta3)

SSE1_gls <- sum(res_gls_1^2)
SSE2_gls <- sum(res_gls_2^2)
SSE3_gls <- sum(res_gls_3^2)

SCE1 <- SSE1_gls / (399 - 4)
SCE2 <- SSE2_gls / (399 - 3)
SCE3 <- SSE3_gls / (399 - 4)

# ------------------------------------------------------------
# 3. Matrices de varianza y correlación estimadas
# ------------------------------------------------------------

cat("\n📊 Matriz de varianzas y covarianzas del tiempo (Gamma_hat):\n")
print(Gamma_hat)

cat("\n📊 Matriz de varianzas y covarianzas entre variables (Sigma_hat):\n")
print(Sigma_hat)

cat("\n📊 Matriz de correlaciones del tiempo (Gamma_hat_cor):\n")
print(Gamma_hat_cor)

cat("\n📊 Matriz de correlaciones entre variables (Sigma_hat_cor):\n")
print(Sigma_hat_cor)

# ------------------------------------------------------------
# 4. Varianza de los estimadores GLS
# ------------------------------------------------------------

var_beta_gls <- solve(t(X) %*% Omega_inv %*% X)

cat("\n📐 Matriz de varianzas y covarianzas de los estimadores beta:\n")
print(var_beta_gls)

# ------------------------------------------------------------
# 5. Test de significancia de los coeficientes
# ------------------------------------------------------------

se_beta     <- sqrt(diag(var_beta_gls))
beta_vector <- as.numeric(beta_gls)

t_values <- beta_vector / se_beta
p_values <- 2 * (1 - pnorm(abs(t_values)))

resultados_beta <- data.frame(
  Estimado         = beta_vector,
  `Error estándar` = se_beta,
  `t`              = t_values,
  `p-valor`        = p_values
)

rownames(resultados_beta) <- c(
  "Intercepto_FR", "Edad_FR", "Tiempo_FR", "Tiempo2_FR",
  "Intercepto_BIS", "Tiempo_BIS", "Tiempo2_BIS",
  "Intercepto_PAS", "ASA_PAS", "Tiempo_PAS", "Tiempo2_PAS"
)

cat("\n📊 Test de significancia para cada coeficiente beta:\n")
print(round(resultados_beta, 5))


# ============================================================
# -------------------- SIN PROMEDIO ---------------------------
# ============================================================

# --- DATOS ---
datos1 <- AnchoEstandDef   # formato ancho
datos  <- LargoEstandDef  # formato largo


# --- IDENTIFICACIÓN DE ECUACIÓN ---
datos <- datos %>%
  mutate(
    ecuacion = case_when(
      vname == "FR"  ~ 1,
      vname == "BIS" ~ 2,
      vname == "PAS" ~ 3
    )
  ) %>%
  arrange(ecuacion, id, Tiempo)

datos1 <- datos1 %>%
  mutate(
    id = factor(id),
    tiempo = case_when(
      Tiempo == 0  ~ 1,
      Tiempo == 5  ~ 2,
      Tiempo == 10 ~ 3,
      Tiempo == 15 ~ 4,
      Tiempo == 30 ~ 5,
      Tiempo == 45 ~ 6,
      Tiempo == 60 ~ 7
    )
  )


# --- NÚMERO DE SUJETOS Y TIEMPOS ---
N  <- length(unique(datos$id))
T_ <- length(unique(datos$Tiempo))


# --- AJUSTE DEL MODELO ---

# Paso 1: Ajuste OLS por separado
modelo_y1 <- gls(
  FR ~ Edad + Tiempo + Tiempo2FR,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

modelo_y2 <- gls(
  BIS ~ Tiempo + Tiempo2BIS,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

modelo_y3 <- gls(
  PAS ~ Tiempo + ASA + Tiempo2PAS,
  data        = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights     = varIdent(form = ~ 1 | tiempo),
  method      = "REML"
)

datos1$resid_y1 <- residuals(modelo_y1)
datos1$resid_y2 <- residuals(modelo_y2)
datos1$resid_y3 <- residuals(modelo_y3)


# Paso 2: Estimar Sigma_hat (sin promedio)
Sigma_data_prom <- datos1 %>%
  dplyr::select(resid_y1, resid_y2, resid_y3)

Sigma_hat_prom <- as.matrix(Sigma_data_prom)

Sigma_hat <- (t(Sigma_hat_prom) %*% Sigma_hat_prom) / (N*T_)

Sigma_hat_cor <- cor(Sigma_data_prom)


# Paso 3: Estimar Gamma_hat
make_resid_matrix <- function(colname) {
  
  mat <- datos1 %>%
    dplyr::select(id, Tiempo, !!sym(colname)) %>%
    distinct() %>%
    pivot_wider(
      names_from  = Tiempo,
      values_from = !!sym(colname),
      values_fn   = mean
    ) %>%
    dplyr::select(-id)
  
  mat <- as.data.frame(lapply(mat, as.numeric))
  as.matrix(mat)
}

T1 <-  make_resid_matrix("resid_y1")
T2 <-  make_resid_matrix("resid_y2")
T3 <-  make_resid_matrix("resid_y3")

TT<- rbind(T1,T2,T3)

Gamma_hat <- (t(TT) %*% TT) / (N*3)

Gamma_hat_cor <- cor(rbind(
  make_resid_matrix("resid_y1"),
  make_resid_matrix("resid_y2"),
  make_resid_matrix("resid_y3")
))


# Paso 4: Construir matriz de covarianza total
Omega_hat <- kronecker(Sigma_hat, kronecker(diag(N), Gamma_hat))
Omega_inv <- solve(Omega_hat)

Omega_hat_cor <- kronecker(
  Sigma_hat_cor,
  kronecker(diag(N), Gamma_hat_cor)
)


# Paso 5: Construir X y y
X_blocks <- list()

for (eq in 1:3) {
  
  datos_eq <- datos %>%
    filter(ecuacion == eq) %>%
    mutate(intercepto = 1)
  
  if (eq == 1) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, Edad, Tiempo, Tiempo2) %>%
      as.matrix()
  } else if (eq == 2) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, Tiempo, Tiempo2) %>%
      as.matrix()
  } else if (eq == 3) {
    X_eq <- datos_eq %>%
      dplyr::select(intercepto, ASA, Tiempo, Tiempo2) %>%
      as.matrix()
  }
  
  X_blocks[[eq]] <- X_eq
}

X <- bdiag(X_blocks)

y <- c(
  datos %>% filter(ecuacion == 1) %>% pull(val),
  datos %>% filter(ecuacion == 2) %>% pull(val),
  datos %>% filter(ecuacion == 3) %>% pull(val)
)


# Paso 6: Estimación GLS
beta_gls <- solve(t(X) %*% Omega_inv %*% X) %*%
  t(X) %*% Omega_inv %*% y


# ============================================================
# ===================== RESULTADOS FINALES ===================
# ============================================================


cat("\n============================================================\n")
cat("      RESULTADOS FINALES DEL MODELO GLS SIN PROMEDIO         \n")
cat("============================================================\n\n")

cat("📌 Estimaciones finales de los coeficientes beta (GLS)\n\n")

# ------------------------------------------------------------
# 1. Estimaciones de beta por ecuación
# ------------------------------------------------------------

beta1 <- beta_gls[1:4]
beta2 <- beta_gls[5:7]
beta3 <- beta_gls[8:11]

beta_gls_matrix <- rbind(
  c(beta1[1], beta1[2], beta1[3], beta1[4]),
  c(beta2[1], NA,       beta2[2], beta2[3]),
  c(beta3[1], beta3[2], beta3[3], beta3[4])
)

colnames(beta_gls_matrix) <- c(
  "Intercepto",
  "Edad/ASA",
  "Tiempo1",
  "Tiempo2"
)

rownames(beta_gls_matrix) <- c(
  "Ecuacion1_FR",
  "Ecuacion2_BIS",
  "Ecuacion3_PAS"
)

print(beta_gls_matrix)

# ------------------------------------------------------------
# 2. Residuos GLS y errores cuadráticos
# ------------------------------------------------------------

X1 <- X_blocks[[1]]
X2 <- X_blocks[[2]]
X3 <- X_blocks[[3]]

y1 <- datos %>% filter(ecuacion == 1) %>% pull(val)
y2 <- datos %>% filter(ecuacion == 2) %>% pull(val)
y3 <- datos %>% filter(ecuacion == 3) %>% pull(val)

res_gls_1 <- y1 - as.numeric(X1 %*% beta1)
res_gls_2 <- y2 - as.numeric(X2 %*% beta2)
res_gls_3 <- y3 - as.numeric(X3 %*% beta3)

SSE1_gls <- sum(res_gls_1^2)
SSE2_gls <- sum(res_gls_2^2)
SSE3_gls <- sum(res_gls_3^2)

SCE1 <- SSE1_gls / (399 - 4)
SCE2 <- SSE2_gls / (399 - 3)
SCE3 <- SSE3_gls / (399 - 4)

# ------------------------------------------------------------
# 3. Matrices de varianza y correlación estimadas
# ------------------------------------------------------------

cat("\n📊 Matriz de varianzas y covarianzas del tiempo (Gamma_hat):\n")
print(Gamma_hat)

cat("\n📊 Matriz de varianzas y covarianzas entre variables (Sigma_hat):\n")
print(Sigma_hat)

cat("\n📊 Matriz de correlaciones del tiempo (Gamma_hat_cor):\n")
print(Gamma_hat_cor)

cat("\n📊 Matriz de correlaciones entre variables (Sigma_hat_cor):\n")
print(Sigma_hat_cor)

# ------------------------------------------------------------
# 4. Varianza de los estimadores GLS
# ------------------------------------------------------------

var_beta_gls <- solve(t(X) %*% Omega_inv %*% X)

cat("\n📐 Matriz de varianzas y covarianzas de los estimadores beta:\n")
print(var_beta_gls)

# ------------------------------------------------------------
# 5. Test de significancia de los coeficientes
# ------------------------------------------------------------

se_beta     <- sqrt(diag(var_beta_gls))
beta_vector <- as.numeric(beta_gls)

t_values <- beta_vector / se_beta
p_values <- 2 * (1 - pnorm(abs(t_values)))

resultados_beta <- data.frame(
  Estimado         = beta_vector,
  `Error estándar` = se_beta,
  `t`              = t_values,
  `p-valor`        = p_values
)

rownames(resultados_beta) <- c(
  "Intercepto_FR", "Edad_FR", "Tiempo_FR", "Tiempo2_FR",
  "Intercepto_BIS", "Tiempo_BIS", "Tiempo2_BIS",
  "Intercepto_PAS", "ASA_PAS", "Tiempo_PAS", "Tiempo2_PAS"
)

cat("\n📊 Test de significancia para cada coeficiente beta:\n")
print(round(resultados_beta, 5))

# ============================================================
# ---------------- MODELO GLS POR SEPARADO -------------------
# ============================================================

# ------------------------------------------------------------
# Preparación de los datos
# ------------------------------------------------------------

datos1 <- AnchoEstandDef
datos  <- LargoEstandDef

datos1 = mutate(
  datos1,
  id = factor(id)
)

datos1 = mutate(
  datos1,
  tiempo = case_when(
    Tiempo == 0  ~ 1,
    Tiempo == 5  ~ 2,
    Tiempo == 10 ~ 3,
    Tiempo == 15 ~ 4,
    Tiempo == 30 ~ 5,
    Tiempo == 45 ~ 6,
    Tiempo == 60 ~ 7
  )
)

# ============================================================
# Modelo GLS por separado – FR
# ============================================================

Modelo_1 = gls(
  FR ~ Edad + Tiempo + Tiempo2FR,
  data = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights = varIdent(form = ~ 1 | tiempo),
  method = 'REML'
)

summary(Modelo_1)

# ------------------------------------------------------------
# Residuos y errores – Modelo FR
# ------------------------------------------------------------

residuales <- residuals(Modelo_1)

SSE1 <- sum(residuales^2)
SCE1 <- SSE1 / 395

# ============================================================
# Modelo GLS por separado – BIS
# ============================================================

Modelo_2 = gls(
  BIS ~ Tiempo + Tiempo2BIS,
  data = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights = varIdent(form = ~ 1 | tiempo),
  method = 'REML'
)

summary(Modelo_2)

# ------------------------------------------------------------
# Residuos y errores – Modelo BIS
# ------------------------------------------------------------

residuales2 <- residuals(Modelo_2)

SSE2 <- sum(residuales2^2)
SCE2 <- SSE2 / 396

# ============================================================
# Modelo GLS por separado – PAS
# ============================================================

Modelo_3 = gls(
  PAS ~ Tiempo + ASA + Tiempo2PAS,
  data = datos1,
  correlation = corSymm(form = ~ tiempo | id),
  weights = varIdent(form = ~ 1 | tiempo),
  method = 'REML'
)

summary(Modelo_3)

# ------------------------------------------------------------
# Residuos y errores – Modelo PAS
# ------------------------------------------------------------

residuales3 <- residuals(Modelo_3)

SSE3 <- sum(residuales3^2)
SCE3 <- SSE3 / 395
