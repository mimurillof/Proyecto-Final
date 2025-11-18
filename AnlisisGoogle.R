# 0. Cargar Librerías
library(mvtnorm)

# 1. Carga de datos y preparación
# Asegúrese de que el archivo 'GoogleSearchIndex.txt' esté en su directorio de trabajo
covid.dat <- read.delim("GoogleSearchIndex.txt")

# ---- LÍNEA CORREGIDA ----
# Los datos de entrenamiento son los primeros 57 puntos.
# Se eliminó el `[2]` extra al final.
y.dat <- covid.dat$covid[1:57]

p <- 2         ## Orden del proceso AR
n.all <- length(y.dat) ## T, número total de datos (57)
n <- n.all - p ## Número de observaciones modeladas (57 - 2 = 55)

# Vector de respuesta Y (y_3 a y_57)
Y <- matrix(y.dat[(p + 1):n.all], ncol = 1)

# Matriz de diseño Fmtx (p x n). Filas son los rezagos y_t-1, y_t-2.
# Nota: La matriz F de la formulación matricial (n x p) es t(Fmtx)
Fmtx <- matrix(c(y.dat[p:(n.all - 1)], y.dat[1:(n.all - 2)]), nrow = p, byrow = TRUE)

# 2. Definición de Priors (Hiperparámetros)
# Priors solicitados: m0=(0, 0)^T, C0=10*I2, n0=0.02, d0=0.02
m0 <- matrix(rep(0, p), ncol = 1) # Vector de medias a priori
C0 <- 10 * diag(p)                # Matriz de covarianza a priori
n0 <- 0.02
d0 <- 0.02

# 3. Cálculo de los Parámetros Posteriores (m, C, n*, d*)
# e = y - F^T * m0
e <- Y - t(Fmtx) %*% m0

# Q = F^T * C0 * F + I_n
Q <- t(Fmtx) %*% C0 %*% Fmtx + diag(n)

# Q.inv = Inversa de Q
Q.inv <- chol2inv(chol(Q))

# A = C0 * F * Q^{-1}
A <- C0 %*% Fmtx %*% Q.inv

# m = m0 + A * e
m <- m0 + A %*% e

# C = C0 - A * Q * A^T
C <- C0 - A %*% Q %*% t(A)

# n* = n + n0
n.star <- n + n0

# d* = (y - F^T * m0)^T * Q^{-1} * (y - F^T * m0) + d0
d.star <- t(Y - t(Fmtx) %*% m0) %*% Q.inv %*% (Y - t(Fmtx) %*% m0) + d0

# 4. Simulación de 5000 Muestras Posteriores
n.sample <- 5000

nu.sample <- rep(0, n.sample)
phi.sample <- matrix(0, nrow = n.sample, ncol = p)

# --- MEJORA METODOLÓGICA ---
# Se establece la semilla una sola vez fuera del bucle para reproducibilidad.
set.seed(123)

for (i in 1:n.sample) {
  # Muestrear nu de IG(n*/2, d*/2). IG(a, b) = 1/G(a, b).
  nu.new <- 1 / rgamma(1, shape = n.star / 2, rate = d.star / 2)
  nu.sample[i] <- nu.new
  
  # Muestrear phi de N(m, nu*C) condicional
  phi.new <- rmvnorm(1, mean = m, sigma = nu.new * C)
  phi.sample[i, ] <- phi.new
}

# 5. Inferencia Posterior (Estimación de la Media Posterior)
phi1_mean <- mean(phi.sample[, 1])
phi2_mean <- mean(phi.sample[, 2])
nu_mean <- mean(nu.sample)

# Mostrar resultados
cat("--- Resultados de la Inferencia Posterior (Datos Google Covid) ---\n")
cat(paste("Número de muestras:", n.sample, "\n"))
cat("Estimación posterior de la media de phi_1 (coeficiente AR 1):", round(phi1_mean, 4), "\n")
cat("Estimación posterior de la media de phi_2 (coeficiente AR 2):", round(phi2_mean, 4), "\n")
cat("Estimación posterior de la media de nu (parámetro de varianza del ruido):", round(nu_mean, 4), "\n")