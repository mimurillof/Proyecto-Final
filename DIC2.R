# Asegúrese de que la librería mvtnorm esté instalada para el muestreo normal multivariado
# install.packages("mvtnorm")
library(mvtnorm)

# ==============================================================================
# PASO 1: CARGA DE DATOS Y CONFIGURACIÓN DEL MODELO AR(1)
# ==============================================================================

# Leer datos del Índice de Búsqueda de Google
# ASUMIENDO que 'GoogleSearchIndex.txt' está en el directorio de trabajo
covid.dat <- read.delim("GoogleSearchIndex.txt")
covid.dat$covid <- as.numeric(covid.dat$covid)

# Datos de entrenamiento T=57
y.sample <- covid.dat$covid[1:57]

p <- 1 # Orden del modelo AR(1)
n.all <- length(y.sample) # T = 57
n <- n.all - p # Tamaño de muestra efectivo n = 56

# Definición de Y (vector de respuesta, y_2 a y_57)
Y <- matrix(y.sample[(p + 1):n.all], ncol = 1) # n x 1

# Definición de Fmtx (matriz de diseño, y_1 a y_56)
# Fmtx es p x n (1 x 56)
Fmtx <- matrix(y.sample[1:n], nrow = p) 

# ==============================================================================
# PASO 2: DEFINICIÓN DE PRIORS Y CÁLCULO DE PARÁMETROS POSTERIORES
# Los parámetros Phi y Nu siguen una distribución posterior conjugada [4, 5]
# ==============================================================================

# Hiperparámetros a priori [6]
m0 <- matrix(0, ncol = 1) # m_0 = 0 (1x1)
C0 <- matrix(10, ncol = 1) # C_0 = 10 (1x1)
n0 <- 0.02 # n_0 = 0.02
d0 <- 0.02 # d_0 = 0.02

# Cálculo de parámetros posteriores (m, C, n*, d*) [7]
# En la notación de regresión y = F^T * phi + epsilon, Fmtx es F (p x n)
e <- Y - t(Fmtx) %*% m0
Q <- t(Fmtx) %*% C0 %*% Fmtx + diag(n)
Q.inv <- chol2inv(chol(Q)) 
A <- C0 %*% Fmtx %*% Q.inv
m <- m0 + A %*% e # Media posterior de Phi (m)
C <- C0 - A %*% Q %*% t(A) # Matriz de covarianza posterior de Phi (C)
n.star <- n + n0 # Grados de libertad posteriores de Nu (n*)
d.star <- t(Y - t(Fmtx) %*% m0) %*% Q.inv %*% (Y - t(Fmtx) %*% m0) + d0 # Parámetro d*

# ==============================================================================
# PASO 3: MUESTREO POSTERIOR (5000 MUESTRAS)
# ==============================================================================

n.sample <- 5000
set.seed(42) # Para reproducibilidad

nu.sample <- rep(0, n.sample) # Muestras de la varianza Nu (nu)
phi.sample <- matrix(0, nrow = n.sample, ncol = p) # Muestras de los coeficientes Phi (phi)

for (i in 1:n.sample) {
  # 1. Muestrear Nu | y (Gamma Inversa, IG)
  # IG(alpha, beta) es 1/G(alpha, beta). rgamma usa shape (alpha) y rate (beta/scale inversa) [8, 9]
  nu.new <- 1 / rgamma(1, shape = n.star / 2, rate = d.star / 2)
  nu.sample[i] <- nu.new
  
  # 2. Muestrear Phi | Nu, y (Normal Multivariada) [5]
  phi.new <- rmvnorm(1, mean = m, sigma = nu.new * C) 
  phi.sample[i, ] <- phi.new
}

# ==============================================================================
# PASO 4: CÁLCULO DEL CRITERIO DE INFORMACIÓN DE DESVIACIÓN (DIC)
# ==============================================================================

# Definición de la función de log-verosimilitud condicional (Log Likelihood)
# L(phi, nu | y) = Sum_{t=p+1}^{T} log(N(y_t | f_t^T*phi, nu)) [10, 11]
cal_log_likelihood <- function(phi, nu) {
  # Media de Y: F^T * phi (n x 1)
  mu.y <- t(Fmtx) %*% phi
  
  # Calculamos la log-densidad normal para cada una de las n observaciones
  log.lik <- sapply(1:n, function(k) {
    # Y[k, 1] es y_t; mu.y[k, 1] es la media f_t^T*phi; sqrt(nu) es la desviación estándar
    dnorm(Y[k, 1], mu.y[k, 1], sqrt(nu), log = TRUE)
  })
  
  return(sum(log.lik))
}

# 4.1. Calcular log(p(y | theta_hat_bayes)) [10, 12]
phi.bayes.mean <- colMeans(phi.sample) # Media posterior de Phi
nu.bayes.mean <- mean(nu.sample) # Media posterior de Nu

log.lik.bayes <- cal_log_likelihood(phi.bayes.mean, nu.bayes.mean) 

# 4.2. Calcular la Esperanza Posterior de la Log-Verosimilitud E_post[log(p(y | theta))] [12, 13]
post.log.lik <- sapply(1:n.sample, function(k) {
  cal_log_likelihood(phi.sample[k, ], nu.sample[k])
})
E.post.log.lik <- mean(post.log.lik)

# 4.3. Calcular el número efectivo de parámetros (p_DIC) [13, 14]
p_DIC <- 2 * (log.lik.bayes - E.post.log.lik)

# 4.4. Calcular el DIC final [14-16]
# DIC = -2 * log(p(y | theta_hat_bayes)) + 2 * p_DIC
DIC <- -2 * log.lik.bayes + 2 * p_DIC

# ==============================================================================
# PASO 5: RESULTADOS
# ==============================================================================

print("----------------------------------------------------------------------")
print("ANÁLISIS BAYESIANO AR(1) DEL ÍNDICE DE BÚSQUEDA DE GOOGLE (T=57, n=56, S=5000)")
print(paste("Hiperparámetros a priori: m0=0, C0=10, n0=0.02, d0=0.02"))
print("----------------------------------------------------------------------")
cat("Log-Verosimilitud en la media posterior (Log L_Bayes):", round(log.lik.bayes, 4), "\n")
cat("Esperanza Posterior de la Log-Verosimilitud (E[Log L]):", round(E.post.log.lik, 4), "\n")
cat("Número efectivo de parámetros (p_DIC):", round(p_DIC, 4), "\n")
cat("\n")
cat("El valor DIC obtenido es:", round(DIC, 4), "\n")
print("----------------------------------------------------------------------")