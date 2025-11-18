# Asegúrese de que la librería mvtnorm esté instalada para el muestreo normal multivariado
# install.packages("mvtnorm")
library(mvtnorm)

# ==============================================================================
# PASO 1: CARGA DE DATOS Y CONFIGURACIÓN DEL MODELO AR(3)
# ==============================================================================

# Leer datos de terremotos
# ASUMIENDO que 'earthquakes.txt' está en el directorio de trabajo
earthquakes.dat <- read.delim("earthquakes.txt")
earthquakes.dat$Quakes <- as.numeric(earthquakes.dat$Quakes)

# Datos de entrenamiento T=100
y.sample <- earthquakes.dat$Quakes[1:100]

p <- 3 # Orden del modelo AR(3)
n.all <- length(y.sample) # T = 100
n <- n.all - p # Tamaño de muestra efectivo n = 97 [2]

# Definición de Y (vector de respuesta) y Fmtx (matriz de diseño)
# Y contiene y_{p+1} hasta y_T (y_4 a y_100)
Y <- matrix(y.sample[(p + 1):n.all], ncol = 1) 

# Fmtx es la matriz de diseño (p x n) donde cada columna es [y_{t-1}, y_{t-2}, y_{t-3}]^T
# La matriz Fmtx se define de tal manera que F^T * phi es la media (n x 1)
Fmtx <- matrix(0, nrow = p, ncol = n)

for (i in 1:p) {
  # El rezago i corresponde a y_{t-i}. Esto va desde y_{p+1-i} hasta y_{T-i}
  # Para i=1 (phi1), usamos y_3 a y_99
  start.y <- p + 1 - i
  end.y <- n.all - i
  Fmtx[i, ] <- y.sample[start.y:end.y]
}

# ==============================================================================
# PASO 2: DEFINICIÓN DE PRIORS Y CÁLCULO DE PARÁMETROS POSTERIORES
# ==============================================================================

# Hiperparámetros a priori
m0 <- matrix(rep(0, p), ncol = 1) # m_0 = (0, 0, 0)^T [Query]
C0 <- diag(p) * 10 # C_0 = 10*I_3 [Query]
n0 <- 0.02 # n_0 = 0.02 [Query]
d0 <- 0.02 # d_0 = 0.02 [Query]

# Cálculo de parámetros posteriores (m, C, n*, d*) [4, 5]
# Note: Fmtx en el código es F en la notación de las fuentes (p x n)
# Utilizamos t(Fmtx) como F^T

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

nu.sample <- rep(0, n.sample) # Muestras de la varianza Nu (nu)
phi.sample <- matrix(0, nrow = n.sample, ncol = p) # Muestras de los coeficientes Phi (phi)

for (i in 1:n.sample) {
  # 1. Muestrear Nu | y (Gamma Inversa) [5, 6]
  # IG(alpha, beta) es 1/G(alpha, beta). Gamma en R usa shape (alpha) y rate (beta/scale inversa)
  nu.new <- 1 / rgamma(1, shape = n.star / 2, rate = d.star / 2)
  nu.sample[i] <- nu.new
  
  # 2. Muestrear Phi | Nu, y (Normal Multivariada) [5, 6]
  phi.new <- rmvnorm(1, mean = m, sigma = nu.new * C) 
  phi.sample[i, ] <- phi.new
}

# ==============================================================================
# PASO 4: CÁLCULO DEL CRITERIO DE INFORMACIÓN DE DESVIACIÓN (DIC)
# ==============================================================================

# La log-verosimilitud condicional es la suma de log-densidades normales [7]
# L(phi, nu | y) = Prod_{t=p+1}^{T} N(y_t | f_t^T*phi, nu)
# log(L) = Sum_{t=p+1}^{T} log(N(y_t | f_t^T*phi, nu))
cal_log_likelihood <- function(phi, nu) {
  # phi debe ser un vector de p elementos
  # nu debe ser un escalar (varianza)
  
  # Media de Y: F^T * phi (n x 1)
  mu.y <- t(Fmtx) %*% phi
  
  # dnorm calcula la densidad normal. log=TRUE devuelve el logaritmo de la densidad.
  # Aplicamos dnorm a cada una de las n observaciones en Y
  log.lik <- sapply(1:n, function(k) {
    dnorm(Y[k, 1], mu.y[k, 1], sqrt(nu), log = TRUE)
  })
  
  # La log-verosimilitud es la suma de las log-densidades
  return(sum(log.lik))
}

# 4.1. Calcular log(p(y | theta_hat_bayes)) [7, 8]
phi.bayes.mean <- colMeans(phi.sample) # Media posterior de Phi
nu.bayes.mean <- mean(nu.sample) # Media posterior de Nu

log.lik.bayes <- cal_log_likelihood(phi.bayes.mean, nu.bayes.mean) # Log-Verosimilitud en la media posterior

# 4.2. Calcular la Esperanza Posterior de la Log-Verosimilitud E_post[log(p(y | theta))] [9, 10]
post.log.lik <- sapply(1:n.sample, function(k) {
  cal_log_likelihood(phi.sample[k, ], nu.sample[k])
})
E.post.log.lik <- mean(post.log.lik)

# 4.3. Calcular el número efectivo de parámetros (p_DIC) [11, 12]
p_DIC <- 2 * (log.lik.bayes - E.post.log.lik)

# 4.4. Calcular el DIC final [11, 12]
# DIC = -2 * log(p(y | theta_hat_bayes)) + 2 * p_DIC
DIC <- -2 * log.lik.bayes + 2 * p_DIC

# ==============================================================================
# PASO 5: RESULTADOS
# ==============================================================================

print("----------------------------------------------------------------------")
print("ANÁLISIS BAYESIANO AR(3) DE TERREMOTOS (T=100, n=97, S=5000)")
print(paste("Hiperparámetros a priori: m0=0, C0=10*I3, n0=0.02, d0=0.02"))
print("----------------------------------------------------------------------")
cat("Log-Verosimilitud en la media posterior:", round(log.lik.bayes, 4), "\n")
cat("Esperanza Posterior de la Log-Verosimilitud:", round(E.post.log.lik, 4), "\n")
cat("Número efectivo de parámetros (p_DIC):", round(p_DIC, 4), "\n")
cat("\n")
cat("El valor DIC obtenido es:", round(DIC, 4), "\n")
print("----------------------------------------------------------------------")