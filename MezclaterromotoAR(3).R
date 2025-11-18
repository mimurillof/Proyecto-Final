# Paso 1: Librerías y Carga de Datos
# Asegúrese de tener instalados los paquetes MCMCpack y mvtnorm
library(MCMCpack) # Para rdirichlet [2, 18]
library(mvtnorm)  # Para rmvnorm [2, 18]

# 1.1 Leer y preparar los datos de terremotos (earthquakes.txt) [3]
# NOTA: Se asume que el archivo 'earthquakes.txt' está en el directorio de trabajo.
# Adaptar la ruta según sea necesario:
# earthquakes.dat <- read.delim("~/ruta/a/earthquakes.txt") 
earthquakes.dat <- read.delim("earthquakes.txt") 

earthquakes.dat$Quakes = as.numeric(earthquakes.dat$Quakes)

y.dat = earthquakes.dat$Quakes[1:100] ## Datos de entrenamiento y_1 a y_100 [3]
n.all = length(y.dat) # T = 100

# Paso 2: Configuración del Modelo y Priors
p = 3  ## Orden del proceso AR [Instrucción]
K = 2  ## Número de componentes de mezcla [Instrucción]

# 2.1 Definición de las matrices Y y Fmtx
# Y (Vector de respuesta): y_{p+1} a y_T. n = T - p = 100 - 3 = 97
Y = matrix(y.dat[(p + 1):n.all], ncol = 1) 
n = length(Y) # n = 97

# Fmtx (Matriz de diseño): p x n (3 x 97) [2]
# Fmtx tiene p filas (rezagos) y n columnas (observaciones a modelar)
# Fmtx[:, j] = (y_{j+p-1}, y_{j+p-2}, ..., y_j)^T
# Para AR(3): Fmtx[19] = y_{t-1}, Fmtx[3] = y_{t-2}, Fmtx[20] = y_{t-3}
Fmtx = matrix(0, nrow = p, ncol = n)

for (i in 1:p) {
  # Los rezagos para la observación y_t son y_{t-i}
  Fmtx[i, ] = y.dat[(p + 1 - i):(n.all - i)]
}

# 2.2 Hiperparámetros a priori (Prioridades débilmente informativas) [Instrucción]
m0 = matrix(rep(0, p), ncol = 1)       # m0 = (0, 0, 0)^T [2]
C0 = 10 * diag(p)                     # C0 = 10 * I_3 [2]
C0.inv = solve(C0)                    # Inversa de C0 (necesaria para d_star)
n0 = 0.02                             # n0 = 0.02 [10]
d0 = 0.02                             # d0 = 0.02 [10]
a = rep(1, K)                         # a_1 = a_2 = 1 [2]

# Paso 3: Funciones del Muestreador de Gibbs (Adaptadas para p=3, K=2)

# Función para muestrear omega (ponderaciones) [2, 11]
sample_omega = function(L.cur) {
  # n.vec: Número de observaciones asignadas a cada componente k
  n.vec = sapply(1:K, function(k) {
    sum(L.cur == k)
  })
  rdirichlet(1, a + n.vec) # Muestreo de la distribución Dirichlet [2]
}

# Función para muestrear L_t (variable de configuración para una observación) [6, 11]
# Esta función debe recibir y, Fmtx, beta, omega, nu
sample_L_one = function(beta.cur, omega.cur, nu.cur, y.cur, Fmtx.cur) {
  # nu.cur es la varianza única para todos los componentes (modelo de localización)
  prob_k = function(k) {
    # Seleccionar coeficientes beta_k para el componente k [6]
    beta.use = beta.cur[((k - 1) * p + 1):(k * p)]
    
    # Media de la predicción: f_t^T * beta_k
    mean.norm = sum(Fmtx.cur * beta.use)
    
    # Probabilidad de que y.cur pertenezca a k: omega_k * N(y_cur | mean, sqrt(nu)) [6]
    omega.cur[k] * dnorm(y.cur, mean = mean.norm, sd = sqrt(nu.cur))
  }
  
  prob.vec = sapply(1:K, prob_k)
  # Normalizar y muestrear [6]
  L.sample = sample(1:K, 1, prob = prob.vec / sum(prob.vec))
  return(L.sample)
}

# Función para muestrear L (todo el vector de configuraciones) [6, 12]
sample_L = function(y, x, beta.cur, omega.cur, nu.cur) {
  # y[j, 1] es la observación, x[, j] es el vector de diseño f_j [6]
  L.new = sapply(1:n, function(j) {
    sample_L_one(
      beta.cur,
      omega.cur,
      nu.cur,
      y.cur = y[j, ],
      Fmtx.cur = x[, j]
    )
  })
  return(L.new)
}

# Función para muestrear nu (varianza del error) [7, 12, 13]
# Usamos la versión que incorpora los grados de libertad de los K betas (n + pK + n0) [12, 21]
sample_nu = function(L.cur, beta.cur) {
  # n* = n + pK + n0 [12, 21]
  n.star = n0 + n + p * K
  
  # 1. Suma de errores cuadrados de la verosimilitud [21]
  err.y = function(idx) {
    L.use = L.cur[idx]
    beta.use = beta.cur[((L.use - 1) * p + 1):(L.use * p)]
    err = Y[idx, ] - sum(Fmtx[, idx] * beta.use)
    return(err ^ 2)
  }
  sum.err.y = sum(sapply(1:n, err.y))
  
  # 2. Suma de errores cuadrados del prior de Beta (sum_k (beta_k - m0)^T * C0^{-1} * (beta_k - m0)) [21]
  err.beta = function(k.cur) {
    beta.use = beta.cur[((k.cur - 1) * p + 1):(k.cur * p)]
    beta.use.minus.m0 = matrix(beta.use, ncol = 1) - m0
    # C0.inv es 1/10 * I_3 [10]
    t(beta.use.minus.m0) %*% C0.inv %*% beta.use.minus.m0 
  }
  sum.err.beta = sum(sapply(1:K, err.beta))
  
  # d* = d0 + sum.err.y + sum.err.beta [13, 21]
  d.star = d0 + sum.err.y + sum.err.beta
  
  # Muestrear de IG(n*/2, d*/2) [7, 21]
  return(1 / rgamma(1, shape = n.star / 2, rate = d.star / 2))
}

# Función para muestrear beta_k (coeficientes AR para el componente k) [8, 13, 14]
sample_beta = function(k, L.cur, nu.cur) {
  idx.select = (L.cur == k)
  n.k = sum(idx.select) # número de observaciones asignadas al componente k
  
  if (n.k == 0) {
    # Si no hay datos asignados, muestrear del prior [8, 13]
    m.k = m0
    C.k = C0
  } else {
    # Filtrar datos y matriz de diseño para el componente k [13]
    y.tilde.k = Y[idx.select, ]
    Fmtx.tilde.k = Fmtx[, idx.select]
    
    # Calcular los parámetros posteriores (m_k, C_k) usando las fórmulas del modelo conjugado [14]
    e.k = y.tilde.k - t(Fmtx.tilde.k) %*% m0
    Q.k = t(Fmtx.tilde.k) %*% C0 %*% Fmtx.tilde.k + diag(n.k)
    Q.k.inv = chol2inv(chol(Q.k))
    A.k = C0 %*% Fmtx.tilde.k %*% Q.k.inv
    m.k = m0 + A.k %*% e.k
    C.k = C0 - A.k %*% Q.k %*% t(A.k)
  }
  
  # Muestrear beta_k de N(m_k, nu * C_k) [8, 14]
  rmvnorm(1, m.k, nu.cur * C.k)
}

# Paso 4: Ejecución del Muestreador de Gibbs

## Configuración MCMC
nsim = 10000 # Número total de iteraciones [Instrucción]
burn_in = 5000 # Período de burn-in [Instrucción]
sample.select.idx = seq(burn_in + 1, nsim, by = 1) # Muestras posteriores útiles [9, 17]
n.post.sample = length(sample.select.idx) # 5000 muestras

## Almacenamiento de parámetros [8]
beta.mtx = matrix(0, nrow = p * K, ncol = nsim)
L.mtx = matrix(0, nrow = n, ncol = nsim)
omega.mtx = matrix(0, nrow = K, ncol = nsim)
nu.vec = rep(0, nsim)

## Valores iniciales [8]
beta.cur = rep(0, p * K)
L.cur = rep(1, n)
omega.cur = rep(1 / K, K)
nu.cur = 1

## Bucle del Muestreador de Gibbs [9]
for (i in 1:nsim) {
  set.seed(i) # Permite reproducibilidad en cada paso [9]
  
  # Muestrear omega [9]
  omega.cur = sample_omega(L.cur)
  omega.mtx[, i] = omega.cur
  
  # Muestrear L [9]
  L.cur = sample_L(Y, Fmtx, beta.cur, omega.cur, nu.cur)
  L.mtx[, i] = L.cur
  
  # Muestrear nu [9]
  nu.cur = sample_nu(L.cur, beta.cur)
  nu.vec[i] = nu.cur
  
  # Muestrear beta [9]
  beta.cur = as.vector(sapply(1:K, function(k) {
    sample_beta(k, L.cur, nu.cur)
  }))
  beta.mtx[, i] = beta.cur
  
  # Mostrar progreso
  if (i %% 2000 == 0) {
    print(paste("Número de iteraciones completadas:", i))
  }
}

# Paso 5: Cálculo de la Media Posterior para la Última Observación (y_{100})

# y_100 corresponde al índice n=97 en el vector Y [3]
idx_y100 = 97 

# La predicción in-sample se basa en muestrear y_t de su condicional N(f_t^T * beta_{L_t}, nu) [4, 17]
post.pred.y.mix = function(idx) {
  k.vec.use = L.mtx[, idx]    # Configuraciones L para la muestra idx [17]
  beta.use = beta.mtx[, idx]  # Coeficientes beta para la muestra idx [17]
  nu.use = nu.vec[idx]        # Varianza para la muestra idx [17]
  
  # Función para obtener la media de la predicción in-sample [17]
  get.mean = function(s) {
    k.use = k.vec.use[s] # Componente asignado a la observación Y[s]
    
    # Coeficientes beta_k seleccionados [17]
    beta.k.use = beta.use[((k.use - 1) * p + 1):(k.use * p)] 
    
    # Media: f_s^T * beta_k [17]
    sum(Fmtx[, s] * beta.k.use)
  }
  
  mu.y = sapply(1:n, get.mean) # Vector de medias para Y
  
  # Muestrear los nuevos valores de y de la distribución normal [17]
  sapply(1:length(mu.y), function(k) {
    rnorm(1, mu.y[k], sqrt(nu.use))
  })
}

# Generar 5000 muestras de predicción in-sample (después del burn-in)
y.post.pred.sample = sapply(sample.select.idx, post.pred.y.mix)

# La función summary.vec95 de la fuente [17, 22]
summary.vec95 = function(vec) {
  # El segundo elemento es la media [22]
  c(
    unname(quantile(vec, 0.025)),
    mean(vec),
    unname(quantile(vec, 0.975))
  )
}

# Aplicar la función de resumen a cada fila (observación de Y)
summary.y = apply(y.post.pred.sample, MARGIN = 1, summary.vec95)

# Media posterior para la última observación y_100 (fila 2, columna idx_y100)
posterior_mean_y100 = summary.y[2, idx_y100]

# Resultado Final
cat("\n--- Resultado de la Predicción ---\n")
cat(
  paste(
    "Media Posterior para la última observación (y_100, i.e., Y[4]):",
    posterior_mean_y100,
    "\n"
  )
)