# Paso 1: Librerías y Carga de Datos
# Asegúrese de tener instalados los paquetes MCMCpack y mvtnorm
library(MCMCpack) # Para rdirichlet [3]
library(mvtnorm)  # Para rmvnorm [3]

# 1.1 Leer y preparar los datos del índice de búsqueda de Google (GoogleSearchIndex.txt)
# NOTA: Se asume que el archivo 'GoogleSearchIndex.txt' está en el directorio de trabajo.
# Adaptar la ruta según sea necesario:
covid.dat <- read.delim("GoogleSearchIndex.txt") # Carga los datos [1]

# Extraemos los datos de entrenamiento (y_1 a y_57)
y.dat = covid.dat$covid[1:57] ## Datos de entrenamiento [1]
n.all = length(y.dat) # T = 57

# Paso 2: Configuración del Modelo y Priors
p = 1  ## Orden del proceso AR [Instrucción]
K = 2  ## Número de componentes de mezcla [Instrucción]

# 2.1 Definición de las matrices Y y Fmtx
# Y (Vector de respuesta): y_{p+1} a y_T. n = T - p = 57 - 1 = 56
Y = matrix(y.dat[(p + 1):n.all], ncol = 1) 
n = length(Y) # n = 56

# Fmtx (Matriz de diseño): p x n (1 x 56) [4]
# Fmtx[i, j] = y_{j+p-i}
Fmtx = matrix(0, nrow = p, ncol = n)

for (i in 1:p) {
  # Para AR(1), i=1. Fmtx[1, j] = y_{j} (rezago de la observación Y[j] = y_{j+1})
  Fmtx[i, ] = y.dat[(p + 1 - i):(n.all - i)]
}

# 2.2 Hiperparámetros a priori (Prioridades débilmente informativas) [Instrucción]
# Dado que p=1, m0 y C0 son escalares o matrices 1x1
m0 = matrix(rep(0, p), ncol = 1)      # m0 = 0 [Instrucción]
C0 = 10 * diag(p)                     # C0 = 10 * I_1 = 10 [Instrucción]
C0.inv = solve(C0)                    # Inversa de C0 (1/10)
n0 = 0.02                             # n0 = 0.02 [Instrucción]
d0 = 0.02                             # d0 = 0.02 [Instrucción]
a = rep(1, K)                         # a_1 = a_2 = 1 [Instrucción]

# Paso 3: Funciones del Muestreador de Gibbs (Adaptadas para p=1, K=2) [5]

# Función para muestrear omega (ponderaciones) [6]
sample_omega = function(L.cur) {
  n.vec = sapply(1:K, function(k) {
    sum(L.cur == k)
  })
  rdirichlet(1, a + n.vec)
}

# -------------------------------------------------------------------------
# FUNCIÓN CORREGIDA PARA ESTABILIDAD NUMÉRICA
# -------------------------------------------------------------------------
# Función para muestrear L_t (variable de configuración para una observación) [7]
sample_L_one = function(beta.cur, omega.cur, nu.cur, y.cur, Fmtx.cur) {
  prob_k = function(k) {
    # Seleccionar coeficientes beta_k para el componente k (p=1)
    beta.use = beta.cur[((k - 1) * p + 1):(k * p)]
    
    # Media de la predicción: f_t^T * beta_k
    mean.norm = sum(Fmtx.cur * beta.use)
    
    # Probabilidad de que y.cur pertenezca a k: omega_k * N(y_cur | mean, sqrt(nu))
    omega.cur[k] * dnorm(y.cur, mean = mean.norm, sd = sqrt(nu.cur))
  }
  
  prob.vec = sapply(1:K, prob_k)
  
  # --- CORRECCIÓN ---
  # Se añade una pequeña constante para evitar la división por cero si todas
  # las probabilidades son numéricamente cero (underflow).
  prob.vec.stable = prob.vec + 1e-10 
  
  L.sample = sample(1:K, 1, prob = prob.vec.stable / sum(prob.vec.stable))
  return(L.sample)
}


# Función para muestrear L (todo el vector de configuraciones) [7]
sample_L = function(y, x, beta.cur, omega.cur, nu.cur) {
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

# Función para muestrear nu (varianza del error) [8, 9]
# n* = n0 + n + pK. Aquí n* = 0.02 + 56 + (1*2) = 58.02
sample_nu = function(L.cur, beta.cur) {
  n.star = n0 + n + p * K # pK = 1*2 = 2 [8]
  
  # 1. Suma de errores cuadrados de la verosimilitud (Residuals)
  err.y = function(idx) {
    L.use = L.cur[idx]
    beta.use = beta.cur[((L.use - 1) * p + 1):(L.use * p)]
    err = Y[idx, ] - sum(Fmtx[, idx] * beta.use)
    return(err ^ 2)
  }
  sum.err.y = sum(sapply(1:n, err.y))
  
  # 2. Suma de errores cuadrados del prior de Beta (sum_k (beta_k - m0)^T * C0^{-1} * (beta_k - m0))
  err.beta = function(k.cur) {
    beta.use = beta.cur[((k.cur - 1) * p + 1):(k.cur * p)]
    beta.use.minus.m0 = matrix(beta.use, ncol = 1) - m0
    # C0.inv es 1/10 * I_1
    t(beta.use.minus.m0) %*% C0.inv %*% beta.use.minus.m0 
  }
  sum.err.beta = sum(sapply(1:K, err.beta))
  
  # d* = d0 + sum.err.y + sum.err.beta [10]
  d.star = d0 + sum.err.y + sum.err.beta
  
  # Muestrear de IG(n*/2, d*/2) [11]
  return(1 / rgamma(1, shape = n.star / 2, rate = d.star / 2))
}

# Función para muestrear beta_k (coeficientes AR para el componente k) [10]
sample_beta = function(k, L.cur, nu.cur) {
  idx.select = (L.cur == k)
  n.k = sum(idx.select)
  
  if (n.k == 0) {
    # Si no hay datos asignados, muestrear del prior
    m.k = m0
    C.k = C0
  } else {
    # Filtrar datos y matriz de diseño para el componente k
    y.tilde.k = matrix(Y[idx.select, ], ncol=1) # Asegurar que sea matriz si solo hay 1 fila
    Fmtx.tilde.k = matrix(Fmtx[, idx.select], nrow=p) # p=1
    
    # Calcular los parámetros posteriores (m_k, C_k) usando las fórmulas del modelo conjugado [10]
    e.k = y.tilde.k - t(Fmtx.tilde.k) %*% m0
    Q.k = t(Fmtx.tilde.k) %*% C0 %*% Fmtx.tilde.k + diag(n.k)
    Q.k.inv = chol2inv(chol(Q.k))
    A.k = C0 %*% Fmtx.tilde.k %*% Q.k.inv
    m.k = m0 + A.k %*% e.k
    C.k = C0 - A.k %*% Q.k %*% t(A.k)
  }
  
  # Muestrear beta_k de N(m_k, nu * C_k) [12]
  rmvnorm(1, m.k, nu.cur * C.k)
}

# Paso 4: Ejecución del Muestreador de Gibbs

## Configuración MCMC
nsim = 10000 # Número total de iteraciones [Instrucción]
burn_in = 5000 # Período de burn-in [Instrucción]
sample.select.idx = seq(burn_in + 1, nsim, by = 1) # Muestras posteriores útiles
n.post.sample = length(sample.select.idx) # 5000 muestras

## Almacenamiento de parámetros
beta.mtx = matrix(0, nrow = p * K, ncol = nsim) # 2x10000
L.mtx = matrix(0, nrow = n, ncol = nsim) # 56x10000
omega.mtx = matrix(0, nrow = K, ncol = nsim) # 2x10000
nu.vec = rep(0, nsim)

## Valores iniciales
beta.cur = rep(0, p * K) # (beta1_1, beta2_1)
L.cur = rep(1, n)
omega.cur = rep(1 / K, K)
nu.cur = 1

## Bucle del Muestreador de Gibbs
for (i in 1:nsim) {
  set.seed(i)
  
  # Muestrear omega
  omega.cur = sample_omega(L.cur)
  omega.mtx[, i] = omega.cur
  
  # Muestrear L
  L.cur = sample_L(Y, Fmtx, beta.cur, omega.cur, nu.cur)
  L.mtx[, i] = L.cur
  
  # Muestrear nu
  nu.cur = sample_nu(L.cur, beta.cur)
  nu.vec[i] = nu.cur
  
  # Muestrear beta (beta_k, k=1, 2)
  beta.cur = as.vector(sapply(1:K, function(k) {
    sample_beta(k, L.cur, nu.cur)
  }))
  beta.mtx[, i] = beta.cur
  
  # Mostrar progreso
  if (i %% 2000 == 0) {
    print(paste("Número de iteraciones completadas:", i))
  }
}

# Paso 5: Cálculo de la Media Posterior para la Última Observación (y_{57})

# y_57 corresponde al índice n=56 en el vector Y
idx_y57 = 56 

# Generación de la distribución predictiva posterior in-sample [13, 14]
post.pred.y.mix = function(idx) {
  k.vec.use = L.mtx[, idx]    # Configuraciones L para la muestra idx
  beta.use = beta.mtx[, idx]  # Coeficientes beta para la muestra idx
  nu.use = nu.vec[idx]        # Varianza para la muestra idx
  
  # Función para obtener la media de la predicción in-sample (mu.y = Fmtx^T * beta_L) [14]
  get.mean = function(s) {
    k.use = k.vec.use[s] # Componente asignado a la observación Y[s]
    
    # Coeficientes beta_k seleccionados (p=1)
    beta.k.use = beta.use[((k.use - 1) * p + 1):(k.use * p)] 
    
    # Media: f_s^T * beta_k
    sum(Fmtx[, s] * beta.k.use)
  }
  
  mu.y = sapply(1:n, get.mean) # Vector de medias para Y
  
  # Muestrear los nuevos valores de y de la distribución normal (Predicción in-sample)
  sapply(1:length(mu.y), function(k) {
    rnorm(1, mu.y[k], sqrt(nu.use))
  })
}

# Generar 5000 muestras de predicción in-sample (después del burn-in)
y.post.pred.sample = sapply(sample.select.idx, post.pred.y.mix)

# La función summary.vec95 calcula la media posterior (segundo elemento) [13, 15]
summary.vec95 = function(vec) {
  c(
    unname(quantile(vec, 0.025)),
    mean(vec),
    unname(quantile(vec, 0.975))
  )
}

# Aplicar la función de resumen a cada fila (observación de Y)
summary.y = apply(y.post.pred.sample, MARGIN = 1, summary.vec95)

# Media posterior para la última observación y_57 (fila 2, columna idx_y57)
posterior_mean_y57 = summary.y[2, idx_y57]

# Resultado Final
cat("\n--- Resultado de la Media Posterior ---\n")
cat(
  paste(
    "Media Posterior para la última observación (y_57, índice 56 en Y):",
    posterior_mean_y57,
    "\n"
  )
)