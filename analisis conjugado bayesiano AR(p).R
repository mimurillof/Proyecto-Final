# 1. Cargar librerías necesarias
# Usaremos 'mvtnorm' para la distribución normal multivariante (rmvnorm)
# y 'chol2inv' para operaciones matriciales más robustas que 'solve'.
# 'fields' o 'colorRamps' no son estrictamente necesarias aquí, pero se incluyen si se desea replicar las gráficas de densidad.
if (!require(mvtnorm)) install.packages("mvtnorm"); library(mvtnorm)
# library(fields) # Opcional
# library(colorRamps) # Opcional

# 2. Simulación de los datos AR(2)
# Parámetros del modelo AR(2)
phi1 = 0.1
phi2 = 0.8
v = 1 # Nu (varianza)

set.seed(1)
# n=200 es el número total de observaciones (T)
m1.sample = arima.sim(n=200, model=list(order=c(2,0,0), ar=c(phi1, phi2), sd=sqrt(v)))

## Plot de los datos simulados (tal como se proporciona en la consulta)
plot.ts(m1.sample, ylab=expression(italic(y)[italic(t)]), xlab=expression(italic(t)),
        main="Serie temporal AR(2) simulada")

# 3. Preparación de los datos para la regresión matricial
# El modelo AR(p) requiere p valores iniciales fijos [5]. Aquí p=2.
p = 2 
n.all = length(m1.sample) # T = 200
n = n.all - p # Número de observaciones modeladas (n = 198) [1, 6]

# Vector de observaciones a modelar (Y_3 a Y_200)
Y = matrix(m1.sample[(p+1):n.all], ncol=1) # y [2, 7]

# Matriz de Diseño F (valores pasados)
# Cada fila t de F es [Y_(t-1), Y_(t-2)] [6].
# El código utiliza Fmtx, que es la transpuesta de la matriz de diseño F estándar,
# tal como se utiliza en los ejemplos de las fuentes para facilitar el cálculo [7].
Fmtx = matrix(c(m1.sample[p:(n.all-1)], m1.sample[1:(n.all-p)]), nrow=p, byrow=TRUE) 

# Nota: t(Fmtx) en R corresponde a la matriz F en la notación y = F*phi + epsilon [1, 2].

# 4. Definición de los hiperparámetros a priori
# Priori especificada en la consulta: m_0=(0, 0)^T, C_0=10I_2, n_0=2, d_0=2
m0 = matrix(c(0, 0), ncol=1) # Vector de medias a priori para phi1 y phi2 [8]
C0 = 10 * diag(p)          # Matriz de covarianza a priori (10*I_2) [8]
n0 = 2                     # Parámetro de forma para la IG [8]
d0 = 2                     # Parámetro de escala inversa para la IG [8]

# 5. Cálculo de los hiperparámetros posteriores (m, C, n*, d*) [9]

# Términos intermedios (e, Q, A)
e = Y - t(Fmtx) %*% m0
Q = t(Fmtx) %*% C0 %*% Fmtx + diag(n)
Q.inv = chol2inv(chol(Q)) 
A = C0 %*% Fmtx %*% Q.inv

# Parámetros posteriores para la media de Phi
m = m0 + A %*% e # Media posterior de phi condicionada a nu [4, 9]
C = C0 - A %*% Q %*% t(A) # Matriz de covarianza posterior de phi condicionada a nu [4, 9]

# Parámetros posteriores para Nu (n*, d*)
n.star = n + n0 # Grados de libertad posteriores [9]
d.star = t(Y - t(Fmtx) %*% m0) %*% Q.inv %*% (Y - t(Fmtx) %*% m0) + d0 # Escala posterior [9]
d.star = as.numeric(d.star) # Convertir a escalar

# 6. Simulación de muestras posteriores (MCMC)
n.sample = 5000 # Número de muestras posteriores solicitadas

nu.sample = rep(0, n.sample)
phi.sample = matrix(0, nrow=n.sample, ncol=p)

# Loop para muestrear secuencialmente nu y luego phi [4]
for (i in 1:n.sample) {
  # Muestreo de nu (varianza) a partir de la distribución Gamma Inversa IG(n*/2, d*/2)
  # IG(alpha, beta) es equivalente a 1/Gamma(alpha, rate=beta) [10, 11].
  # La IG es la distribución marginal posterior de nu [4].
  nu.new = 1 / rgamma(1, shape=n.star/2, rate=d.star/2)
  nu.sample[i] = nu.new
  
  # Muestreo de phi condicionado a nu.new. N(m, nu.new * C) [4]
  # Usamos rmvnorm de la librería 'mvtnorm'
  phi.new = rmvnorm(1, mean=m, sigma=nu.new * C) 
  phi.sample[i,] = phi.new
}

# 7. Cálculo de las medias posteriores (Estimadores puntuales)
# Las medias posteriores son las estimaciones puntuales bayesianas [12].
phi1_hat = mean(phi.sample[,1])
phi2_hat = mean(phi.sample[,2])
# La media posterior de una IG(alpha, beta) es beta / (alpha - 1) para alpha > 1 [10].
# Como alpha = n*/2, la media es d*/(n*/2 - 1) = 2*d* / (n* - 2)
# Alternativamente, usamos la media de las muestras:
nu_hat = mean(nu.sample)

# 8. Mostrar los resultados
cat("--- Análisis Bayesiano Conjugado AR(2) ---\n")
cat(paste("Número de observaciones (n):", n, "\n"))
cat(paste("Número de muestras MCMC:", n.sample, "\n\n"))
cat("Medias Posteriores de los Parámetros (Basadas en 5000 muestras):\n")
cat(paste("Media Posterior de phi_1 (AR1):", round(phi1_hat, 4), "\n"))
cat(paste("Media Posterior de phi_2 (AR2):", round(phi2_hat, 4), "\n"))
cat(paste("Media Posterior de nu (Varianza):", round(nu_hat, 4), "\n"))

cat("\n--- Parámetros Posteriores (Hiperparámetros) ---\n")
cat(paste("n* (Grados de libertad posterior):", n.star, "\n"))
cat(paste("d* (Escala posterior):", round(d.star, 4), "\n"))
cat("Vector m (Media de phi condicional):\n")
print(m)
cat("Matriz C (Covarianza de phi condicional):\n")
print(C)