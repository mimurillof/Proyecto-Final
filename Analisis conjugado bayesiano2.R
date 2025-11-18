# 1. Cargar librerías necesarias
if (!require(mvtnorm)) install.packages("mvtnorm"); library(mvtnorm)

# --- Bloque de Simulación de Datos (Necesario si la variable no está cargada) ---
# Simulación de 200 observaciones con phi1=0.1, phi2=0.8, nu=1.
phi1.true = 0.1
phi2.true = 0.8
v.true = 1 

set.seed(1)
m1.sample = arima.sim(n=200, model=list(order=c(2,0,0), ar=c(phi1.true, phi2.true), sd=sqrt(v.true)))
# ----------------------------------------------------------------------------------

# 2. Preparación de los datos para la regresión matricial
p = 2  # Orden del proceso AR
n.all = length(m1.sample) # T = 200
n = n.all - p # Número de observaciones modeladas (n = 198)

# Vector de observaciones a modelar (y)
Y = matrix(m1.sample[(p+1):n.all], ncol=1) 

# Matriz de Diseño (Fmtx es la transpuesta de F en la notación de las fuentes: y = F^T * phi + epsilon)
# Las filas de t(Fmtx) serán [Y_(t-1), Y_(t-2)]
Fmtx = matrix(c(m1.sample[p:(n.all-1)], m1.sample[1:(n.all-p)]), nrow=p, byrow=TRUE) 

# 3. Definición de los hiperparámetros A PRIORI (Pregunta 4)
# m_0=(1, 1)^T, C_0=I_2, n_0=0.01, d_0=0.01
m0 = matrix(c(1, 1), ncol=1) # Media a priori de phi
C0 = diag(p)          # Matriz de covarianza a priori (I_2)
n0 = 0.01             # Parámetro de forma para la IG
d0 = 0.01             # Parámetro de escala inversa para la IG

# 4. Cálculo de los hiperparámetros POSTERIORES (m, C, n*, d*)
# Estas fórmulas se basan en la derivación del posterior conjugado [5]

# 4.1. Parámetros para Phi (m y C)
# Recordar que la notación en las fuentes usa F^T, y Fmtx en el código es la matriz de regresores F.
F_design = t(Fmtx) # La matriz de diseño F (n x p)

e = Y - F_design %*% m0
# Q = F^T * C0 * F + I_n. Como Fmtx = t(F_design), usamos t(Fmtx) para F_design:
Q = F_design %*% C0 %*% Fmtx + diag(n)
Q.inv = chol2inv(chol(Q)) 
A = C0 %*% Fmtx %*% Q.inv

m = m0 + A %*% e # Media posterior de phi condicional a nu
C = C0 - A %*% Q %*% t(A) # Covarianza posterior de phi condicional a nu

# 4.2. Parámetros para Nu (n*, d*)
n.star = n + n0 
d.star = t(Y - F_design %*% m0) %*% Q.inv %*% (Y - F_design %*% m0) + d0 
d.star = as.numeric(d.star) # Convertir a escalar

# 5. Simulación de muestras posteriores
n.sample = 5000 

nu.sample = rep(0, n.sample)
phi.sample = matrix(0, nrow=n.sample, ncol=p)

# Usamos set.seed para asegurar reproducibilidad del muestreo posterior, si fuera necesario
# set.seed(2) # Usar una semilla diferente a la de la simulación de datos

for (i in 1:n.sample) {
  # Muestreo de nu (varianza) de la distribución Gamma Inversa IG(n*/2, d*/2) [2]
  # Usamos 1 / rgamma(shape=alpha, rate=beta)
  nu.new = 1 / rgamma(1, shape=n.star/2, rate=d.star/2)
  nu.sample[i] = nu.new
  
  # Muestreo de phi condicionado a nu.new. N(m, nu.new * C) [2]
  phi.new = rmvnorm(1, mean=m, sigma=nu.new * C) 
  phi.sample[i,] = phi.new
}

# 6. Cálculo de las medias posteriores
phi1_hat = mean(phi.sample[,1])
phi2_hat = mean(phi.sample[,2])
nu_hat = mean(nu.sample)

# 7. Mostrar resultados
cat("--- Análisis Bayesiano Conjugado AR(2) (Prior Q4) ---\n")
cat("Hiperparámetros A Priori: m0=(1, 1), C0=I_2, n0=0.01, d0=0.01\n\n")

cat("Medias Posteriores (Estimaciones Puntuales):\n")
cat(paste("Media Posterior de phi_1 (AR1):", round(phi1_hat, 4), "\n"))
cat(paste("Media Posterior de phi_2 (AR2):", round(phi2_hat, 4), "\n"))
cat(paste("Media Posterior de nu (Varianza):", round(nu_hat, 4), "\n"))

# Resultados de la Pregunta 4:
phi1_q4 = round(phi1_hat, 4)
phi2_q4 = round(phi2_hat, 4)
nu_q4 = round(nu_hat, 4)