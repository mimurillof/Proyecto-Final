library(mvtnorm)

# 1. Carga de datos y preparación
# Asegúrese de que el archivo 'earthquakes.txt' esté en su directorio de trabajo
# En el código de la fuente, se usa read.delim con un path específico,
# si el archivo está en el directorio actual, puede simplificarlo.
# Adaptamos la lectura de datos de la fuente [6]
earthquakes.dat <- read.delim("earthquakes.txt") 
earthquakes.dat$Quakes = as.numeric(earthquakes.dat$Quakes)

y.dat = earthquakes.dat$Quakes[1:100] ## Datos de entrenamiento (T=100) [6]

# 2. Configuración del Modelo AR(2)
p = 2  ## Orden del proceso AR [7]
n.all = length(y.dat) ## T, número total de datos (100)
n = n.all - p ## Número de observaciones modeladas (100 - 2 = 98)

# Vector de respuesta Y (y_3 a y_100) [7]
Y = matrix(y.dat[(p + 1):n.all], ncol = 1) 

# Matriz de diseño Fmtx (p x n) [7]. Sus filas son los rezagos y_t-1, y_t-2, etc.
Fmtx = matrix(c(y.dat[p:(n.all - 1)], y.dat[1:(n.all - 2)]), nrow = p, byrow = TRUE) 
# Nota: La matriz F (n x p) en la formulación de regresión y = F*phi + epsilon
# es t(Fmtx) en esta implementación.

# 3. Definición de Priors (Hiperparámetros)
# Priors solicitados: m0=(0, 0)^T, C0=10*I2, n0=0.02, d0=0.02
m0 = matrix(rep(0, p), ncol = 1) # Vector de medias a priori [2, 4]
C0 = 10 * diag(p)              # Matriz de covarianza a priori * 10 [2, 4]
n0 = 0.02                      # Hiperparámetro n0/2 para IG [2, 4]
d0 = 0.02                      # Hiperparámetro d0/2 para IG [2, 4]

# 4. Cálculo de los Parámetros Posteriores (m, C, n*, d*) [9, 12]
# Utilizamos t(Fmtx) como la matriz de diseño F (n x p)
e = Y - t(Fmtx) %*% m0
Q = t(Fmtx) %*% C0 %*% Fmtx + diag(n)
Q.inv = chol2inv(chol(Q)) # Inversa de Q
A = C0 %*% Fmtx %*% Q.inv

m = m0 + A %*% e # Media posterior de phi condicional [9]
C = C0 - A %*% Q %*% t(A) # Matriz de covarianza posterior de phi condicional [9]

n.star = n + n0 # Grados de libertad posteriores para nu [9]
d.star = t(Y - t(Fmtx) %*% m0) %*% Q.inv %*% (Y - t(Fmtx) %*% m0) + d0 # Parámetro de escala posterior para nu [9]

# 5. Simulación de 5000 Muestras Posteriores
n.sample = 5000

nu.sample = rep(0, n.sample) # Para almacenar muestras de nu (varianza)
phi.sample = matrix(0, nrow = n.sample, ncol = p) # Para almacenar muestras de phi (coeficientes AR)

for (i in 1:n.sample) {
  set.seed(i) # Usado para reproducibilidad, siguiendo el ejemplo de la fuente [11]
  
  # Muestrear nu de IG(n*/2, d*/2) [10]. IG(a, b) = 1/G(a, b) [13, 14].
  nu.new = 1 / rgamma(1, shape = n.star / 2, rate = d.star / 2)
  nu.sample[i] = nu.new
  
  # Muestrear phi de N(m, nu*C) condicional [10]
  phi.new = rmvnorm(1, mean = m, sigma = nu.new * C)
  phi.sample[i, ] = phi.new
}

# 6. Inferencia Posterior (Estimación de la Media Posterior)
phi1_mean = mean(phi.sample[, 1])
phi2_mean = mean(phi.sample[, 2])
nu_mean = mean(nu.sample)

# Mostrar resultados
cat("--- Resultados de la Inferencia Posterior ---\n")
cat("Estimación posterior de la media de phi_1 (coeficiente AR 1):", phi1_mean, "\n")
cat("Estimación posterior de la media de phi_2 (coeficiente AR 2):", phi2_mean, "\n")
cat("Estimación posterior de la media de nu (parámetro de varianza del ruido):", nu_mean, "\n")