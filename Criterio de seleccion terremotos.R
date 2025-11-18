# Paso 1: Lectura y preparación de los datos de terremotos
# ASUMIMOS que el archivo 'earthquakes.txt' está en el directorio de trabajo actual.

# Lectura del archivo de datos [1]
earthquakes.dat <- read.delim("earthquakes.txt")

# Convertir la columna 'Quakes' a formato numérico [1]
earthquakes.dat$Quakes <- as.numeric(earthquakes.dat$Quakes)

# Usar los 100 primeros datos como conjunto de entrenamiento (T=100) [1]
y.sample <- earthquakes.dat$Quakes[1:100]

# Paso 2: Configuración de parámetros para AIC y BIC
n.all <- length(y.sample) # T = 100
p.star <- 15 # Orden máximo fijo para definir el tamaño de muestra efectivo [4, 5]
n <- n.all - p.star # Tamaño de muestra efectivo n = 85 [3, 5]

# Vector de respuesta Y: Observaciones y_{p*+1} hasta y_T (y_{16} a y_{100}) [6, 7]
Y <- matrix(y.sample[(p.star + 1):n.all], ncol = 1) 
sample.all <- matrix(y.sample, ncol = 1) # Todos los datos de entrenamiento
p_values_to_test <- seq(2, 5, by = 1) # Órdenes a evaluar: 2, 3, 4, 5

# Paso 3: Función para construir la Matriz de Diseño F (p x n)
# La matriz F contiene los valores rezagados que actúan como regresores [6]
design.mtx <- function(p_cur) {
  # Fmtx tendrá p_cur filas (rezagos) y n columnas (puntos de tiempo) [6]
  Fmtx <- matrix(0, nrow = p_cur, ncol = n)
  
  # Llenar la matriz fila por fila (rezago por rezago) [7, 8]
  for (i in 1:p_cur) {
    # start.y es y_{p* + 1 - i}
    start.y <- p.star + 1 - i
    # end.y es y_{p* + n - i} = y_{T - i}
    end.y <- start.y + n - 1
    
    # La fila i contiene los rezagos i de las n observaciones [8]
    Fmtx[i, ] <- sample.all[start.y:end.y, 1]
  }
  return(Fmtx)
}

# Paso 4: Función para calcular AIC y BIC para un orden p
criteria.ar <- function(p_cur) {
  if (p_cur == 0) {
    return(c(NA, NA))
  }
  
  Fmtx <- design.mtx(p_cur) # Matriz F (p x n)
  
  # 1. Calcular phi_hat (estimador de Mínimos Cuadrados Ordinarios) [9]
  # phi_hat = (F F^T)^(-1) F Y
  # Utilizamos t(Fmtx) como F^T en la notación de regresión y Fmtx como F.
  # chol2inv(chol(...)) es similar a la inversa 'solve' [7, 10]
  
  # Fmtx %*% t(Fmtx) es p x p.
  beta.hat <- chol2inv(chol(Fmtx %*% t(Fmtx))) %*% Fmtx %*% Y
  
  # 2. Calcular R (Suma de Residuos al Cuadrado, SSR) [11, 12]
  # R = (Y - F^T * phi_hat)^T * (Y - F^T * phi_hat)
  R <- t(Y - t(Fmtx) %*% beta.hat) %*% (Y - t(Fmtx) %*% beta.hat)
  
  R_val <- as.numeric(R)
  
  # La varianza residual muestral (sp.square) se estima como R / (n - p) [12]
  sp.square <- R_val / (n - p_cur)
  
  # 3. Calcular AIC [12, 13]
  # AIC = 2*p + n*log(R / (n-p))
  aic <- 2 * p_cur + n * log(sp.square)
  
  # 4. Calcular BIC [12, 13]
  # BIC = log(n)*p + n*log(R / (n-p))
  bic <- log(n) * p_cur + n * log(sp.square)
  
  result <- c(aic, bic)
  return(result)
}

# Paso 5: Ejecutar el cálculo para los órdenes p = 2, 3, 4, 5
criteria <- sapply(p_values_to_test, criteria.ar)
criteria_df <- data.frame(t(criteria))
colnames(criteria_df) <- c("AIC", "BIC")
rownames(criteria_df) <- p_values_to_test

# Encontrar el orden óptimo (el valor que minimiza el criterio) [13, 14]
best_aic_p <- p_values_to_test[which.min(criteria_df$AIC)]
best_bic_p <- p_values_to_test[which.min(criteria_df$BIC)]

# Paso 6: Mostrar los resultados
print("Resultados de AIC y BIC para los datos de terremotos (p* = 15, n = 85):")
print(criteria_df)
cat("\n")
cat("El criterio AIC se minimiza en el orden (p):", best_aic_p, "\n")
cat("El criterio BIC se minimiza en el orden (p):", best_bic_p, "\n")

# Respuesta a la pregunta basada en la minimización
cat("\nBasándose en este cálculo, el orden que utilizará para los datos del terremoto es:", best_bic_p, " (si ambos criterios coinciden).")