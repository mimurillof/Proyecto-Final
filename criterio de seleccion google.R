# Paso 1: Lectura y preparación de los datos del índice de búsqueda de Google
# ASUMIMOS que el archivo 'GoogleSearchIndex.txt' está en el directorio de trabajo.

# Lectura del archivo de datos
covid.dat <- read.delim("GoogleSearchIndex.txt")

# Asegurarse de que la columna de datos 'covid' sea numérica
covid.dat$covid <- as.numeric(covid.dat$covid)

# Usar los primeros 57 datos como conjunto de entrenamiento (T=57) [4]
y.sample <- covid.dat$covid[1:57]

# Paso 2: Configuración de parámetros para AIC y BIC
n.all <- length(y.sample) # T = 57
p.star <- 5 # Orden máximo fijo p*
n <- n.all - p.star # Tamaño de muestra efectivo n = 52 [5]

# Vector de respuesta Y: Observaciones y_{p*+1} hasta y_T (y_6 a y_57)
Y <- matrix(y.sample[(p.star + 1):n.all], ncol = 1) 
sample.all <- matrix(y.sample, ncol = 1) # Todos los datos de entrenamiento
p_values_to_test <- seq(1, 4, by = 1) # Órdenes a evaluar: 1, 2, 3, 4

# Paso 3: Función para construir la Matriz de Diseño F (p x n)
# F contiene los valores rezagados (regresores)
design.mtx <- function(p_cur) {
  # Fmtx tendrá p_cur filas (rezagos) y n columnas (puntos de tiempo) [6]
  Fmtx <- matrix(0, nrow = p_cur, ncol = n)
  
  # Llenar la matriz fila por fila (rezago por rezago)
  for (i in 1:p_cur) {
    # start.y es y_{p* + 1 - i}
    start.y <- p.star + 1 - i
    # end.y es y_{T - i}
    end.y <- start.y + n - 1
    
    Fmtx[i, ] <- sample.all[start.y:end.y, 1]
  }
  return(Fmtx)
}

# Paso 4: Función para calcular AIC y BIC
criteria.ar <- function(p_cur) {
  if (p_cur == 0) {
    return(c(NA, NA))
  }
  
  Fmtx <- design.mtx(p_cur) # Matriz F (p x n)
  
  # 1. Calcular phi_hat (Estimador MCO)
  # phi_hat = (F F^T)^(-1) F Y [7]
  beta.hat <- chol2inv(chol(Fmtx %*% t(Fmtx))) %*% Fmtx %*% Y
  
  # 2. Calcular R (Suma de Residuos al Cuadrado, SSR) [8]
  R <- t(Y - t(Fmtx) %*% beta.hat) %*% (Y - t(Fmtx) %*% beta.hat)
  R_val <- as.numeric(R)
  
  # Varianza residual muestral
  sp.square <- R_val / (n - p_cur)
  
  # 3. Calcular AIC [8]
  # AIC = 2*p + n*log(R / (n-p))
  aic <- 2 * p_cur + n * log(sp.square)
  
  # 4. Calcular BIC [8]
  # BIC = log(n)*p + n*log(R / (n-p))
  bic <- log(n) * p_cur + n * log(sp.square)
  
  result <- c(aic, bic)
  return(result)
}

# Paso 5: Ejecutar el cálculo para los órdenes p = 1, 2, 3, 4
criteria <- sapply(p_values_to_test, criteria.ar)
criteria_df <- data.frame(t(criteria))
colnames(criteria_df) <- c("AIC", "BIC")
rownames(criteria_df) <- p_values_to_test

# Encontrar el orden óptimo (el valor que minimiza el criterio) [9]
best_aic_p <- p_values_to_test[which.min(criteria_df$AIC)]
best_bic_p <- p_values_to_test[which.min(criteria_df$BIC)]

# Paso 6: Mostrar los resultados
print(paste("Resultados de AIC y BIC para los datos del índice de búsqueda de Google (p* =", p.star, ", n =", n, "):"))
print(criteria_df)
cat("\n")
cat("Orden óptimo (p) según AIC:", best_aic_p, "\n")
cat("Orden óptimo (p) según BIC:", best_bic_p, "\n")