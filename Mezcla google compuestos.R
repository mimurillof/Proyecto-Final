# Paso 1: Cargar librerías necesarias
library(MCMCpack)
library(mvtnorm)
library(Matrix) # Necesaria para la función nearPD

# Cargar los datos desde el archivo GoogleSearchIndex.txt
google_data <- read.delim("GoogleSearchIndex.txt")

# Paso 2: Definir variables globales
y <- google_data$covid      # Vector de datos de la columna 'covid'
n.all <- length(y)          # Longitud total de la serie (T = 57)
p <- 2                      # Orden del proceso AR(p)

# Paso 3: La función de modelado con la corrección definitiva
model_comp_mix <- function(tot_num_comp) {
  
  ## hyperparameters
  m0 <- matrix(rep(0, p), ncol = 1)
  C0 <- 10 * diag(p)
  C0.inv <- solve(C0)
  n0 <- 0.02
  d0 <- 0.02
  K <- tot_num_comp
  a <- rep(1, K)
  
  Y <- matrix(y[(p + 1):n.all], ncol = 1)
  n <- length(Y)
  Fmtx <- rbind(y[p:(n.all - 1)], y[1:(n.all - p)])
  
  sample_L_one <- function(beta.cur, omega.cur, nu.cur, y.cur, Fmtx.cur) {
    log_prob_k <- function(k) {
      beta.use <- beta.cur[((k - 1) * p + 1):(k * p)]
      mean.val <- sum(beta.use * Fmtx.cur)
      log(omega.cur[k]) + dnorm(y.cur, mean = mean.val, sd = sqrt(nu.cur), log = TRUE)
    }
    log.prob.vec <- sapply(1:K, log_prob_k)
    max.log.prob <- max(log.prob.vec)
    prob.vec <- exp(log.prob.vec - max.log.prob)
    L.sample <- sample(1:K, 1, prob = prob.vec / sum(prob.vec))
    return(L.sample)
  }
  
  ## ----- INICIO DE LA SECCIÓN CORREGIDA -----
  sample_nu <- function(L.cur, beta.cur) {
    # CORRECCIÓN DEFINITIVA: Se restaura el término "+ p*K" según la derivación teórica[cite: 85, 324, 687].
    # Es necesario porque el prior de los 'p*K' coeficientes beta depende de nu.
    n.star <- n0 + n + p * K
    
    err.y <- function(idx) {
      L.use <- L.cur[idx]
      beta.use <- beta.cur[((L.use - 1) * p + 1):(L.use * p)]
      err <- Y[idx,] - sum(Fmtx[, idx] * beta.use)
      return(err^2)
    }
    err.beta <- function(k.cur) {
      beta.use <- beta.cur[((k.cur - 1) * p + 1):(k.cur * p)]
      beta.use.minus.m0 <- matrix(beta.use, ncol = 1) - m0
      t(beta.use.minus.m0) %*% C0.inv %*% beta.use.minus.m0
    }
    d.star <- d0 + sum(sapply(1:n, err.y)) + sum(sapply(1:K, err.beta))
    1 / rgamma(1, shape = n.star / 2, rate = d.star / 2)
  }
  ## ----- FIN DE LA SECCIÓN CORREGIDA -----
  
  sample_beta <- function(k, L.cur, nu.cur) {
    idx.select <- (L.cur == k)
    n.k <- sum(idx.select)
    if (n.k == 0) {
      m.k <- m0
      C.k <- C0
    } else {
      y.tilde.k <- matrix(Y[idx.select,], ncol = 1)
      Fmtx.tilde.k <- matrix(Fmtx[, idx.select], nrow = p)
      e.k <- y.tilde.k - t(Fmtx.tilde.k) %*% m0
      Q.k <- t(Fmtx.tilde.k) %*% C0 %*% Fmtx.tilde.k + diag(n.k)
      Q.k.inv <- chol2inv(chol(Q.k))
      A.k <- C0 %*% Fmtx.tilde.k %*% Q.k.inv
      m.k <- m0 + A.k %*% e.k
      C.k <- C0 - A.k %*% Q.k %*% t(A.k)
    }
    
    # Asegurar que la matriz de covarianza sea simétrica y positiva semi-definida
    C.k <- (C.k + t(C.k)) / 2
    eigen_check <- try(eigen(C.k, symmetric = TRUE, only.values = TRUE)$values, silent = TRUE)
    if (inherits(eigen_check, "try-error") || any(eigen_check < 1e-8)) {
      C.k <- as.matrix(nearPD(C.k, corr = FALSE, keepDiag = TRUE)$mat)
    }
    
    rmvnorm(1, m.k, nu.cur * C.k)
  }
  
  sample_omega <- function(L.cur) {
    n.vec <- sapply(1:K, function(k) { sum(L.cur == k) })
    rdirichlet(1, a + n.vec)
  }
  
  sample_L <- function(y, x, beta.cur, omega.cur, nu.cur) {
    L.new <- sapply(1:n, function(j) { sample_L_one(beta.cur, omega.cur, nu.cur, y.cur = y[j,], Fmtx.cur = x[, j]) })
    return(L.new)
  }
  
  # El resto del muestreador y cálculo de DIC sigue igual...
  nsim <- 20000
  beta.mtx <- matrix(0, nrow = p * K, ncol = nsim)
  L.mtx <- matrix(0, nrow = n, ncol = nsim)
  omega.mtx <- matrix(0, nrow = K, ncol = nsim)
  nu.vec <- rep(0, nsim)
  beta.cur <- rep(0, p * K)
  L.cur <- rep(1, n)
  omega.cur <- rep(1 / K, K)
  nu.cur <- 1
  
  for (i in 1:nsim) {
    set.seed(i)
    omega.cur <- sample_omega(L.cur)
    omega.mtx[, i] <- omega.cur
    L.cur <- sample_L(Y, Fmtx, beta.cur, omega.cur, nu.cur)
    L.mtx[, i] <- L.cur
    nu.cur <- sample_nu(L.cur, beta.cur)
    nu.vec[i] <- nu.cur
    beta.cur <- as.vector(sapply(1:K, function(k) { sample_beta(k, L.cur, nu.cur) }))
    beta.mtx[, i] <- beta.cur
    if (i %% 5000 == 0) {
      print(paste("Completadas", i, "iteraciones para K =", K))
    }
  }
  
  cal_log_likelihood_mix_one <- function(idx, beta, nu, omega) {
    norm.lik <- rep(0, K)
    for (k.cur in 1:K) {
      mean.norm <- sum(Fmtx[, idx] * beta[((k.cur - 1) * p + 1):(k.cur * p)])
      norm.lik[k.cur] <- dnorm(Y[idx, 1], mean.norm, sqrt(nu), log = FALSE)
    }
    log.lik <- log(sum(norm.lik * omega))
    return(log.lik)
  }
  
  cal_log_likelihood_mix <- function(beta, nu, omega) {
    sum(sapply(1:n, function(idx) { cal_log_likelihood_mix_one(idx = idx, beta = beta, nu = nu, omega = omega) }))
  }
  
  sample.select.idx <- seq(10001, 20000, by = 1)
  beta.mix <- rowMeans(beta.mtx[, sample.select.idx])
  nu.mix <- mean(nu.vec[sample.select.idx])
  omega.mix <- rowMeans(omega.mtx[, sample.select.idx])
  log.lik.bayes.mix <- cal_log_likelihood_mix(beta.mix, nu.mix, omega.mix)
  post.log.lik.mix <- sapply(sample.select.idx, function(k) { cal_log_likelihood_mix(beta.mtx[, k], nu.vec[k], omega.mtx[, k]) })
  E.post.log.lik.mix <- mean(post.log.lik.mix)
  p_DIC.mix <- 2 * (log.lik.bayes.mix - E.post.log.lik.mix)
  DIC.mix <- -2 * log.lik.bayes.mix + 2 * p_DIC.mix
  return(DIC.mix)
}

# Paso 4: Ejecutar la función para K = 2, 3, 4, 5 y mostrar los resultados
components_to_test <- 2:5
dic_results <- sapply(components_to_test, model_comp_mix)

# Crear un dataframe para mostrar los resultados de forma clara
results_df <- data.frame(
  Numero_de_Componentes_K = components_to_test,
  DIC_Score = dic_results
)

print("--- Resultados del Criterio de Información de Devianza (DIC) ---")
print(results_df)

# Encontrar el mejor modelo (el que tiene el DIC más bajo)
best_model <- results_df[which.min(results_df$DIC_Score), ]

cat("\n--- Conclusión ---\n")
cat(paste("El número óptimo de componentes de mezcla es K =", best_model$Numero_de_Componentes_K,
          "con un valor DIC de", round(best_model$DIC_Score, 2), ".\n"))

# --- SCRIPT DE EJECUCIÓN Y DIAGNÓSTICO CORREGIDO ---

# Paso 4: Ejecutar la función para K = 2, 3, 4, 5
components_to_test <- 2:5
# Usamos lapply porque nuestra función ahora devuelve una lista compleja
model_results_list <- lapply(components_to_test, model_comp_mix)

# Extraer los puntajes DIC de la lista de resultados
dic_scores <- sapply(model_results_list, function(res) res$DIC_Score)

# Crear un dataframe para mostrar los resultados de forma clara
results_df <- data.frame(
  Numero_de_Componentes_K = components_to_test,
  DIC_Score = dic_scores
)

print("--- Resultados del Criterio de Información de Devianza (DIC) ---")
print(results_df)

# Encontrar el mejor modelo (el que tiene el DIC más bajo)
best_model_idx <- which.min(results_df$DIC_Score)
best_model <- results_df[best_model_idx, ]

cat("\n--- Conclusión ---\n")
cat(paste("El número óptimo de componentes de mezcla es K =", best_model$Numero_de_Componentes_K,
          "con un valor DIC de", round(best_model$DIC_Score, 2), ".\n"))


# --- CÓDIGO DE DIAGNÓSTICO INTEGRADO ---

# Ahora podemos acceder a L.mtx de forma segura desde la lista de resultados
# Buscamos el resultado correspondiente a K=5. En nuestra lista, es el 4to elemento.
results_k5 <- model_results_list[[4]] # El 4to elemento corresponde a K=5
L_matrix_k5 <- results_k5$L_Matrix
K <- 5 # Nos aseguramos de que K esté definido como 5 para el análisis
n <- n.all - p

# 1. Analizar las asignaciones de componentes de la muestra posterior para K=5
sample.select.idx <- seq(10001, 20000, by = 1)
posterior_L <- L_matrix_k5[, sample.select.idx]

# 2. Calcular el tamaño promedio de cada componente
# Contamos, para cada una de las 10,000 iteraciones posteriores, cuántos puntos hay en cada componente
component_counts_posterior <- apply(posterior_L, 2, function(col) {
  table(factor(col, levels = 1:K))
})

# Promediamos esos conteos a través de todas las iteraciones
avg_component_sizes <- rowMeans(component_counts_posterior)

# 3. Mostrar los resultados del diagnóstico
cat("\n--- Diagnóstico de Tamaño de Componentes para K = 5 ---\n")
print(avg_component_sizes)
cat("\n--- Interpretación ---\n")
cat("Si uno o más componentes tienen un tamaño promedio muy pequeño (ej. < 5), \n")
cat("es una fuerte evidencia de que son 'componentes fantasma' y el modelo está sobreajustado.\n")