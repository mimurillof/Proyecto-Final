# Proyecto de análisis de datos - Script principal
# Objetivo
#   Ejecutar un flujo completo de análisis bayesiano de la frecuencia anual de
#   terremotos (magnitud > 7) siguiendo el tutorial técnico y la guía del
#   proyecto. El script:
#     1. Explora los datos y guarda resúmenes y gráficos.
#     2. Determina el orden de un modelo AR(p) mediante AIC/BIC.
#     3. Ajusta el modelo AR seleccionado bajo un enfoque conjugado bayesiano.
#     4. Ajusta modelos de mezcla AR mediante un muestreador de Gibbs y calcula DIC.
#     5. Produce predicciones (in-sample y out-of-sample) y compara modelos.
# Salidas
#   - Gráficos en `output/plots/`.
#   - Tablas y resúmenes en `output/tables/`.
#   - Objetos R serializados en `output/rds/`.
# Requisitos
#   - Archivo `earthquakes.txt` en el directorio de trabajo.
#   - Paquetes R: mvtnorm, MCMCpack.
# Uso
#   Rscript proyecto_analisis_datos.R

## ---------------------------------------------------------------------------
## 0. Configuración inicial
## ---------------------------------------------------------------------------

required_pkgs <- c("mvtnorm", "MCMCpack")

load_or_stop <- function(pkg) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
        stop(sprintf("El paquete '%s' no está instalado. Instálelo antes de ejecutar el script.", pkg))
    }
}

invisible(lapply(required_pkgs, load_or_stop))

set.seed(123)

output_dir <- "output"
plot_dir <- file.path(output_dir, "plots")
table_dir <- file.path(output_dir, "tables")
rds_dir <- file.path(output_dir, "rds")

for (dir_path in c(output_dir, plot_dir, table_dir, rds_dir)) {
    dir.create(dir_path, showWarnings = FALSE, recursive = TRUE)
}

## ---------------------------------------------------------------------------
## 1. Carga y exploración de datos
## ---------------------------------------------------------------------------

data_path <- "earthquakes.txt"
if (!file.exists(data_path)) {
    stop(sprintf("No se encontró el archivo '%s' en el directorio de trabajo.", data_path))
}

earthquakes <- read.delim(data_path)
if (!all(c("Year", "Quakes") %in% names(earthquakes))) {
    stop("El archivo 'earthquakes.txt' debe contener las columnas 'Year' y 'Quakes'.")
}

earthquakes$Year <- as.integer(earthquakes$Year)
earthquakes$Quakes <- as.numeric(earthquakes$Quakes)
if (anyNA(earthquakes$Quakes)) {
    stop("Se detectaron valores faltantes en la columna 'Quakes'.")
}

n_total <- nrow(earthquakes)
train_n <- 100
expected_min_total <- train_n + 3
if (n_total < expected_min_total) {
    stop(sprintf("Se requieren al menos %d observaciones para reservar %d en el conjunto de prueba.", expected_min_total, expected_min_total - train_n))
}
if (n_total < 110) {
    message(sprintf("El conjunto de datos contiene %d observaciones (<110). Se reservarán %d para prueba.", n_total, n_total - train_n))
}

y_train <- earthquakes$Quakes[1:train_n]
y_test <- earthquakes$Quakes[(train_n + 1):n_total]
years_train <- earthquakes$Year[1:train_n]
years_test <- earthquakes$Year[(train_n + 1):n_total]

summary_stats <- data.frame(
    subconjunto = c("Entrenamiento", "Prueba"),
    n = c(length(y_train), length(y_test)),
    media = c(mean(y_train), mean(y_test)),
    mediana = c(median(y_train), median(y_test)),
    sd = c(sd(y_train), sd(y_test)),
    min = c(min(y_train), min(y_test)),
    max = c(max(y_train), max(y_test))
)
write.csv(summary_stats, file.path(table_dir, "resumen_estadistico.csv"), row.names = FALSE)
cat("\nResumen estadístico guardado en output/tables/resumen_estadistico.csv\n")

ts_plot_path <- file.path(plot_dir, "serie_tiempo_entrenamiento.png")
png(ts_plot_path, width = 900, height = 500)
plot(years_train, y_train, type = "o", pch = 16, col = "steelblue",
     xlab = "Año", ylab = "Número de terremotos (M>7)",
     main = "Frecuencia anual de grandes terremotos (Entrenamiento)")
abline(h = mean(y_train), col = "tomato", lwd = 2, lty = 2)
legend("topright", legend = c("Observaciones", "Media"),
       col = c("steelblue", "tomato"), lty = c(1, 2), pch = c(16, NA))
dev.off()

acf_plot_path <- file.path(plot_dir, "acf_entrenamiento.png")
png(acf_plot_path, width = 900, height = 500)
acf(y_train, main = "ACF - Serie entrenamiento")
dev.off()

pacf_plot_path <- file.path(plot_dir, "pacf_entrenamiento.png")
png(pacf_plot_path, width = 900, height = 500)
pacf(y_train, main = "PACF - Serie entrenamiento")
dev.off()

cat("Gráficos exploratorios guardados en output/plots/\n")

## ---------------------------------------------------------------------------
## 2. Selección de orden para el modelo AR(p)
## ---------------------------------------------------------------------------

build_design_matrix <- function(series, p) {
    n_total <- length(series)
    if (p >= n_total) {
        stop("El orden p debe ser menor al número de observaciones.")
    }
    Y <- matrix(series[(p + 1):n_total], ncol = 1)
    n <- length(Y)
    Fmtx <- matrix(0, nrow = p, ncol = n)
    for (i in seq_len(p)) {
        Fmtx[i, ] <- series[(p + 1 - i):(n_total - i)]
    }
    list(Y = Y, F = Fmtx)
}

compute_information_criteria <- function(series, p_candidates, p_star = max(p_candidates)) {
    n_total <- length(series)
    if (p_star >= n_total) {
        stop("p_star debe ser menor al número de observaciones disponibles.")
    }
    n_eff <- n_total - p_star
    Y <- matrix(series[(p_star + 1):n_total], ncol = 1)
    sample_all <- matrix(series, ncol = 1)

    design_for_p <- function(p_cur) {
        Fmtx <- matrix(0, nrow = p_cur, ncol = n_eff)
        for (i in seq_len(p_cur)) {
            start_idx <- p_star + 1 - i
            end_idx <- start_idx + n_eff - 1
            Fmtx[i, ] <- sample_all[start_idx:end_idx, 1]
        }
        Fmtx
    }

    calc_ic <- function(p_cur) {
        if (p_cur == 0) {
            return(c(aic = NA_real_, bic = NA_real_))
        }
        Fm <- design_for_p(p_cur)
        beta_hat <- chol2inv(chol(Fm %*% t(Fm))) %*% Fm %*% Y
        residuals <- Y - t(Fm) %*% beta_hat
        R <- as.numeric(t(residuals) %*% residuals)
        sp_sq <- R / (n_eff - p_cur)
        c(
            aic = 2 * p_cur + n_eff * log(sp_sq),
            bic = log(n_eff) * p_cur + n_eff * log(sp_sq)
        )
    }

    crit_matrix <- sapply(p_candidates, calc_ic)
    data.frame(
        p = p_candidates,
        AIC = crit_matrix["aic", ],
        BIC = crit_matrix["bic", ]
    )
}

p_grid <- 1:6
ic_df <- compute_information_criteria(y_train, p_grid, p_star = max(p_grid))
write.csv(ic_df, file.path(table_dir, "seleccion_ar.csv"), row.names = FALSE)

best_aic_p <- ic_df$p[which.min(ic_df$AIC)]
best_bic_p <- ic_df$p[which.min(ic_df$BIC)]
cat("\nCriterios de información guardados en output/tables/seleccion_ar.csv\n")
cat(sprintf("Orden óptimo según AIC: p = %d\n", best_aic_p))
cat(sprintf("Orden óptimo según BIC: p = %d\n", best_bic_p))

selected_p <- best_bic_p

## ---------------------------------------------------------------------------
## 3. Modelo AR(p) conjugado
## ---------------------------------------------------------------------------

fit_ar_conjugate <- function(series, p, n_samples = 5000,
                             m0 = rep(0, p), C0 = diag(p) * 10,
                             n0 = 2, d0 = 2) {
    design <- build_design_matrix(series, p)
    Y <- design$Y
    Fmtx <- design$F
    n <- length(Y)

    m0 <- matrix(m0, ncol = 1)
    C0 <- as.matrix(C0)

    e <- Y - t(Fmtx) %*% m0
    Q <- t(Fmtx) %*% C0 %*% Fmtx + diag(n)
    Q_inv <- chol2inv(chol(Q))
    A <- C0 %*% Fmtx %*% Q_inv

    m <- m0 + A %*% e
    C <- C0 - A %*% Q %*% t(A)
    n_star <- n + n0
    d_star <- t(Y - t(Fmtx) %*% m0) %*% Q_inv %*% (Y - t(Fmtx) %*% m0) + d0

    phi_samples <- matrix(0, nrow = n_samples, ncol = p)
    nu_samples <- numeric(n_samples)

    for (i in seq_len(n_samples)) {
        nu_new <- 1 / rgamma(1, shape = n_star / 2, rate = d_star / 2)
        phi_new <- mvtnorm::rmvnorm(1, mean = m, sigma = nu_new * C)
        phi_samples[i, ] <- phi_new
        nu_samples[i] <- nu_new
    }

    list(
        Y = as.numeric(Y),
        F = Fmtx,
        posterior = list(m = m, C = C, n_star = n_star, d_star = d_star),
        samples = list(phi = phi_samples, nu = nu_samples),
        settings = list(p = p)
    )
}

ar_prior <- list(
    m0 = rep(0, selected_p),
    C0 = diag(selected_p) * 10,
    n0 = 2,
    d0 = 2
)

ar_fit <- fit_ar_conjugate(
    series = y_train,
    p = selected_p,
    n_samples = 5000,
    m0 = ar_prior$m0,
    C0 = ar_prior$C0,
    n0 = ar_prior$n0,
    d0 = ar_prior$d0
)

phi_mean <- colMeans(ar_fit$samples$phi)
nu_mean <- mean(ar_fit$samples$nu)

ar_summary <- data.frame(
    parametro = c(paste0("phi_", seq_len(selected_p)), "nu"),
    media_posterior = c(phi_mean, nu_mean),
    sd_posterior = c(apply(ar_fit$samples$phi, 2, sd), sd(ar_fit$samples$nu))
)
write.csv(ar_summary, file.path(table_dir, "ar_posterior_resumen.csv"), row.names = FALSE)
cat(sprintf("\nModelo AR(%d) ajustado. Resumen en output/tables/ar_posterior_resumen.csv\n", selected_p))

summary_vec <- function(vec) {
    c(
        q025 = unname(quantile(vec, 0.025)),
        mean = mean(vec),
        q975 = unname(quantile(vec, 0.975))
    )
}

posterior_predict_in_sample <- function(ar_fit, n_draws = 4000) {
    Y <- ar_fit$Y
    Fmtx <- ar_fit$F
    phi_samples <- ar_fit$samples$phi
    nu_samples <- ar_fit$samples$nu
    n <- length(Y)

    draw_idx <- sample(seq_len(nrow(phi_samples)), size = n_draws, replace = TRUE)
    pred_matrix <- matrix(0, nrow = n, ncol = n_draws)

    for (j in seq_len(n_draws)) {
        s <- draw_idx[j]
        mu_vec <- as.numeric(crossprod(phi_samples[s, ], Fmtx))
        pred_matrix[, j] <- rnorm(n, mean = mu_vec, sd = sqrt(nu_samples[s]))
    }

    pred_matrix
}

ar_in_sample_draws <- posterior_predict_in_sample(ar_fit, n_draws = 4000)

ar_in_sample_summary <- t(apply(ar_in_sample_draws, 1, summary_vec))
colnames(ar_in_sample_summary) <- c("q025", "mean", "q975")

write.csv(
    data.frame(obs_index = (selected_p + 1):train_n, ar_in_sample_summary),
    file.path(table_dir, "ar_prediccion_insample.csv"),
    row.names = FALSE
)

train_rmse_ar <- sqrt(mean((ar_in_sample_summary[, "mean"] - ar_fit$Y)^2))
cat(sprintf("RMSE in-sample del modelo AR(%d): %.3f\n", selected_p, train_rmse_ar))

forecast_ar <- function(series, phi_samples, nu_samples, h, n_draws = 4000) {
    p <- ncol(phi_samples)
    draw_idx <- sample(seq_len(nrow(phi_samples)), size = n_draws, replace = TRUE)
    pred_matrix <- matrix(0, nrow = h, ncol = n_draws)

    for (j in seq_len(n_draws)) {
        s <- draw_idx[j]
        phi_cur <- phi_samples[s, ]
        nu_cur <- nu_samples[s]
        lag_vec <- rev(tail(series, p))
        for (step in seq_len(h)) {
            mu <- sum(lag_vec * phi_cur)
            y_new <- rnorm(1, mean = mu, sd = sqrt(nu_cur))
            pred_matrix[step, j] <- y_new
            lag_vec <- c(y_new, head(lag_vec, -1))
        }
    }

    pred_matrix
}

ar_forecast_draws <- forecast_ar(
    series = y_train,
    phi_samples = ar_fit$samples$phi,
    nu_samples = ar_fit$samples$nu,
    h = length(y_test),
    n_draws = 4000
)

ar_forecast_summary <- t(apply(ar_forecast_draws, 1, summary_vec))
colnames(ar_forecast_summary) <- c("q025", "mean", "q975")

ar_forecast_table <- data.frame(
    year = years_test,
    ar_forecast_summary,
    observado = y_test
)
write.csv(ar_forecast_table, file.path(table_dir, "ar_prediccion_outsample.csv"), row.names = FALSE)

ar_rmse_test <- sqrt(mean((ar_forecast_table$mean - ar_forecast_table$observado)^2))
cat(sprintf("RMSE out-of-sample del modelo AR(%d): %.3f\n", selected_p, ar_rmse_test))

saveRDS(ar_fit, file.path(rds_dir, "ar_fit.rds"))

## ---------------------------------------------------------------------------
## 4. Modelos de mezcla AR(p) con muestreador de Gibbs
## ---------------------------------------------------------------------------

run_gibbs_ar_mix <- function(series, p, K, nsim = 16000, burn_in = 8000,
                             m0 = rep(0, p), C0 = diag(p) * 10,
                             n0 = 2, d0 = 2, a = rep(1, K), seed = 321) {
    set.seed(seed)

    design <- build_design_matrix(series, p)
    Y <- as.numeric(design$Y)
    Fmtx <- design$F
    n <- length(Y)

    m0 <- matrix(m0, ncol = 1)
    C0 <- as.matrix(C0)

    beta_mtx <- matrix(0, nrow = p * K, ncol = nsim)
    L_mtx <- matrix(0, nrow = n, ncol = nsim)
    omega_mtx <- matrix(0, nrow = K, ncol = nsim)
    nu_mtx <- matrix(0, nrow = K, ncol = nsim)

    beta_cur <- rep(0, p * K)
    L_cur <- sample(seq_len(K), size = n, replace = TRUE)
    omega_cur <- rep(1 / K, K)
    nu_cur <- rep(var(series), K)

    for (iter in seq_len(nsim)) {
        counts <- tabulate(L_cur, nbins = K)
        omega_cur <- as.numeric(MCMCpack::rdirichlet(1, a + counts))

        prob_matrix <- matrix(0, nrow = n, ncol = K)
        for (k in seq_len(K)) {
            beta_use <- beta_cur[((k - 1) * p + 1):(k * p)]
            mu_vec <- as.numeric(crossprod(beta_use, Fmtx))
            prob_matrix[, k] <- omega_cur[k] * dnorm(Y, mean = mu_vec, sd = sqrt(nu_cur[k]))
        }
        prob_matrix <- prob_matrix / rowSums(prob_matrix)
        L_cur <- apply(prob_matrix, 1, function(prob) sample.int(K, 1, prob = prob))

        for (k in seq_len(K)) {
            idx_select <- which(L_cur == k)
            n_k <- length(idx_select)
            if (n_k == 0) {
                nu_cur[k] <- 1 / rgamma(1, shape = n0 / 2, rate = d0 / 2)
            } else {
                Y_k <- matrix(Y[idx_select], ncol = 1)
                F_k <- Fmtx[, idx_select, drop = FALSE]
                e_k <- Y_k - t(F_k) %*% m0
                Q_k <- t(F_k) %*% C0 %*% F_k + diag(n_k)
                Qk_inv <- chol2inv(chol(Q_k))
                d_star <- d0 + t(Y_k - t(F_k) %*% m0) %*% Qk_inv %*% (Y_k - t(F_k) %*% m0)
                n_star <- n0 + n_k
                nu_cur[k] <- as.numeric(1 / rgamma(1, shape = n_star / 2, rate = d_star / 2))
            }
        }

        for (k in seq_len(K)) {
            idx_select <- which(L_cur == k)
            n_k <- length(idx_select)
            if (n_k == 0) {
                beta_cur[((k - 1) * p + 1):(k * p)] <- mvtnorm::rmvnorm(1, mean = m0, sigma = nu_cur[k] * C0)
            } else {
                Y_k <- matrix(Y[idx_select], ncol = 1)
                F_k <- Fmtx[, idx_select, drop = FALSE]
                e_k <- Y_k - t(F_k) %*% m0
                Q_k <- t(F_k) %*% C0 %*% F_k + diag(n_k)
                Qk_inv <- chol2inv(chol(Q_k))
                A_k <- C0 %*% F_k %*% Qk_inv
                m_k <- m0 + A_k %*% e_k
                C_k <- C0 - A_k %*% Q_k %*% t(A_k)
                beta_cur[((k - 1) * p + 1):(k * p)] <- mvtnorm::rmvnorm(1, mean = m_k, sigma = nu_cur[k] * C_k)
            }
        }

        beta_mtx[, iter] <- beta_cur
        L_mtx[, iter] <- L_cur
        omega_mtx[, iter] <- omega_cur
        nu_mtx[, iter] <- nu_cur

        if (iter %% 3000 == 0) {
            message(sprintf("Iteración %d completada para mezcla K = %d", iter, K))
        }
    }

    idx_post <- seq(burn_in + 1, nsim)
    list(
        Y = Y,
        F = Fmtx,
        samples = list(
            beta = beta_mtx,
            L = L_mtx,
            omega = omega_mtx,
            nu = nu_mtx,
            idx_post = idx_post
        ),
        settings = list(p = p, K = K, nsim = nsim, burn_in = burn_in,
                        m0 = m0, C0 = C0, n0 = n0, d0 = d0, a = a)
    )
}

calc_mix_loglik <- function(beta_vec, nu_vec, omega_vec, Y, Fmtx, p, K) {
    loglik <- 0
    for (t in seq_len(length(Y))) {
        dens <- numeric(K)
        for (k in seq_len(K)) {
            beta_use <- beta_vec[((k - 1) * p + 1):(k * p)]
            mu <- sum(Fmtx[, t] * beta_use)
            dens[k] <- omega_vec[k] * dnorm(Y[t], mean = mu, sd = sqrt(nu_vec[k]))
        }
        loglik <- loglik + log(sum(dens))
    }
    loglik
}

mix_dic <- function(fit) {
    beta_mtx <- fit$samples$beta
    nu_mtx <- fit$samples$nu
    omega_mtx <- fit$samples$omega
    idx_post <- fit$samples$idx_post
    p <- fit$settings$p
    K <- fit$settings$K
    Y <- fit$Y
    Fmtx <- fit$F

    loglik_samples <- sapply(idx_post, function(i) {
        calc_mix_loglik(beta_mtx[, i], nu_mtx[, i], omega_mtx[, i], Y, Fmtx, p, K)
    })

    beta_mean <- rowMeans(beta_mtx[, idx_post, drop = FALSE])
    nu_mean <- rowMeans(nu_mtx[, idx_post, drop = FALSE])
    omega_mean <- rowMeans(omega_mtx[, idx_post, drop = FALSE])

    loglik_at_mean <- calc_mix_loglik(beta_mean, nu_mean, omega_mean, Y, Fmtx, p, K)
    loglik_mean <- mean(loglik_samples)
    p_dic <- 2 * (loglik_at_mean - loglik_mean)
    dic <- -2 * loglik_at_mean + 2 * p_dic

    list(dic = dic, p_dic = p_dic)
}

posterior_predict_mix_insample <- function(fit, n_draws = 4000) {
    Y <- fit$Y
    Fmtx <- fit$F
    p <- fit$settings$p
    K <- fit$settings$K
    idx_post <- fit$samples$idx_post
    beta_mtx <- fit$samples$beta
    nu_mtx <- fit$samples$nu
    L_mtx <- fit$samples$L

    draw_idx <- sample(idx_post, size = n_draws, replace = TRUE)
    pred_matrix <- matrix(0, nrow = length(Y), ncol = n_draws)

    for (j in seq_len(n_draws)) {
        s <- draw_idx[j]
        beta_cur <- beta_mtx[, s]
        nu_cur <- nu_mtx[, s]
        L_cur <- L_mtx[, s]
        for (t in seq_len(length(Y))) {
            k_use <- L_cur[t]
            beta_use <- beta_cur[((k_use - 1) * p + 1):(k_use * p)]
            mu <- sum(Fmtx[, t] * beta_use)
            pred_matrix[t, j] <- rnorm(1, mean = mu, sd = sqrt(nu_cur[k_use]))
        }
    }

    pred_matrix
}

predict_mix_future <- function(series, fit, h, n_draws = 4000) {
    p <- fit$settings$p
    K <- fit$settings$K
    idx_post <- fit$samples$idx_post
    beta_mtx <- fit$samples$beta
    nu_mtx <- fit$samples$nu
    omega_mtx <- fit$samples$omega

    draw_idx <- sample(idx_post, size = n_draws, replace = TRUE)
    pred_matrix <- matrix(0, nrow = h, ncol = n_draws)

    for (j in seq_len(n_draws)) {
        s <- draw_idx[j]
        beta_cur <- beta_mtx[, s]
        nu_cur <- nu_mtx[, s]
        omega_cur <- omega_mtx[, s]
        lag_vec <- rev(tail(series, p))
        for (step in seq_len(h)) {
            k_use <- sample.int(K, 1, prob = omega_cur)
            beta_use <- beta_cur[((k_use - 1) * p + 1):(k_use * p)]
            mu <- sum(lag_vec * beta_use)
            y_new <- rnorm(1, mean = mu, sd = sqrt(nu_cur[k_use]))
            pred_matrix[step, j] <- y_new
            lag_vec <- c(y_new, head(lag_vec, -1))
        }
    }

    pred_matrix
}

K_candidates <- 2:4

mix_results <- lapply(K_candidates, function(K) {
    message(sprintf("\nAjustando mezcla AR(%d) con K = %d\n", selected_p, K))
    fit <- run_gibbs_ar_mix(
        series = y_train,
        p = selected_p,
        K = K,
        nsim = 16000,
        burn_in = 8000,
        m0 = rep(0, selected_p),
        C0 = diag(selected_p) * 10,
        n0 = 2,
        d0 = 2,
        a = rep(1, K),
        seed = 500 + K
    )
    dic <- mix_dic(fit)
    list(fit = fit, dic = dic)
})

mix_dic_table <- data.frame(
    K = K_candidates,
    DIC = sapply(mix_results, function(res) res$dic$dic),
    p_DIC = sapply(mix_results, function(res) res$dic$p_dic)
)
write.csv(mix_dic_table, file.path(table_dir, "mix_dic.csv"), row.names = FALSE)

best_K_idx <- which.min(mix_dic_table$DIC)
best_mix <- mix_results[[best_K_idx]]
best_K <- mix_dic_table$K[best_K_idx]

cat(sprintf("\nMezcla seleccionada: AR(%d) con K = %d (menor DIC).\n", selected_p, best_K))

mix_in_sample_draws <- posterior_predict_mix_insample(best_mix$fit, n_draws = 4000)

mix_in_sample_summary <- t(apply(mix_in_sample_draws, 1, summary_vec))
colnames(mix_in_sample_summary) <- c("q025", "mean", "q975")
write.csv(
    data.frame(obs_index = (selected_p + 1):train_n, mix_in_sample_summary),
    file.path(table_dir, "mix_prediccion_insample.csv"),
    row.names = FALSE
)

train_rmse_mix <- sqrt(mean((mix_in_sample_summary[, "mean"] - best_mix$fit$Y)^2))
cat(sprintf("RMSE in-sample de la mezcla AR(%d) con K = %d: %.3f\n", selected_p, best_K, train_rmse_mix))

mix_forecast_draws <- predict_mix_future(
    series = y_train,
    fit = best_mix$fit,
    h = length(y_test),
    n_draws = 4000
)

mix_forecast_summary <- t(apply(mix_forecast_draws, 1, summary_vec))
colnames(mix_forecast_summary) <- c("q025", "mean", "q975")

mix_forecast_table <- data.frame(
    year = years_test,
    mix_forecast_summary,
    observado = y_test
)
write.csv(mix_forecast_table, file.path(table_dir, "mix_prediccion_outsample.csv"), row.names = FALSE)

mix_rmse_test <- sqrt(mean((mix_forecast_table$mean - mix_forecast_table$observado)^2))
cat(sprintf("RMSE out-of-sample de la mezcla AR(%d) con K = %d: %.3f\n", selected_p, best_K, mix_rmse_test))

saveRDS(best_mix, file.path(rds_dir, "mix_fit.rds"))

## ---------------------------------------------------------------------------
## 5. Comparación final de modelos
## ---------------------------------------------------------------------------

comparison_table <- data.frame(
    modelo = c(sprintf("AR(%d)", selected_p), sprintf("Mezcla AR(%d) K=%d", selected_p, best_K)),
    criterio = c("BIC", "DIC"),
    valor_criterio = c(ic_df$BIC[ic_df$p == selected_p], mix_dic_table$DIC[best_K_idx]),
    RMSE_in_sample = c(train_rmse_ar, train_rmse_mix),
    RMSE_out_sample = c(ar_rmse_test, mix_rmse_test)
)
write.csv(comparison_table, file.path(table_dir, "comparacion_modelos.csv"), row.names = FALSE)

cat("\nResumen comparativo guardado en output/tables/comparacion_modelos.csv\n")
cat("\nProceso completado. Revise la carpeta 'output' para consultar las salidas generadas.\n")
