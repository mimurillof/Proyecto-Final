# Proyecto de análisis de datos

## Resumen ejecutivo
El estudio analiza la frecuencia anual de terremotos de magnitud superior a 7 mediante un enfoque bayesiano. Se ajustaron un modelo autorregresivo AR(p) y una mezcla de modelos AR siguiendo la guía del proyecto. El orden óptimo según AIC/BIC fue `p = 3`, y el modelo AR(3) se estimó con priors normales-inversa gamma débiles. Posteriormente se evaluaron mezclas AR(3) con distintos números de componentes usando DIC, seleccionando `K = 3`. Ambos enfoques proporcionan predicciones coherentes para 2018–2020, con medias entre 10 y 14 eventos y amplios intervalos de credibilidad. La mezcla AR(3) K=3 logra una ligera mejora en RMSE out-of-sample (2.60 frente a 2.62), lo que sugiere evidencia moderada de cambios de régimen, aunque la diferencia es marginal debido al escaso horizonte de prueba (tres años).

## Introducción
El objetivo es caracterizar la dinámica temporal del número anual de grandes terremotos (magnitud > 7) y generar predicciones a corto plazo. Se busca determinar si la estructura temporal puede representarse por un único proceso AR o si requiere un modelo más flexible que permita múltiples regímenes. La metodología se basa en el tutorial de implementación provisto y la guía del proyecto: selección de orden, especificación jerárquica, ajuste bayesiano, validación y comparación. El análisis se realiza con un conjunto de datos de 103 observaciones (1918–2020), reservando los últimos tres años para evaluación fuera de muestra.

## Datos
Los datos provienen del archivo `earthquakes.txt`, que incluye el conteo anual de terremotos de magnitud > 7. Se reservaron 100 observaciones para entrenamiento (1918–2017) y tres para prueba (2018–2020). La tabla resume estadísticas descriptivas.

| Subconjunto     | n   | Media | Mediana | Desv. Est. | Mín | Máx |
|-----------------|-----|-------|---------|------------|-----|-----|
| Entrenamiento   | 100 | 12.77 | 12      | 4.08       | 5   | 24  |
| Prueba          | 3   | 12.00 | 10      | 4.36       | 9   | 17  |

Los gráficos exploratorios (`output/plots/serie_tiempo_entrenamiento.png`, `acf_entrenamiento.png`, `pacf_entrenamiento.png`) muestran una serie sin tendencia evidente, con oscilaciones alrededor de la media y autocorrelación persistente en los primeros rezagos, lo que motiva modelos AR de orden moderado.

## Modelo AR
### Selección de orden
Se evaluaron órdenes `p = 1,…,6` usando una muestra efectiva común (`p* = 6`). AIC y BIC coinciden en `p = 3` (`BIC = 283.44`, `AIC = 275.81`; ver `output/tables/seleccion_ar.csv`).

### Especificación y priors
Se empleó un modelo AR(3) con priors conjugados:
- `φ | ν ~ Normal(m0, ν C0)` con `m0 = 0`, `C0 = 10 I_3`.
- `ν ~ Inversa-Gamma(n0/2, d0/2)` con `n0 = d0 = 2`.
Esto permite obtener distribuciones posteriores cerradas para coeficientes y varianza.

### Resultados posteriores
La tabla resume medias y desviaciones estándar posteriores (`output/tables/ar_posterior_resumen.csv`).

| Parámetro | Media | Desv. Est. |
|-----------|-------|------------|
| φ₁        | 0.33  | 0.09       |
| φ₂        | 0.20  | 0.10       |
| φ₃        | 0.44  | 0.09       |
| ν         | 16.90 | 2.45       |

Los coeficientes indican dependencia positiva hasta tres rezagos, con mayor peso en el tercer rezago. La varianza posterior implica una desviación estándar residual cercana a 4.11.

### Predicción
- **Dentro de muestra:** RMSE = 4.10 (`output/tables/ar_prediccion_insample.csv`).
- **Fuera de muestra (2018–2020):**
  | Año | Observado | Media | IC 95% |
  |-----|-----------|-------|--------|
  | 2018| 17        | 14.03 | [5.87, 22.27] |
  | 2019| 10        | 13.14 | [4.75, 21.79] |
  | 2020| 9         | 10.36 | [1.27, 19.38] |
  RMSE = 2.62 (`output/tables/ar_prediccion_outsample.csv`).

Las predicciones capturan el nivel observado, aunque los intervalos son amplios, reflejando la incertidumbre inherente.

## Modelo AR mixto
### Configuración y priors
Se consideraron mezclas AR(3) con `K ∈ {2,3,4}` componentes, cada uno con la misma estructura jerárquica que el modelo AR, pero con pesos `ω ~ Dirichlet(1,…,1)` y varianzas específicas `ν_k`. Se ejecutó un muestreador de Gibbs con 16 000 iteraciones y burn-in de 8 000.

### Selección de componentes
Los valores de DIC (`output/tables/mix_dic.csv`) son: `K=2` → 557.14, `K=3` → 505.40, `K=4` → 557.23. Se eligió `K = 3`. El `p_DIC` negativo indica que la mezcla introduce gran flexibilidad; se monitoreó la estabilidad de las cadenas y no se observaron fallos aparentes, aunque se recomienda precaución al interpretar DIC en mezclas.

### Desempeño
- **Dentro de muestra:** RMSE = 3.75 (`output/tables/mix_prediccion_insample.csv`).
- **Fuera de muestra:** Predicciones muy similares al modelo AR, con medias 13.88, 12.85 y 10.55 para 2018–2020, respectivamente, y RMSE = 2.60 (`output/tables/mix_prediccion_outsample.csv`). Los intervalos posterior mixtos son algo más amplios (por ejemplo, para 2020 el IC 95% es [-1.10, 23.46]), reflejando la posibilidad de regímenes alternativos.

## Comparación de modelos
La tabla resume criterios y errores (`output/tables/comparacion_modelos.csv`).

| Modelo               | Criterio | Valor | RMSE in-sample | RMSE out-of-sample |
|----------------------|----------|-------|----------------|--------------------|
| AR(3)                | BIC      | 283.44| 4.10           | 2.62               |
| Mezcla AR(3) K=3     | DIC      | 505.40| 3.75           | 2.60               |

El modelo de mezcla ofrece ligera mejora en ajustes y errores fuera de muestra, además de mayor flexibilidad para capturar cambios de régimen. Sin embargo, la ventaja cuantitativa es pequeña y debe sopesarse con el costo computacional y la interpretabilidad.

## Conclusiones
1. **Modelo preferido:** La mezcla AR(3) con tres componentes se posiciona como la opción más flexible y con menor RMSE fuera de muestra, aunque la ganancia respecto al AR(3) es marginal. El corto horizonte de prueba (tres observaciones) limita la capacidad para declarar una superioridad concluyente.
2. **Interpretación:** Los coeficientes positivos sugieren que años con alta actividad tienden a ser seguidos por años también activos. La mezcla indica posibles regímenes con diferente intensidad, compatible con episodios de mayor volatilidad sísmica.
3. **Limitaciones:** La muestra de prueba es pequeña; los intervalos predictivos son muy amplios; el DIC puede comportarse de forma inestable en modelos de mezcla. No se incluyen covariables geofísicas ni se modelan dependencias más complejas (e.g., Markov-switching explícito).
4. **Trabajo futuro:** Ampliar el horizonte histórico, incorporar covariables externas, analizar modelos de cambio de régimen con estructura de transición explícita y evaluar métricas predictivas adicionales (log-predictive density, CRPS).

En conjunto, el análisis bayesiano reproduce los patrones conocidos de la serie y ofrece un marco replicable para comparar modelos autorregresivos simples y variantes de mezcla en contextos de riesgo sísmico.

