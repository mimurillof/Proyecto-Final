Análisis Bayesiano de Series Temporales: Un Estudio Comparativo de Modelos AR y de Mezcla AR sobre Datos de Terremotos

1. Resumen Ejecutivo

Este informe presenta un marco metodológico para el análisis bayesiano de la frecuencia anual de terremotos de gran magnitud (magnitud > 7) a nivel mundial, utilizando datos que abarcan el período de 1918 a 2020. El objetivo es delinear un procedimiento riguroso para modelar la dinámica temporal de este fenómeno natural, identificar patrones subyacentes y establecer un protocolo para evaluar la capacidad predictiva de diferentes enfoques estadísticos. La comprensión de estas dinámicas es fundamental para la evaluación de riesgos y la preparación ante desastres.

Para lograr este objetivo, se especifican, contrastan y se detalla el procedimiento de evaluación para dos modelos de series temporales principales: un modelo Autorregresivo (AR) estándar, que captura dependencias lineales con valores pasados, y un modelo de Mezcla de AR, una alternativa más flexible diseñada para detectar la presencia de múltiples regímenes o estados dinámicos en la serie. Se describe cómo la selección de los parámetros clave del modelo, como el orden p para el modelo AR y el número de componentes de mezcla K para el modelo de mezcla, se realizaría de manera rigurosa utilizando criterios de información estadísticos bien establecidos: el Criterio de Información de Akaike (AIC), el Criterio de Información Bayesiano (BIC) y el Criterio de Información de Desviación (DIC).

Los hallazgos de este informe son de naturaleza metodológica. Se detalla el proceso para seleccionar el orden óptimo del modelo AR, que buscaría minimizar los criterios AIC y BIC, y el procedimiento para seleccionar el número de componentes del modelo de mezcla, que se basaría en la minimización del DIC. La comparación final de los modelos se fundamentaría en la evaluación de estos criterios de información y en métricas de rendimiento predictivo, como el Error Cuadrático Medio (RMSE), calculadas sobre un conjunto de datos de prueba. Se argumenta que la superioridad de un modelo sobre otro dependería de si la flexibilidad adicional del modelo de mezcla se justifica por una mejora significativa en el ajuste y la precisión predictiva.

En conclusión, este análisis describe un marco bayesiano integral para modelar la frecuencia anual de terremotos. El informe subraya la importancia de comparar modelos de diversa flexibilidad y proporciona un camino claro para la selección de modelos basada en principios estadísticos formales. Aunque no se presentan resultados numéricos finales, se establece que la capacidad del modelo de mezcla para representar distintos regímenes dinámicos lo convierte en un candidato conceptualmente poderoso para comprender fenómenos naturales complejos que pueden no adherirse a un único proceso homogéneo.

2. Introducción

El objetivo de este informe es modelar la dinámica temporal del número anual de terremotos de magnitud superior a 7 a nivel mundial, utilizando un conjunto de datos que abarca desde 1918 hasta 2020. El análisis de series temporales de fenómenos geofísicos como este es crucial para entender sus patrones de ocurrencia y mejorar nuestra capacidad de anticipación. Las preguntas clave que guían esta investigación son: ¿Es la serie temporal estacionaria, es decir, sus propiedades estadísticas se mantienen constantes a lo largo del tiempo? ¿Presenta alguna tendencia secular o patrón periódico discernible? Y, finalmente, ¿cuáles son las predicciones a corto plazo para la frecuencia de terremotos, y con qué grado de incertidumbre?

Para abordar estas preguntas, se empleará un enfoque de análisis bayesiano, que permite una cuantificación coherente de la incertidumbre en todos los parámetros del modelo. Se ajustarán y compararán dos clases de modelos de series temporales. Primero, un modelo Autorregresivo (AR) servirá como punto de referencia, capturando la dependencia lineal de la serie con sus propios valores pasados. En segundo lugar, se explorará un modelo de Mezcla de AR, que es significativamente más flexible. Este modelo postula que la serie puede ser generada por una de varias dinámicas AR subyacentes, permitiendo la existencia de diferentes "regímenes" o "estados" de actividad sísmica a lo largo del tiempo.

La estructura de este informe sigue una progresión lógica. Primero, se describirá el conjunto de datos y su preparación para el análisis. A continuación, se detallará la especificación, el procedimiento de ajuste y el método de evaluación para el modelo AR, incluyendo la selección de su orden. Posteriormente, se realizará el mismo proceso para el modelo de Mezcla de AR, detallando cómo seleccionar el número óptimo de componentes. Luego, se delineará cómo llevar a cabo una comparación formal y cuantitativa entre ambos modelos para determinar cuál ofrecería una mejor descripción de los datos. Finalmente, se presentarán las conclusiones metodológicas del análisis, discutiendo el potencial de cada enfoque y sus limitaciones.

El análisis comienza, como es debido, con una descripción detallada del conjunto de datos que constituye la base empírica de este estudio.

3. Datos

La base de este análisis es un conjunto de datos de gran relevancia geofísica que consiste en el recuento anual del número de terremotos a nivel mundial con una magnitud superior a 7 en la escala de Richter. Estos datos, obtenidos del Servicio Geológico de Estados Unidos (USGS), cubren un período de más de un siglo, desde 1918 hasta 2020, proporcionando una ventana temporal significativa para el estudio de patrones de actividad sísmica.

Para llevar a cabo un modelado y una evaluación rigurosos, el conjunto de datos se dividió en dos subconjuntos. Las primeras 100 observaciones, correspondientes a los años 1918 a 2017, se designaron como el conjunto de entrenamiento (y.dat). Este subconjunto se utilizaría para el ajuste y la estimación de los parámetros de los modelos. Las últimas 3 observaciones, correspondientes a los años 2018 a 2020, se reservaron como conjunto de prueba (y.new) para evaluar la precisión de las predicciones fuera de la muestra de cada modelo.

El siguiente código en R se utilizaría para cargar y preparar los datos para el análisis:

# Cargar los datos desde el archivo
earthquakes.dat <- read.delim("earthquakes.txt")
earthquakes.dat$Quakes=as.numeric(earthquakes.dat$Quakes)

# Dividir en conjunto de entrenamiento y prueba
y.dat=earthquakes.dat$Quakes[1:100]
y.new=earthquakes.dat$Quakes[101:103]


Una exploración gráfica inicial de la serie temporal de entrenamiento (1918-2017) revela una serie que fluctúa alrededor de un nivel medio sin una tendencia clara al alza o a la baja, lo que sugiere que la serie podría ser estacionaria. Sin embargo, la visualización también muestra períodos de variabilidad cambiante y algunos picos abruptos, donde la frecuencia de terremotos parece aumentar temporalmente. Esta aparente heterogeneidad en el comportamiento de la serie justifica la exploración no solo de un modelo AR simple, sino también de modelos más complejos, como las mezclas de AR, que pueden capturar formalmente estos posibles cambios de régimen.

Con los datos preparados y una comprensión inicial de su estructura, el siguiente paso es delinear el ajuste del primer modelo candidato: el modelo Autorregresivo.

4. Modelo Autorregresivo (AR)

El modelo Autorregresivo, o AR, es un pilar fundamental en el análisis de series temporales. Su premisa es que el valor actual de una serie puede explicarse como una función lineal de sus propios valores pasados. Por su simplicidad e interpretabilidad, constituye un excelente punto de partida para modelar la dinámica de la frecuencia de terremotos, permitiéndonos cuantificar la dependencia lineal de la actividad sísmica de un año con respecto a los años anteriores.

Especificación del Modelo Jerárquico

El modelo bayesiano AR de orden p, AR(p), se especifica de forma jerárquica. La verosimilitud del modelo se formula de manera análoga a un modelo de regresión lineal, donde los regresores son los valores pasados de la propia serie.

La ecuación del modelo en forma matricial es:

y = Fφ + ε

donde y es un vector (n x 1) de observaciones, F es la matriz de diseño (n x p) donde cada fila contiene los p valores pasados correspondientes, φ es el vector (p x 1) de coeficientes autorregresivos, y ε es un vector (n x 1) de errores. La distribución de la verosimilitud, asumiendo errores normales e independientes, es una Normal multivariada:

p(y | φ, ν) = N(Fφ, νI_n)

Aquí, ν representa la varianza de las innovaciones (errores) y I_n es la matriz identidad.

Para completar la especificación bayesiana, se asignan distribuciones a priori a los parámetros φ y ν. Se utilizan priors condicionales conjugados para facilitar la inferencia posterior:

* Prior para los coeficientes φ (condicionado a ν): Se asume una distribución Normal multivariada. p(φ | ν) = N(φ | m_0, νC_0)
* Prior para la varianza ν: Se asume una distribución Inversa-Gamma. p(ν) = IG(ν | n_0/2, d_0/2)

En este marco, m_0, C_0, n_0 y d_0 son hiperparámetros que deben ser especificados por el analista.

Selección del Orden del Modelo (p)

Una decisión crucial en el modelado AR es la elección del orden p, que determina cuántos rezagos incluir. Para seleccionar el orden óptimo, se utilizarían los Criterios de Información de Akaike (AIC) y Bayesiano (BIC), que equilibran el ajuste del modelo con su complejidad. Para realizar una comparación justa entre modelos de diferente orden, se calcularían para un rango de valores candidatos (e.g., p=1 a 15) utilizando un tamaño de muestra común de n = T - p*, donde p* es el orden máximo considerado.

Sus fórmulas son:

* AIC = 2p + n*log(R / (n-p))
* BIC = log(n)p + n*log(R / (n-p))

Donde p es el orden del modelo, n es el tamaño de la muestra y R es la suma de los residuos al cuadrado. El término log(n)p en el BIC impone una penalización más fuerte a la complejidad que el término 2p del AIC, por lo que el BIC tiende a preferir modelos más parsimoniosos. El orden p preferido sería aquel que minimice el valor de estos criterios.

Elección de Hiperparámetros a Priori

Se elegirían hiperparámetros a priori débilmente informativos para permitir que los datos dominen la inferencia. Esta elección se fundamenta en el principio bayesiano de que, en ausencia de un conocimiento experto sólido sobre los valores de los parámetros, la inferencia debe ser impulsada principalmente por la verosimilitude (los datos). Por ejemplo, se podría establecer m_0 como un vector de ceros, C_0 como una matriz diagonal con varianza grande (e.g., 10), y n_0 y d_0 como valores pequeños (e.g., 2 y 2) para obtener una distribución a priori difusa para la varianza ν.

Inferencia Posterior

Una vez especificados el modelo y los priors, el teorema de Bayes se utiliza para derivar las distribuciones posteriores de los parámetros. Gracias a la conjugación, estas tienen formas analíticas conocidas: p(φ | ν, y) = N(m, νC) y p(ν | y) = IG(n*/2, d*/2). A partir de estas distribuciones, se podrían generar muestras para obtener estimaciones puntuales (como la media posterior) y de intervalo (como los intervalos de credibilidad del 95%) para cada coeficiente φ y para la varianza ν del modelo AR(p) seleccionado.

Predicción a Futuro

La predicción a h pasos adelante se realizaría de forma secuencial. Para cada muestra de la distribución posterior de los parámetros (φ y ν), se generaría una trayectoria futura. La predicción de y_{T+1} se basaría en los últimos p datos observados. La predicción de y_{T+2} utilizaría el valor de y_{T+1} recién simulado, y así sucesivamente. Este proceso recursivo, repetido para miles de muestras posteriores, generaría distribuciones predictivas completas para cada instante futuro, permitiendo cuantificar la incertidumbre a través de la construcción de intervalos de credibilidad para 2018, 2019 y 2020.

Aunque el modelo AR(p) proporciona una base sólida para la dinámica lineal, la inspección visual de los datos en la Sección 3 sugirió una posible heterogeneidad. Esto motiva la exploración de una clase de modelos más flexible, las mezclas de AR, capaces de capturar un comportamiento subyacente de cambio de régimen.

5. Modelo de Mezcla de AR

Para explorar la posibilidad de que la serie de terremotos sea impulsada por diferentes dinámicas subyacentes, se especifica un modelo de Mezcla de AR. Este modelo postula que los datos son generados por una mezcla de K procesos AR distintos, cada uno representando un "régimen" o "estado" diferente del sistema. Esto permite capturar no linealidades y cambios estructurales que un modelo AR estándar no puede, como alternar entre períodos de alta y baja actividad sísmica.

Especificación del Modelo Jerárquico

Se especifica un modelo de mezcla de localización y escala de AR(p) con K componentes. La densidad de una observación y_t es una suma ponderada de K densidades Normales:

y_t ~ Σ_{k=1}^{K} ω_k N(f_t^T β_k, ν_k)

donde f_t es el vector de p valores pasados. Este modelo es más flexible que una mezcla de localización simple, ya que permite que cada componente k tenga su propio parámetro de varianza ν_k. El modelo se formula jerárquicamente introduciendo una variable de configuración latente L_t ∈ {1, ..., K} que indica de qué componente se generó y_t.

Las distribuciones a priori para los parámetros del modelo son:

* Pesos de la Mezcla ω: Se asume una distribución de Dirichlet. ω ~ Dir(a_1, ..., a_K)
* Coeficientes β_k para el componente k: Se asume una distribución Normal multivariada. β_k ~ N(m_0, ν_k C_0)
* Varianza ν_k para el componente k: Se asume una distribución Inversa-Gamma. ν_k ~ IG(n_0/2, d_0/2)

Aquí, ω representa los pesos de los regímenes, β_k captura la dinámica autorregresiva del régimen k, y ν_k modela la variabilidad o volatilidad específica de ese régimen.

Selección del Número de Componentes (K)

La elección del número de componentes K es un paso crítico. Para ello, se utilizaría el Criterio de Información de Desviación (DIC), una generalización bayesiana de AIC y BIC. A diferencia de estos últimos, el DIC aprovecha la distribución posterior de los parámetros para estimar la complejidad del modelo a través del "número efectivo de parámetros", p_DIC. Su fórmula es:

DIC = -2 * log(p(y | θ_hat_bayes)) + 2 * p_DIC

Se ajustarían modelos de mezcla con un número variable de componentes (e.g., K de 2 a 5) y se calcularía el DIC para cada uno. El modelo con el menor valor de DIC sería el preferido, ya que representaría el mejor equilibrio entre ajuste y complejidad.

Elección de Hiperparámetros a Priori

Al igual que con el modelo AR, se utilizarían priors débilmente informativos para m_0, C_0, n_0 y d_0 para permitir que los datos guíen la inferencia. Para los pesos de la mezcla, se usaría un prior de Dirichlet simétrico, como a = rep(1, K), que asigna igual probabilidad a priori a todas las combinaciones de pesos de los componentes.

Inferencia Posterior con Muestreador de Gibbs

La inferencia posterior para el modelo de mezcla no tiene una solución analítica cerrada y se realiza computacionalmente mediante un Muestreador de Gibbs. Este es un algoritmo MCMC que genera muestras de la distribución posterior conjunta. La inferencia se lleva a cabo mediante un proceso iterativo: el muestreador genera muestras de la distribución posterior de los parámetros muestreando iterativamente cada parámetro (los pesos ω, las configuraciones latentes L_t, los coeficientes específicos del componente β_k y las varianzas ν_k) de su distribución condicional completa, manteniendo todos los demás parámetros en sus valores actuales. Tras verificar la convergencia de las cadenas, las muestras generadas se utilizarían para resumir las distribuciones posteriores de los parámetros del modelo seleccionado.

Predicción a Futuro

El procedimiento de predicción para el modelo de mezcla es similar al del modelo AR, pero con un paso adicional en cada instante futuro T+h. Para cada muestra posterior de los parámetros, primero se debe muestrear la variable de configuración latente L_{T+h} de una distribución discreta con probabilidades dadas por los pesos ω actuales. Luego, se genera la predicción usando los parámetros β_k y ν_k del componente k seleccionado. Este proceso recursivo, repetido para miles de muestras posteriores, proporcionaría las distribuciones predictivas para los años 2018, 2019 y 2020.

Con los procedimientos para ambos modelos definidos, el siguiente paso sería delinear una comparación directa entre ellos.

6. Comparación de Modelos

Para determinar de manera concluyente qué modelo ofrecería una mejor descripción de la dinámica de la frecuencia de terremotos, sería esencial realizar una comparación formal. Esta comparación se basaría tanto en criterios de información, que equilibran el ajuste y la complejidad, como en el rendimiento predictivo sobre datos no observados.

Una comparación formal implicaría evaluar tanto el ajuste dentro de la muestra como el rendimiento predictivo fuera de la muestra. Se compararía el DIC del modelo de mezcla seleccionado con el BIC del modelo AR seleccionado; un valor más bajo, incluso para el modelo más complejo, favorecería la especificación de la mezcla.

Además, se calcularía una métrica de error predictivo como el Error Cuadrático Medio (RMSE) en el conjunto de prueba (2018-2020). El RMSE mediría la desviación promedio entre las predicciones del modelo (usando la media predictiva posterior) y los valores reales observados. El modelo que arrojara el menor RMSE sería considerado superior en su capacidad predictiva.

Esta evidencia cuantitativa determinaría el modelo preferido. Si el modelo de mezcla demostrara ser superior (menor DIC y menor RMSE), sugeriría que la dinámica de la serie de terremotos no es homogénea y es mejor capturada por un modelo que permite cambios de régimen. La flexibilidad adicional del modelo de mezcla estaría justificada por la mejora en el ajuste y la precisión predictiva, lo que implicaría que la frecuencia de terremotos puede, de hecho, exhibir diferentes estados de actividad, como períodos de mayor frecuencia y variabilidad que se alternan con períodos más tranquilos.

Con el protocolo de comparación establecido, podemos proceder a delinear las conclusiones que se derivarían de dicho análisis.

7. Conclusiones

Este análisis ha delineado un marco bayesiano integral para modelar la frecuencia anual de grandes terremotos. Se ha especificado y detallado el proceso de inferencia tanto para un modelo AR(p) estándar como para un modelo de mezcla de AR más flexible. El marco demuestra cómo criterios formales como BIC y DIC, combinados con la precisión predictiva fuera de la muestra, proporcionarían una base de principios para la selección de modelos.

Si la aplicación completa de este marco favoreciera al modelo de mezcla, la interpretación de sus resultados ofrecería una visión matizada de la dinámica sísmica. Por ejemplo, si se seleccionara un modelo con dos componentes, se podría interpretar la existencia de dos regímenes o "estados" distintos. Se analizarían las estimaciones posteriores para caracterizar cada estado, por ejemplo: un 'estado de calma' con una frecuencia media más baja y una dinámica estable, y un 'estado activo' con una frecuencia media más alta y mayor variabilidad.

Este enfoque permitiría abordar las preguntas de investigación iniciales de una manera más sofisticada. La serie podría no ser estacionaria en un sentido estricto, sino más bien estacionaria por tramos dentro de cada régimen inferido. No se identificaría una tendencia secular clara, sino un patrón de cambio entre estados. Las predicciones a corto plazo del modelo, promediando sobre la incertidumbre de estar en cualquiera de los regímenes en el futuro, representarían la mejor estimación del comportamiento esperado.

Es crucial reconocer las limitaciones de este enfoque metodológico. Los modelos AR y de mezcla AR asumen relaciones lineales dentro de cada régimen, y no se incluyeron variables exógenas (como mediciones de tensión tectónica u otros factores geofísicos) que podrían mejorar la comprensión causal y la precisión predictiva.

En conclusión, este informe demuestra el valor del modelado bayesiano de series temporales para delinear un enfoque riguroso para entender fenómenos naturales complejos. La comparación formal entre un modelo simple y uno más flexible es esencial para decidir si la evidencia apoya una estructura de regímenes ocultos en los datos de terremotos. Esto resalta la importancia de ir más allá de los modelos estándar para evitar conclusiones simplistas y obtener una visión más profunda y útil de las dinámicas que gobiernan nuestro mundo.
