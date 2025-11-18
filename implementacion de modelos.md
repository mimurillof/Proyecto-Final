Tutorial Técnico: Implementación de Modelos Autorregresivos y de Mezcla en R

1.0 Introducción a los Modelos Autorregresivos Bayesianos

Este documento sirve como un tutorial técnico detallado para implementar y analizar modelos autorregresivos (AR) y modelos de mezcla de AR desde una perspectiva bayesiana, utilizando el lenguaje de programación R. A lo largo de este informe, cubriremos el proceso completo, desde la formulación teórica de los modelos y la especificación de distribuciones a priori, hasta la inferencia posterior, la selección de modelos mediante criterios de información y la generación de predicciones a futuro.

Los modelos autorregresivos (AR) son una herramienta fundamental para el análisis de series de tiempo estacionarias. Su estructura, que modela el valor actual de una serie como una función lineal de sus valores pasados, permite capturar la dependencia temporal inherente a muchos procesos del mundo real. Además de su utilidad como modelos independientes, los modelos AR actúan como componentes esenciales en marcos más complejos diseñados para datos no estacionarios o con dinámicas cambiantes, como los modelos de mezcla que exploraremos más adelante.

A continuación, comenzaremos con la base matemática que sustenta al modelo autorregresivo simple, conocido como AR(p).

2.0 El Modelo Autorregresivo Simple: AR(p)

2.1 Formulación Teórica del Modelo AR(p)

Antes de implementar cualquier modelo, es crucial comprender su base teórica. El modelo autorregresivo de orden p, o AR(p), postula que el valor actual de una serie de tiempo, Y_t, puede explicarse como una combinación lineal de sus p valores pasados.

La ecuación fundamental del modelo AR(p) se define como:

Y_t = Σ(j=1 a p) φ_j Y_{t-j} + ε_t

Donde cada componente tiene un significado específico:

* Y_t: Es el valor de la serie de tiempo en el instante t.
* φ_j: Son los coeficientes autorregresivos, que cuantifican la influencia del valor de la serie en el tiempo t-j sobre el valor actual.
* Y_{t-j}: Son los valores pasados (rezagados o "lags") de la serie de tiempo que actúan como predictores.
* ε_t: Es el término de innovación o error en el tiempo t, que representa la información nueva que no puede ser explicada por los valores pasados.

Para que el modelo esté bien definido, se establecen dos supuestos clave sobre las innovaciones ε_t:

1. Independencia Condicional: Las innovaciones son condicionalmente independientes de los valores pasados de la serie (ε_t ⊥ Y_τ para todo τ < t).
2. Distribución Normal: Las innovaciones son independientes e idénticamente distribuidas (i.i.d.) según una distribución Normal con media cero y varianza constante ν. Simbólicamente: ε_t ~ i.i.d. N(0, ν).

Bajo el supuesto de normalidad de los errores, la distribución condicional de Y_t dados sus valores pasados y los parámetros del modelo también es Normal. Esto nos permite derivar la función de verosimilitude condicional. La distribución de Y_t se expresa como:

Y_t | Y_{t-1..t-p}, φ, ν ~ N(Σ(j=1 a p) φ_j Y_{t-j}, ν)

Para simplificar la notación y aprovechar las herramientas del álgebra lineal, el modelo AR(p) se puede expresar en forma matricial, revelando su profunda analogía con la regresión lineal múltiple. Si consideramos n = T - p observaciones (condicionando sobre las primeras p), la ecuación es:

y = F^Tφ + ε

Donde, de acuerdo con la notación de la fuente y la implementación en R:

* y (vector n x 1): Contiene las observaciones a modelar, (Y_{p+1}, ..., Y_T)^T.
* F (matriz de diseño p x n): Cada columna t contiene los p regresores para la observación Y_t, es decir, (Y_{t-1}, Y_{t-2}, ..., Y_{t-p})^T. Su transpuesta, F^T es una matriz n x p.
* φ (vector p x 1): Agrupa los coeficientes autorregresivos, (φ_1, ..., φ_p)^T.
* ε (vector n x 1): Contiene las innovaciones, con ε ~ N(0, νI_n).

Dentro del marco bayesiano, completamos la especificación del modelo definiendo distribuciones a priori para los parámetros φ y ν. La elección de priors Normal-Inversa-Gamma no es arbitraria; es una decisión estratégica arraigada en la eficiencia computacional. Estos son priors conjugados para la verosimilitud Normal, lo que significa que las distribuciones posteriores para φ y ν también serán Normal e Inversa-Gamma, respectivamente. Esto proporciona una solución analítica de forma cerrada para la posterior, evitando la necesidad de métodos MCMC más complejos en este caso específico.

* Prior para φ condicionado a ν: Se asume una distribución Normal multivariada. p(φ | ν) = N(φ | m_0, νC_0)
* Prior para ν: Se asume una distribución Inversa-Gamma. p(ν) = IG(ν | n_0/2, d_0/2)

Con el modelo completamente especificado, ahora podemos proceder a su implementación práctica en R.

2.2 Implementación del Análisis Conjugado en R

En esta sección, demostraremos cómo ajustar un modelo AR(2) a datos simulados. El proceso cubrirá desde la generación de los datos hasta la inferencia sobre los parámetros del modelo a partir de sus distribuciones posteriores.

Simulación de Datos

Primero, simulamos 200 observaciones de un proceso AR(2) con coeficientes φ₁ = 0.5, φ₂ = 0.4 y una varianza de innovación ν = 1.

## simulate data
phi1=0.5
phi2=0.4
v=1
set.seed(1)
y.sample=arima.sim(n=200,model=list(order=c(2,0,0),ar=c(phi1,phi2),sd=sqrt(v)))
plot.ts(y.sample,ylab=expression(italic(y)[italic(t)]),xlab=expression(italic(t)),
main='')


Nota: El código anterior genera un gráfico de la serie de tiempo simulada.

Análisis de Sensibilidad (Opcional pero Recomendado)

Un paso importante en el modelado bayesiano es evaluar la robustez de los resultados a la elección de los hiperparámetros a priori. Un análisis de sensibilidad consiste en ajustar el modelo con diferentes conjuntos de hiperparámetros para verificar si la distribución posterior cambia significativamente. En el contexto de este ejemplo, se exploraron tres conjuntos de priors:

1. m₀ = (0,0)ᵀ, C₀ = I₂, n₀ = 2, d₀ = 2
2. m₀ = (0,0)ᵀ, C₀ = I₂, n₀ = 6, d₀ = 1
3. m₀ = (-0.5,-0.5)ᵀ, C₀ = I₂, n₀ = 6, d₀ = 1 El análisis demostró que, para este caso, la posterior era robusta y casi idéntica bajo las tres especificaciones, lo que nos da confianza en la inferencia.

Inferencia Posterior

Procedemos con la inferencia utilizando el primer conjunto de hiperparámetros. El código a continuación prepara las matrices de datos, define los hiperparámetros y calcula los parámetros de las distribuciones posteriores para φ y ν.

p=2 # Order of the AR process
n.all=length(y.sample)
Y=matrix(y.sample[3:n.all],ncol=1)
Fmtx=matrix(c(y.sample[2:(n.all-1)],y.sample[1:(n.all-2)]),nrow=p,byrow=TRUE)
n=length(Y)

# Set prior hyperparameters
m0=matrix(rep(0,p),ncol=1)
C0=diag(p)
n0=2
d0=2

# Calculate posterior parameters
e=Y-t(Fmtx)%*%m0
Q=t(Fmtx)%*%C0%*%Fmtx+diag(n)
Q.inv=chol2inv(chol(Q))
A=C0%*%Fmtx%*%Q.inv
m=m0+A%*%e
C=C0-A%*%Q%*%t(A)
n.star=n+n0
d.star=t(Y-t(Fmtx)%*%m0)%*%Q.inv%*%(Y-t(Fmtx)%*%m0)+d0


Ahora llegamos al núcleo de la computación bayesiana. Habiendo derivado los parámetros posteriores analíticamente, procederemos a extraer muestras de estas distribuciones. Este proceso de muestreo es lo que nos permite pasar de fórmulas abstractas a representaciones concretas y visuales de nuestra incertidumbre: los histogramas posteriores. Extraemos 5,000 muestras para caracterizar nuestra incertidumbre.

# Sample from posterior distributions
n.sample=5000
nu.sample=rep(0,n.sample)
phi.sample=matrix(0,nrow=n.sample,ncol=p)
for (i in 1:n.sample) {
    set.seed(i)
    nu.new=1/rgamma(1,shape=n.star/2,rate=d.star/2)
    nu.sample[i]=nu.new
    phi.new=rmvnorm(1,mean=m,sigma=nu.new*C)
    phi.sample[i,]=phi.new
}


Los histogramas de las muestras posteriores nos proporcionan una representación visual de las distribuciones posteriores marginales para cada parámetro. Estas distribuciones encapsulan toda nuestra información sobre los parámetros φ₁, φ₂ y ν después de observar los datos.

par(mfrow=c(1,3))
hist(phi.sample[,1],freq=FALSE,xlab=expression(phi[1]),main="",ylim=c(0,6.4))
lines(density(phi.sample[,1]),type='l',col='red')
hist(phi.sample[,2],freq=FALSE,xlab=expression(phi[2]),main="",ylim=c(0,6.4))
lines(density(phi.sample[,2]),type='l',col='red')
hist(nu.sample,freq=FALSE,xlab=expression(nu),main="")
lines(density(nu.sample),type='l',col='red')


Nota: El bloque de código anterior genera tres histogramas que visualizan las distribuciones posteriores marginales para φ₁, φ₂ y ν.

Comprobación del Modelo

Un paso crucial en el ciclo de modelado es verificar qué tan bien se ajusta el modelo a los datos. Para ello, generamos predicciones posteriores dentro de la muestra. Para cada una de las 5,000 muestras de parámetros, simulamos una nueva serie de tiempo. Luego, calculamos la media y un intervalo de credibilidad del 95% para cada punto de tiempo y lo graficamos sobre los datos verdaderos.

## get in sample prediction
post.pred.y=function(s){
    beta.cur=matrix(phi.sample[s,],ncol=1)
    nu.cur=nu.sample[s]
    mu.y=t(Fmtx)%*%beta.cur
    sapply(1:length(mu.y), function(k){rnorm(1,mu.y[k],sqrt(nu.cur))})
}
y.post.pred.sample=sapply(1:5000, post.pred.y)

## show the result
summary.vec95=function(vec){
    c(unname(quantile(vec,0.025)),mean(vec),unname(quantile(vec,0.975)))
}
summary.y=apply(y.post.pred.sample,MARGIN=1,summary.vec95)
plot(Y,type='b',xlab='Time',ylab='',ylim=c(-7,7),pch=16)
lines(summary.y[2,],type='b',col='grey',lty=2,pch=4)
lines(summary.y[1,],type='l',col='purple',lty=3)
lines(summary.y[3,],type='l',col='purple',lty=3)
legend("topright",legend=c('Truth','Mean','95% C.I.'),lty=1:3,col=c('black','grey','purple'), horiz = T,pch=c(16,4,NA))


Nota: El código anterior genera un gráfico que superpone la media posterior y el intervalo de credibilidad del 95% sobre los datos observados para evaluar el ajuste del modelo.

El gráfico muestra que la media posterior (línea gris) sigue de cerca los datos reales, y los datos se encuentran casi en su totalidad dentro del intervalo de credibilidad del 95% (líneas púrpuras), lo que indica un buen ajuste del modelo. Habiendo validado el modelo, el siguiente paso lógico es utilizarlo para predecir valores futuros.

2.3 Selección del Orden del Modelo  con AIC y BIC

Aunque nuestro modelo AR(2) se ajusta bien a los datos simulados, en un escenario del mundo real no conoceríamos el orden verdadero a priori. Ahora entramos en una fase crucial de la validación del modelo: ¿cómo defendemos nuestra elección de p=2 frente a alternativas como p=1 o p=5? Esta no es una decisión arbitraria; es un compromiso fundamental entre capturar la señal (ajuste) y modelar el ruido (complejidad). El AIC y el BIC son nuestras herramientas de principio para navegar este compromiso.

El Criterio de Información de Akaike (AIC) y el Criterio de Información Bayesiano (BIC) son dos de las herramientas más utilizadas para este propósito. Sus fórmulas son:

* AIC = 2*p + n*log(R / (n-p))
* BIC = log(n)*p + n*log(R / (n-p))

Aquí, p es el orden del modelo, n es el número de observaciones, y R es la suma de los residuos al cuadrado. Ambos criterios penalizan la complejidad del modelo (el primer término) y premian el buen ajuste (el segundo término). La principal diferencia es que el BIC impone una penalización más fuerte a la complejidad (log(n)*p vs 2*p), por lo que tiende a seleccionar modelos más simples (más parsimoniosos). La regla de decisión es elegir el orden p que minimiza el valor del criterio.

A continuación, se muestra el código R para simular un proceso AR(2) con 100 observaciones y luego calcular y graficar el AIC y BIC para órdenes p desde 1 hasta 15.

Primero, simulamos los datos y configuramos las variables para el análisis.

## Simulate AR(2) data
set.seed(1)
AR.model = list(order = c(2, 0, 0), ar = c(0.5,0.4))
y.sample = arima.sim(n=100,model=AR.model,sd=0.1)

## Setup for model comparison
n.all=length(y.sample)
p.star=15
Y=matrix(y.sample[(p.star+1):n.all],ncol=1)
sample.all=matrix(y.sample,ncol=1)
n=length(Y)
p=seq(1,p.star,by=1)


A continuación, definimos una función para crear la matriz de diseño F para cualquier orden p dado. Esta función es crucial ya que asegura que todos los modelos se comparen sobre el mismo conjunto de n observaciones.

## Function to create the design matrix for a given p
design.mtx=function(p_cur){
    Fmtx=matrix(0,ncol=n,nrow=p_cur)
    for (i in 1:p_cur) {
        start.y=p.star+1-i
        end.y=start.y+n-1
        Fmtx[i,]=sample.all[start.y:end.y,1]
    }
    return(Fmtx)
}


Ahora, creamos una función que calcula AIC y BIC. Internamente, esta función utiliza design.mtx, calcula el estimador de mínimos cuadrados para los coeficientes (beta.hat), la suma de residuos al cuadrado (R), y finalmente aplica las fórmulas de los criterios.

## Function to calculate AIC and BIC for a given p
criteria.ar=function(p_cur){
    Fmtx=design.mtx(p_cur)
    beta.hat=chol2inv(chol(Fmtx%*%t(Fmtx)))%*%Fmtx%*%Y
    R=t(Y-t(Fmtx)%*%beta.hat)%*%(Y-t(Fmtx)%*%beta.hat)
    aic=2*p_cur+n*log(R/(n-p_cur))
    bic=log(n)*p_cur+n*log(R/(n-p_cur))
    result=c(aic,bic)
    return(result)
}


Finalmente, aplicamos la función a todos los órdenes de p de 1 a 15 y graficamos los resultados.

## Calculate and plot criteria
criteria=sapply(p,criteria.ar)
plot(p,criteria[1,],type='p',pch='a',col='red',xlab='AR order p',ylab='Criterion',
     ylim=c(min(criteria)-10,max(criteria)+10))
points(p,criteria[2,],pch='b',col='blue')


Nota: El código anterior genera un gráfico de dispersión que muestra los valores de AIC (rojo) y BIC (azul) para cada orden p de 1 a 15.

Como se observa en el gráfico, tanto el AIC (puntos 'a' en rojo) como el BIC (puntos 'b' en azul) alcanzan su valor mínimo en p=2. Esto indica que ambos criterios identificaron correctamente el orden verdadero del proceso simulado. Una vez que hemos seleccionado el orden apropiado, podemos proceder con confianza a la predicción de valores futuros.

2.4 Predicción a Futuro con Modelos AR

La predicción es una de las aplicaciones más importantes del análisis de series de tiempo. El enfoque bayesiano ofrece una ventaja significativa: en lugar de proporcionar una única estimación puntual para el futuro, genera una distribución de probabilidad completa para cada valor futuro. Esto nos permite cuantificar la incertidumbre asociada a nuestras predicciones.

El proceso de predicción a h pasos hacia adelante es secuencial o recursivo. Para predecir Y_{T+h}, necesitamos los valores de la serie en los instantes Y_{T+h-1}, Y_{T+h-2}, .... La regla clave es:

* Si T+h-j ≤ T, el valor Y_{T+h-j} es una observación conocida del conjunto de datos original.
* Si T+h-j > T, el valor Y_{T+h-j} es desconocido y debe ser reemplazado por y_{T+h-j}^{(s)}, el valor simulado en un paso anterior de la predicción para la s-ésima muestra posterior.

La siguiente función de R, y_pred_h_step, implementa este algoritmo. Para una muestra posterior s dada de los parámetros, la función itera h.step veces. En cada iteración, calcula la media de la predicción, genera un nuevo valor y.new a partir de la distribución Normal correspondiente, y actualiza el vector de rezagos y.cur para ser utilizado en la siguiente iteración.

## the prediction function
y_pred_h_step=function(h.step,s){
    phi.cur=matrix(phi.sample[s,],ncol=1)
    nu.cur=nu.sample[s]
    y.cur=c(y.sample[200],y.sample[199]) # Initialize with (y_T, y_{T-1})
    y.pred=rep(0,h.step)
    p=length(y.cur)
    for (i in 1:h.step) {
        mu.y=sum(y.cur*phi.cur)
        y.new=rnorm(1,mu.y,sqrt(nu.cur))
        y.pred[i]=y.new
        # Update lag vector: new value at the front, drop the last one
        y.cur=c(y.new,y.cur[-p])
    }
    return(y.pred)
}


Usando la función sapply, podemos ejecutar este proceso para cada una de nuestras 5,000 muestras posteriores, generando 5,000 trayectorias de predicción a 3 pasos.

set.seed(1)
y.post.pred.ahead=sapply(1:5000, function(s){y_pred_h_step(h.step=3,s=s)})

par(mfrow=c(1,3))
hist(y.post.pred.ahead[1,],freq=FALSE,xlab=expression(y[201]),main="")
lines(density(y.post.pred.ahead[1,]),type='l',col='red')
hist(y.post.pred.ahead[2,],freq=FALSE,xlab=expression(y[202]),main="")
lines(density(y.post.pred.ahead[2,]),type='l',col='red')
hist(y.post.pred.ahead[3,],freq=FALSE,xlab=expression(y[203]),main="")
lines(density(y.post.pred.ahead[3,]),type='l',col='red')


Nota: El código anterior genera tres histogramas que muestran las distribuciones predictivas posteriores para Y₂₀₁, Y₂₀₂, y Y₂₀₃.

Los histogramas resultantes representan las distribuciones predictivas posteriores para Y₂₀₁, Y₂₀₂ y Y₂₀₃. A partir de estas distribuciones, podemos calcular resúmenes numéricos como la media posterior y los intervalos de credibilidad del 95%.

summary.vec95=function(vec){
    c(unname(quantile(vec,0.025)),mean(vec),unname(quantile(vec,0.975)))
}
apply(y.post.pred.ahead,MARGIN=1,summary.vec95)


	Y₂₀₁	Y₂₀₂	Y₂₀₃
2.5%	-1.8859	-2.0504	-2.3962
Media	0.0715	0.0622	0.0770
97.5%	2.0706	2.1599	2.5287

Esta tabla resume nuestras predicciones. Para el primer paso adelante (Y₂₀₁), nuestra mejor estimación puntual es 0.0715, y tenemos un 95% de credibilidad de que el valor real se encontrará entre -1.8859 y 2.0706.

El modelo AR(p) es una herramienta potente, pero su supuesto fundamental es la estabilidad estructural, es decir, que la dinámica del proceso subyacente es constante en el tiempo. ¿Qué sucede cuando esta suposición se viola? Considere una serie financiera que se comporta con calma durante las operaciones normales pero se vuelve errática durante una crisis. Un único modelo AR no logrará capturar ambos regímenes. Para abordar esto, debemos mejorar nuestro conjunto de herramientas con modelos que tengan en cuenta explícitamente tales rupturas estructurales. Esto nos lleva al potente marco de los Modelos de Mezcla.

3.0 Modelos de Mezcla de AR para Series de Tiempo Complejas

3.1 Fundamentos y Formulación del Modelo de Mezcla

Un único modelo AR es insuficiente para series de tiempo que exhiben no linealidades o cambios de régimen, donde la dinámica subyacente de la serie cambia con el tiempo. Los modelos de mezcla de AR abordan este desafío al postular que la serie es generada por una combinación de K diferentes procesos AR, cada uno representando un "régimen" o "estado" distinto.

En este tutorial, nos centraremos en el modelo de mezcla de localización y escala de AR(p), una extensión flexible que permite que cada componente tenga su propia media y varianza. Este modelo se especifica de forma jerárquica:

* Distribución de y_t: La observación y_t se modela como una suma ponderada de K distribuciones Normales, donde cada Normal corresponde a un componente AR con su propia media (localización) y varianza (escala): y_t ~ Σ_{k=1}^{K} ω_k N(f_t^T β_k, ν_k)
* Variable Latente L_t: Para cada observación y_t, se introduce una variable de configuración latente L_t ∈ {1, ..., K}, que indica de cuál de los K componentes fue generada la observación.
* Distribuciones a Priori: Se definen priors para todos los parámetros del modelo:
  * Ponderaciones (ω): Siguen una distribución de Dirichlet: ω ~ Dir(a_1, ..., a_K).
  * Coeficientes AR (β_k): Cada vector de coeficientes β_k sigue una distribución Normal multivariada: β_k ~ N(m_0, ν_k C_0).
  * Varianzas (ν_k): Cada varianza ν_k sigue una distribución Inversa-Gamma: ν_k ~ IG(n_0/2, d_0/2).

La distribución posterior completa, p(ω, β, ν, L | y), es compleja. Sin embargo, podemos derivar las distribuciones condicionales completas para cada parámetro, que forman la base de un algoritmo de Muestreo de Gibbs para la inferencia posterior:

* Para ω: La condicional completa es una distribución de Dirichlet: ω | ... ~ Dir(a_1 + Σ 1(L_t=1), ..., a_K + Σ 1(L_t=K))
* Para L_t: La probabilidad de que la observación t pertenezca al componente k es proporcional a la verosimilitud de la observación bajo ese componente, ponderada por el peso del componente: p(L_t = k | ...) ∝ ω_k N(y_t | f_t^T β_k, ν_k)
* Para ν_k y β_k: Para cada componente k, las condicionales completas son análogas a las de un modelo AR simple, utilizando solo los datos asignados a ese componente. ν_k | ... ~ IG(...) β_k | ... ~ N(...)

Estas distribuciones condicionales nos permiten construir un Muestreador de Gibbs, un algoritmo MCMC que muestrea iterativamente cada parámetro de su condicional completa para generar muestras de la distribución posterior conjunta.

3.2 Implementación del Muestreador de Gibbs en R

Esta sección guía a través de la implementación de un Muestreador de Gibbs en R para ajustar un modelo de mezcla de localización y escala AR(2) a datos simulados.

Simulación de Datos

Primero, generamos 200 observaciones de una mezcla de tres procesos AR(2) distintos.

y=c(-1,0,1)
for (i in 4:200) {
    set.seed(i)
    U=runif(1)
    if(U<=0.5){
        y.new=rnorm(1,0.1*y[i-1]+0.1*y[i-2],0.25)
    }else if(U>0.8){
        y.new=rnorm(1,0.3*y[i-1]+0.5*y[i-2],0.25)
    }else{
        y.new=rnorm(1,0.4*y[i-1]-0.5*y[i-2],0.25)
    }
    y=c(y,y.new)
}


Configuración del Modelo

A continuación, cargamos las librerías necesarias, definimos las constantes del modelo (orden p, número de componentes K), creamos las matrices de datos y especificamos los hiperparámetros a priori.

library(MCMCpack)
library(mvtnorm)

p=2 ## order of AR process
K=3 ## number of mixing component
Y=matrix(y[3:200],ncol=1)
Fmtx=matrix(c(y[2:199],y[1:198]),nrow=2,byrow=TRUE)
n=length(Y)

## prior hyperparameters
m0=matrix(rep(0,p),ncol=1)
C0=10*diag(p)
n0=1
d0=1
a=rep(1,K)


Funciones de Muestreo

Implementamos las distribuciones condicionales completas como funciones separadas en R.

* sample_omega: Muestrea el vector de pesos ω de una distribución Dirichlet, basado en las asignaciones actuales de componentes L.cur.
* sample_L: Muestrea el vector completo de asignaciones L, llamando internamente a una función sample_L_one que asigna cada observación y_t a un componente k con una probabilidad proporcional a ω_k * N(y_t | ..., ν_k).
* sample_nu: Muestrea la varianza ν_k para un componente k. Filtra los datos asignados al componente k, calcula los parámetros de la posterior Inversa-Gamma, y extrae una muestra.
* sample_beta: Muestrea los coeficientes β_k para un componente k. De manera similar, filtra los datos, calcula los parámetros de la posterior Normal multivariada (que depende de ν_k), y extrae una muestra.

sample_omega=function(L.cur){
    n.vec=sapply(1:K, function(k){sum(L.cur==k)})
    rdirichlet(1,a+n.vec)
}

sample_L=function(y,x,beta.cur,omega.cur,nu.cur){
    sample_L_one=function(beta.cur,omega.cur,nu.cur,y.cur,Fmtx.cur){
        prob_k=function(k){
            beta.use=beta.cur[((k-1)*p+1):(k*p)]
            omega.cur[k]*dnorm(y.cur,mean=sum(beta.use*Fmtx.cur),sd=sqrt(nu.cur[k]))
        }
        prob.vec=sapply(1:K, prob_k)
        sample(1:K,1,prob=prob.vec/sum(prob.vec))
    }
    sapply(1:n, function(j){sample_L_one(beta.cur,omega.cur,nu.cur,y.cur=y[j,],Fmtx.cur=x[,j])})
}

sample_nu=function(k,L.cur){
    idx.select=(L.cur==k)
    n.k=sum(idx.select)
    if(n.k==0){
        d.k.star=d0
        n.k.star=n0
    }else{
        y.tilde.k=Y[idx.select,]
        Fmtx.tilde.k=Fmtx[,idx.select]
        e.k=y.tilde.k-t(Fmtx.tilde.k)%*%m0
        Q.k=t(Fmtx.tilde.k)%*%C0%*%Fmtx.tilde.k+diag(n.k)
        Q.k.inv=chol2inv(chol(Q.k))
        d.k.star=d0+t(e.k)%*%Q.k.inv%*%e.k
        n.k.star=n0+n.k
    }
    1/rgamma(1,shape=n.k.star/2,rate=d.k.star/2)
}

sample_beta=function(k,L.cur,nu.cur){
    nu.use=nu.cur[k]
    idx.select=(L.cur==k)
    n.k=sum(idx.select)
    if(n.k==0){
        m.k=m0
        C.k=C0
    }else{
        y.tilde.k=Y[idx.select,]
        Fmtx.tilde.k=Fmtx[,idx.select]
        e.k=y.tilde.k-t(Fmtx.tilde.k)%*%m0
        Q.k=t(Fmtx.tilde.k)%*%C0%*%Fmtx.tilde.k+diag(n.k)
        Q.k.inv=chol2inv(chol(Q.k))
        A.k=C0%*%Fmtx.tilde.k%*%Q.k.inv
        m.k=m0+A.k%*%e.k
        C.k=C0-A.k%*%Q.k%*%t(A.k)
    }
    rmvnorm(1,m.k,nu.use*C.k)
}


El Muestreador de Gibbs

Con las funciones de muestreo definidas, configuramos el MCMC (número de iteraciones, matrices para almacenar muestras, valores iniciales) y ejecutamos el bucle principal que llama secuencialmente a cada función de muestreo.

nsim=20000
## store parameters and set initial values
beta.mtx=matrix(0,nrow=p*K,ncol=nsim)
L.mtx=matrix(0,nrow=n,ncol=nsim)
omega.mtx=matrix(0,nrow=K,ncol=nsim)
nu.mtx=matrix(0,nrow=K,ncol=nsim) # Store component-specific variances

beta.cur=rep(0,p*K)
L.cur=rep(1,n)
omega.cur=rep(1/K,K)
nu.cur=rep(1,K) # Initialize a vector of variances

## Gibbs Sampler Loop
for (i in 1:nsim) {
    set.seed(i)
    omega.cur=sample_omega(L.cur)
    omega.mtx[,i]=omega.cur
    
    L.cur=sample_L(Y,Fmtx,beta.cur,omega.cur,nu.cur)
    L.mtx[,i]=L.cur
    
    nu.cur=sapply(1:K,function(k){sample_nu(k,L.cur)})
    nu.mtx[,i]=nu.cur
    
    beta.cur=as.vector(sapply(1:K, function(k){sample_beta(k,L.cur,nu.cur)}))
    beta.mtx[,i]=beta.cur
    
    if(i%%1000==0){ print(paste("Number of iterations:",i)) }
}


Análisis de Resultados

Finalmente, utilizamos las muestras posteriores (después de un período de burn-in) para generar predicciones dentro de la muestra y evaluar el ajuste del modelo, graficando la media posterior y el intervalo de credibilidad del 95%.

sample.select.idx=seq(10001,20000,by=1)
post.pred.y.mix=function(idx){
    k.vec.use=L.mtx[,idx]
    beta.use=beta.mtx[,idx]
    nu.use=nu.mtx[,idx]
    get.mean=function(s){
        k.use=k.vec.use[s]
        sum(Fmtx[,s]*beta.use[((k.use-1)*p+1):(k.use*p)])
    }
    get.sd=function(s){
        k.use=k.vec.use[s]
        sqrt(nu.use[k.use])
    }
    mu.y=sapply(1:n, get.mean)
    sd.y=sapply(1:n, get.sd)
    sapply(1:length(mu.y), function(k){rnorm(1,mu.y[k],sd.y[k])})
}
y.post.pred.sample=sapply(sample.select.idx, post.pred.y.mix)
summary.vec95=function(vec){
    c(unname(quantile(vec,0.025)),mean(vec),unname(quantile(vec,0.975)))
}
summary.y=apply(y.post.pred.sample,MARGIN=1,summary.vec95)
plot(Y,type='b',xlab='Time',ylab='',pch=16,ylim=c(-1.2,1.5))
lines(summary.y[2,],type='b',col='grey',lty=2,pch=4)
lines(summary.y[1,],type='l',col='purple',lty=3)
lines(summary.y[3,],type='l',col='purple',lty=3)
legend("topright",legend=c('Truth','Mean','95% C.I.'),lty=1:3,
col=c('black','grey','purple'),horiz = T,pch=c(16,4,NA))


Nota: El código anterior genera un gráfico que superpone la media posterior y el intervalo de credibilidad del 95% sobre los datos simulados para evaluar el ajuste del modelo de mezcla.

El gráfico demuestra que el modelo de mezcla se ajusta bien a los datos simulados, capturando su dinámica compleja. El siguiente paso es determinar de manera formal el número óptimo de componentes para la mezcla.

3.3 Selección del Número de Componentes  con DIC

Así como debemos seleccionar el orden p en un modelo AR, en un modelo de mezcla debemos seleccionar el número de componentes K. El Criterio de Información de Desviación (DIC) es una herramienta bayesiana diseñada para esta tarea, generalizando el concepto del AIC para modelos jerárquicos.

El DIC equilibra el ajuste del modelo con su complejidad. Su fórmula es:

DIC = -2 * log(p(y | θ_hat_bayes)) + 2 * p_DIC

Los componentes son:

* θ_hat_bayes: Es la media posterior de los parámetros del modelo, E_post(θ).
* log(p(y | θ_hat_bayes)): Es la log-verosimilitud evaluada en la media posterior, que mide el ajuste del modelo en su punto central.
* p_DIC: Es el "número efectivo de parámetros", que actúa como término de penalización por complejidad. Se calcula como: p_DIC = 2 * (log(p(y | θ_hat_bayes)) - E_post[log(p(y | θ))]) Donde E_post[log(p(y | θ))] es el promedio de la log-verosimilitud sobre todas las muestras de la posterior, aproximado vía Monte Carlo.

La lógica para calcular el DIC a partir de las muestras de la posterior en R es la siguiente. Primero, se define una función para calcular la log-verosimilitud de la mezcla para un conjunto de parámetros, asegurándose de que maneje un vector de varianzas nu (uno por componente).

# Function to calculate log-likelihood for one observation
cal_log_likelihood_mix_one=function(idx,beta,nu_vec,omega){
    norm.lik=rep(0,K)
    for (k.cur in 1:K) {
        mean.norm=sum(Fmtx[,idx]*beta[((k.cur-1)*p+1):(k.cur*p)])
        # Use the specific variance for component k
        norm.lik[k.cur]=dnorm(Y[idx,1],mean.norm,sqrt(nu_vec[k.cur]),log=FALSE)
    }
    log.lik=log(sum(norm.lik*omega))
    return(log.lik)
}

# Function to calculate total log-likelihood for all observations
cal_log_likelihood_mix=function(beta,nu_vec,omega){
    sum(sapply(1:n, function(idx){cal_log_likelihood_mix_one(idx=idx,beta=beta,nu_vec=nu_vec,omega=omega)}))
}

# Calculate posterior means for all parameters
sample.select.idx=seq(10001,20000,by=1) # Use post burn-in samples
beta.mix.bayes=rowMeans(beta.mtx[,sample.select.idx])
nu.mix.bayes=rowMeans(nu.mtx[,sample.select.idx]) # Vector of posterior mean variances
omega.mix.bayes=rowMeans(omega.mtx[,sample.select.idx])

# Log-likelihood at the posterior mean
log.lik.bayes.mix=cal_log_likelihood_mix(beta.mix.bayes,nu.mix.bayes,omega.mix.bayes)

# Average log-likelihood over all posterior samples
post.log.lik.mix=sapply(sample.select.idx, function(k){cal_log_likelihood_mix(beta.mtx[,k],nu.mtx[,k],omega.mtx[,k])})
E.post.log.lik.mix=mean(post.log.lik.mix)

# Calculate p_DIC and DIC
p_DIC.mix=2*(log.lik.bayes.mix-E.post.log.lik.mix)
DIC.mix=-2*log.lik.bayes.mix+2*p_DIC.mix


La estrategia consiste en encapsular este proceso en una función (model_comp_mix) que toma K como entrada, ajusta el modelo de mezcla y devuelve su DIC. Al ejecutar esta función para diferentes valores de K (por ejemplo, K=2, 3, 4, 5), se puede crear una tabla de comparación y seleccionar el modelo con el valor de DIC más bajo. Una vez seleccionado el número óptimo de componentes, podemos proceder a la predicción.

3.4 Predicción a Futuro con Modelos de Mezcla de AR

El proceso de predicción para modelos de mezcla extiende el de los modelos AR simples, añadiendo un paso para tener en cuenta la estructura de la mezcla. La predicción a h pasos futuros se realiza de forma secuencial para cada muestra posterior s.

El algoritmo para cada punto de tiempo futuro T+h y cada muestra posterior s consta de dos pasos clave:

1. Muestrear la Variable de Configuración Latente: Primero, se determina de qué componente provendrá la nueva observación muestreando L_{T+h}^{(s)} de una distribución Discreta con las probabilidades dadas por el vector de pesos posterior ω^{(s)}. L_{T+h}^{(s)} ~ Discrete(ω_1^{(s)}, ..., ω_K^{(s)})
2. Muestrear el Valor Futuro: Una vez seleccionado el componente (digamos, k = L_{T+h}^{(s)}), se muestrea el valor futuro y_{T+h}^{(s)} de una distribución Normal, utilizando los coeficientes β_k^{(s)} y la varianza ν_k^{(s)} correspondientes a ese componente. y_{T+h}^{(s)} ~ N( (f_{T+h}^{(s)})^T β_k^{(s)}, ν_k^{(s)} )

Al igual que en el modelo AR simple, la construcción del vector de diseño f_{T+h}^{(s)} es recursiva y debe utilizar valores previamente simulados si el rezago corresponde a un tiempo > T.

La siguiente función de R implementa este algoritmo de predicción. Para una muestra s de los parámetros, itera h.step veces. En cada iteración, primero muestrea el componente a usar (k.use), selecciona el vector de coeficientes beta y la varianza nu correspondientes, genera el nuevo valor y.new y actualiza el vector de rezagos y.cur para el siguiente paso.

y_pred_h_step_mix = function(h.step, s){
    # 1. Load the s-th posterior sample of parameters
    omega.cur = omega.mtx[,s]
    beta.cur = beta.mtx[,s]
    nu.cur = nu.mtx[,s]
    
    # 2. Initialize the lag vector with the last p observed data points
    y.cur = y[(length(y)):(length(y)-p+1)] # Initialize as (y_T, y_{T-1}, ...)
    y.pred = rep(0, h.step)
    
    # 3. Loop for h steps
    for (i in 1:h.step) {
        # Step 1: Sample the latent component
        k.use = sample(1:K, 1, prob = omega.cur)
        
        # Select corresponding parameters for the chosen component
        beta.use = beta.cur[((k.use-1)*p+1):(k.use*p)]
        nu.use = nu.cur[k.use]
        
        # Step 2: Sample the future value
        mu.y = sum(y.cur * beta.use)
        y.new = rnorm(1, mu.y, sqrt(nu.use))
        
        y.pred[i] = y.new
        
        # Update the lag vector for the next iteration
        y.cur = c(y.new, y.cur[-p])
    }
    return(y.pred)
}


4.0 Conclusión del Tutorial

Este informe ha proporcionado un tutorial técnico completo sobre la implementación de modelos autorregresivos (AR) y modelos de mezcla de AR desde una perspectiva bayesiana. Hemos cubierto el proceso completo, desde la formulación teórica y la inferencia bayesiana (usando análisis conjugado para el modelo AR y un Muestreador de Gibbs para el modelo de mezcla), pasando por la selección de modelos mediante criterios formales (AIC, BIC y DIC), hasta la generación de predicciones a futuro que cuantifican la incertidumbre.

La reflexión final subraya la utilidad de estos modelos en el análisis de series de tiempo. El modelo AR simple es una herramienta robusta y fundamental para series estacionarias, mientras que el modelo de mezcla de AR ofrece la flexibilidad necesaria para capturar dinámicas más complejas, como cambios de régimen o no linealidades. La elección entre un modelo y otro debe estar guiada tanto por la exploración inicial de los datos como por los resultados de los criterios de comparación de modelos, que equilibran formalmente el ajuste y la complejidad.

Finalmente, es importante reconocer que el campo del análisis de series de tiempo es vasto. Los modelos discutidos aquí pueden extenderse de varias maneras para abordar estructuras de datos aún más complejas. Posibles extensiones incluyen los modelos de media móvil autorregresiva (ARMA) o los modelos con cambio de régimen de Markov (Markov-Switching), que imponen una estructura de dependencia temporal en las transiciones de régimen. Estos temas avanzados ofrecen un camino para continuar el aprendizaje y profundizar en el fascinante mundo del modelado de series de tiempo.
