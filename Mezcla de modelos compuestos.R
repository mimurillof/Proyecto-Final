# Paso 1: Cargar librerías y datos
library(MCMCpack)
library(mvtnorm) # Necesaria para rmvnorm

# Cargar los datos desde el archivo earthquakes.txt
# Asegúrate de que el archivo esté en tu directorio de trabajo
earthquakes <- read.table("earthquakes.txt", header = TRUE)

# Paso 2: Definir variables globales necesarias para la función
y <- earthquakes$Quakes   # Vector de datos de series de tiempo
n.all <- length(y)        # Longitud total de la serie (T)
p <- 2                    # Orden del proceso AR(p). Se establece en 2.


# Paso 3: La función de modelado (con Fmtx corregido internamente)
# No es necesario cambiar la lógica interna, solo cómo se llama
model_comp_mix=function(tot_num_comp){
  
  ## hyperparameters
  m0=matrix(rep(0,p),ncol=1)  ## p es el orden del proceso AR
  C0=10*diag(p)
  C0.inv=solve(C0)
  n0=0.02
  d0=0.02
  K=tot_num_comp  ## Número de componentes de la mezcla
  a=rep(1,K)
  
  # Definición de Y y Fmtx (corregido)
  Y=matrix(y[(p+1):n.all],ncol=1)  # y_{p+1:T}
  n=length(Y)
  
  # Construcción corregida y más clara de la matriz de diseño F (Fmtx)
  # Fila 1: y_{t-1}, Fila 2: y_{t-2}
  Fmtx <- rbind(y[p:(n.all - 1)], y[1:(n.all - p)])
  
  
  ## Funciones del Muestreador de Gibbs (sin cambios)
  
  sample_omega=function(L.cur){
    n.vec=sapply(1:K, function(k){sum(L.cur==k)})
    rdirichlet(1,a+n.vec)
  }
  
  sample_L_one=function(beta.cur,omega.cur,nu.cur,y.cur,Fmtx.cur){
    prob_k=function(k){
      beta.use=beta.cur[((k-1)*p+1):(k*p)]
      omega.cur[k]*dnorm(y.cur,mean=sum(beta.use*Fmtx.cur),sd=sqrt(nu.cur))
    }
    prob.vec=sapply(1:K, prob_k)
    L.sample=sample(1:K,1,prob=prob.vec/sum(prob.vec))
    return(L.sample)
  }
  
  sample_L=function(y,x,beta.cur,omega.cur,nu.cur){
    L.new=sapply(1:n, function(j){sample_L_one(beta.cur,omega.cur,nu.cur,y.cur=y[j,],Fmtx.cur=x[,j])})
    return(L.new)
  }
  
  sample_nu=function(L.cur,beta.cur){
    n.star=n0+n+p*K
    err.y=function(idx){
      L.use=L.cur[idx]
      beta.use=beta.cur[((L.use-1)*p+1):(L.use*p)]
      err=Y[idx,]-sum(Fmtx[,idx]*beta.use)
      return(err^2)
    }
    err.beta=function(k.cur){
      beta.use=beta.cur[((k.cur-1)*p+1):(k.cur*p)]
      beta.use.minus.m0=matrix(beta.use,ncol=1)-m0
      t(beta.use.minus.m0)%*%C0.inv%*%beta.use.minus.m0
    }
    
    d.star=d0+sum(sapply(1:n,err.y))+sum(sapply(1:K,err.beta))
    1/rgamma(1,shape=n.star/2,rate=d.star/2)
  }
  
  
  sample_beta=function(k,L.cur,nu.cur){
    idx.select=(L.cur==k)
    n.k=sum(idx.select)
    if(n.k==0){
      m.k=m0
      C.k=C0
    }else{
      y.tilde.k=matrix(Y[idx.select,], ncol=1) # Asegurar que siga siendo matriz
      Fmtx.tilde.k=matrix(Fmtx[,idx.select], nrow=p) # Asegurar que siga siendo matriz
      e.k=y.tilde.k-t(Fmtx.tilde.k)%*%m0
      Q.k=t(Fmtx.tilde.k)%*%C0%*%Fmtx.tilde.k+diag(n.k)
      Q.k.inv=chol2inv(chol(Q.k))
      A.k=C0%*%Fmtx.tilde.k%*%Q.k.inv
      m.k=m0+A.k%*%e.k
      C.k=C0-A.k%*%Q.k%*%t(A.k)
    }
    
    rmvnorm(1,m.k,nu.cur*C.k)
  }
  
  nsim=20000
  
  ## Almacenamiento de parámetros
  beta.mtx=matrix(0,nrow=p*K,ncol=nsim)
  L.mtx=matrix(0,nrow=n,ncol=nsim)
  omega.mtx=matrix(0,nrow=K,ncol=nsim)
  nu.vec=rep(0,nsim)
  
  ## Valores iniciales
  beta.cur=rep(0,p*K)
  L.cur=rep(1,n)
  omega.cur=rep(1/K,K)
  nu.cur=1
  
  ## Muestreador de Gibbs
  for (i in 1:nsim) {
    set.seed(i)
    
    omega.cur=sample_omega(L.cur)
    omega.mtx[,i]=omega.cur
    
    L.cur=sample_L(Y,Fmtx,beta.cur,omega.cur,nu.cur)
    L.mtx[,i]=L.cur
    
    nu.cur=sample_nu(L.cur,beta.cur)
    nu.vec[i]=nu.cur
    
    beta.cur=as.vector(sapply(1:K, function(k){sample_beta(k,L.cur,nu.cur)}))
    beta.mtx[,i]=beta.cur
    
    if(i%%5000==0){
      # Mensaje de progreso
      print(paste("Completadas", i, "iteraciones para K =", K))
    }
  }
  
  ## Cálculo del DIC
  cal_log_likelihood_mix_one=function(idx,beta,nu,omega){
    norm.lik=rep(0,K)
    for (k.cur in 1:K) {
      mean.norm=sum(Fmtx[,idx]*beta[((k.cur-1)*p+1):(k.cur*p)])
      norm.lik[k.cur]=dnorm(Y[idx,1],mean.norm,sqrt(nu),log=FALSE)
    }
    log.lik=log(sum(norm.lik*omega))
    return(log.lik)
  }
  
  cal_log_likelihood_mix=function(beta,nu,omega){
    sum(sapply(1:n, function(idx){cal_log_likelihood_mix_one(idx=idx,beta=beta,nu=nu,omega=omega)}))
  }
  
  sample.select.idx=seq(10001,20000,by=1)
  
  beta.mix=rowMeans(beta.mtx[,sample.select.idx])
  nu.mix=mean(nu.vec[sample.select.idx])
  omega.mix=rowMeans(omega.mtx[,sample.select.idx])
  
  log.lik.bayes.mix=cal_log_likelihood_mix(beta.mix,nu.mix,omega.mix)
  
  post.log.lik.mix=sapply(sample.select.idx, function(k){cal_log_likelihood_mix(beta.mtx[,k],nu.vec[k],omega.mtx[,k])})
  E.post.log.lik.mix=mean(post.log.lik.mix)
  
  p_DIC.mix=2*(log.lik.bayes.mix-E.post.log.lik.mix)
  
  DIC.mix=-2*log.lik.bayes.mix+2*p_DIC.mix
  
  return(DIC.mix)
}

# Paso 4: Ejecutar la función para K = 2, 3, 4, 5 y mostrar los resultados
# Esto puede tardar varios minutos en completarse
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