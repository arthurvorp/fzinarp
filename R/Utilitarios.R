
#' @importFrom gamlss.dist rPIG dPIG
#' @importFrom VGAM dzinegbin dzipois
#' @importFrom stats dbinom dnbinom dpois rbinom rnbinom rpois qnbinom qpois acf pacf ts.plot optim var
#' @importFrom graphics barplot legend par points segments
#' @importFrom progress progress_bar


#initially, we presented some auxiliar functions that will be
#necessary to execute the EM algorithm.

#####################################################################
############################ ZIPIG DENSITY ##########################
#####################################################################

#a error occur when the pig and zipig density is calculated for x<0 zero by means of
#dPIG and dZIPIG function, then we proposed the dpig and dzipig function. The dpig and dzipig
#functions are equal zero when elements of vector x is less than zero, and
#they are equal pig and zipig density, respectively, when these elements is greater than
#zero or equal zero.


dpig=function(x,mu,sigma)
{
  phi=1/sigma

  #initially, we consider that all the values of the dpig function are zero.
  y=rep(0,length(x))

  #Then, we replace the zero values by the values of the ZIPIG density when x>=0.
  if(any(x>=0))
  {
    pos=which(x>=0)
    y[pos]=dPIG(x[pos],mu=mu,sigma=1/phi)
  }

  return(y)
}

dzipig=function(x,mu,sigma,nu)
{
  phi=1/sigma

  #initially, we consider that all the values of the dzipig function are zero.
  y=rep(0,length(x))

  #Then, we replace the zero values by the value of the ZIPIG density when x>=0.
  if(any(x>=0))
  {
    pos=which(x>=0)
    y[pos]=nu*(x[pos]==0)+(1-nu)*dpig(x[pos],mu=mu,sigma=1/phi)
  }

  return(y)
}

#####################################################################
########################## ZERO INFLATED DENSITY ####################
#####################################################################
#this function returns the probability vector of the zero inflated probability function.
#r is equal rho.
#th is equal lambda, if the innovations follow ZIP distribution, and th is equal
#the vector (mu,phi), if the innovations follow ZINB or ZIPIG distribution.
#family: poisson, negative binomial (NB) or PIG.

dzi=function(z,r,th,family)
{
  if(family=="Pois") return( dzipois(z,th,r) )
  if(family=="NB") return( dzinegbin(z,pstr0=r,munb=th[1],size=th[2]) )
  if(family=="PIG") return( dzipig(z,mu=th[1],sigma=1/th[2],nu=r) )
}

##############################################################################
######################## density of sum of two r.v.'s ########################
##############################################################################
#this function returns the probabilities of the distribution of the sum X+Y, where X and Y are
#independent non negative integer r.v.
#arguments:
#x: x is the vector of size k1+1 (k1 is arbitrary) of the probabilities of the r.v. X,
#that is, x is equal (P(X=0),P(X=1),...,P(X=k1)).
#y: y is the vector of size k2+1 (k2 is arbitrary) of the probabilities of the r.v. Y,
#that is, y is equal (P(Y=0),P(Y=1),...,P(Y=k2)).
#top: top is the greatest probability that will be calculate of the r.v. X+Y.
#Thus, the probabilities that convolution function will compute will are
#P(X+Y=0), P(X+Y=1), ...., P(X+Y=top).

#Then, let be sxy the greatest value that X+Y can take, the convolution function
#returns the vector ( P(X+Y=0), P(X+Y=1), ...., P(X+Y=top) ), if top<=sxy, and
#( P(X+Y=0), P(X+Y=1), ...., P(X+Y=sxy) ), if top>sxy.

convolution=function(x,y,top)
{
  prob=vector() #prob will be the probabilities P(X+Y=0), P(X+Y=1), ...., P(X+Y=top),
  #or P(X+Y=0), P(X+Y=1), ...., P(X+Y=sxy).
  n_x=length(x); n_y=length(y); sxy=length(x)+length(y)-2
  x=c(x,rep(0,n_y)); y=c(y,rep(0,n_x))
  TOP=min(sxy+1,top+1)
  for(i in 1:TOP)
  {
    prob[i]=sum( x[1:i]*y[i-0:(i-1)] ) #prob[i]=P(X+Y=i-1)
  }
  return(prob)
}

#n=1e6
#x=rbinom(0:n,5,0.7)
#y=rbinom(0:n,10,0.3)
#round(prop.table(table(x+y)),3)
#round(convolution(dbinom(0:5,5,0.7),dbinom(0:10,10,0.3),20),3)

######################################################################
######################## sum of Binomials r.v.'s #####################
######################################################################

#this function calculates the probabilities of the sum of Binomials r.v.'s

#z: the vector of points which the function will returns the probabilities.
#n: the vector of parameters n of the r.v.'s Binomials.
#pr: the vector of parameters p of the r.v.'s Binomials.

#Let X1,...,Xn r.v.'s with Bin(n[1],pr[1]),...,Bin(n[p],...,pr[p]) distribution,
#respectively. The function below computes first the density of X1, then the
#density of X1+X2, applying the convolution of X1 and X2 by means of convolution
#function, and so the density of X1+X2+X3, applying the convolution of X1+X2 and
#X3, and so on.

dsumbin=function(z,n,pr)
{
  if( any(n<0) ) return(rep(0,length(z)))

  p=length(n)

  cv=dbinom(0:n[1],n[1],pr[1]) #density of X1

  if(p>1)
  {
    for(i in 2:p)
    {
      d_bin=dbinom(0:n[i],n[i],pr[i]) #density of Xi
      cv=convolution(cv,d_bin,max(z)) #convolution of X1+...+X(i-1) and Xi
    }
  }
  #Let Sn=X1+...+Xn and supp_Sn=n[1]+...+n[p] the support of Sn, then note that
  #cv is now the vector P(Sn=0),...,P(Sn=v), where v=min(supp_Sn,max(z)).
  if(max(z)>sum(n)) cv=c(cv, rep(0,max(z)-sum(n)) )
  #now, cv is P(Sn=0),...,P(Sn=max(z))

  if(any(z<0))
  {
    pos=which(z<0)
    z[pos]=0
    cv=cv[z+1]
    cv[pos]=0
  } else {
    cv=cv[z+1] # extracts the specific probabilities for the values specified in 'z' (shift +1 beccause of R 1-based indexing)
  }

  return(cv)

}

#n=c(3,4,7)
#p=c(0.5,0.7,0.3)
#x=vector()
#for(i in 1:1e5) x[i]=rbinom(1,n[1],p[1])+rbinom(1,n[2],p[2])+rbinom(1,n[3],p[3])
#round(prop.table(table(x)),3)

#round(dsumbin(0:40,n,p),3)

#####################################################################
######################## transition probability (ZI-INAR(p)) ########
#####################################################################

#it returns transition probabilities of the ZI-INAR(p) process of the state ylast to z

#arguments:

#z: next state.
#ylast: current state.
#a: alpha parameter.
#th: it is the same of the dzi function.
#family: Pois, negative binomial (NB) or PIG.

#remark: the notation ylast, a, th and familiy will be use over this program.

dprob_trans=function(z,ylast,a,r,th,family)
{
  if( any(ylast<0) ) return(rep(0,length(z)))

  top=max(z,sum(ylast),0)

  pr1=dsumbin(0:top,ylast,a)
  pr2=dzi(0:top,r,th,family)

  prob=convolution(pr1,pr2,max(z,0))

  if(any(z<0))
  {
    pos=which(z<0)
    z[pos]=0
    prob=prob[z+1]
    prob[pos]=0
  } else {
    prob=prob[z+1]
  }

  return(prob)
}

#z=0:10
#ylast=c(2,4,1)
#a=c(0.3,0.2,0.1)
#r=0.5
#th=c(2,1)
#family="NB"

#x=vector()
#for(i in 1:1e6) x[i]=rbinom(1,ylast[1],a[1])+rbinom(1,ylast[2],a[2])+
#                      rbinom(1,ylast[3],a[3])+rzinegbin(1,size=th[2],mu=th[1],pstr0=r)
#round(prop.table(table(x)),3)

#round(dprob_trans(z,ylast,a,r,th,family),3)

#####################################################################
##################### Conditional log-likelihood ####################
#####################################################################

#It retuns the conditional log-likelihood function of the ZI-INAR(p)
#process.

loglike=function(y,a,r,th,family,p)
{
  n=length(y)

  if(th[length(th)]>0) #it is necessary to avoid wearing messenges in BFGS
  {
    L=sum(log(sapply((p+1):n,
                     function(t){dprob_trans(y[t],y[(t-1):(t-p)],a,r,th,family)})))
  } else {
    L=-1e20
  }

  return(L)
}

#####################################################################
####################### Complete log-likelihood #####################
#####################################################################

############################# Matrix of betas

#this function returns the matrix of betas.

BETA=function(beta)
{
  p=length(beta)
  A=matrix(NA,nrow=p,ncol=p)
  for(i in 1:p)
  {
    A[i,]=rep(beta[i],p)
  }
  diag(A)=1
  return(A)
}

############################ complete log-likelihood function

#this function computes the complete log-likelihood function proportional
#to alpha.

#stsum: it is the vector of length p defined by st[p+1,i]+...+st[n,i], for i=1,...,p.
#ytstsum: it is the vector of length p defined by
#(y[(p+1)-i]-st[p+1,i])+...+(y[n-i]-st[n,i]), for i=1,...,p.
#beta: vector of parameters beta.

loglike_complete=function(stsum,ytstsum,beta)
{
  if(any(beta>=1) || any(beta<0))
  {
    Q=-1e20
  } else {
    A=BETA(beta)
    alpha=solve(A)%*%beta

    Q=sum(stsum*log(alpha))+sum(ytstsum*log(1-alpha))
  }
  return(Q)
}

###############################################################################
################ distribution of (S[t,j]|Y[t(-p)]=y[t(-p)]) ###################
###############################################################################

#it returns the numerator of the probability P(S[t,j]=s[t,j]|Y[t(-p)]=y[t(-p)]),
#that is, the denominator given by P(Y[t]=y[t]|Y[t(-p)]=y[t(-p)]) is ignored.
#top is the minimum value between y[t],...,y[t-i].

#as mentioned previously, a, r and th are the parameters of the process.
#family: Pois, negative binomial (NB) or PIG.

fst_propto=function(y,t,j,a,r,th,family)
{
  p=length(a)

  yt=y[t]
  ylast=y[(t-1):(t-p)]

  top=min(yt,ylast[j])

  bin=dsumbin(0:top,ylast[j],a[j])

  if(p>1)
  {
    inov=dprob_trans(yt-0:top,ylast[-j],a[-j],r,th,family)
  } else {
    inov=dzi(yt-0:top,r,th,family)
  }

  fst=bin*inov

  return(fst)
}

#####################################################################
######################## distribution of (B[t]*S[t,j]|y[t(-p)]) ########
#####################################################################

#it returns the numerator of the probability P(Bt*S[t,j]=k|Y[t(-p)]=y[t(-p)]),
#that is, the denominator given by P(Y[t]=y[t]|Y[t(-p)]=y[(-p)])
#is ignored. top is the minimum value between y[t] and y[t(-p)].

fbtst_propto=function(y,t,j,a,r,th,family)
{
  fbtst=(1-r)*fst_propto(y,t,j,a,0,th,family)
  return(fbtst)
}

#####################################################################
############################ expectation ############################
#####################################################################

#this function returns the expectation of the non-negative integer r.v. with probability
#function f

expectation=function(f)
{
  n=length(f)-1
  E=sum(0:n*f)
  return(E)
}

###################################################################
######################### LATENT (PIG) ###########################
###################################################################

#####################################################################
################ distribution of S[t,1]+...+S[t,p]|y ################
#####################################################################

#it returns the numerator of the probability
#P(S[t,1]+...+S[t,p]=s|y), that is, the denominator given by
#P(Y[t]=y[t]|Y[t(-p)]=y[t(-p)]) is ignored. top is the minimum value
#between y[t],...,y[t-i].

fstsum_propto=function(y,t,a,r,th,family)
{
  p=length(a)

  yt=y[t]
  ylast=y[(t-1):(t-p)]

  top=min(yt,sum(ylast))

  bin=dsumbin(0:top,ylast,a)
  inov=dzi(yt-0:top,r,th,family)

  fstsum=bin*inov

  return(fstsum)
}

#####################################################################
################ Expectation of Bt*Zt|y and Bt/St|y ##############
#####################################################################

#this function returns the expectations E(Bt*Zt|y[t],ty[t-1]) and E(Bt/Zt|y[t],ty[t-1])

#fstsum_p: fstsum_p is a list of vectors, where fst[[t]] is the numerator of the
#probability function of the r.v. St|Y[t(-p)]=y[t(-p)], which will be obtained in EM algorithm.
#y_obs: it is y[p+1],...,y[n].

expectation_EZ=function(fstsum_p,y_obs,t,r,mu,phi)
{
  fstsum_p=unlist(fstsum_p[[t]])
  top=length(fstsum_p)-1
  st=0:top

  #expectation E(Bt*Zt|St=st,Y[t(-p)]=y[t(-p)])
  Ez=(1-r)*(y_obs[t]-st+1)/mu*dpig(y_obs[t]-st+1,mu=mu,sigma=1/phi)/
    dzipig(y_obs[t]-st,mu=mu,sigma=1/phi,nu=r)

  vt=(y_obs[t]-st)+1*(y_obs[t]==st) #this is necessary to avoid 0/0 in the next expression

  #expectation E(Bt/Zt|St=st,Y[t(-p)]=y[t(-p)])
  Ezinv=(y_obs[t]>st)*mu/vt*dpig(y_obs[t]-st-1,mu,1/phi)/
    dpig(y_obs[t]-st,mu,1/phi)+
    (y_obs[t]==st)*(sqrt(phi*(phi+2*mu))+1)/phi*
    (1-r)*dpig(0,mu=mu,sigma=1/phi)/dzipig(0,mu=mu,sigma=1/phi,nu=r)

  E1=sum(Ez*fstsum_p) #numerator of the expectation E(Bt*Zt|y)
  E2=sum(Ezinv*fstsum_p) #numerator of the expectation E(Bt/Zt|y)

  return(c(E1,E2))
}

#######################################
###### ZINARP SAMPLE GENERATOR #######

## First, we define the densities of the available distributions

# For Poisson, we use R native "dpois(x, lambda)"

# For Negative Binomial, we use "dnbinom(x, mu = 'location parameter', size = 'dispersion parameter')"

# For Poisson Inverse Gaussian
# gamlss::dPIG(x, mu = 'location parameter', sigma = '1/phi'), phi is the dispersion parameter



## Now, for the zero inflated versions of those distributions

### ZERO INFLATED POISSON
## n = sample size
## lambda = Poisson parameter (location)
## rho = Zero inflated parameter (probability of structural zeros)
rzip <- function(n, lambda, rho=0){

  if(rho < 0 || rho > 1){
    stop("rho must be between 0 and 1")
  }
  if(lambda < 0){
    stop("lambda must be non-negative")
  }

  z <- rbinom(n, 1, prob=rho)
  sample <- rpois(n, lambda)
  sample[z==1] <- 0
  return(sample)
}


### ZERO INFLATED NEGATIVE BINOMIAL
## n = sample size
## mu = location parameter
## phi = dispersion parameter
## rho = Zero inflated parameter (probability of structural zeros)
rzinb <- function(n, mu, phi, rho=0){

  if(rho < 0 || rho > 1){
    stop("rho must be between 0 and 1")
  }
  if(mu < 0){
    stop("mu must be non-negative")
  }
  if(phi <= 0){
    stop("phi must be positive")
  }

  z <- rbinom(n, 1, prob=rho)
  sample <- rnbinom(n, mu = mu, size = phi)
  sample[z==1] <- 0
  return(sample)
}


### ZERO INFLATED POISSON INVERSE GAUSSIAN
## n = sample size
## mu = location parameter
## phi = dispersion parameter
## rho = Zero inflated parameter (probability of structural zeros)
rzipig <- function(n, mu, phi, rho=0){

  if(rho < 0 || rho > 1){
    stop("rho must be between 0 and 1")
  }
  if(mu < 0){
    stop("mu must be non-negative")
  }
  if(phi <= 0){
    stop("phi must be positive")
  }

  z <- rbinom(n, 1, prob=rho)
  sample <- rPIG(n, mu = mu, sigma = 1/phi)
  sample[z==1] <- 0
  return(sample)
}




########## MAIN FUNCTION #############

# Arguments:

# n = length of the time series
# alpha = vector of autoregressive parameters
# par = parameters of the chosen distribution;
#   if Poisson or ZIP, par = lambda;
#   if NB, ZINB, PIG or ZIPIG, par = c(mu,phi).
# rho = zero inflated parameter (probability of structural zeros)
# family = distribution of the innovations.
#   Must be "Pois" for Poisson, "NB" for Negative Binomial
#   or "PIG" for Poisson Inverse Gaussian

rzinarp=function(n,alpha,par,rho,family)
{

  n_neg=100      # number of the initial values that will be disregarded
  p=length(alpha)
  muy=par[1]*(1-rho)/(1-sum(alpha)) # expected value of Y_t

  y=vector()
  S=matrix(NA,nrow=n+n_neg,ncol=p)
  y[1:p]=round(muy) # first p values initialized as the expected value

  if(family=="Pois") w=rzip(n+n_neg,par,rho)
  if(family=="NB") w=rzinb(n+n_neg,mu=par[1],phi=par[2],rho=rho)
  if(family=="PIG") w=rzipig(n+n_neg,mu=par[1],phi=par[2],rho=rho)

  for(i in (p+1):(n+n_neg))
  {
    # sum(S[i,]) represents the remaining elements of the process
    # w represents the innovation
    S[i,]=rbinom(p,y[(i-1):(i-p)],alpha)
    y[i]=sum(S[i,])+w[i]
  }

  y=y[-(1:n_neg)]
  w=w[-(1:n_neg)]


  return(y)

}


#### CORRECTION

rzinar=function(n,alpha,mu,phi=NULL,rho=0,family)
{
  n_neg=100      # number of the initial values that will be disregarded
  p=length(alpha)
  muy=mu*(1-rho)/(1-sum(alpha)) # expected value of Y_t

  y=vector()
  S=matrix(NA,nrow=n+n_neg,ncol=p)
  y[1:p]=round(muy) # first p values initialized as the expected value

  if(family=="Pois") w=rzip(n+n_neg,mu,rho)
  if(family=="NB") w=rzinb(n+n_neg,mu=mu,phi=phi,rho=rho)
  if(family=="PIG") w=rzipig(n+n_neg,mu=mu,phi=phi,rho=rho)

  for(i in (p+1):(n+n_neg))
  {
    # sum(S[i,]) represents the remaining elements of the process
    # w represents the innovation
    S[i,]=rbinom(p,y[(i-1):(i-p)],alpha)
    y[i]=sum(S[i,])+w[i]
  }

  y=y[-(1:n_neg)]
  w=w[-(1:n_neg)]


  return(y)

}

### Some useful plots to explore a given Zinar(p) process
exp_zinarp <- function(x){
  if (sum(x%%1 != 0) > 0 | sum(x < 0) > 0) {
    stop("x must be a ZINAR(p) process.")
  }
  df <- data.frame(values = x)
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mfrow = c(2, 2))
  stats::ts.plot(df$values, main = "Time Series Plot", gpars = list(xlab = "Time",
                                                                    ylab = "Value"))
  graphics::barplot(table(x)/length(x), xlab = "Values", ylab = "Relative Frequency",
                    ylim = c(0, max(table(x)/length(x)) + 0.1), main = "Bar plot")
  stats::acf(x, main = "ACF")
  stats::pacf(x, main = "PACF")
}


est_phi <- function(dados){

  n <- length(dados)
  mu_hat <- mean(dados)
  var_hat <- var(dados)

  # Moments Method
  phi_inicial <- (mu_hat^2) / (var_hat - mu_hat)
  if (is.na(phi_inicial) || phi_inicial <= 0) {
    phi_inicial <- 0.1
  }

  log_lik_phi <- function(log_phi) {
    phi <- exp(log_phi)
    ll <- sum(lgamma(dados + phi) - lgamma(phi)) +
      n * phi * log(phi) -
      sum((dados + phi) * log(mu_hat + phi))
    return(-ll)
  }

  resultado_otim <- optim(
    par = log(phi_inicial),
    fn = log_lik_phi,
    method = "BFGS",
    hessian = TRUE
  )

  phi_emv <- exp(resultado_otim$par)

  return(phi_emv)
}

comp <- function(x, mu = NULL, phi = NULL){
  if(is.null(mu)) {
    mu <- mean(x)
  }

  if(is.null(phi)) {
    phi <- est_phi(x)
  }

  max_x <- max(x)
  upper <- max(
    qpois(0.95, lambda = mu),
    qnbinom(0.95, mu = mu, size = phi),
    max_x
  )
  vals <- 0:upper

  obs_freq <- table(factor(x, levels = vals)) / length(x)

  pois_prob <- dpois(vals, lambda = mu)
  nb_prob <- dnbinom(vals, size = phi, mu = mu)

  ymax <- max(c(obs_freq, pois_prob, nb_prob)) + 0.05


  bp <- barplot(obs_freq,
                xlab = "Values",
                ylab = "Relative Frequency",
                ylim = c(0, ymax),
                main = "Relative frequency: observed vs theoretical")

  # Poisson
  points(bp, pois_prob,
         col = "red",
         pch = 16)

  segments(bp, 0,
           bp, pois_prob,
           col = "red",
           lwd = 2)

  # Negative Binomial
  points(bp, nb_prob,
         col = "blue",
         pch = 16)

  segments(bp, 0,
           bp, nb_prob,
           col = "blue",
           lwd = 2)

  legend("topright",
         legend = c("Poisson", "Neg. Binomial"),
         col = c("red", "blue"),
         lwd = 2,
         pch = 16)
}



################ YULE WALKER ESTIMATION ##################
#this function cumputes the moments estimation of the parameters

#arguments:

#y: time serie.
#model: "zinar", if the innovation follow ZI distribution, and "inar", otherwise.
#family: "poisson","negative binomial","gaussian inverse".
#p: order of the process

YW=function(y,p,family,model)
{

  # autocorrelation matrix

  R=matrix(NA,p,p)

  r0=acf(y,plot=F)$acf[1:(p+1)]
  r=r0[2:(p+1)]
  for(i in 1:p) for(j in 1:p) R[i,j]=r0[abs(i-j)+1]

  ################### estimation of alpha

  alpha=as.vector(solve(R)%*%r)
  for(i in 1:p) alpha[i]=ifelse(alpha[i]<=0,0.01,alpha[i])
  if(sum(alpha)>=1) alpha=0.99*alpha/sum(alpha)

  ################### estimation of rho

  delta=var(y)/mean(y)
  if(model=="zinar")
  {
    rho=mean(y==0)
    if(family=="Pois")
    {
      rho=( delta*(1-sum(alpha*r))-(1-sum(alpha^2)) )/
        (delta*(1-sum(alpha*r))-(1-sum(alpha^2))+mean(y)*(1-sum(alpha))^2)
      rho=max(0.01,min(rho,0.99))
    }
  } else {
    rho=0
  }

  ################### estimation of the parameteres of the innovation.

  th=vector()
  th[1]=mean(y)*(1-sum(alpha))/(1-rho)

  if(family=="NB" || family=="PIG")
  {
    th[2]=th[1]*(1-sum(alpha))/
      (delta*(1-sum(alpha*r))-(1-sum(alpha^2))-th[1]*rho*(1-sum(alpha)))
    if(th[2]<=0 || th[2]>=5) th[2]=5
  }

  YW=c(alpha,rho,th)

  return(YW)

}


#####################################################################
############################ EM ALGORITHM ###########################
#####################################################################

#this function computes the estimates of the EM algorithm of the ZI-INAR(p) process
#argumens:
#y: time serie.
#initial: initial values of the parameters estimates.
#tol: tolerance for the convergence of the algorithm.
#iter: maximum number of iterations of the algorithm.
#model: "zinar", if the innovations have ZI distribution, and "inar", otherwise.
#family: "pois" for poisson, "NB" for negative binomial or "PIG" for gaussian inverse.
#p: order of the process.

#y=rzinarp(300,c(0.3,0.2),0.4,c(2,1),"gaussian inverse")
#p=2
#initial=YW(y,"zinar","negative binomial",p)
#tol=1e-5
#iter=1000
#model="zinar"
#family="NB"

EM=function(y,p,family,model="zinar",initial=NULL,tol=1e-4,iter=1000)
{
  if(is.null(initial)) {
    initial <- YW(y,p,family,model)
  }

  n=length(y)
  pb <- progress::progress_bar$new(total=iter)
  L=vector() #vector of the log likelihood for the Aitken criteria.

  k=0 #count of the iterations

  a=initial[1:p]; r=ifelse(model=="inar",0,initial[p+1])
  th=initial[(p+2):length(initial)]

  if(p>1)
  {
    b=vector() #vector of betas
    for(i in 1:p) b[i]=a[i]/(1-sum(a)+a[i])
  }

  criterio=1
  while(criterio>tol && k<iter)
  {
    k=k+1

    if(k==1) L[1]=loglike(y,a,r,th,family,p)
    L[k+1]=loglike(y,a,r,th,family,p)

    p_t=sapply((p+1):n,function(t) dprob_trans(y[t],y[(t-1):(t-p)],a,r,th,family))

    #################################################################
    ############################ E STEP #############################
    #################################################################

    ############## latent st and btst

    st=btst=matrix(NA,nrow=n-p,ncol=p)
    for(j in 1:p)
    {
      fst_p=lapply((p+1):n,function(t) fst_propto(y,t,j,a,r,th,family))
      fbtst_p=lapply((p+1):n,function(t) fbtst_propto(y,t,j,a,r,th,family))
      st[,j]=sapply(fst_p,expectation)/p_t
      btst[,j]=sapply(fbtst_p,expectation)/p_t
    }

    ############## latent wt

    if(model=="zinar")
    {
      wt=r*sapply((p+1):n,function(t) dsumbin(y[t],y[(t-1):(t-p)],a))/p_t
    } else {
      wt=rep(0,n-p)
    }

    ############## latente bt*zt e bt/zt (gaussian inverse)

    if(family=="PIG")
    {
      fstsum_p=lapply((p+1):n,function(t) fstsum_propto(y,t,a,r,th,family))
      EZ_propto=function(t) expectation_EZ(fstsum_p,y[(p+1):n],t,r,th[1],th[2])
      E_propto=sapply(1:(n-p), EZ_propto)
      EZ=E_propto[1,]/p_t; EZinv=E_propto[2,]/p_t
    }

    #################################################################
    ############################ M STEP #############################
    #################################################################

    ######## innovation parameters

    if(p>1)
    {
      stsum=apply(st,2,sum) #st[p+1,i]+...+st[n,i], for i=1,...,p.
      btstsum=apply(btst,2,sum) #btst[p+1,i]+...+btst[n,i], for i=1,...,p.
    } else {
      stsum=sum(st) #st[p+1,i]+...+st[n,i], for i=1,...,p.
      btstsum=sum(btst) #btst[p+1,i]+...+btst[n,i], for i=1,...,p.
    }
    ytstsum=sapply(1:p,function(i) sum(y[((p+1)-i):(n-i)])-stsum[i])
    #(y[(p+1)-i]-st[p+1,i])+...+(y[n-i]-st[n,i]), for i=1,...,p.

    if(family=="Pois")
    {
      th=(sum((1-wt)*y[(p+1):n])-sum(btstsum))/sum(1-wt)
    }

    if(family=="NB")
    {
      th[1]=mu=(sum((1-wt)*y[(p+1):n])-sum(btstsum))/sum(1-wt)

      log_neg=function(phi) -loglike(y,a,r,c(th[1],phi),family,p)
      EMV=optim(par=min(5,th[2]),fn=log_neg,method="BFGS")
      th[2]=EMV[[1]]

      th=c(th[[1]],th[[2]])
    }

    if(family=="PIG")
    {
      th[1]=(sum((1-wt)*y[(p+1):n])-sum(btstsum))/sum(EZ)
      th[2]=sum(1-wt)/(sum(EZ)+sum(EZinv)-2*sum(1-wt))
    }

    ######## alpha

    if(p==1)
    {
      a=sum(st)/sum(y[1:(n-1)])
    } else {
      log_complete_neg=function(beta) -loglike_complete(stsum,ytstsum,beta)
      EMV=optim(par=b,fn=log_complete_neg,method="BFGS")
      b=EMV[[1]]
      a=as.vector(solve(BETA(b))%*%b)
    }

    ######## rho

    r=mean(wt)

    #############################################################
    ######################### criteria ##########################
    #############################################################

    L[k+2]=loglike(y,a,r,th,family,p)
    ck=(L[k+2]-L[k+1])/(L[k+1]-L[k])
    L_inf=L[k+1]+(L[k+2]-L[k+1])/(1-ck)

    criterio=abs(L[k+2]-L_inf)
    pb$tick()
  }
    pb$update(1)


  theta=rbind(c(a,r,th))

  logver <- loglike(y=y, a=a, r=r, th=th, family=family, p=p)
  if (model=="zinar"){
    k <- length(theta)
  } else {
    k <- length(theta) - 1
  }
  aicm <- -2*(n/(n-p))*logver + 2*k
  bicm <- -2*(n/(n-p))*logver + p*log(n)

  names(a) <- paste0("alpha", 1:p)

  if(family == "Pois"){
  saida <- list(
    alpha = a,
    rho = r,
    mu = th[1],
    aic_m = aic_m,
    bic_m = bic_m
  )
  } else {
    saida <- list(
      alpha = a,
      rho = r,
      mu = th[1],
      phi = th[2],
      aicm = aicm,
      bicm = bicm
    )
  }

  return(saida)

}
