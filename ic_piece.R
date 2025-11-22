
ic_piece<-function(TL,TR,x) {
  
p=ncol(x)  
gamma=rep(0.001,p)
########################
####  EM algorithm  ####
########################
fit.interval <- icfit(Surv(TL,TR, type='interval2')~1)    
n=length(TL)
delta<-ifelse(TR==Inf,0,1)
nr=ncol(fit.interval$A)
AA<-matrix(0,n,nr)
survt <- fit.interval$intmap[1,1:nr]    
AA<-fit.interval$A
dim(AA)
lamb<-rep(1/nr,nr)  
clamb<-cumsum(lamb)

for(ii2 in 1:100){
         
  
  pp=ee=rr=zmat=matrix(0,n,nr);   
  
  for(i in 1:n){
 
    for (j in 1:nr) { 
      if(AA[i,j]==1){
        elinear=exp((x%*%gamma)[i])
        pp[i,j]=lamb[j]*elinear*exp(-clamb[j]*elinear)
      }   
    } 
    if(delta[i]==1) {ee[i,]=delta[i]*pp[i,]/sum(pp[i,])}
    
    for (j in 1:nr){
      rr[i,j]=ifelse(delta[i]==1,sum(ee[i,j:nr]),ifelse(survt[j]<=TL[i],1,0))  
    }
  }
  
  
 barx=rep(0,nr); barx1=barx11=matrix(0,nr,p)

 for(kk in 1:p){  
   for(j in 1:nr){
    tot=tot1=0
    for(i in 1:n){
      elinear1=exp((x%*%gamma)[i])
      tot=tot+elinear1*rr[i,j]
      tot1=tot1+elinear1*rr[i,j]*x[i,kk]
              }
    barx[j]=tot; barx1[j,kk]=tot1;
      }}
 
 barx11=array(0,dim=c(p,p,nr))
 
 for(kk in 1:p){ 
   for(kk1 in kk:p){
    for(j in 1:nr){
      tot11=0
     for(i in 1:n){
       elinear1=exp((x%*%gamma)[i])
       tot11=tot11+elinear1*rr[i,j]*x[i,kk]*x[i,kk1]
     }
     barx11[kk,kk1,j]=barx11[kk1,kk,j]=tot11
    }}}
 
 g=rep(0,p)
 for(kk in 1:p){
  tot1=0
  for(j in 1:nr){
    for(i in 1:n){
      if(delta[i]==1){
        tot1=tot1+ee[i,j]*(x[i,kk]-barx1[j,kk]/barx[j])
            }
          }
        }
     g[kk]=tot1
    }
  
  
  Jacob=matrix(0,p,p)
  for(kk in 1:p){
     for(kk1 in kk:p){
     tot11=0
    for(i in 1:n){
     if(delta[i]==1){
      for(j in 1:nr){
        tot11<-tot11+ee[i,j]*(barx11[kk,kk1,j]/barx[j]-barx1[j,kk]*barx1[j,kk1]/barx[j]^2)
         } }
       }
     Jacob[kk,kk1]=Jacob[kk1,kk]=tot11
     }}
  

  gamma.hat =gamma+solve(Jacob)%*%g
  gamma<-gamma.hat
 
  lamb<-rep(0,nr)
  
  for(j in 1:nr) {
    tot=tot1=0
    for(i in 1:n) {
      elinear=exp((x%*%gamma)[i])
      if(delta[i]==1) tot=tot+ee[i,j]
      tot1=tot1+rr[i,j]*elinear
    }
    lamb[j]=tot/tot1
  }
  
  err2=sum(abs(solve(Jacob)%*%g))
  clamb=clam=cumsum(lamb)            
  
  print(c(ii2,err2, gamma))
  gammase=sqrt(diag(solve(Jacob)))
  
  if(err2<0.005) break
}

return(list("gamma"=gamma,"clamb"=clamb, "time"=survt, "ee"=ee, "se"=gammase))
  
}

       
