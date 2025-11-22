####****** simulation ******####
#################################
### library load

library(MASS)
#library(lcmm)
library(dplyr)
library(nlme)
#$nstall.packages("interval")
library(interval)
library(statmod)  
library(mnormt)


set.seed(134567)

repp=30

est_joint=est_se=matrix(0,repp,5)   ##  Estimates and se of the parameters in joint model

auc_joint1=auc_joint2=auc_joint3=matrix(0,repp,4)  ## auc_joint 
auc_land1=auc_land2=auc_land3=matrix(0,repp,4)     ## auc_land  
bs_joint1=bs_joint2=bs_joint3=matrix(0,repp,4)     ##  bs_joint 
bs_land1=bs_land2=bs_land3=matrix(0,repp,4)        ##  bs_land  
bsj1=bsj2=bsj3=matrix(0, repp,4)
aucj1=aucj2=aucj3=matrix(0,repp,4)
cenpp=rep(0,repp)
auc_joint11=auc_joint22=auc_joint33=matrix(0,repp,4)  ## auc_joint 
auc_land11=auc_land22=auc_land33=matrix(0,repp,4)  



for(iii in 1:repp) {
  
  print(iii)
  ############### training set
  
  n=200   ## sample size
  t=y=matrix(0,n,30)    ## longitudinal data
  rep0=rep(0,n)         ## replication  
  x1=rnorm(n,0,0.5)    ## covariate  X~N(0,0.5^2)
  
  beta0=0.5; beta1=0.5; beta2=0.5  #beta=c(0.5,  0.5, 0.5)
  
  rho <--0.3  #-0.1
  mu1 <- 0; s1 <-0.3
  mu2 <- 0; s2 <-0.3
  # Parameters for bivariate normal distribution
  mu <- c(mu1,mu2) # Mean
  sigma <- matrix(c(s1^2, s1*s2*rho, s1*s2*rho, s2^2),ncol=2)
  
  bvn1 <- mvrnorm(n, mu = mu, Sigma = sigma )
  colnames(bvn1) <- c("b1","b2")
  b1<-bvn1[,1]; b2=bvn1[,2]
  
 
  print ("eta=0.5, n=100")
  
  kk=0
  surv<-rep(0,n)
  gamma1=0.5; link=eta=1.0
 
  beta111=0.5
  for (i in 1:n){
    u1=runif(1)
    scal=0.3
    mm=beta0+beta2*x1[i]+b1[i]
    
    Q22<-1+link*(b2[i]+beta111)*(-log(u1))/(scal*exp(gamma1*x1[i]+link*mm)) 
    #Q22<-1+link*(b2[i])*(-log(u1))/(scal*exp(gamma1*x1[i]+link*mm)) 
    #print(c(i,Q22))
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    if(Q22<0) { u11=runif(1); Q22<-1+link*(b2[i]+beta111)*(-log(u11))/(scal*exp(gamma1*x1[i]+link*mm)) }
    surv[i]=1/(link*(b2[i]+beta111))*log(Q22)   ### surv_time
  }
  
  c_time<-runif(n,1,2)  ### censoring time
  delta<-ifelse(c_time<surv,0,1)
  #summary(surv)
   table(delta)   #(censoring rate 35-40%) 
  event_t<-pmin(c_time,surv) 
  cenpp[iii]<-mean(delta)
  
  ## at least one observation per a subject
  
  for(i in 1:n) {
    err=rnorm(1,0,0.1)
    t[i,1]=tt22=0.0001
    y[i,1]=beta0+beta1*t[i,1]+beta2*x1[i]+b1[i]+b2[i]*t[i,1]+err
    for(j in 2:30){
      tt11=runif(1,0.1,0.2)
      tt22=tt22+tt11
      t[i,j]=tt22
      rep0[i]=j
      err=rnorm(1,0,0.1)
      y[i,j]=beta0+beta1*t[i,j]+beta2*x1[i]+b1[i]+b2[i]*t[i,j]+err
      if(event_t[i]<tt22) break
    }
  }
  
  ID<-seq(1,n)
  TL=TR=rep(0,n)
  jj2=0
  for(i in 1:n) {
    if(delta[i]==0) {TL[i]=event_t[i]; TR[i]=Inf}
    if(delta[i]==1) {jj=rep0[i]-1; TL[i]=t[i,jj]; TR[i]=t[i,rep0[i]]}
  }
   table(rep0)

  TL=round(TL,4); TR=round(TR,4); event_t=round(event_t,4); x1=round(x1,3)

  ntt=sum(rep0)
  ntt
  yyy=ttt=ID=xxx=term_t=rep1=delta1=rep(0,ntt)
  
  jj=0
  
  for(i in 1:n) {
    jj2=0
    for(j in 1:rep0[i]){
      jj=jj+1;
      yyy[jj]=y[i,j]   
      ttt[jj]=t[i,j]   
      ID[jj]=i
      xxx[jj]=x1[i]  
      term_t[jj]=event_t[i]  
      rep1[jj]=j
      delta1[jj]=delta[i]
    }}
  
  
  ttt=round(ttt,3);yyy=round(yyy,3)
  dat<-data.frame(ID,ttt,yyy,xxx,term_t,rep1,delta1)  
  
  data2<-dat[dat$ttt<dat$term_t,]
  
  
  ID<-seq(1,n)
  data0.id<-data.frame(surv,TL,TR,x1,delta,event_t,ID,rep0)
  
  ID2<-unique(data2$ID)
  data.id<-data.frame(matrix(0,length(ID2),ncol(data0.id)))
  colnames(data.id)<-c("surv","TL","TR","x1","delta","event_t","ID","repp")
  
  for(i in 1:length(ID2)){
    for(jj in 1:n){
      if(ID2[i]==ID[jj]) data.id[i,]<-data0.id[jj,]
    }
  }
  
  
  nt=nrow(data.id)/2;nt=n/2 ; nv=nrow(data.id)-nt+1
  gamma=rep(-0.5,2) ## hazard
  beta=rep(0.5,3)  ## beta
 
  data.id22<-data.id[1:nt,]
  xx=data.id22$x1
  
  data22<-data2[data2$ID<(nt+1),]
 
  
  ttt<-data22$ttt; xxx=data22$xxx; yyy=data22$yyy
 
  
  fit1<-ic_joint(data22,data.id22,xx,data22$ttt,data22$yyy,data22$xxx)
  
  ######################################################################
  #   AUC
  ######################################################################
  gamma=fit1$gamma; betas<-fit1$beta; survt=fit1$time;  clamb=fit1$clamb

  s1=0.2; s2=0.4; s3=0.6; 
  th_v=c(0.3,0.5,0.7,0.9); 
  
  est_joint[iii,]<-c(betas,gamma)
  est_se[iii,]<-c(fit1$se1,fit1$se2)
    
  G=cov(cbind(fit1$CE1, fit1$CE2))
  ########################################################################
  #
  #  validation set
  #
  ########################################################################
  data.id3<-data.id[data.id$ID>nt,]
  data33<-data2[data2$ID>nt,]
  
  nn=nrow(data.id3)
  xp=matrix(0,nn,2)
  survp=matrix(0,nn,length(survt))
  s1=0.2; s2=0.4; s3=0.6; 
  th_v=c(0.3,0.5,0.7,0.9); 
  xp[,1]=data.id3$x1
  nt2=nrow(data33)
  
  rep3<-table(data33$ID)
  bhat=matrix(0,nn,2)
  
  for(i in 1:nn){
    nr=rep3[i]
    zz=matrix(1,nr,2)
    xx2=matrix(1,nr,3)
    yy=rep(0,nr)
    kk=0
    for(jj in 1:nt2) {    
      if(data33$ID[jj]==data.id3$ID[i]) {kk=kk+1;zz[kk,2]=data33$ttt[jj];xx2[kk,2]=zz[kk,2]; xx2[kk,3]=data33$xxx[jj]; yy[kk]=data33$yyy[jj]}
      }
    V=matrix(0,nt,nt)
    V=zz%*%G%*%t(zz)+diag(fit1$sig,nr)
    bhat[i,]=t(G%*%t(zz)%*%solve(V)%*%(yy-xx2%*%betas))
    
  }
   
    lamb=rep(0,length(survt))
    lamb[1]=clamb[1]
   for(i in 1:nn){
    csum=0
        for(j in 1:length(survt)) {
      if(data.id3$TR[i]<=survt[1])      xp[i,2]=betas%*%matrix(c(1,survt[1],xp[i,1]))+bhat[i,1]+bhat[i,2]*survt[1]
      else                              xp[i,2]=betas%*%matrix(c(1,survt[j],xp[i,1]))+bhat[i,1]+bhat[i,2]*survt[j]
      
      if(j>1) lamb[j]=clamb[j]-clamb[j-1]
      csum=csum+lamb[j]*exp(gamma[1,1]*xp[i,1]+gamma[2,1]*xp[i,2])
      survp[i,j]=exp(-csum)
    } }
 
  
    
    
    auc111<-AUC_ic3(s1,th_v,data.id3,survp,survt)
    auc_joint1[iii,]<-auc111$auc1
    auc_joint11[iii,]<-auc111$auc
    bs_joint1[iii,]<-brier3(data.id3,survt,survp,s1,th_v)$bs 
    
    auc222<-AUC_ic3(s2,th_v,data.id3,survp,survt)
    auc_joint2[iii,]<-auc222$auc1
    auc_joint22[iii,]<-auc222$auc
    bs_joint2[iii,]<-brier3(data.id3,survt,survp,s2,th_v)$bs 
    
    
    auc333<-AUC_ic3(s3,th_v,data.id3,survp,survt)
    auc_joint3[iii,]<-auc333$auc1
    auc_joint33[iii,]<-auc333$auc
    bs_joint3[iii,]<-brier3(data.id3,survt,survp,s3,th_v)$bs   
    
###################################################################################
#landmarking : landmarking
###################################################################################
  ss=c(s1,s2,s3)
 
  for(kk in 1:3){
    
    s=ss[kk]
    data2.id22<-data.id22[data.id22$TL>=s,]
    
    ntt=nrow(data22)
    n2=nrow(data2.id22)
    mm=rep(0,n2)


    
    for(i in 1:n2){
      for(jj in 2:ntt) {
        jj2=jj-1
        if(data22$ID[jj]==data2.id22$ID[i]){
        if(data22$ttt[jj]>s&data22$ttt[jj2]<s)  {mm[i]=data22$yyy[jj2]; break}
        if(data22$ttt[jj]<s)    mm[i]=data22$yyy[jj]
        }
      }}
    
    xp0=cbind(data2.id22$x1,mm)
    
    
    fit0<-ic_piece(data2.id22$TL,data2.id22$TR,xp0)
    
    gamma=fit0$gamma; clamb=fit0$clamb; survt0=fit0$time; 


###################################################
 #    validation: landmarking
########################################################   
    
    n22=nrow(data.id3) ; ntt=nrow(data33)
    mm=rep(0,n22)
    survp0=matrix(0,n22,length(survt0))
    xp00=matrix(0,n22,2)
    
    for(i in 1:n22){
      for(jj in 2:ntt) {
        jj2=jj-1
        if(data33$ID[jj]==data.id3$ID[i]){
        if(data33$ttt[jj]>s&data33$ttt[jj2]<s)   { mm[i]=data33$yyy[jj2]; break}
        if(data33$ttt[jj]<s)                       mm[i]=data33$yyy[jj]  
        }
      }}
     xp00[,2]=mm
    
   for(i in 1:n22){
      xp00[i,1]=data.id3$x1[i]
      for(j in 1:length(survt0)) {
        survp0[i,j]=exp(-clamb[j]*exp(gamma[1,1]*xp00[i,1]+gamma[2,1]*xp00[i,2]))
      } }
    
     
     auc111<-AUC_ic3(s1,th_v,data.id3,survp,survt)
     
     if(kk==1) auc_land11[iii,]<-AUC_ic3(s1,th_v,data.id3,survp0,survt0)$auc
     if(kk==2) auc_land22[iii,]<-AUC_ic3(s2,th_v,data.id3,survp0,survt0)$auc  ### checking
     if(kk==3) auc_land33[iii,]<-AUC_ic3(s3,th_v,data.id3,survp0,survt0)$auc
     
     if(kk==1) bs_land1[iii,]<- brier3(data.id3,survt0,survp0,s1,th_v)$bs 
     if(kk==2) bs_land2[iii,]<- brier3(data.id3,survt0,survp0,s2,th_v)$bs  
     if(kk==3) bs_land3[iii,]<- brier3(data.id3,survt0,survp0,s3,th_v)$bs 
     
    
    }
  }

apply(est_joint,2,mean)
apply(est_joint,2,sd)
apply(est_se,2,mean)

round(apply(auc_joint11,2,mean),3)
round(apply(auc_joint22,2,mean),3)
round(apply(auc_joint33,2,mean),3)
round(apply(auc_land11,2,mean),3)
round(apply(auc_land22,2,mean),3)
round(apply(auc_land33,2,mean),3)

round(apply(bs_joint1,2,mean),3)
round(apply(bs_joint2,2,mean),3)
round(apply(bs_joint3,2,mean),3)
round(apply(bs_land1,2,mean),3)
round(apply(bs_land2,2,mean),3)
round(apply(bs_land3,2,mean),3)
