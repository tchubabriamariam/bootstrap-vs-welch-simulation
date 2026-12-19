#Statistics with Programming - Project
#Hypothesis testing part: Welch t-test and permutation test
#Mariam Tchubabria and Irakli Diasamidze
#Software: R, base R only (no extra packages)
#how to run: put this file in a folder and source it. It saves the table as table_tests.csv
#and the plots as typeI.pdf and power.pdf in the same folder.


#Settings

set.seed(2026) #seed for the whole simulation

Nsim <- 1000 #number of Monte Carlo simulations per scenario
Np <- 4999 #random permutations
al <- 0.05 #significance level
th1 <- 0.5 #true difference under H1

dists <- c("Normal","Uniform","Exponential")
ns <- c(10,100) #small and large samples, n1=n2=n


#Data generation

#all three distributions have variance 1 and mean 0 for group 1.
#group 2 is the same distribution shifted by th (0 under H0, 0.5 under H1)
#uniform on (-sqrt(3),sqrt(3)) has variance (2*sqrt(3))^2/12 = 1
#Exp(1) has mean 1 and variance 1, so Exp(1)-1 has mean 0 and variance 1
gen <- function(d,n,th){
  if(d=="Normal"){
    x1 <- rnorm(n,0,1)
    x2 <- rnorm(n,th,1)
  }
  if(d=="Uniform"){
    x1 <- runif(n,-sqrt(3),sqrt(3))
    x2 <- runif(n,th-sqrt(3),th+sqrt(3))
  }
  if(d=="Exponential"){
    x1 <- rexp(n,1)-1
    x2 <- rexp(n,1)-1+th
  }
  return(list(x1=x1,x2=x2))
}


#Welch t confidence interval

#theta hat = mean(x2)-mean(x1), so we always do group 2 minus group 1
welch <- function(x1,x2){
  n1 <- length(x1) #sample sizes
  n2 <- length(x2)
  v1 <- var(x1)/n1 #s1^2/n1, var() divides by n-1
  v2 <- var(x2)/n2 #s2^2/n2
  th <- mean(x2)-mean(x1) #theta hat
  se <- sqrt(v1+v2) #standard error
  nu <- (v1+v2)^2/(v1^2/(n1-1)+v2^2/(n2-1)) #Welch-Satterthwaite df
  q <- qt(0.975,nu) #t value, 2.5% above it
  return(c(lo=th-q*se,hi=th+q*se))
}


#Welch t-test

#T_obs = theta hat / SE, p value = 2*P(t_nu >= |T_obs|)
welchtest <- function(x1,x2){
  n1 <- length(x1)
  n2 <- length(x2)
  v1 <- var(x1)/n1
  v2 <- var(x2)/n2
  t <- (mean(x2)-mean(x1))/sqrt(v1+v2) #observed Welch t statistic
  nu <- (v1+v2)^2/(v1^2/(n1-1)+v2^2/(n2-1)) #Welch-Satterthwaite df
  p <- 2*pt(-abs(t),nu) #two-sided p value
  return(c(t=t,p=p))
}

#Welch t statistic alone, we need it for the permutation test
tw <- function(x1,x2){
  (mean(x2)-mean(x1))/sqrt(var(x1)/length(x1)+var(x2)/length(x2))
}


#Permutation test with Welch t statistic

#we pool both groups and give the labels randomly again, keeping n1 and n2.
#to make it fast we only pick which positions go to group 1,
#group 2 is everything else, so its sums are total minus group 1 sums.
#variance from sums: var = (sum(x^2)-n*mean^2)/(n-1)
permp <- function(x1,x2,Np){
  n1 <- length(x1)
  n2 <- length(x2)
  z <- c(x1,x2) #pooled data
  N <- n1+n2
  t0 <- tw(x1,x2) #observed Welch t
  id <- t(replicate(Np,sample.int(N,n1))) #Np x n1 matrix of positions for group 1
  g1 <- matrix(z[id],nrow=Np) #each row is one new group 1
  s1 <- rowSums(g1)
  q1 <- rowSums(g1^2)
  s2 <- sum(z)-s1 #group 2 is the rest
  q2 <- sum(z^2)-q1
  mm1 <- s1/n1
  mm2 <- s2/n2
  vv1 <- (q1-n1*mm1^2)/(n1-1)
  vv2 <- (q2-n2*mm2^2)/(n2-1)
  tp <- (mm2-mm1)/sqrt(vv1/n1+vv2/n2) #Welch t for every permutation
  #when a permutation gives back the original groups |tp| should be equal to |t0|,
  #but computing from sums gives a tiny rounding difference, so we allow 1e-10
  p <- (1+sum(abs(tp)>=abs(t0)-1e-10))/(Np+1)
  return(p)
}


#Checks before the big simulation

#we check that our functions give the same as R built in functions
x <- gen("Exponential",10,0)
welchtest(x$x1,x$x2)
t.test(x$x2,x$x1)$statistic #same t
t.test(x$x2,x$x1)$p.value #same p value

#checking the permutation function with a slow simple loop (same seed, same permutations)
x <- gen("Normal",10,0.5)
set.seed(5)
permp(x$x1,x$x2,4999)
set.seed(5)
tp <- numeric(4999)
z <- c(x$x1,x$x2)
for(b in 1:4999){
  i <- sample.int(20,10)
  tp[b] <- tw(z[i],z[-i])
}
(1+sum(abs(tp)>=abs(tw(x$x1,x$x2))-1e-10))/5000 #same p value as permp


#Main simulation

set.seed(2026) #we set the seed again so the results do not depend on the checks above

#one row of res = one simulated dataset in one scenario
res <- list()
k <- 1
t_start <- Sys.time()
for(d in dists){
  for(n in ns){
    for(h in c("H0","H1")){
      th <- ifelse(h=="H0",0,th1) #true theta
      out <- matrix(NA,nrow=Nsim,ncol=5)
      colnames(out) <- c("wlo","whi","wt","wp","pp")
      for(s in 1:Nsim){
        x <- gen(d,n,th)
        w <- welch(x$x1,x$x2) #Welch interval, only used for a check
        wt <- welchtest(x$x1,x$x2) #Welch test
        pp <- permp(x$x1,x$x2,Np) #permutation test
        out[s,] <- c(w,wt,pp)
      }
      res[[k]] <- data.frame(dist=d,n=n,hyp=h,theta=th,out)
      k <- k+1
      cat(d,"n =",n,h,"done\n")
    }
  }
}
Sys.time()-t_start #how long it took
res <- do.call(rbind,res)
write.csv(res,"test_simulations.csv",row.names=FALSE)


#Performance measures

mcse <- function(p) sqrt(p*(1-p)/Nsim) #Monte Carlo standard error of a proportion

#rejection rate for every scenario and test:
#type I error under H0, power under H1
tt <- list()
k <- 1
for(d in dists){
  for(n in ns){
    for(h in c("H0","H1")){
      r <- res[res$dist==d & res$n==n & res$hyp==h,] #the 1000 rows of this scenario
      rw <- mean(r$wp<al) #share of datasets where the Welch test rejects H0
      rp <- mean(r$pp<al) #share of datasets where the permutation test rejects H0
      tt[[k]] <- data.frame(Distribution=d,n=n,Hypothesis=h,
                            Method=c("Welch t-test","Permutation test"),
                            Rejection=c(rw,rp),MCSE=mcse(c(rw,rp)))
      k <- k+1
    }
  }
}
tt <- do.call(rbind,tt)
tt_print <- tt
tt_print[,5:6] <- round(tt_print[,5:6],4)
tt_print
write.csv(tt_print,"table_tests.csv",row.names=FALSE)

#Welch test rejects exactly when the Welch CI does not contain 0, we check it
all((res$wp<al)==(res$wlo>0 | res$whi<0))

#how often Welch and permutation test give the same decision
tapply((res$wp<al)==(res$pp<al),paste(res$dist,res$n,res$hyp),mean)

#95% Monte Carlo range around 0.05
0.05+c(-1,1)*1.96*mcse(0.05)


#Plots

cols <- c("black","red") #Welch, permutation
pchs <- c(1,2) #point shapes
#band draws the 0.05 line (dashed) and the Monte Carlo range (dotted)
band <- function(p0){
  abline(h=p0,lty=2,col="gray40")
  abline(h=p0+c(-1,1)*1.96*mcse(p0),lty=3,col="gray60")
}
tm <- c("Welch t-test","Permutation test")

#type I error vs sample size
pdf("typeI.pdf",paper="special",width=9,height=3.6)
par(mfrow=c(1,3))
for(d in dists){
  plot(NA,xlim=c(5,105),ylim=c(0,0.1),xaxt="n",xlab="Sample size n1=n2",ylab="Type I error",
       main=d)
  axis(1,at=ns)
  band(0.05)
  for(m in 1:2){
    r <- tt[tt$Distribution==d & tt$Hypothesis=="H0" & tt$Method==tm[m],]
    lines(r$n,r$Rejection,type="b",col=cols[m],pch=pchs[m])
  }
  if(d=="Normal") legend("topright",tm,col=cols,pch=pchs,lty=1,bty="n")
}
dev.off()

#power vs sample size
pdf("power.pdf",paper="special",width=9,height=3.6)
par(mfrow=c(1,3))
for(d in dists){
  plot(NA,xlim=c(5,105),ylim=c(0,1),xaxt="n",xlab="Sample size n1=n2",ylab="Power",
       main=d)
  axis(1,at=ns)
  for(m in 1:2){
    r <- tt[tt$Distribution==d & tt$Hypothesis=="H1" & tt$Method==tm[m],]
    lines(r$n,r$Rejection,type="b",col=cols[m],pch=pchs[m])
  }
  if(d=="Normal") legend("bottomright",tm,col=cols,pch=pchs,lty=1,bty="n")
}
dev.off()

#Extra check: critical values for n1=n2=10 under H0

#the Welch test rejects when |T|>t_{0.975,nu} (about 2.10 for n=10).
#cv_true is the 95% point of |T| found from a large simulation (the true critical value),
#cv_perm is the average 95% point of the permutation distribution over 200 datasets.
set.seed(2026)
for(d in dists){
  tt <- replicate(20000,{x <- gen(d,10,0); tw(x$x1,x$x2)})
  cv_true <- quantile(abs(tt),0.95,names=FALSE)
  cv_perm <- mean(replicate(200,{
    x <- gen(d,10,0)
    z <- c(x$x1,x$x2)
    tp <- replicate(999,{i <- sample.int(20,10); tw(z[i],z[-i])})
    quantile(abs(tp),0.95,names=FALSE)
  }))
  cat(d,"true:",round(cv_true,3),"permutation:",round(cv_perm,3),"t table:",round(qt(0.975,18),3),"\n")
}

sessionInfo()
