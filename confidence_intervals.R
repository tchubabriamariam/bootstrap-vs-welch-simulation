#Statistics with Programming - Project
#Confidence interval part: Welch, percentile bootstrap and BCa bootstrap
#Mariam Tchubabria and Irakli Diasamidze
#Software: R, base R only (no extra packages)
#how to run: put this file in a folder and source it. It saves ci_simulations.csv,
#table_ci.csv and the plots coverage.pdf and width.pdf in the same folder.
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

#trying it on the example
x1 <- c(-0.63,0.18,-0.84,1.60,0.33,-0.82,0.49,0.74,0.58,-0.31)
x2 <- c(2.01,0.89,-0.12,-1.71,1.62,0.46,0.48,1.44,1.32,1.09)
#welch(x1,x2)
#t.test(x2,x1)$conf.int #R built in Welch, should be the same

#Bootstrap percentile interval

#we resample with replacement inside each group separately,
#so every bootstrap sample keeps n1 values from group 1 and n2 from group 2.
#with B=999 the 2.5% and 97.5% points are exactly the 25th and 975th sorted values,
#quantile type 6 gives exactly these.
bootci <- function(x1,x2,B){
  n1 <- length(x1)
  n2 <- length(x2)
  #each row of the matrix is one bootstrap sample, so rowMeans gives all B means at once
  m1 <- rowMeans(matrix(sample(x1,B*n1,replace=TRUE),nrow=B))
  m2 <- rowMeans(matrix(sample(x2,B*n2,replace=TRUE),nrow=B))
  bt <- m2-m1 #B bootstrap differences
  #percentile interval
  pc <- quantile(bt,c(0.025,0.975),type=6,names=FALSE)
  return(c(plo=pc[1],phi=pc[2]))
}

#Bootstrap percentile and BCa intervals

#we resample with replacement inside each group separately,
#so every bootstrap sample keeps n1 values from group 1 and n2 from group 2.
#with B=999 the 2.5% and 97.5% points are exactly the 25th and 975th sorted values,
#quantile type 6 gives exactly these.
bootciwithbca <- function(x1,x2,B){
  n1 <- length(x1)
  n2 <- length(x2)
  th <- mean(x2)-mean(x1) #theta hat, BCa needs it                         
  #each row of the matrix is one bootstrap sample, so rowMeans gives all B means at once
  m1 <- rowMeans(matrix(sample(x1,B*n1,replace=TRUE),nrow=B))
  m2 <- rowMeans(matrix(sample(x2,B*n2,replace=TRUE),nrow=B))
  bt <- m2-m1 #B bootstrap differences
  #percentile interval
  pc <- quantile(bt,c(0.025,0.975),type=6,names=FALSE)
  
  #BCa                                                                      
  #bias correction z0: how much of the bootstrap distribution is below theta hat
  z0 <- qnorm(mean(bt<th))
  #acceleration a with the jackknife, leaving out one observation at a time.
  #if we leave out x1[i] the difference becomes mean(x2)-mean(x1[-i]), same idea for group 2.
  #we do it inside each group
  j1 <- sapply(1:n1,function(i) mean(x2)-mean(x1[-i]))
  j2 <- sapply(1:n2,function(i) mean(x2[-i])-mean(x1))
  L <- c((n1-1)*(mean(j1)-j1),(n2-1)*(mean(j2)-j2)) #jackknife influence values
  a <- sum(L^3)/(6*sum(L^2)^1.5)
  #new percentile levels
  z <- qnorm(c(0.025,0.975))
  a12 <- pnorm(z0+(z0+z)/(1-a*(z0+z)))
  bc <- quantile(bt,a12,type=6,names=FALSE)
  
  return(c(plo=pc[1],phi=pc[2],blo=bc[1],bhi=bc[2]))
}

#set.seed(10)
#bootci(x1,x2,999)
#set.seed(10)
#bootciwithbca(x1,x2,999)

#simulation setup part

#settings

set.seed(2026) #seed for the whole simulation

Nsim <- 1000 #number of Monte Carlo simulations per scenario
B <- 999 #bootstrap replications
th1 <- 0.5 #true difference under H1

dists <- c("Normal","Uniform","Exponential")
ns <- c(10,100) #small and large samples, n1=n2=n


#data generation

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

#main simulation

#one row of res = one simulated dataset in one scenario
res <- list()
k <- 1
t_start <- Sys.time()
for(d in dists){
  for(n in ns){
    for(h in c("H0","H1")){
      th <- ifelse(h=="H0",0,th1) #true theta
      out <- matrix(NA,nrow=Nsim,ncol=6)
      colnames(out) <- c("wlo","whi","plo","phi","blo","bhi")
      for(s in 1:Nsim){
        x <- gen(d,n,th)
        w <- welch(x$x1,x$x2)
        bc <- bootciwithbca(x$x1,x$x2,B)
        out[s,] <- c(w,bc)
      }
      res[[k]] <- data.frame(dist=d,n=n,hyp=h,theta=th,out)
      k <- k+1
      cat(d,"n =",n,h,"done\n")
    }
  }
}
Sys.time()-t_start #how long it took
res <- do.call(rbind,res)
#setwd("/Users/admin/Desktop/year 4/Statistics In Programming/project")
write.csv(res,"ci_simulations.csv",row.names=FALSE)
head(res) 
#getwd()


#performance measures

mcse <- function(p) sqrt(p*(1-p)/Nsim) #Monte Carlo standard error of a proportion

#coverage and average width for every scenario and method
cit <- list()
k <- 1
for(d in dists){
  for(n in ns){
    for(h in c("H0","H1")){
      r <- res[res$dist==d & res$n==n & res$hyp==h,] #the 1000 rows of this scenario
      th <- r$theta[1] #true theta of this scenario
      lo <- list(r$wlo,r$plo,r$blo) #lower limits of the 3 methods
      hi <- list(r$whi,r$phi,r$bhi) #upper limits of the 3 methods
      mt <- c("Welch t","Percentile bootstrap","BCa bootstrap")
      for(m in 1:3){
        cv <- mean(lo[[m]]<=th & th<=hi[[m]]) #coverage
        cit[[k]] <- data.frame(Distribution=d,n=n,Hypothesis=h,Method=mt[m],
                               Coverage=cv,MCSE=mcse(cv),
                               Width=mean(hi[[m]]-lo[[m]]))
        k <- k+1
      }
    }
  }
}
cit <- do.call(rbind,cit)
cit_print <- cit
cit_print[,5:7] <- round(cit_print[,5:7],4)
cit_print
write.csv(cit_print,"table_ci.csv",row.names=FALSE)

#95% Monte Carlo range around 0.95
0.95+c(-1,1)*1.96*mcse(0.95)

#plots

cols <- c("black","red","blue") #Welch, percentile, BCa
pchs <- c(1,2,3) #point shapes
#band draws the 0.95 line (dashed) and the Monte Carlo range (dotted)
band <- function(p0){
  abline(h=p0,lty=2,col="gray40")
  abline(h=p0+c(-1,1)*1.96*mcse(p0),lty=3,col="gray60")
}

#coverage vs sample size
pdf("coverage.pdf",paper="special",width=9,height=6)
par(mfrow=c(2,3))
mt <- c("Welch t","Percentile bootstrap","BCa bootstrap")
for(h in c("H0","H1")){
  for(d in dists){
    plot(NA,xlim=c(5,105),ylim=c(0.85,0.99),xaxt="n",xlab="Sample size n1=n2",ylab="Coverage",
         main=paste(d,", ",h,sep=""))
    axis(1,at=ns)
    band(0.95)
    for(m in 1:3){
      r <- cit[cit$Distribution==d & cit$Hypothesis==h & cit$Method==mt[m],]
      lines(r$n,r$Coverage,type="b",col=cols[m],pch=pchs[m])
    }
    if(d=="Normal" & h=="H0") legend("bottomright",mt,col=cols,pch=pchs,lty=1,bty="n",cex=0.9)
  }
}
dev.off()

#average width vs sample size
pdf("width.pdf",paper="special",width=9,height=6)
par(mfrow=c(2,3))
for(h in c("H0","H1")){
  for(d in dists){
    plot(NA,xlim=c(5,105),ylim=c(0,2),xaxt="n",xlab="Sample size n1=n2",ylab="Average width",
         main=paste(d,", ",h,sep=""))
    axis(1,at=ns)
    for(m in 1:3){
      r <- cit[cit$Distribution==d & cit$Hypothesis==h & cit$Method==mt[m],]
      lines(r$n,r$Width,type="b",col=cols[m],pch=pchs[m])
    }
    if(d=="Normal" & h=="H0") legend("topright",mt,col=cols,pch=pchs,lty=1,bty="n",cex=0.9)
  }
}
dev.off()

R.version.string
