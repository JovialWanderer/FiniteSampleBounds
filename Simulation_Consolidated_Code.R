library(copula)
library(boot)

set.seed(42)

#Global parameters
theta<- 2
true_lambda<- 2- 2^(1/theta) #Gumbel upper-tail dependence
n_main<- 1000 #default sample size
k_star_fn<- function(n){ #optimal k (alpha=1)
  floor(n^(2/3))
}

cat(sprintf("Copula family: Gumbel(theta=%g)\n",theta))
cat(sprintf("True lambda: %.4f\n",true_lambda))
cat("\n")

#rank-based estimator
rank_lambda<- function(x,y,k) {
  n<- length(x)
  rx<- rank(x)
  ry<- rank(y)
  sum(rx> n- k & ry > n- k)/k
}

#threshold estimator(using true marginals)
thresh_lambda<- function(u,v,k) {
  n<- length(u)
  un<- 1- k/n
  sum(u > un & v > un)/k
}


#EXPERIMENT 1- Bias-Variance Tradeoff (U-shape)
n<- n_main
k_grid<- seq(5,300,by= 5)
n_reps<- 500
gumbel_cop<- gumbelCopula(theta,dim= 2)

errors<- sapply(k_grid,function(k) {
  err<- replicate(n_reps,{
 samp<- rCopula(n,gumbel_cop)
 abs(rank_lambda(samp[,1],samp[,2],k)-true_lambda)
  })
  mean(err)
})

#Theoretical bound(Theorem 1.1-corrected variance)
delta<- 0.05
b<- log(2/delta)
alpha<- 1
C_const<- 1

theo_bound<- sapply(k_grid,function(k) {
  p_hat<- true_lambda*k/n
  var_estimator<- n*p_hat*(1- p_hat)/k^2
  stochastic<- b/(3*k)+ sqrt(b^2/(9*k^2)+ 2*b*var_estimator)
  bias<- C_const*(k/n)^alpha
  stochastic+ bias
})

k_opt<- n^(2*alpha/(2*alpha+1))

#Empirical optimum
k_emp_opt<- k_grid[which.min(errors)]
min_emp_error<- min(errors)

cat(sprintf("Theoretical k*= %.1f\n",k_opt))
cat(sprintf("Empirical k*= %d  (MAE= %.4f)\n",k_emp_opt,min_emp_error))
cat(sprintf("Bound at k*= %.4f\n",
theo_bound[which.min(abs(k_grid-k_opt))]))
cat(sprintf("Looseness ratio= %.1f\n",
theo_bound[which.min(abs(k_grid- k_opt))]/min_emp_error))
cat("\n")

#Plot 1a: U-shape
pdf("plot1a_bias_variance_tradeoff.pdf",width= 7,height= 5)
plot(k_grid,errors,type= 'l',lwd= 2,xlab= 'k',ylab= 'Mean absolute error',
     main= 'Bias-Variance Tradeoff')
abline(v= k_opt,col= 'red',lty= 2,lwd= 1.5)
legend('topright',c('Empirical MAE',expression(paste('Optimal',k,'*'))),
       col= c('black','red'),lty= c(1,2),lwd= c(2,1.5))
dev.off()

#Plot 1b:Empirical MAE vs Theoretical Bound
pdf("plot1b_mae_vs_bound.pdf",width= 7,height= 5)
plot(k_grid,errors,type= 'l',lwd= 2,ylim= c(0,max(theo_bound)*1.05),xlab= 'k',
     ylab= 'Error',main= 'Empirical MAE vs Theoretical Bound')
lines(k_grid,theo_bound,col= 'blue',lty= 2,lwd= 2)
abline(v= k_opt,col= 'red',lty= 2,lwd= 1.5)
legend('topright',c('Empirical MAE','Theorem 1.1 bound',expression(paste('Optimal ',k,'*'))),
 col= c('black','blue','red'),lty= c(1,2,2),lwd= c(2,2,1.5))
dev.off()

#Plot 1c:Log-scale comparison
pdf("plot1c_logscale.pdf",width= 7,height= 5)
plot(k_grid,errors,type= 'l',lwd= 2,log= 'xy',xlab='k(log scale)',ylab= 'Error (log scale)',
     main= 'Empirical MAE vs Bound (log-log scale)')
lines(k_grid,theo_bound,col= 'blue',lty= 2,lwd= 2)
abline(v= k_opt,col= 'red',lty= 2,lwd= 1.5)
legend('topright',c('Empirical MAE','Theorem 1.1 bound',expression(paste('Optimal ',k,'*'))),
 col= c('black','blue','red'),lty= c(1,2,2),lwd= c(2,2,1.5))
dev.off()

cat("Plots saved: plot1a,plot1b,plot1c\n\n")


#EXPERIMENT 2-Rank-based vs Threshold Estimator
n_vals<- c(200,500,1000,2000)
n_reps2<- 500
comp_results<- data.frame()

for (n in n_vals) {
  k<- k_star_fn(n)
  gumbel_cop<- gumbelCopula(theta,dim= 2)
  res<- replicate(n_reps2,{
    samp<- rCopula(n,gumbel_cop)
    u<- samp[,1]; v<- samp[,2]
    #Threshold estimator with TRUE marginals
    t_est<- thresh_lambda(u,v,k)
    #Threshold estimator with ESTIMATED marginals
    Fhat_x<- ecdf(u)(u)
    Fhat_y<- ecdf(v)(v)
    un<- 1- k/n
    t_est_fair<- sum(Fhat_x > un & Fhat_y > un)/k
    #Rank estimator
    r_est<- rank_lambda(u,v,k)
    c(t_est,t_est_fair,r_est)})
  mse_oracle<- mean((res[1,]- true_lambda)^2)
  mse_fair<- mean((res[2,]- true_lambda)^2)
  mse_rank<- mean((res[3,]- true_lambda)^2)
  comp_results<- rbind(comp_results,data.frame(
    n=n,k=k,
    MSE_oracle= round(mse_oracle,5),
    MSE_fair_thresh= round(mse_fair,5),
    MSE_rank= round(mse_rank,5),
    diff_rank_fair= round(mse_rank- mse_fair,5)
    ))}

cat("\nTable: Rank vs Threshold MSE Comparison\n")
print(comp_results)
cat("\n")



#EXPERIMENT 3-Coverage: Asymptotic CI vs BCa Bootstrap

#bootstrap statistic for BCa
lambda_stat<- function(data,idx,k) {
  n<- nrow(data)
  xb<- data[idx,1]; yb<- data[idx,2]
  rank_lambda(xb,yb,k)
}

bca_ci<- function(x,y,k,B= 499) {
  data<- cbind(x,y)
  boot_out<- boot(data,statistic= lambda_stat,R= B,k= k)
  ci<- tryCatch(
 boot.ci(boot_out,type= "bca",conf= 0.95),
 error= function(e) NULL
  )
  if (is.null(ci)) {
 ci_p<- boot.ci(boot_out,type= "perc",conf= 0.95)
 c(ci_p$percent[4],ci_p$percent[5])
  } else {
 c(ci$bca[4],ci$bca[5])
  }
}

n_reps3<- 500
cov_results<- data.frame()

for (n in n_vals) {
  k<- k_star_fn(n)
  gumbel_cop<- gumbelCopula(theta,dim= 2)
  
  cov_asymp<- logical(n_reps3)
  cov_bca<- logical(n_reps3)
  wid_asymp<- numeric(n_reps3)
  wid_bca<- numeric(n_reps3)
  
  for (i in 1:n_reps3) {
 samp<- rCopula(n,gumbel_cop)
 x<- samp[,1]; y<- samp[,2]
 
 lam_hat<- rank_lambda(x,y,k)
 
 #Asymptotic CI (Theorem 1.3-corrected finite-sample variance)
 se_a<- sqrt((lam_hat/k)*(1- lam_hat*k/n))
 lo_a<- lam_hat- 1.96*se_a
 hi_a<- lam_hat+ 1.96*se_a
 cov_asymp[i]<- (true_lambda>= lo_a) & (true_lambda<= hi_a)
 wid_asymp[i]<- hi_a- lo_a
 
 #BCa bootstrap CI
 ci_b<- bca_ci(x,y,k,B= 499)
 cov_bca[i]<- (true_lambda>= ci_b[1]) & (true_lambd <= ci_b[2])
 wid_bca[i]<- ci_b[2]- ci_b[1]
  }
  
  cov_results<- rbind(cov_results,data.frame(
 n= n,
 k= k,
 cov_asymp= round(mean(cov_asymp),3),
 cov_bca= round(mean(cov_bca),3),
 width_asymp = round(mean(wid_asymp),4),
 width_bca= round(mean(wid_bca),4)
  ))
  cat(sprintf("Done n= %d\n",n))
}

cat("\nTable: Coverage and CI Width\n")
print(cov_results)
cat("\n")

#SUMMARY
cat("ALL EXPERIMENTS COMPLETE\n")
cat("\nKey numerical results:\n")
cat(sprintf("True lambda (Gumbel,theta=2)= %.4f\n",true_lambda))
cat(sprintf("Theoretical k* (n=1000)= %.0f\n",k_opt))
cat(sprintf("Empirical k* (n=1000)= %d\n",k_emp_opt))
cat(sprintf("Looseness ratio of bound~ %.0fx\n",
theo_bound[which.min(abs(k_grid-k_opt))]/min_emp_error))
cat("\n")