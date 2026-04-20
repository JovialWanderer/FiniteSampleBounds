#EXPERIMENT 4-Real Data: Danube River

danube_available<- tryCatch({
  library(graphicalExtremes)
  data(danube)
  TRUE
}, error = function(e) FALSE)

if (danube_available) {
  X<- danube$data_clustered
  edges<- danube$flow_edges
  cat(sprintf("Number of declustered events : %d\n", nrow(X)))
  cat(sprintf("Number of stations: %d\n", ncol(X)))
  cat(sprintf("Number of river edges: %d\n\n", nrow(edges)))
  danube_results<- data.frame()
  for (e in 1:nrow(edges)) {
    
    s1<- edges[e, 1]
    s2<- edges[e, 2]
    
    x_dan<- X[, s1]
    y_dan<- X[, s2]
    n_dan<- length(x_dan)
    
    #k*
    k_dan<- k_star_fn(n_dan)
    k_dan<- min(k_dan, floor(n_dan/2))
    
    #lambda estimate
    lam_dan<- rank_lambda(x_dan, y_dan, k_dan)
    
    #CI
    se_dan<- sqrt((lam_dan/k_dan)*(1-lam_dan*k_dan/n_dan))
    ci_lo<- pmax(lam_dan-1.96*se_dan, 0)
    ci_hi<- pmin(lam_dan+1.96*se_dan, 1)
    
    # stochastic bound
    delta_d<- 0.05
    b_d<- log(2/delta_d)
    p_hat_d<- lam_dan*k_dan/n_dan
    var_est_d<- n_dan*p_hat_d*(1-p_hat_d)/k_dan^2
    stoch_bound_d<- b_d/(3*k_dan)+sqrt(b_d^2/(9*k_dan^2)+2*b_d*var_est_d)
    
    cat(sprintf("Edge %d: Stations %d-%d\n", e, s1, s2))
    cat(sprintf("lambda_hat= %.4f\n", lam_dan))
    cat(sprintf("95%% CI= [%.4f, %.4f]\n", ci_lo, ci_hi))
    cat(sprintf("Stochastic bound= %.4f\n\n", stoch_bound_d))
    
    danube_results<- rbind(danube_results, data.frame(
      edge= e,
      s1= s1,
      s2= s2,
      n= n_dan,
      k= k_dan,
      lambda= round(lam_dan, 4),
      CI_lo= round(ci_lo, 4),
      CI_hi= round(ci_hi, 4)
    ))
    
    #STABILITY PLOT FOR THIS EDGE
    k_grid<- 5:floor(n_dan/3)
    lambda_est<- sapply(k_grid, function(k) {
      rank_lambda(x_dan, y_dan, k)
    })
    
    #Smooth
    lambda_smooth<- stats::filter(lambda_est, rep(1/5, 5), sides = 2)
    lambda_smooth<- as.numeric(lambda_smooth)
    
    valid<- !is.na(lambda_smooth)
    k_valid<- k_grid[valid]
    lam_valid<- lambda_smooth[valid]
    
    abs_diff<- abs(diff(lam_valid))
    
    #plateau detection
    W<- min(15, length(abs_diff)-1)
    
    if (length(abs_diff) > W) {
      rolling_roughness<- sapply(1:(length(abs_diff)-W+1), function(i) {
        sum(abs_diff[i:(i+W-1)])
      })
      
      best_start<- which.min(rolling_roughness)
      plateau_idx<- best_start:(best_start+W)
      
      k_plateau_lo<- k_valid[plateau_idx[1]]
      k_plateau_hi<- k_valid[plateau_idx[length(plateau_idx)]]
      
      plateau_range<- which(k_grid >= k_plateau_lo & k_grid <= k_plateau_hi)
      lam_plateau<- mean(lambda_est[plateau_range])
    } else {
      #fallback
      k_plateau_lo<- min(k_grid)
      k_plateau_hi<- max(k_grid)
      lam_plateau<- mean(lambda_est)
    }
    
    #k*
    k_star_dan<- k_star_fn(n_dan)
    lam_kstar<- rank_lambda(x_dan, y_dan, k_star_dan)
    file_name<- sprintf("plot4_edge_%02d.pdf", e, s1, s2)
    pdf(file_name, width = 7, height = 5)
    plot(k_grid, lambda_est, type = 'l', lwd = 2,
         xlab = 'k', ylab = expression(hat(lambda)),
         main = sprintf("Tail Dependence: Edge %d (%d-%d)", e, s1, s2))
    rect(k_plateau_lo, par("usr")[3], k_plateau_hi, par("usr")[4],
         col = rgb(0.9, 0.9, 0.9, 0.5), border = NA)
    lines(k_grid, lambda_est, lwd = 2)
    abline(h = lam_plateau, col = 'red', lty = 2, lwd = 1.5)
    abline(v = k_star_dan, col = 'blue', lty = 2, lwd = 1.5)
    legend('bottomright',c(expression(hat(lambda)(k)),sprintf('Plateau = %.3f', lam_plateau),
             bquote(k^"*" == .(k_star_dan))),col = c('black', 'red', 'blue'),lty= c(1, 2, 2), lwd= c(2, 1.5, 1.5))
    dev.off()
    cat(sprintf("  Plot saved: %s\n\n", file_name))
  }
  
  cat("Summary table:\n")
  print(danube_results)
  
} else {
  cat("Package graphicalExtremes not available.\n")
  cat("Install with: install.packages('graphicalExtremes')\n")
}
cat("\n")