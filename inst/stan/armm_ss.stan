data {
    // indices
    int n_obs;                          // # observations
    int n_ts;                           // # time series
    array[n_ts] int obs_per;                  // # observations per time series
    int n_coef;                         // # coefficients (fixed effects + intercepts)
    array[n_coef] int g_per_ff;               // # groups per fixed effect
    array[sum(g_per_ff)] int lev_per_g;       // # levels per group (repeated by fixed effect)
    array[n_ts, sum(g_per_ff)] int b_groups;  // grouping structure for betas
    array[n_ts] int p_groups;                 // grouping structure for phis
    int<lower=0, upper=1> change;       // logical for parameterization
                                        // (0 = predict mean; 1 = predict change);
    // data
    array[n_obs] real y;                      // response variables
    array[n_obs, n_coef] real x;              // predictor variables
    array[n_obs] real<lower=0> time;          // response variable times
    real<lower=0> p_bound;              // upper bound for phis
}
parameters {
    array[n_coef] real alpha;                         // fixed effects and intercepts
    array[sum(lev_per_g)] real z;                     // standardized variates for group levels
    // real<lower=0, upper=p_bound> phi[max(p_groups)];  // autoregressive parameter for each
    array[max(p_groups)] real<lower=0, upper=1> phi;  // autoregressive parameter for each
    array[sum(g_per_ff)] real<lower=0> sig_beta;      // group standard deviations
    array[n_obs - n_ts] real ze;                      // random deviates for proc. error
    real<lower=0> sig_proc;                     // process error standard deviation
    real<lower=0> sig_obs;                      // observation error standard deviation
}
transformed parameters {
    array[n_ts,n_coef] real beta; // coefficients
    array[n_obs] real y_pred;     // predicted values
    {
        int xy_pos = 1;         // position in x and y vectors
        // loop over time series:
        for (ts in 1:n_ts){
            int beta_pos = 1;   // position in sig_beta vector
            // loop over coefficients:
            for (c in 1:n_coef){
                if(g_per_ff[c]==0) {
                    beta[ts,c] = alpha[c];
                } else {
                    array[g_per_ff[c]] real sigs;
                    array[g_per_ff[c]] real zs;
                    // loop over groups:
                    for(i in beta_pos:(beta_pos + g_per_ff[c] - 1)){
                        sigs[i - beta_pos + 1] = sig_beta[i];
                        zs[i - beta_pos + 1] = z[b_groups[ts, i]];
                    } // i
                    // calculate coefficients (fixed + random effect):
                    beta[ts,c] = alpha[c] + dot_product(sigs, zs);
                    beta_pos += g_per_ff[c];
                }
            } // c
            // predicted values:
            if (change == 1) {
                y_pred[xy_pos] = dot_product(beta[ts,], x[xy_pos,]);
                    for (t in (xy_pos + 1):(xy_pos + obs_per[ts] - 1)) {
                        y_pred[t] = dot_product(beta[ts,], x[t,]) +
                            phi[p_groups[ts]]^(time[t] - time[t-1]) * y_pred[t-1]+
                                sig_proc * ze[t - ts];
                } // t
            } else {
                y_pred[xy_pos] = dot_product(beta[ts,], x[xy_pos,]);
                    for (t in (xy_pos + 1):(xy_pos + obs_per[ts] - 1)) {
                        y_pred[t] = dot_product(beta[ts,], x[t,]) +
                            phi[p_groups[ts]]^(time[t] - time[t-1]) *
                                (y_pred[t-1] - dot_product(beta[ts,], x[t-1,]))+
                                sig_proc * ze[t - ts];
                } // t
            }
           xy_pos += obs_per[ts];
        } // ts
    }
}
model {
    // priors:
    alpha ~ normal(0, 1);
    z ~ normal(0, 1);
    for (i in 1:sum(g_per_ff)){
        sig_beta[i] ~ gamma(1.5, 3);
    }
    for (i in 1:max(p_groups)){
        // phi[i] ~ normal(0, 0.5) T[0, p_bound];
        phi[i] ~ beta(2, 2);
    }
    ze ~ normal(0, 1);
    sig_obs ~ gamma(1.5, 3);
    sig_proc ~ gamma(1.5, 3);
    // observations:
    y ~ normal(y_pred, sig_obs);
}
generated quantities {
  array[n_obs] real log_lik;
  real log_lik_sum;
  for(i in 1:n_obs){
    log_lik[i] = normal_lpdf(y[i] | y_pred[i], sig_obs);
  }
  log_lik_sum = sum(log_lik);
}
