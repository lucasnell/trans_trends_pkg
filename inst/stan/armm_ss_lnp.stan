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
    array[n_obs] int y;                      // response variables
    array[n_obs, n_coef] real x;              // predictor variables
    array[n_obs] real<lower=0> time;          // response variable times
    real<lower=0> p_bound;              // upper bound for phis
    int<lower=0, upper=1> start_stat;   // logical for first latent state of each series
                                        // (0 = x * beta, no process error;
                                        //  1 = drawn from stationary distribution)
    array[start_stat ? n_ts : 0, n_coef] real x_start; // predictors for the first
                                        // state's mean when start_stat = 1
    // real offset[n_obs];                 // offsets
    vector[n_obs] y_offset;                 // offsets
}
parameters {
    array[n_coef] real alpha;                         // fixed effects and intercepts
    array[sum(lev_per_g)] real z;                     // standardized variates for group levels
    // real<lower=0, upper=p_bound> phi[max(p_groups)];  // autoregressive parameter for each
    array[max(p_groups)] real<lower=0, upper=1> phi;  // autoregressive parameter for each
    array[sum(g_per_ff)] real<lower=0> sig_beta;      // group standard deviations
    array[n_obs - n_ts] real ze;                      // random deviates for proc. error
    array[start_stat ? n_ts : 0] real ze_start;       // random deviates for first states
    real<lower=0> sig_proc;                     // process error standard deviation
    real<lower=0> sig_obs;                      // observation error standard deviation
    array[n_obs] real<lower=0> y_pred;                 // predicted value with observation error
}
transformed parameters {
    array[n_ts,n_coef] real beta; // coefficients
    // real ly_pred[n_obs];     // predicted values
    vector[n_obs] ly_pred;     // predicted values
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
            // first latent state:
            if (start_stat == 1) {
                // autoregressive coefficient over the series' first time step:
                real ph = phi[p_groups[ts]];
                real mu_start = dot_product(beta[ts,], x_start[ts,]);
                if (obs_per[ts] > 1) ph = ph^(time[xy_pos+1] - time[xy_pos]);
                if (change == 1) mu_start /= 1 - ph;
                ly_pred[xy_pos] = mu_start + sig_proc / sqrt(1 - square(ph)) * ze_start[ts];
            } else {
                ly_pred[xy_pos] = dot_product(beta[ts,], x[xy_pos,]);
            }
            // predicted values:
            if (change == 1) {
                for (t in (xy_pos + 1):(xy_pos + obs_per[ts] - 1)) {
                    ly_pred[t] = dot_product(beta[ts,], x[t,]) +
                        phi[p_groups[ts]]^(time[t] - time[t-1]) * ly_pred[t-1]+
                        // offset[t] +
                        sig_proc * ze[t - ts];
                } // t
            } else {
                for (t in (xy_pos + 1):(xy_pos + obs_per[ts] - 1)) {
                    ly_pred[t] = dot_product(beta[ts,], x[t,]) +
                        phi[p_groups[ts]]^(time[t] - time[t-1]) *
                        (ly_pred[t-1] - dot_product(beta[ts,], x[t-1,]))+
                        // offset[t] +
                        sig_proc * ze[t - ts];
                } // t
            }
           xy_pos += obs_per[ts];
        } // ts
    }
}
model {
    // priors:
    alpha ~ normal(0, 5);
    z ~ normal(0, 1);
    for (i in 1:sum(g_per_ff)){
        sig_beta[i] ~ gamma(1.5, 3);
    }
    for (i in 1:max(p_groups)){
        // phi[i] ~ normal(0, 0.5) T[0, p_bound];
        phi[i] ~ beta(2, 2);
    }
    ze ~ normal(0, 1);
    ze_start ~ normal(0, 1);
    sig_obs ~ gamma(1.5, 3);
    sig_proc ~ gamma(1.5, 3);
    // likelihood:
    // y_pred ~ lognormal(ly_pred, sig_obs);
    y_pred ~ lognormal(ly_pred + y_offset, sig_obs);
    y ~ poisson(y_pred);
}
generated quantities {
  array[n_obs] real log_lik;
  real log_lik_sum;
  for(i in 1:n_obs){
    log_lik[i] = poisson_lpmf(y[i] | y_pred[i]) +
                  lognormal_lpdf(y_pred[i] | ly_pred[i] + y_offset[i], sig_obs);
  }
  log_lik_sum = sum(log_lik);
}
