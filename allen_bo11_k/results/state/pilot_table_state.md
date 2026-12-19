| statistic | real median [95% CI] | gain-only sim | real − sim [95% CI] | real>sim | p | p Holm | pc0.5 | pc1.0 | p pc1.0 vs sim |
|---|---|---|---|---|---|---|---|---|---|
| A1 encoding: R2(INT) - R2(MIX) x100 | 0.368 [0.244, 0.492] | -0.016 | 0.384 [0.264, 0.505] | 2/2 |  | 1.0000 | 0.123 | 0.287 |  |
| A2 generalisation gap, direction (d') | 0.287 [0.193, 0.381] | 0.393 | -0.107 [-0.656, 0.442] | 1/2 |  | 1.0000 | 0.475 | 0.410 |  |
| A2 generalisation gap, TF (d') | 0.276 [0.174, 0.377] | 0.094 | 0.181 [0.087, 0.276] | 2/2 |  | 1.0000 | 0.153 | 0.338 |  |
| A2 state-aware - pooled, direction | -0.489 [-0.698, -0.279] | -0.457 | -0.032 [-0.201, 0.137] | 1/2 |  | 1.0000 | -0.173 | -0.588 |  |
| A2 state-aware - pooled, TF | -0.163 [-0.254, -0.073] | -0.244 | 0.080 [0.003, 0.158] | 2/2 |  | 1.0000 | -0.233 | -0.184 |  |
| A2 within-state - pooled, direction | 0.230 [0.196, 0.263] | 0.247 | -0.017 [-0.035, 0.000] | 1/2 |  | 1.0000 | 0.428 | 0.280 |  |
| A2 within-state - pooled, TF | 0.150 [0.048, 0.252] | -0.003 | 0.153 [0.123, 0.183] | 2/2 |  | 1.0000 | -0.007 | 0.106 |  |
| A3 state effect log(d'hi/d'lo), direction | 0.168 [0.036, 0.299] | 0.280 | -0.112 [-0.225, 0.001] | 1/2 |  | 1.0000 | 0.326 | 0.325 |  |
| A3 state effect log(d'hi/d'lo), TF | 0.552 [0.543, 0.560] | 0.558 | -0.006 [-0.028, 0.016] | 1/2 |  | 1.0000 | 1.256 | 1.118 |  |
| A3 interaction TF - direction (log ratio) | 0.384 [0.261, 0.507] | 0.278 | 0.106 [0.015, 0.198] | 2/2 |  | 1.0000 | 0.930 | 0.792 |  |
| A2 gain-only decoder d', direction | -0.024 [-0.028, -0.020] | 0.097 |  [, ] | 0/2 |  | 1.0000 |  |  |  |
| A2 gain-only decoder d', TF | 0.057 [0.036, 0.079] | 0.037 |  [, ] | 2/2 |  | 1.0000 |  |  |  |

| secondary / control | real median [95% CI] | p vs 0 | sim | real − sim [95% CI] | p real vs sim | pc1.0 | p pc1.0 vs sim |
|---|---|---|---|---|---|---|---|
| A1 time-blocked CV | 0.384 [0.239, 0.530] |  | -0.016 | 0.400 [0.258, 0.543] |  | 0.287 |  |
| A1 drift-controlled INTD-MIXD | 0.404 [0.252, 0.556] |  | -0.032 | 0.435 [0.284, 0.587] |  | 0.218 |  |
| A1 beyond rate-nonlinear gain INTQ-MIXQ | 0.327 [0.183, 0.470] |  | -0.013 | 0.340 [0.197, 0.483] |  | 0.258 |  |
| A1 MIX+mu^2 - MIX | -0.233 [-0.312, -0.153] |  | -0.253 | 0.020 [-0.044, 0.084] |  | -0.108 |  |
| A1 state residualised on running+time | 0.013 [-0.016, 0.041] |  |  |  [, ] |  |  |  |
| A1 session time in place of state | 0.439 [-0.038, 0.915] |  |  |  [, ] |  |  |  |
| A2 gap, random splits, direction | 0.960 [0.839, 1.081] |  | 0.521 | 0.439 [0.378, 0.500] |  | 0.734 |  |
| A2 gap, random splits, TF | 0.438 [0.329, 0.548] |  | 0.125 | 0.313 [0.252, 0.374] |  | 0.306 |  |
| A3 interaction, random splits | 0.280 [0.163, 0.398] |  | 0.073 | 0.208 [0.187, 0.228] |  | 0.798 |  |
| A3 interaction, absolute d' | -0.261 [-1.093, 0.570] |  | -0.947 | 0.686 [0.194, 1.177] |  | -0.665 |  |
| A2 gap TF, AUC-d' | 0.365 [0.194, 0.536] |  | 0.049 | 0.316 [0.182, 0.450] |  | 0.337 |  |
| drift: early/late gap, direction | 1.927 [1.621, 2.234] |  | 0.164 | 1.763 [1.604, 1.923] |  | 0.147 |  |
| drift: early/late gap, TF | 0.593 [0.462, 0.724] |  | 0.097 | 0.496 [0.352, 0.640] |  | 0.134 |  |
| residual-state gap, direction | 0.139 [0.042, 0.237] |  |  |  [, ] |  |  |  |
| residual-state gap, TF | 0.181 [0.158, 0.204] |  |  |  [, ] |  |  |  |
| residual-state effect TF | -0.169 [-0.211, -0.127] |  |  |  [, ] |  |  |  |
| residual-state interaction | -0.344 [-0.396, -0.291] |  |  |  [, ] |  |  |  |

confounds / context (medians): n_mice=2, s_run=0.640, s_t0=0.084, s_autocorr1=0.791, state_time_overlap=0.501, s_stim_share=0.071, s_ghat_within=0.999, gain_pupil=, n_pupil=0, R2_MIX=0.195, drift_gain=0.136, R2_MIX_resid=0.009, ntrain_dir_blocked=15.188, ntrain_tf_blocked=24.250, within_dir=5.427, within_tf=1.418, excess_dR2_vs_s_run=-1.000, excess_inter_vs_s_run=1.000, excess_dR2_vs_gain_pupil=
