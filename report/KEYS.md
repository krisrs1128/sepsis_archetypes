# Placeholder keys

Each `{{result:<key>}}` is read from `data/results/summary.json`; dots walk nested objects. Each value must be a single scalar.

| Key | Meaning |
|---|---|
| winsor.n_clipped | Residual values clipped by Winsorizing in the activation step |
| winsor.n_values | Total residual values in the activation step |
| winsor.score_cor | Correlation of activation scores with and without Winsorizing |
| diagnostics.min_ess | Smallest effective sample size over all parameters |
| diagnostics.max_rhat | Largest R-hat over all parameters |
| validation.activation_cor | Median correlation of activation scores with truth (simulation) |
| validation.response_cor | Median correlation of response scores with truth (simulation) |
| validation.d_coverage | Coverage of 90% intervals for d_a |
| validation.sbc | Verdict of the rank-uniformity test (300 datasets) |
| validation.indep_cor | Rank correlation of activation and response when simulated independently |
| validation.noise_share | Largest share of any marker explained by factors on pure noise |
| validation.rust_r_agree | Verdict of Rust vs R sampler agreement |
| compare.activation.chosen | Held-out score, chosen activation model |
| compare.activation.loglin | Held-out score, log-linear on plasma |
| compare.activation.asinh | Held-out score, asinh of _secreted |
| compare.activation.noplasma | Held-out score, lumen ignoring plasma |
| compare.level.chosen | Held-out score, chosen level model |
| compare.level.all_baseline | Held-out score, all baseline markers, 5 factors |
| compare.level.nobaseline | Held-out score, no baseline, 3 factors |
| compare.response.chosen | Held-out score, chosen response model |
| compare.response.given_level | Held-out score, response given level |
| compare.response.given_lumen | Held-out score, response given lumen |
| loadings.activation_factor1_top | Top markers on activation factor 1 |
| loadings.activation_factor2_top | Top markers on activation factor 2 |
| loadings.level_top | Top markers on level factors |
| loadings.response_top | Top markers on response factors |
| noise.explained_share_real | Largest share of any marker explained by factors, real fit |
| top10.cytokine_n80 | Patients with >80% probability in top 10 on cytokine factor |
| top10.endothelial_n80 | Same, endothelial factor |
| top10.cytokine_n_uncertain | Patients with uncertain top-10 status, cytokine factor |
| top10.endothelial_n_uncertain | Same, endothelial factor |
| clinical.min_adj_p | Smallest adjusted p-value over clinical associations |
| ppc.cor_arms | Predictive check: correlation between NO and DT arms |
| ppc.frac_rise_drug | Predictive check: share of markers rising with drug |
| ppc.skewness | Predictive check: skewness |
| ppc.marker_cor | Predictive check: correlations between markers |
| ppc.max_influence | Predictive check: influence of the most extreme patient |
| refit.stable_count | Number of refit findings marked stable |
| refit.unstable_count | Number of refit findings marked unstable |
