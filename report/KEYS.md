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
| validation.sbc_fixed_s | KS p<0.01 counts when SBC fixes the noise scale from data |
| validation.indep_abs_cor | Median absolute rank correlation, independent simulation |
| validation.noise_share_p95 | 95th percentile of the pure-noise largest share |
| validation.min_ess_sim | Smallest ESS over simulated fits |
| validation.rust_r_real_z | Largest |z| of Rust vs R on real activation data |
| loadings.activation_factor1_raw_top | Top 5 raw loadings, activation factor 1 |
| loadings.activation_factor2_raw_top | Top 5 raw loadings, activation factor 2 |
| loadings.level_factor1_top | Top markers, level factor 1 |
| loadings.level_factor2_top | Top markers, level factor 2 |
| loadings.response_factor1_top | Top markers, response factor 1 |
| loadings.response_factor2_top | Top markers, response factor 2 |
| noise.level_max_share | Largest share explained, level step, real fit |
| noise.response_max_share | Largest share explained, response step, real fit |
| patients.cytokine_standouts | Stand-out patient IDs and probabilities, cytokine factor (rendered file only) |
| patients.endothelial_standouts | Same, endothelial factor |
| avg.spearman_cytokine | Rank correlation of cytokine factor with simple average |
| avg.spearman_endothelial | Rank correlation of endothelial factor with simple average |
| avg.n_changed_cytokine | Patients whose rank changes, cytokine |
| avg.n_changed_endothelial | Patients whose rank changes, endothelial |
| clinical.n_tests | Number of clinical association tests |
| clinical.min_holm_p | Smallest Holm-adjusted p-value |
| clinical.min_raw_p | Smallest unadjusted p-value |
| clinical.n_bh_below_01 | Tests with BH-adjusted p below 0.1 |
| clinical.n_raw_below_05 | Tests with unadjusted p below 0.05 |
| clinical.top_variable | Clinical variable of the smallest adjusted p |
| clinical.top_score | Score of the smallest adjusted p |
| ppc.cor_arms_p / _range | p-value and 90% replicate range, same for frac_rise_drug, skewness, marker_cor, max_influence (suffix `_p`, `_range`) |
| refit.factors3_activation_rho / _overlap | Unstable 3-factor refit, activation: Spearman and shared top-10 count |
| refit.factors3_level_rho / _overlap | Same, level |
