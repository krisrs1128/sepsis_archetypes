# Bayesian factor models for sepsis activation and drug response

Placeholder numbers are read from `data/results/summary.json` by `render_report()`. Numbers marked "from exploratory checks" come from `docs/checks/` and are recomputed by the tasks.

## 1. Experiment

Each patient's sample is followed through three steps: plasma, then the endothelial lumen, then the lumen with and without drug (NO and DT). We use 50 sepsis patients and 12 markers; 48 patients are in the drug experiment.

![Three-step experiment pipeline](figures/pipeline.pdf)

**Figure 1.** At each step a small factor model describes what the previous step does not explain. Source: `figures/pipeline.tex`.

Three results are reported per patient, each with uncertainty:

- **Activation:** did the endothelium secrete more than this patient's plasma predicts?
- **Level:** are drug-experiment concentrations high given that patient's lumen values?
- **Response:** how did the drug change concentrations?

## 2. Methods

### 2.1 Data

We index patients by $i$ and markers by $a$. Lowercase letters are **log** concentrations:

| Symbol | Meaning |
|---|---|
| $p, \ell$ | plasma, lumen |
| $u, v$ | without drug (NO), with drug (DT) |
| $S = \tfrac12(u + v)$ | level |
| $\Delta = v - u$ | response |

No information is lost by using $S$ and $\Delta$, because $u = S - \tfrac12\Delta$ and $v = S + \tfrac12\Delta$.

- **Logs, without a shift.** Logs cut median plasma skewness from 1.83 to 0.40 (from exploratory checks). A shifted log turns each marker's minimum into an outlier.
- **`_secreted` is not modelled.** It equals $e^{\ell} - d^0_a e^{p}$. We use it only to recover the lab's decay factors $d^0_a$.
- **Detection limits are ignored.** Values at a limit are treated as measured.
- **Used only after fitting:** ARDS, survival, AKI, RRT, subphenotype, Coverage and direct plasma assays. Healthy controls are scored but not fitted.

**Winsorizing.** One rule applies to every patient: limit values to median $\pm$ 3 MAD, marker by marker. For the drug experiment we compute $S$ and $\Delta$ first, then clip each, and also clip $\ell$ where it predicts $S$. For activation we clip each residual from the fitted plasma-lumen curve. In exploratory checks this affected 12 of 600 values and left scores almost unchanged (correlation above 0.99). Realised numbers: {{result:winsor.n_clipped}} of {{result:winsor.n_values}} values clipped; score correlation {{result:winsor.score_cor}}.

Clipping $u$ and $v$ separately moves a patient off its line of constant $\Delta$. Clipping the level preserves the contrast.

### 2.2 Model

Each step has an outcome $y$ and, except for response, a predictor $x$ from the previous step:

$$
y_{ia} = g_a(x_{ia}) + \sigma_a r_{ia}, \qquad
r_{ia} = \lambda_a^\top f_i + \varepsilon_{ia}, \quad f_i \sim N(0, I_K), \quad \varepsilon_{ia} \sim N(0,\psi_a).
$$

| Step | Outcome $y$ | Predictor $x$ | Mean $g_a(x)$ |
|---|---|---|---|
| Activation | $\ell$ | $p$ | $\log(d_a e^{x} + c_a)$ |
| Level | $S$ | $\ell$ | $\alpha_a + \beta_a(x - \bar x_a)$ |
| Response | $\Delta$ | none | $\mu_a$ |

$K$ is the number of factors, and $K = 2$ in every step.

The residual $r_{ia}$ finds patients unusual for one marker. The factor scores $f_i$ find patients unusual across related markers.

![Activation curve](figures/activation.pdf)

**Figure 2.** Lumen is carryover $d_a e^{p}$ plus secretion $c_a$. At low plasma it is mostly secretion; at high plasma, mostly carryover. A patient above the curve (vermillion) secretes more than plasma predicts. Source: `figures/activation.tex`.

**Priors.**

$$
\lambda_a \sim N\left(0, \tfrac{1}{2K} I_K\right), \quad \psi_a^{-1} \sim \mathrm{Gamma}(2, \tfrac12), \quad
\log d_a \sim N(\log d^0_a, 0.2^2), \quad \log c_a \sim N(\tilde\ell_a, 2^2).
$$

Here $d_a$ is the carryover (decay) factor, $c_a$ is secretion and $\tilde\ell_a$ is the median of $\ell_{ia}$ over patients. The coefficients $\alpha_a$, $\beta_a$ and $\mu_a$ get $N(0,1)$ priors after $y$ and $x$ are standardized. The scale $\sigma_a$ is fixed at the residual standard deviation of a least squares fit. The priors on $\lambda$ and $\psi$ give each standardized residual a typical standard deviation of 0.87, close to 1 in the data (from exploratory checks).

**Assumptions.**

1. Patients are independent; factors and noise are Gaussian on the log scale.
2. Markers are independent given the $K$ factors and the predictor.
3. Carryover and secretion add on the original scale.
4. The response does not depend on level or lumen.

**Simulating patients.** The steps combine as $\pi(\ell,S,\Delta \mid p) = \pi(\ell \mid p)\,\pi(S \mid \ell)\,\pi(\Delta)$. From a patient's plasma we can simulate $\ell$, then $u$ and $v$, from the prior or the posterior. Plasma is an input.

### 2.3 Estimation

A Gibbs sampler draws from the full posterior. With residual matrix $R$, $\Psi = \mathrm{diag}(\psi)$:

1. **Scores.** $f_i \sim N(V\Lambda^\top\Psi^{-1}r_i, V)$, $V = (I_K + \Lambda^\top\Psi^{-1}\Lambda)^{-1}$.
2. **Loadings.** $\lambda_a \sim N(A_a F^\top r_{\cdot a}/\psi_a, A_a)$, $A_a = (F^\top F/\psi_a + 2K I_K)^{-1}$.
3. **Noise.** $\psi_a^{-1} \sim \mathrm{Gamma}(2 + n/2,\ \tfrac12 + \tfrac12\lVert r_{\cdot a} - F\lambda_a\rVert^2)$.
4. **Means.** Normal conditional draws for $(\alpha_a,\beta_a)$ or $\mu_a$. For activation, $(\log d_a, \log c_a)$ are updated together by random-walk Metropolis because they are strongly correlated.

Rotating the factors leaves the likelihood unchanged. We take the varimax rotation of the rank-$K$ square root of the posterior mean of $\Lambda\Lambda^\top$ and align every draw to it. Reported sampler diagnostics: smallest effective sample size {{result:diagnostics.min_ess}}; maximum $\hat R$ {{result:diagnostics.max_rhat}}.

### 2.4 Relation to SPEAR

SPEAR (Gygi et al. 2024) fits shared factors to all assays and a response with a cross-validated weight $w$. We keep its Gaussian factor structure and aim, but fit one set of factors per step given the previous step (no $w$), give the response its own factors, and use exact sampling with shrunken loadings instead of a variational approximation with sparse loadings.

### 2.5 Validation

Simulated data use the real plasma values, 50 patients and known parameters.

| Test | Pass when | Result |
|---|---|---|
| Activation scores match truth (median correlation) | $\geq 0.90$ | {{result:validation.activation_cor}} |
| Response scores match truth | $\geq 0.88$ | {{result:validation.response_cor}} |
| 90% intervals for $d_a$ contain truth | 85 to 95% | {{result:validation.d_coverage}} |
| Prior-drawn parameters give uniform posterior ranks | no clear departure | {{result:validation.sbc}} |
| Activation simulated independently of response | rank correlation near 0 | {{result:validation.indep_cor}} |
| Pure noise: largest share explained by factors | reported with real fit | {{result:validation.noise_share}} |
| Smallest effective sample size | $\geq 400$ | {{result:diagnostics.min_ess}} |
| Rust and R samplers agree | within Monte Carlo error | {{result:validation.rust_r_agree}} |

Pure noise matters for interpretation: with few patients, a marker can appear well explained by chance.

### 2.6 Model comparison

Scores are mean log densities per held-out patient (higher is better) and are comparable only within a step.

| Step | Chosen model | Alternatives |
|---|---|---|
| Activation | {{result:compare.activation.chosen}} | {{result:compare.activation.loglin}} (log-linear); {{result:compare.activation.asinh}} (asinh `_secreted`); {{result:compare.activation.noplasma}} (ignoring plasma) |
| Level | {{result:compare.level.chosen}} | {{result:compare.level.all_baseline}} (all baseline, 5 factors); {{result:compare.level.nobaseline}} (no baseline, 3 factors) |
| Response | {{result:compare.response.chosen}} | {{result:compare.response.given_level}} (given level); {{result:compare.response.given_lumen}} (given lumen) |

The chosen models score {{result:compare.activation.chosen}}, {{result:compare.level.chosen}} and {{result:compare.response.chosen}}. Two factors per step is a choice for simplicity, not a clear winner (exploratory checks gave small gains for a third or fourth factor, within about two standard errors). These scores come from the exploratory comparison in `docs/plan.md`, section 3, not from the final fits.

### 2.7 Limits

- **Endothelial activation is harder to measure.** By the lab's factors, about 60 to 90% of lumen vWFA2, thrombomodulin, sTNFR1 and sVCAM1 is carryover (from exploratory checks), so a large secretion change moves $r$ only slightly.
- **Data prefer higher carryover than the lab** for those four markers; scores are stable to the prior standard deviation on $\log d_a$ (from exploratory checks).
- **Level factors may be technical,** possibly including batch effects.
- **The same patients were used to choose and assess models.** Associations with clinical outcomes are exploratory.

## 3. Factor interpretations

Loadings are on the scale of the log concentration (loading times the step's residual scale), so they are comparable across markers within a step. Markers are listed by absolute size. The sign of a factor is arbitrary; we read each factor as "high score means high on the listed markers".

**Activation.** The fit separates two groups, as planned.

- *Factor 1, cytokine:* {{result:loadings.activation_factor1_top}} on the scaled loadings; by raw loading {{result:loadings.activation_factor1_raw_top}}. These are inflammatory cytokines, with PAI-1 and Ang2.
- *Factor 2, endothelial:* {{result:loadings.activation_factor2_top}} on the scaled loadings; by raw loading {{result:loadings.activation_factor2_raw_top}}. These are the endothelial markers, and IL-6 also loads. Because 60 to 90% of lumen vWFA2, thrombomodulin, sTNFR1 and sVCAM1 is carryover (section 2.7), this factor rests on a small secretion signal.

The two factors line up with the collaborators' simple averages: rank correlation {{result:avg.spearman_cytokine}} for cytokine and {{result:avg.spearman_endothelial}} for endothelial. The model still reorders patients: {{result:avg.n_changed_cytokine}} and {{result:avg.n_changed_endothelial}} patients move by 10 or more places or enter or leave the top 10 (cytokine, endothelial). The model discounts what plasma already predicts, which a simple average does not.

**Level.** Factor 1: {{result:loadings.level_factor1_top}}. Factor 2: {{result:loadings.level_factor2_top}}. These describe drug-experiment concentrations that the patient's own lumen does not predict. We do not name them; they may be technical (section 2.7).

**Response.** Factor 1: {{result:loadings.response_factor1_top}}. Factor 2: {{result:loadings.response_factor2_top}}. Response loadings are small on the log scale.

**How much to trust the explained share.** On the real fit, the largest share of any marker explained by the factors is {{result:noise.explained_share_real}} (activation), {{result:noise.level_max_share}} (level) and {{result:noise.response_max_share}} (response). On pure noise with the same sample size the median is {{result:validation.noise_share}} and the 95th percentile {{result:validation.noise_share_p95}}, so the real fits are above what chance gives for the best marker, but a single marker at 0.4 to 0.6 would not be convincing.

## 4. Notable patients

Patient IDs appear only in the rendered file, which is not committed. A patient "stands out" when the posterior probability of being in the top 10 on a factor exceeds 0.8.

- **Cytokine factor:** {{result:top10.cytokine_n80}} patients stand out: {{result:patients.cytokine_standouts}} (probability of top 10). A further {{result:top10.cytokine_n_uncertain}} have a probability between 0.2 and 0.8 and cannot be called.
- **Endothelial factor:** {{result:top10.endothelial_n80}} patients stand out: {{result:patients.endothelial_standouts}}. A further {{result:top10.endothelial_n_uncertain}} are uncertain.

**Plan against results.** The plan expected 5 and 8 confident patients with 12 and 4 uncertain. The fit gives {{result:top10.cytokine_n80}} and {{result:top10.endothelial_n80}} confident, with {{result:top10.cytokine_n_uncertain}} and {{result:top10.endothelial_n_uncertain}} uncertain. The cytokine counts agree; the endothelial list is shorter by one confident and longer by one uncertain patient. The plan numbers came from exploratory fits with different settings.

**Clinical associations (exploratory).** We tested {{result:clinical.n_tests}} score and outcome pairs (activation, level and response factors against ARDS, survival, AKI, RRT, subphenotype and the other recorded variables). {{result:clinical.n_raw_below_05}} have an unadjusted p below 0.05, as expected by chance from this many tests. After Benjamini-Hochberg adjustment the smallest adjusted p is {{result:clinical.min_adj_p}} ({{result:clinical.top_variable}} against {{result:clinical.top_score}}), and {{result:clinical.n_bh_below_01}} are below 0.1. After Holm adjustment the smallest is {{result:clinical.min_holm_p}}. **No association is significant.** The same patients were used to choose and assess the models, so even a nominal association would be a hypothesis, not a finding.

## 5. What the model fails to capture

Predictive checks simulate new data from the fitted level and response models and compare with the observed data. Each line gives the observed value, the Bayesian p-value and the 90% range of replicates.

- **Arms are fitted well.** Correlation between $u$ and $v$: observed {{result:ppc.cor_arms}} (p {{result:ppc.cor_arms_p}}, range {{result:ppc.cor_arms_range}}). Share of values that rise with the drug: {{result:ppc.frac_rise_drug}} (p {{result:ppc.frac_rise_drug_p}}, range {{result:ppc.frac_rise_drug_range}}). Correlation between markers: {{result:ppc.marker_cor}} (p {{result:ppc.marker_cor_p}}, range {{result:ppc.marker_cor_range}}).
- **Skewness is borderline.** Median absolute skewness of $u$ is {{result:ppc.skewness}}, at the top of the replicate range {{result:ppc.skewness_range}} (p {{result:ppc.skewness_p}}). The Gaussian model slightly understates skew.
- **Extreme patients carry too much of the first principal component.** The most influential patient accounts for {{result:ppc.max_influence}} of the first principal component of $u$, at the edge of the replicate range {{result:ppc.max_influence_range}} (p {{result:ppc.max_influence_p}}). This is a weak signal, but it says a few extreme patients may drive a common axis that two Gaussian factors do not describe.
- **The third factor is not reproduced.** Of the refits, {{result:refit.stable_count}} are stable and {{result:refit.unstable_count}} are not. Both unstable ones are the 3-factor refits: activation (Spearman {{result:refit.factors3_activation_rho}}, {{result:refit.factors3_activation_overlap}} of 10 top patients shared) and level ({{result:refit.factors3_level_rho}}, {{result:refit.factors3_level_overlap}} shared). Stability needs correlation of at least 0.9 and 7 shared. So the two-factor structure is robust to dropping extreme patients, to not clipping and to fixing the decay factors, but adding a factor changes the existing ones. Rankings in those steps should not be over-read.
- **Carryover limits activation** (section 2.7): the endothelial factor rests on a small secretion signal and on lab decay factors that the data partly contradict.
- **Level factors may be technical,** and no clinical variable explains them.
- **Model choice and assessment share patients.** Held-out scores and associations are exploratory.
- **Small sample.** 50 patients (48 in the drug experiment) and 12 markers: factor structure beyond two factors cannot be resolved.

## 6. Validation of the sampler

Full table: `notes/table4.csv`. The checks use simulated data, not the clinical data. All pass the thresholds in section 2.5.

- Activation scores match the truth with median correlation {{result:validation.activation_cor}}; response scores {{result:validation.response_cor}}.
- 90% intervals for $d_a$ cover the truth {{result:validation.d_coverage}} of the time (activation / level / response).
- Rank uniformity: {{result:validation.sbc}}. The sampler fixes the noise scale from least squares; if the test also fixes it from the data, noise parameters show departures ({{result:validation.sbc_fixed_s}} parameters below 0.01). That is a flaw of the test, which does not match the sampler, not of the sampler. Passing the true scale restores uniform ranks.
- Independent simulation: mean rank correlation {{result:validation.indep_cor}}, median absolute {{result:validation.indep_abs_cor}}.
- Smallest effective sample size: {{result:validation.min_ess_sim}} in simulation, {{result:diagnostics.min_ess}} on the real fits; largest $\hat R$ {{result:diagnostics.max_rhat}}.
- Rust and R samplers: {{result:validation.rust_r_agree}}. The largest value, {{result:validation.rust_r_real_z}}, is on the real activation data and is under the threshold of 4, but a longer run would tighten it.
- Independence and noise studies use 40 simulated datasets and short chains.
