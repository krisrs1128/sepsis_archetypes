# Bayesian factor models for sepsis activation and drug response

Numbers written as `{{result:key}}` are read from `data/results/summary.json` by `render_report()`. Numbers marked "from exploratory checks" come from `docs/checks/` and are recomputed by the tasks.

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

For patient $i$ and marker $a$, let $P_{ia}$ and $L_{ia}$ be plasma and lumen concentrations. For the drug experiment,

$$
S_{ia} = \tfrac12(\log \mathrm{NO}_{ia} + \log \mathrm{DT}_{ia}), \qquad
\Delta_{ia} = \log \mathrm{DT}_{ia} - \log \mathrm{NO}_{ia}.
$$

No information is lost: $\log \mathrm{NO} = S - \tfrac12\Delta$ and $\log \mathrm{DT} = S + \tfrac12\Delta$.

- **Logs, without a shift.** Logs cut median plasma skewness from 1.83 to 0.40 (from exploratory checks). A shifted log turns each marker's minimum into an outlier.
- **`_secreted` is not modelled.** It equals $L - d^{\mathrm{lab}}_a P$. We use it only to recover the lab's decay factors $d^{\mathrm{lab}}_a$.
- **Detection limits are ignored.** Values at a limit are treated as measured.
- **Used only after fitting:** ARDS, survival, AKI, RRT, subphenotype, Coverage and direct plasma assays. Healthy controls are scored but not fitted.

**Winsorizing.** One rule applies to every patient: limit values to median $\pm$ 3 MAD, marker by marker. For the drug experiment we compute $S$ and $\Delta$ first, then clip each, and also clip $\log L$ where it predicts $S$. For activation we clip each residual from the fitted plasma-lumen curve. In exploratory checks this affected 12 of 600 values and left scores almost unchanged (correlation above 0.99). Realised numbers: {{result:winsor.n_clipped}} of {{result:winsor.n_values}} values clipped; score correlation {{result:winsor.score_cor}}.

Clipping NO and DT separately moves a patient off its line of constant $\Delta$. Clipping the level preserves the contrast.

### 2.2 Model

Each step has an outcome $y$ and, except for response, a predictor $x$ from the previous step:

$$
y_{ia} = m_a(x_{ia};\theta_a) + s_a r_{ia}, \qquad
r_{ia} = \lambda_a^\top f_i + \varepsilon_{ia}, \quad f_i \sim N(0, I_2), \quad \varepsilon_{ia} \sim N(0,\psi_a).
$$

| Step | Outcome $y$ | Predictor $x$ | Expected value $m_a$ |
|---|---|---|---|
| Activation | $\log L$ | $\log P$ | $\log(d_a e^{x} + c_a)$ |
| Level | $S$ | $\log L$ | $\alpha_a + \beta_a(x - \bar x_a)$ |
| Response | $\Delta$ | none | $\mu_a$ |

The residual $r_{ia}$ finds patients unusual for one marker. The factor scores $f_i$ find patients unusual across related markers.

![Activation curve](figures/activation.pdf)

**Figure 2.** Lumen is carryover $d_a P$ plus secretion $c_a$. At low plasma it is mostly secretion; at high plasma, mostly carryover. A patient above the curve (vermillion) secretes more than plasma predicts. Source: `figures/activation.tex`.

**Priors.**

$$
\lambda_a \sim N(0, \tfrac14 I_2), \quad \psi_a^{-1} \sim \mathrm{Gamma}(2, \tfrac12), \quad
\log d_a \sim N(\log d^{\mathrm{lab}}_a, 0.2^2), \quad \log c_a \sim N(\mathrm{med}_i \log L_{ia}, 2^2).
$$

The coefficients $\alpha_a$, $\beta_a$ and $\mu_a$ get $N(0,1)$ priors after $y$ and $x$ are standardized. The scale $s_a$ is fixed at the residual standard deviation of a least squares fit. The priors on $\lambda$ and $\psi$ give each standardized residual a typical standard deviation of 0.87, close to 1 in the data (from exploratory checks).

**Assumptions.**

1. Patients are independent; factors and noise are Gaussian on the log scale.
2. Markers are independent given the two factors and the predictor.
3. Carryover and secretion add on the original scale.
4. The response does not depend on level or lumen.

**Simulating patients.** The steps combine as $p(L,S,\Delta \mid P) = p(L \mid P)\,p(S \mid L)\,p(\Delta)$. From a patient's plasma we can simulate lumen, then NO and DT, from the prior or the posterior. Plasma is an input.

### 2.3 Estimation

A Gibbs sampler draws from the full posterior. With residual matrix $R$, $\Psi = \mathrm{diag}(\psi)$:

1. **Scores.** $f_i \sim N(V\Lambda^\top\Psi^{-1}r_i, V)$, $V = (I_2 + \Lambda^\top\Psi^{-1}\Lambda)^{-1}$.
2. **Loadings.** $\lambda_a \sim N(A_a F^\top r_{\cdot a}/\psi_a, A_a)$, $A_a = (F^\top F/\psi_a + 4I_2)^{-1}$.
3. **Noise.** $\psi_a^{-1} \sim \mathrm{Gamma}(2 + n/2,\ \tfrac12 + \tfrac12\lVert r_{\cdot a} - F\lambda_a\rVert^2)$.
4. **Expected values.** Normal conditional draws for $(\alpha_a,\beta_a)$ or $\mu_a$. For activation, $(\log d_a, \log c_a)$ are updated together by random-walk Metropolis because they are strongly correlated.

Rotating the factors leaves the likelihood unchanged. We take the varimax rotation of the posterior mean of $\Lambda\Lambda^\top$ and align every draw to it. Reported sampler diagnostics: smallest effective sample size {{result:diagnostics.min_ess}}; maximum $\hat R$ {{result:diagnostics.max_rhat}}.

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

From exploratory checks, the chosen models scored 4.5, -0.4 and 10.3 respectively; two factors per step is a choice for simplicity, not a clear winner.

### 2.7 Limits

- **Endothelial activation is harder to measure.** By the lab's factors, about 60 to 90% of lumen vWFA2, thrombomodulin, sTNFR1 and sVCAM1 is carryover (from exploratory checks), so a large secretion change moves $r$ only slightly.
- **Data prefer higher carryover than the lab** for those four markers; scores are stable to the prior standard deviation on $\log d_a$ (from exploratory checks).
- **Level factors may be technical,** possibly including batch effects.
- **The same patients were used to choose and assess models.** Associations with clinical outcomes are exploratory.

## 3. Factor interpretations

TODO (needs `{{result:loadings.activation_factor1_top}}`, `{{result:loadings.activation_factor2_top}}`, `{{result:loadings.level_top}}`, `{{result:loadings.response_top}}`, `{{result:noise.explained_share_real}}`).

## 4. Notable patients

TODO (needs `{{result:top10.cytokine_n80}}`, `{{result:top10.endothelial_n80}}`, `{{result:top10.cytokine_n_uncertain}}`, `{{result:top10.endothelial_n_uncertain}}`, `{{result:clinical.min_adj_p}}`).

## 5. What the model fails to capture

TODO (needs `{{result:ppc.cor_arms}}`, `{{result:ppc.frac_rise_drug}}`, `{{result:ppc.skewness}}`, `{{result:ppc.marker_cor}}`, `{{result:ppc.max_influence}}`, `{{result:refit.stable_count}}`, `{{result:refit.unstable_count}}`).
