# Bayesian factor models for sepsis activation and drug response: plan

We follow each patient's sample through the experiment: plasma, then the endothelial lumen, then the lumen with and without drug. At each step a small factor model describes what the previous step does not explain. This gives three results per patient, with uncertainty:

- **Activation:** did the endothelium secrete more than this patient's plasma predicts?
- **Level:** are concentrations in the drug experiment high given that patient's lumen values?
- **Response:** how did the drug change concentrations?

All three use the same model and the same sampler. There are no tuning weights and no data splitting. Section 7 has two questions for the lab.

The numbers below come from exploratory scripts in `docs/checks/`. The tasks recompute them.

## 1. Data

We use the 50 sepsis patients and 12 markers, indexed by patient $i$ and marker $a$. Lowercase letters are **log** concentrations:

| Symbol | Meaning |
|---|---|
| $p, \ell$ | plasma, lumen |
| $u, v$ | without drug (NO), with drug (DT) |
| $S = \tfrac12(u + v)$ | level |
| $\Delta = v - u$ | response |

The drug experiment has 48 patients. Nothing is lost by using $S$ and $\Delta$, because $u = S - \tfrac12\Delta$ and $v = S + \tfrac12\Delta$.

- **Logs, without a shift.** All modelled concentrations are positive. The logs cut median plasma skewness from 1.83 to 0.40. The shifted log used earlier turns each marker's minimum into an outlier.
- **`_secreted` is not modelled.** It equals $e^{\ell} - d^0_a e^{p}$, so we use it only to recover the lab's decay factors $d^0_a$.
- **Detection limits are ignored.** Values at a limit are treated as measured.
- **Used only after fitting:** ARDS, survival, AKI, RRT, subphenotype, Coverage and the direct plasma assays (such as DNase and mtDNA). Healthy controls are scored for reference but not fitted.

### Winsorizing

One rule applies to every patient: limit values to $\mathrm{median} \pm 3\,\mathrm{MAD}$, marker by marker.

- **Drug experiment:** compute $S$ and $\Delta$ first, then clip each. Also clip $\ell$ where it predicts $S$.
- **Activation:** clip each residual from the fitted plasma-lumen curve. This affects 12 of 600 values and leaves the scores almost unchanged (correlation above 0.99).

![Clipping each arm changes the contrast; clipping the level preserves it](figures/contrast.svg)

**Figure 1.** Why we clip $S$ and $\Delta$ rather than $u$ and $v$. Clipping each arm separately (grey) moves a patient off its line of constant $\Delta$; for IL6 in #0002, that turns a change of -0.08 into +0.35. We instead clip the level (red), which leaves $\Delta$ unchanged. $\Delta$ is then limited separately, only if it is itself extreme.

## 2. Model

Each step has an outcome $y$ and, except for response, a predictor $x$ from the step before:

$$
\begin{aligned}
y_{ia} &= g_a(x_{ia}) + \sigma_a r_{ia}, \\
r_{ia} &= \lambda_a^\top f_i + \varepsilon_{ia}, \qquad f_i \sim N(0, I_K), \quad \varepsilon_{ia} \sim N(0, \psi_a).
\end{aligned}
$$

| Step | Outcome $y$ | Predictor $x$ | Mean $g_a(x)$ |
|---|---|---|---|
| Activation | $\ell$ | $p$ | $\log(d_a e^{x} + c_a)$ |
| Level | $S$ | $\ell$ | $\alpha_a + \beta_a (x - \bar x_a)$ |
| Response | $\Delta$ | none | $\mu_a$ |

The number of factors $K \geq 1$ is a hyperparameter that the user sets separately for each step. The default is 2.

![Plasma predicts lumen, lumen predicts level, and response stands alone](figures/dag.svg)

**Figure 2.** The three steps as one graph. Each outcome depends on its own factor scores $f_i$ (red) and its own marker parameters; superscripts, omitted in the text, name the outcome. Plasma predicts lumen and lumen predicts level, but no arrow enters $\Delta$ from an earlier step. The arms $u$ and $v$ follow exactly from $S$ and $\Delta$. Priors with fixed constants are not drawn, except the lab's decay factor $d^0_a$.

The residual $r_{ia}$ finds patients who are unusual for a single marker. The factor scores $f_i$ find patients who are unusual across related markers.

![A patient above the curve secretes more than plasma predicts](figures/activation.svg)

**Figure 3.** At low plasma, lumen is mostly secretion $c_a$. At high plasma, it is mostly carryover $d_a e^{p}$. Patient 1 sits above the curve and is activated. Patient 2 has more in the lumen, but no more than plasma predicts.

![A patient's residuals are projected onto the factor plane and shrunk](figures/factors.svg)

**Figure 4.** The 12 residuals of a patient are a point in $\mathbb{R}^{12}$. Here $K = 2$. The model projects this point onto the plane spanned by the $K$ loading vectors, weighting markers by their precision, and shrinks it toward zero. The ellipse is the remaining uncertainty, which we report for every patient.

### Priors

$$
\lambda_a \sim N\left(0, \tfrac{1}{2K} I_K\right), \qquad \psi_a^{-1} \sim \mathrm{Gamma}(2, \tfrac12), \qquad
\log d_a \sim N(\log d^0_a,\ 0.2^2), \qquad \log c_a \sim N(\tilde\ell_a,\ 2^2).
$$

Here $d_a$ is the carryover (decay) factor, $c_a$ is secretion and $\tilde\ell_a$ is the median of $\ell_{ia}$ over patients. The coefficients $\alpha_a$, $\beta_a$ and $\mu_a$ get normal priors centred at zero with standard deviation 1, after $y$ and $x$ are standardized. The scale $\sigma_a$ is fixed at the residual standard deviation of a least squares fit. The prior variance of $\lambda_a^\top f_i$ is 0.5 for every $K$, so adding factors does not inflate the implied variance of a residual. The priors on $\lambda$ and $\psi$ give each standardized residual a typical standard deviation of about 0.9, close to the value of 1 in the data.

### Assumptions

1. Patients are independent, and factors and noise are Gaussian on the log scale.
2. Markers are independent given the $K$ factors and the predictor.
3. Carryover and secretion add on the original scale.
4. The response does not depend on level or lumen. Section 3 gives the evidence.

### Simulating patients

The three steps combine into one model of the experiment given plasma:

$$
\pi(\ell, S, \Delta \mid p) = \pi(\ell \mid p)\, \pi(S \mid \ell)\, \pi(\Delta).
$$

Starting from a patient's plasma, we can therefore simulate $\ell$ and then $u$ and $v$, from either the prior or the posterior. Plasma is an input and is not simulated.

### Estimation

A Gibbs sampler draws from the full posterior. Let $R$ be the matrix of residuals $r_{ia}$ with columns $r_{\cdot a}$, and $\Psi = \mathrm{diag}(\psi)$. Repeat:

1. **Scores.** $f_i \sim N(V \Lambda^\top \Psi^{-1} r_i,\ V)$ with $V = (I_K + \Lambda^\top \Psi^{-1} \Lambda)^{-1}$.
2. **Loadings.** $\lambda_a \sim N(A_a F^\top r_{\cdot a} / \psi_a,\ A_a)$ with $A_a = (F^\top F / \psi_a + 2K I_K)^{-1}$.
3. **Noise.** $\psi_a^{-1} \sim \mathrm{Gamma}\left(2 + \tfrac n2,\ \tfrac12 + \tfrac12 \lVert r_{\cdot a} - F \lambda_a \rVert^2\right)$.
4. **Means.** Draw $(\alpha_a, \beta_a)$ or $\mu_a$ from its normal conditional. For activation, update $(\log d_a, \log c_a)$ together by random-walk Metropolis, because the two are strongly correlated.

Rotating the factors does not change the likelihood. We take the varimax rotation of the rank-$K$ square root of the posterior mean of $\Lambda \Lambda^\top$ and align every draw to it. With $K = 1$, only the sign is aligned.

### Relation to SPEAR

SPEAR (Gygi et al. 2024) fits shared factors to all assays and a response, with a weight $w$ chosen by cross-validation. We keep its Gaussian factor structure and its aim of linking assays to a response, with these changes:

| SPEAR | Here | Reason |
|---|---|---|
| One set of factors, joint likelihood | One set per step, given the step before | Matches the experiment and predicts held-out patients better |
| Weight $w$ | None | Conditioning replaces the trade-off |
| Factors chosen to predict the response | Response has its own factors | Baseline did not predict response in these data |
| Variational approximation, sparse loadings | Exact sampling, shrunken loadings | 12 markers and 50 patients are small enough |

## 3. Evidence so far

Scores are mean log densities per held-out patient, and higher is better. Compare scores only within a step.

| Step | Chosen model | Alternatives |
|---|---|---|
| Activation | **4.5** | log-linear on plasma 1.5; asinh of `_secreted` -1.4; lumen ignoring plasma -7.1 |
| Level | **-0.4** | similarity to all baseline markers, 5 factors -2.5; no baseline, 3 factors -5.0 |
| Response | **10.3** | given level 10.0; given lumen 10.1 |

- **Separate arms fit worse.** In an earlier comparison, joint factors on $(S, \Delta)$ scored 3.3 and joint factors on $(u, v)$ scored -6.3.
- **The scores above use $K = 2$.** This is a default, not a clear winner. Four activation factors gain 0.35 (standard error 0.22), and three level factors gain about 0.4. Three response factors gain nothing.
- **Baseline does not predict response.** SPEAR's own code gave negative cross-validated $R^2$ at every weight. Activation and response scores have rank correlations below 0.1.
- **With $K = 2$, both activation factors are readable.** One is mainly IL1b, TNFa, IL8, Ang2 and IL18. The other is mainly sTNFR1, thrombomodulin, vWFA2 and sVCAM1.
- **Some patients stand out.** Five have more than 80% probability of being in the top 10 on the cytokine factor, and eight on the endothelial factor. Another 12 and 4 are uncertain.

### Limits

- **Endothelial activation is harder to measure.** By the lab's factors, about 60 to 90% of lumen vWFA2, thrombomodulin, sTNFR1 and sVCAM1 is carryover. A large change in secretion then moves $r$ only slightly.
- **The data prefer higher carryover than the lab for those four markers**, for example 0.84 against 0.70 for sTNFR1. The scores are stable to this: changing the prior standard deviation from 0.05 to 0.5 leaves each score correlated at 0.99 or more.
- **Level factors may be technical.** They describe drug-experiment levels that lumen does not predict, which could include batch effects.
- **The same patients were used to choose and to assess the models.** Associations with clinical outcomes are exploratory.

## 4. Tests

Write these before the estimator. Simulated data use the real plasma values, 50 patients and known parameters.

Recovery and calibration run at $K = 2$ and $K = 4$, with data simulated at the same $K$ that is fitted. The checks used $K = 2$.

| Test | Seen in checks | Pass when |
|---|---|---|
| Activation scores match the truth (median correlation) | 0.94, 0.96 | $\geq 0.90$ |
| Response scores match the truth | 0.93, 0.95 | $\geq 0.88$ |
| 90% intervals for $d_a$ contain the truth | 90% | 85 to 95% |
| Parameters drawn from the prior have uniform posterior ranks (300 datasets) | passed for a closely related model | no clear departure |
| Activation simulated independently of response stays unrelated | not run | rank correlation near 0 |
| Pure noise: largest share of any marker explained by factors | median 0.42, 95th percentile 0.65 | reported next to the real fit |
| Smallest effective sample size | 74 for $\log d_a$, too low | $\geq 400$ |
| Rust and R samplers agree | not run | posterior means within Monte Carlo error |

The noise row matters for interpretation. With so few patients, a marker can appear well explained by chance.

## 5. Tasks for parallel agents

```
0 contracts -> A data           \
            -> B sampler         \
            -> C validation       -> E real-data fit -> F report
            -> D visualization   /
```

A to D run at the same time. Each agent edits only its own files and writes tests first.

```
R/types.R            S7 classes: the only place inputs are checked
R/simulate.R         prior, posterior and test-data simulation
R/reference.R        plain R sampler, adapted from docs/checks/
R/prepare.R          Excel to matrices
R/fit.R              calls the sampler, aligns factors, scores patients
R/validate.R         recovery, calibration, model comparison
R/plots.R            theme and one function per figure
stepfactor/          extendr package with the Rust sampler
notebooks/           01-prepare, 02-validate, 03-fit, 04-check (.qmd)
report/report.md     brief technical report
tests/testthat/
data/processed/      the only link from preparation to modelling
```

### 0. Contracts (one agent, first)

- **Add a `.gitignore`** covering `data/`, `docs/checks/output/` and rendered notebooks. The checks contain patient IDs and values.
- **Define two classes.** `step` holds `y`, `x`, the form of $g$, its prior and the number of factors `k` (default 2). `draws` holds samples of `lambda`, `psi`, `theta` and `f`, plus the scale `s` ($\sigma$).
- **Write** `R/simulate.R` and `R/reference.R`, then save one simulated `step` and its `draws` for each of the three steps. Use a different `k` in at least one, so that nothing downstream assumes 2.
- **Done when** the fixtures load and are committed, so agents in separate worktrees can see them.

### A. Data preparation

- **Owns:** `R/prepare.R`, `notebooks/01-prepare.qmd`.
- **Builds:** the section 1 pipeline, one small function per operation, and writes the three real `step` objects.
- **Shows:** histograms by marker for raw, shifted log, log and Winsorized log, in the layout of `distributions_plasma.png`.
- **Tests:** $u$ and $v$ are recovered from $S$ and $\Delta$ before clipping; clipping $S$ leaves $\Delta$ unchanged; the recovered $d^0_a$ is the same for every patient.
- **Runs in the main checkout,** because `data/` is not committed.

### B. Sampler

- **Owns:** `stepfactor/`, `R/fit.R`.
- **Builds:** one Rust function that runs the section 2 updates for all three forms of $g$, and R functions for alignment and for scoring new patients.
- **Tests:** agreement with `R/reference.R` for `k` of 1, 2 and 4; the same seed gives the same draws; reordering patients reorders their data and changes no estimate beyond Monte Carlo error.
- **Done when** the effective sample size target is met.

### C. Validation

- **Owns:** `R/validate.R`, `notebooks/02-validate.qmd`.
- **Builds:** every simulation in section 4, and approximate leave-one-out scores from a single fit (Pareto-smoothed importance sampling) using patient densities with the scores $f_i$ integrated out. Reports these scores for each step over `k` from 1 to 5, to inform the user's choice.
- **Starts with** the R reference sampler and switches to Rust when B finishes.
- **Tests:** approximate scores agree with exact refits for a few patients. Refit any patient the diagnostic flags.

### D. Model visualization

- **Owns:** `R/plots.R`.
- **Builds** views of the model in the data space, following Wickham, Cook and Hofmann:
  - plasma against lumen for each marker, with the fitted curve and predictive band;
  - NO against DT for each marker, with predictive contours;
  - prior and posterior predictive histograms beside the data;
  - a lineup that hides the real data among simulated datasets;
  - a sweep of each of the $K$ factors from -2 to 2, drawn as changes in concentrations;
  - patients on each pair of activation factors, with uncertainty.
- **Style**, from `readings/japan_poster.md`: white ground, black and grey marks, one vermillion accent (`#C8442B`), no gridlines, direct labels, small text, one message per figure.
- **Tests:** every figure renders from the fixtures.

### E. Real-data fit (after A to D)

- **Owns:** `notebooks/03-fit.qmd`, `notebooks/04-check.qmd`.
- **Sets** `k` for each step at the top of `03-fit.qmd`.
- **Fits** the three steps and saves loadings, scores, residuals and top-10 probabilities as CSV.
- **Checks predictions** for the correlation between arms, share of markers that rise with drug, skewness, correlations between markers, and the influence of the most extreme patient. An earlier version matched the first two but gave too little skewness and too little influence.
- **Refits** with one factor more and one fewer in each step, without #0002 and #0095, without Winsorizing, and with $d_a$ fixed at the lab's values. Marks each finding stable or unstable.
- **Compares** activation with the collaborators' cytokine and endothelial averages, and lists patients whose ranking changes.
- **Relates scores to clinical variables** after fitting, reporting all of them with adjusted p-values.

### F. Report (after E)

- **Owns:** `report/`.
- **Writes** a brief Markdown report: the experiment, model, TikZ figures, factor interpretations, notable patients, and features the model fails to capture.
- **Done when** every number is read from a saved result. The methods section can start alongside A to D.

## 6. Conventions

- **Functions** do one thing and return one type, with types stated for inputs and outputs. Only class constructors check inputs.
- **Style** ensures that code passes the styler package conventions with 4 space indentation
- **Notebooks** source `R/` and define no functions.
- **Modelling code** reads only `data/processed/`, never the Excel file.
- **Comments** say why, in one line where possible.

## 7. Questions

1. **How precise are the decay factors?** We assume about 20% error. Were they measured across several plasma concentrations?
