# Model specification — revision draft (Methods §2)

*Draft 2026-11-30. Replaces §§2.1–2.4 of the Google Doc. Notation is used consistently in the simulation, case study and SI. Items marked **[check]** need a decision by the authors.*

## Notation

| Symbol | Meaning |
|---|---|
| $D$ | Study domain: the buffered powerline network (union of candidate units) |
| $P_1,\dots,P_M$ | Candidate survey units: disjoint buffered powerline sections, $\bigcup_i P_i = D$ |
| $S_i\in\{0,1\}$ | Unit $i$ selected for the structured survey; $P_S=\bigcup_{i:S_i=1}P_i$ |
| $\mathbf Y$ | True point pattern of fatalities (unobserved) |
| $\mathbf Y_{PS}$ | Fatalities recorded by the structured (professional) survey |
| $\mathbf Y_{CS}$ | Opportunistic (citizen-science) fatality records |
| $\mathbf V$ | Locations of opportunistic observer activity (all CS bird records, any species) |
| $\omega_1,\omega_2$ | Independent Matérn Gaussian random fields (risk; observer effort) |

## 2.1 Ecological process

$\mathbf Y$ is a log-Gaussian Cox process on $D$ with intensity
$$\log\lambda(\mathbf s)=\beta_0+\mathbf x(\mathbf s)^\top\boldsymbol\beta+\omega_1(\mathbf s).$$
For any $A\subseteq D$ the number of fatalities is Poisson with mean $\Lambda(A)=\int_A\lambda(\mathbf s)\,d\mathbf s$. The **risk** of unit $A$ is $1-\exp\{-\Lambda(A)\}$, the probability of at least one fatality. It depends on $|A|$, so maps report it for a fixed unit, e.g. a 1 km section. (The previous draft computed $\operatorname{logit}^{-1}\{\log\lambda\}$, which is not this quantity.)

## 2.2 Structured survey: preferential selection of areal units, complete census

**Selection.** Given $\omega_1$, the units are selected independently with
$$\operatorname{logit}\phi_i=\gamma_0+\bar{\mathbf z}_i^\top\boldsymbol\gamma+\zeta\,\bar\omega_{1,i},\qquad \bar\omega_{1,i}=\frac1{|P_i|}\int_{P_i}\omega_1(\mathbf u)\,d\mathbf u .$$
$\zeta=0$ gives covariate-driven selection. $\zeta>0$ means experts favour sections with high latent risk beyond what the covariates explain. This is preferential sampling in the sense of Diggle et al. (2010).

The linear areal average is our default. It treats the experts' choice as a unit-level decision based on the section's overall latent risk. The alternative, $\operatorname{logit}\phi_i=\operatorname{logit}\{|P_i|^{-1}\int_{P_i}\operatorname{logit}^{-1}\eta_{\rm sel}(\mathbf u)d\mathbf u\}$ (Wang & Furrer 2021), assumes selection arises from point-level choices. The two coincide when $\eta_{\rm sel}$ varies little within a unit. **[check: keep linear in the main text, Wang & Furrer in the SI]**

**Observation.** Within selected units the census is complete: $\mathbf Y_{PS}=\mathbf Y\cap P_S$.

**Likelihood.** The selection indicators are observed, so we condition on them:
$$p(\mathbf Y_{PS},\mathbf S\mid\cdot)=\underbrace{\prod_{i=1}^M\phi_i^{S_i}(1-\phi_i)^{1-S_i}}_{\text{selection}}\times\underbrace{\exp\Big\{-\int_{P_S}\lambda(\mathbf s)d\mathbf s\Big\}\prod_{\mathbf y\in\mathbf Y_{PS}}\lambda(\mathbf y)}_{\text{LGCP restricted to }P_S}.$$

*Remarks.*
1. The PS point pattern is a Poisson process on $P_S$ with intensity $\lambda$, and is not observed on $D\setminus P_S$. The previous code used intensity $\lambda(\mathbf s)\phi_i$ over all of $D$. That is the *marginal* first-moment intensity, which treats unsurveyed sections as surveyed. It inflated the estimated range and variance of $\omega_1$.
2. When $\zeta=0$, the selection factor does not involve $(\boldsymbol\beta,\omega_1)$, so it can be dropped for inference on the ecological process (ignorable design; Rubin 1976). Selection on observed covariates alone is therefore *not* preferential sampling.
3. When $\zeta\neq0$, the selection factor depends on $\bar\omega_{1,i}$ for **all** $M$ units, including the unsurveyed ones, where the survey provides no data.

## 2.3 Opportunistic records: effort process and mechanistic thinning

**Effort.** Observer activity $\mathbf V$ is an LGCP with
$$\log\mu(\mathbf s)=\alpha_0+\mathbf d(\mathbf s)^\top\boldsymbol\alpha+\omega_2(\mathbf s),$$
where $\mathbf d$ holds accessibility and attractiveness covariates (distance to road, distance to water).

**Thinning, derived rather than postulated.** Suppose visits near a carcass at $\mathbf s$ arrive as a Poisson process with mean $a\,\mu(\mathbf s)$ over the carcass persistence time. Suppose also that each visit independently detects *and* reports it with probability $q(\mathbf s)$. Then
$$p(\mathbf s)=\Pr(\text{reported}\mid\text{carcass at }\mathbf s)=1-\exp\{-a\,q(\mathbf s)\,\mu(\mathbf s)\}=1-\exp\{-\exp(c+\mathbf h(\mathbf s)^\top\boldsymbol\kappa+\log\mu(\mathbf s))\},$$
with $\log\{a\,q(\mathbf s)\}=c+\mathbf h(\mathbf s)^\top\boldsymbol\kappa$, where $\mathbf h$ holds detectability covariates such as land cover. Then $\mathbf Y_{CS}$ is an independent thinning of $\mathbf Y$, i.e. an LGCP with intensity $\lambda(\mathbf s)p(\mathbf s)$.

- This replaces the product $\tau(\mathbf s)\psi(\mathbf s)\delta(\mathbf s)$ of the previous draft. It recovers that product when effort is low ($p\approx a\,q\,\mu$), saturates correctly when effort is high, and gives every parameter an interpretation.
- The observer-specific reporting weights of the earlier SI become unnecessary. That removes the reviewer's concern about plug-in estimated weights.
- **[check]** whether to keep $\mathbf h$ (land cover) in the case study, given 144 records.

**Likelihood.** It is the product of the LGCP likelihood of $\mathbf V$ on $D$ and the thinned-LGCP likelihood of $\mathbf Y_{CS}$.

## 2.4 Joint model

All components share $\omega_1$. The CS records inside surveyed units are a subset of $\mathbf Y_{PS}$, because the census found every carcass there. In the joint model the CS likelihood is therefore evaluated on $D\setminus P_S$ only:
$$p(\cdot)=p(\mathbf S\mid\omega_1,\boldsymbol\gamma,\zeta)\;p(\mathbf Y_{PS}\mid\lambda,P_S)\;p(\mathbf Y_{CS}\cap(D\setminus P_S)\mid\lambda,p)\;p(\mathbf V\mid\mu).$$
Given the latent fields these factors are conditionally independent. (If CS records in surveyed units could be matched to census carcasses, the matched/unmatched indicator would add a Bernoulli term that directly informs $c$. That is not possible with our data. **[check]**)

## 2.5 What identifies what

1. **Absolute scale.** Presence-only data identify $\lambda$ only up to the scale $e^{c}$: in the low-effort regime $\lambda p\approx e^{\beta_0+c}\cdots$. The census in $P_S$ identifies $\beta_0$ and hence $c$. *The structured survey anchors the absolute level, and with it expected counts and risk.*
2. **Preferentiality.** With PS data only, $\zeta$ multiplies $\bar\omega_{1,i}$ at unsurveyed units. When units are farther apart than the range of $\omega_1$, that quantity is essentially unobserved, giving an errors-in-variables problem and a weakly identified, attenuated $\zeta$. $\mathbf Y_{CS}$, with its effort identified through $\mathbf V$, informs $\omega_1$ at unsurveyed units and so identifies $\zeta$.
3. **Conditional ignorability.** As the CS data pin down $\omega_1$, the selection factor carries less information about $(\boldsymbol\beta,\omega_1)$. The bias from ignoring preferential selection then shrinks even if selection is not modelled. Modelling selection remains necessary when CS information is weak, and it is what quantifies $\zeta$. **[to be quantified by the simulation: CS volume × ζ]**

## 2.6 Inference

We use the SPDE representation of the Matérn fields (Lindgren et al. 2011), the LGCP likelihood approximated by mesh-based integration (Simpson et al. 2016), and INLA with iterated linearisation of the non-linear predictor terms through inlabru (Bachl et al. 2019; Lindgren et al. 2024). The non-linear terms are the log-thinning $\log p(\mathbf s)$ and the areal aggregation.

The selection likelihood is implemented with integration points $\{\mathbf u_{ik},w_{ik}\}$ for each unit and a row-normalised aggregation matrix $B$, so that $\bar\omega_{1,i}\approx\sum_k B_{ik}\omega_1(\mathbf u_{ik})$. $\zeta\omega_1$ enters as a scaled copy of $\omega_1$, with $\zeta$ as a hyperparameter.

## 2.7 Priors (to be justified in text; sensitivity analysis in SI)

| Parameter | Prior | Rationale |
|---|---|---|
| $\beta_0,\boldsymbol\beta,\alpha_0,\boldsymbol\alpha,\gamma_0,\boldsymbol\gamma$ | $N(0,\,10^2)$ on standardised covariates **[check]** | weakly informative |
| $c$ | $N(0,\,3^2)$ | spans reporting scales $e^{c}\in(10^{-3},10^{3})$ |
| $\boldsymbol\kappa$ (detectability) | informative, from Domínguez del Valle et al. (2020) | expert-based; sensitivity required |
| $\zeta$ | $N(0,\,2^2)$ | centred on no preference |
| $\omega_1$ range, sd | PC: $P(\rho_1<\rho_0)=0.5$, $P(\sigma_1>1)=0.1$ | Fuglstad et al. (2019) |
| $\omega_2$ range, sd | PC: $P(\rho_2<\rho_0')=0.5$, $P(\sigma_2>1)=0.1$ | |

**Sensitivity analysis.** Halve and double the PC-prior reference values, use $\zeta\sim N(0,1^2)$ and $N(0,5^2)$, and use a vague versus informative $\boldsymbol\kappa$. Report the changes in $\boldsymbol\beta$, $\zeta$ and total risk.

## 2.8 Models compared (simulation and case study)

| ID | Data | Selection model | CS effort/thinning | Purpose |
|---|---|---|---|---|
| M1 Naive pooled | PS ∪ CS | none, LGCP on $D$ | none | Baseline: ignore all biases |
| M2 PS | PS | none, LGCP on $P_S$ | — | Survey only, design ignored |
| M3 PS-pref | PS | Bernoulli with ζ | — | Survey only, preferential sampling modelled |
| M4 CS | CS + V | — | yes | Opportunistic only, $c$ estimated |
| M5 Fusion | PS + CS + V | none | yes | Integration without the preferential term ("everything but preferential sampling") |
| M6 Fusion-pref | PS + CS + V | Bernoulli with ζ | yes | Full model |

Contrasts: M2 vs M3 is the value of a selection model without CS data. M5 vs M6 is the value of a selection model with CS data. M4 vs M5/M6 is the value of the survey, through the absolute scale. M3 vs M6 is the identification of ζ.
