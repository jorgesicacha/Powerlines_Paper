# Revision status: read this first

*Last updated: 2026-12-01. Reconstructed from the files in the repo after a
container rebuild wiped the previous Claude Code sessions (see "Incident" at
the end). Update this file whenever the state changes. It is the record of
where the revision stands.*

## 1. Goal of the revision

Reframe the paper around one defensible thesis (full argument in
[literature_review.md](literature_review.md) §1):

> A standardized survey selects areal units **preferentially** with respect to
> the latent field ω1. Opportunistic CS records, once their own effort is
> identified, cover the unselected units and make the PS parameter ζ (and
> hence β) estimable.

Reviewer Comment 1 asks for this to be **shown**, not asserted. The toy study
below is the first piece of evidence.

## 2. Documents (all in `Doc/revision_dec2026/`)

| File | Content | State |
|---|---|---|
| `literature_review.md` | Positioning, closest competitors (Gelfand & Shirota 2019 is the strongest), risks, annotated bibliography A–F, verification of the old draft's citations, journal comparison | Done 2026-11-30 |
| `references.bib` | 142 entries, each checked against Crossref/arXiv | Done 2026-11-30 |
| `model_specification.md` | Draft of Methods §2: ecological process, PS selection of areal units, CS effort + thinning, joint model, identification, priors, models compared | Draft 2026-11-30 |

The literature-review agent that produced the first two is defined in
`.claude/agents/literature-review.md`.

## 3. Toy verification study (`src_mee/toy/`)

**Purpose** (header of `toy_dgp.R`): check (i) the corrected PS likelihood,
(ii) the CS thinning link, and (iii) whether CS data make ζ identifiable.
Domain 20×20 km, 400 unit cells as sampling units. Truth: β0 = 0.5, βx = 0.75,
σ1 = √0.5, ρ1 = 3, c_thin = log 0.1. Selection scenarios:

| Scenario | Selection | True ζ |
|---|---|---|
| `random` | constant probability 0.08 | 0 |
| `covariate` | depends on x and z | 0 |
| `preferential` | x, z and ζ·ω1 | 1.5 |

**Models** (`toy_models.R`): `old_naive_ps` and `old_ps` (the likelihoods used
in the previous submission's code), `ps_cond` (correct conditional
likelihood), `ps_pref` (+ selection likelihood with ζ), `cs`, `fusion_nopref`,
`fusion_pref` (full model). `ps_pref` and `fusion_pref` are fitted on a ζ grid
(`toy_fit_grid`, −1.5 to 3.5 in steps of 0.5, warm starts, prior N(0, 2)),
because free-ζ fits diverged.

**Result directories**
- `results/`: only `toy_setup.rds` (fixed geometry and covariates).
- `results_v0_buggy/`: first runs, superseded. Do not use. The specific bug
  was documented only in the lost session. `toy_models.R` was last changed on
  2026-11-30 at 21:53.
- `results_v1/`: current runs, CS detection scale estimated (`*_cestimated`).

### Progress in `results_v1/`

| Scenario | Done | Missing |
|---|---|---|
| preferential | 100/100 | — (ps_pref and fusion_pref re-run with the grid, finished 2026-11-30 23:05) |
| covariate | 139/140 | `fusion_pref` seed 012 |
| random | 0/100 | everything (never started) |

Summaries: `summary_preferential.txt` (regenerated 2026-12-01) and
`summary_covariate_PARTIAL_139of140.txt`.
`summary_preferential_STALE_20261130_2054.txt` predates the grid re-run. Its
`fusion_pref` line (β0 bias −3.69, RMSE 16.7) came from divergent fits and is
**not** a result.

### Headline numbers so far (20 replicates; coverage has Monte Carlo error of about ±0.1)

Preferential (true ζ = 1.5):

| Model | β0 bias / RMSE / cover | ζ bias / RMSE / post. sd | log-intensity RMSE |
|---|---|---|---|
| ps_cond | 0.362 / 0.460 / 0.60 | — | 0.848 |
| ps_pref | 0.111 / 0.391 / 0.75 | −0.290 / 0.656 / 0.804 | 0.772 |
| cs | 0.083 / 0.843 / 0.85 | — | 0.907 |
| fusion_nopref | 0.188 / 0.239 / 0.90 | — | 0.637 |
| **fusion_pref** | **0.042 / 0.162 / 0.95** | **0.009 / 0.562 / 0.641** | **0.587** |

Covariate selection (true ζ = 0):
- The **old likelihoods are badly biased**: β0 bias −4.94 (`old_naive_ps`) and
  −1.85 (`old_ps`), with coverage 0.00 and 0.05. Every corrected model has
  |bias| ≤ 0.11 and coverage ≥ 0.85.
- `fusion_pref` does not invent preferentiality: ζ bias 0.17, coverage 0.95.

Reading: in the preferential scenario, adding CS removes the β0 bias and
coverage reaches nominal. The posterior sd of ζ falls from 0.80 to 0.64, which
is real but modest. ζ stays only weakly identified with this amount of data.
The factorial study that varies CS and effort volume (literature_review.md §1)
is what has to show how this scales.

## 4. Next steps

1. **Finish the toy study.** Run from `/workspace`. Re-running skips fits whose
   result file already exists, so the first command only fits seed 012:
   ```bash
   ulimit -s unlimited
   nohup Rscript src_mee/toy/run_toy.R covariate old_naive_ps,old_ps,ps_cond,ps_pref,cs,fusion_nopref,fusion_pref 1 20 3 estimated >> src_mee/toy/results_v1/nohup_cov_resume.out 2>&1
   nohup Rscript src_mee/toy/run_toy.R random ps_cond,ps_pref,cs,fusion_nopref,fusion_pref 1 20 3 estimated >> src_mee/toy/results_v1/nohup_random.out 2>&1
   Rscript src_mee/toy/summarise_toy.R src_mee/toy/results_v1 covariate_cestimated
   Rscript src_mee/toy/summarise_toy.R src_mee/toy/results_v1 random_cestimated
   ```
   Seed 012 is fragile: `fusion_pref` already diverged on it in v0, and
   `nohup_seed12.out` shows `iinla: Giving up`. Run it on its own first
   (`... fusion_pref 12 12 1 estimated`) to see whether it completes.
2. **Factorial simulation** (CS volume × effort volume): bias of ζ and β,
   posterior sd of ζ. This answers Reviewer Comment 1.
3. **Prior-sensitivity analysis** for ζ (literature_review.md §1, risk iv).
4. Write the revision: Methods from `model_specification.md`, Introduction and
   Discussion from `literature_review.md`.

## 5. Incident 2026-12-01

- The overnight run (`run_toy_overnight.sh`) died at **00:42** with
  `Bus error (core dumped)` in the `mclapply` master, while covariate
  `fusion_pref` seed 012 was still pending. WSL then went down and the dev
  container was recreated at 06:50 CET.
- `~/.claude` was not on a volume, so the previous Claude Code conversations,
  their memory and the user-level agent definition were lost. The old
  container was removed, so they cannot be recovered. Everything under
  `/workspace` survived.
- Fixes made in `.devcontainer/`: a named volume `powerlines-claude` for
  `~/.claude`, and `--shm-size=2g` (the default `/dev/shm` is 64 MB). These
  take effect after **Rebuild Container**, which needs one new Claude login.
- **Bigger finding (06:00).** The repo lives in OneDrive
  (`C:\Users\sicacha\OneDrive - Norsk Regnesentral\Documents\GB_Powerlines_2024\Powerlines_Paper`),
  and **C: is 98 % full** (29 GB free; the folder is 131 GB plus 32 GB in
  `.git/objects`). 648 of 1223 files under 50 MB, and 19 of 22 larger ones,
  return `Input/output error`, including hundreds in `.git/` and all of
  `Submission/diagnostics/`. The pattern (old binaries fail; recently used
  scripts and documents read fine) matches OneDrive online-only placeholders
  that cannot be downloaded. It does not look like a failing disk. A full disk
  is also a likely cause of both the WSL crash and the SIGBUS. This is
  plausible but not confirmed.
- The local `.git` is not trustworthy (`git fsck` dies with SIGBUS). Every
  local branch equals or trails `origin`, so GitHub has the full history. Do
  not commit in the OneDrive repo until it reads cleanly.
- Safety copy of every readable file (537 files, 19 MB, `.Rproj.user`
  excluded):
  `/home/vscode/R/_rescue_20261201/powerlines_readable_files.tar.gz` inside
  the `powerlines-rlibs` Docker volume, plus `unreadable_files_list.txt`.
