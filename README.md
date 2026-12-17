# Counting molecular handshakes with a camera

**Single-bond kinetics of phages from particle diffusion** · ML for Microscopy Hackathon 2026, challenge 2.11

A phage held by $n$ LPS anchors on a lipid bilayer diffuses more slowly with every bond, so its motion encodes
its bond number. From the tracks alone we infer

- the hidden bond number $n(t)$ at every position,
- the binding rate $k_\mathrm{on}$ and the loss rate $\gamma = k_\mathrm{off} + k_\mathrm{dig}$,
- the anchor mobility $D_\mathrm{anchor}$,
- the number of binding sites $N$ (6 or 18).

Data: the provided simulated benchmark (P22 and 9NA, 15 conditions, 75 data and 75 test movies).
Paper: [`paper/summary_2.11.pdf`](paper/summary_2.11.pdf).

| On the provided examples with known answers | Result |
|---|---|
| Bond number, exact / within ±1 bond (3 movies, 1.1 M positions) | **56.4 %** / **97.1 %** |
| $k_\mathrm{on}$, $\gamma$, $D_\mathrm{anchor}$, fitted / true (3 movies) | 0.81–0.93 · 0.90–1.03 · 0.89–0.98 |
| $N$ correct (data movies with known $N$) | 23 / 23 |

---

## Method

All code is in [`src/`](src/).

### 1 · Mobility law: every bond adds drag

Each anchor adds the same membrane drag and the phage body adds a little more, so

$$D_n = \frac{D_\mathrm{anchor}}{n+\beta} = \frac{D_1}{1+\alpha\,(n-1)}, \qquad \alpha = \frac{1}{1+\beta}, \qquad D_1 = \alpha\,D_\mathrm{anchor}.$$

The truth-labelled steps give $\alpha = 0.79$–$0.84$ ($\beta = 0.19$–$0.27$), not pure $1/n$ ($\alpha = 1$):
the phage's own drag is about a fifth to a quarter of one anchor's.

### 2 · Quantized-diffusion hidden Markov model ([`bondhmm.py`](src/bondhmm.py))

| Part | Model |
|---|---|
| Hidden state | bond number $n = 1 \dots N$ |
| Observation | per-axis step $\Delta x \sim \mathcal N\!\left(0,\ 2D_n\,\Delta t + 2\sigma^2\right)$; a switch inside a frame gives the mean variance |
| Gain | $n \to n+1$ at $k_\mathrm{on}\,c(t)\,(N-n)$, with $c(t)$ the LPS left |
| Loss | $n \to n-1$ at $\gamma\, n$, with $\gamma = k_\mathrm{off} + k_\mathrm{dig}$ |
| Track end | $1 \to 0$ ends the track; missed frames and tracking loss are modelled |
| Heterogeneity | per-particle $D$ scale, lognormal, integrated with 3-point Gauss–Hermite |

**Fit.** Maximum likelihood per movie (L-BFGS-B over a numba forward algorithm), up to 100 k steps per movie
(50 k for $N = 18$), 4–8 min per fit ([`fit_all.py`](src/fit_all.py)).

### 3 · Decoding and submission ([`solve_all.py`](src/solve_all.py))

- **Bonds per frame:** mixture posterior over 7 per-track $D$-scale nodes × 2 rate multipliers, reported as the
  posterior median ([`decode_mixture.py`](src/decode_mixture.py)).
- **Choice of $N$:** full-data likelihood of the $N = 6$ and $N = 18$ fits, plus the check $\alpha_{18} \ge 0.55$.
- **$k_\mathrm{dig} = 0$:** motion identifies only the sum $\gamma = k_\mathrm{off} + k_\mathrm{dig}$.
- Writes the submission files and runs the provided `score.py` on the public answers.
- Decoder variants and their scores on the 3 labelled movies: [`results/decoder_variants.csv`](results/decoder_variants.csv).

### 4 · Cross-check: bond-fluctuation spectroscopy

[`fcs.py`](src/fcs.py), [`fcs_all.py`](src/fcs_all.py), [`fcs_calibrate.py`](src/fcs_calibrate.py)
(first test: [`fcs_lead_test.py`](src/fcs_lead_test.py)). The autocorrelation of squared steps decays as

$$A\,e^{-\lambda\tau} + B, \qquad \lambda = k_\mathrm{on}\,c + k_\mathrm{off} + k_\mathrm{dig},$$

without detecting any event. The raw $\lambda$ is calibrated on 40 simulations
([`results/fcs_calibration.json`](results/fcs_calibration.json)), and the occupancy from the HMM splits it into
$k_\mathrm{on}c$ and $\gamma$.

---

## Setup

```bash
conda env create -f environment.yml && conda activate bondkin      # or micromamba

# data: Zenodo record 24957323 (md5 16cca1c05ed7f1a813003d18117a3ddb, check it: one of our downloads was corrupt)
wget https://zenodo.org/records/24957323/files/Phage_tracking_kinetics_hackaton.zip
unzip Phage_tracking_kinetics_hackaton.zip -d data_raw
export BONDKIN_DATA=$PWD/data_raw/Phage_tracking_kinetics_hackaton/public   # folder with score.py, data/, test/
```

All scripts read the data from `$BONDKIN_DATA` (default `./data/public`) and write to `./results`.

## Run

```bash
python -I src/fit_all.py --testN 6,18          # HMM fits (hours; cached fits are in results/fits)
python -I src/fcs_all.py; python -I src/fcs_calibrate.py
python -I src/eval_examples.py; python -I src/validate_synthetic.py --n 10; python -I src/score_synthetic.py
python -I src/solve_all.py                     # variants, N choice, decoding, submission, score.py
python -I src/summarize.py; python -I src/resolvability.py
python -I figures/make_figure.py               # paper figure
python -I figures/render_compare.py; python -I figures/make_final.py   # truth-vs-model movie, slides
```

`solve_all.py` reuses the fits in `results/fits/` and needs no refit. The figure scripts also read
`results/decoded_v2/8PXAOX_N6_hmm.parquet` (included; `solve_all.py` writes all of them).

---

## Results

Every number comes from the file in the last column.

**Bond number** (3 labelled example movies)

| Quantity | Value | Source |
|---|---|---|
| exact / MAE (`score.py`, posterior median) | 0.564 / 0.465 | `results/scores_bonds.csv` |
| exact / within ±1 / MAE, pooled | 0.564 / 0.971 / 0.465 | `results/decoder_variants.csv` (fineRates, median) |
| single events, recall / precision (±2 frames, posterior mode) | 0.09–0.17 / 0.17–0.39 | `results/examples_bonds_scores.csv` |

**Kinetics**: mean \|log₁₀ error\| from `score.py`, 3 example movies, $k_\mathrm{dig} = 0$

| Variant | $k_\mathrm{on}$ | $k_\mathrm{off}$ | $k_\mathrm{dig}$ | $D_\mathrm{anchor}$ | Source |
|---|---|---|---|---|---|
| HMM (submitted) | 0.059 | 0.280 | 1.32 | 0.032 | `results/scores_params.csv` |
| spectroscopy | 0.085 | 0.354 | 1.32 | 0.032 | `results/scores_params.csv` |
| hybrid | 0.050 | 0.312 | 1.32 | 0.032 | `results/scores_params.csv` |

| Quantity | Value | Source |
|---|---|---|
| HMM fitted / true: $k_\mathrm{on}$ · $\gamma$ · $D_\mathrm{anchor}$ | 0.81–0.93 · 0.90–1.03 · 0.89–0.98 | `results/examples_kinetics_recovery.csv` |
| spectroscopy fitted / true: $\lambda$ · $k_\mathrm{on}$ · $\gamma$ | 0.83–1.24 · 0.79–1.22 · 0.91–1.26 | `results/fcs_examples_kinetics.csv` |
| 10 own simulations (HMM), \|log₁₀ err\|: $k_\mathrm{on}$ · $\gamma$ · $D_\mathrm{anchor}$ | 0.044 · 0.027 · 0.017 | `results/scores_params_synthetic.csv` |
| spectroscopy $\lambda$, leave-one-out on 40 simulations, median / max \|log₁₀ err\| | 0.055 / 0.30 | `results/fcs_calibration.json` |

**Model structure**

| Quantity | Value | Source |
|---|---|---|
| $\alpha$ from true-bond steps | 0.79–0.84 | `results/examples_true_Dn.csv` |
| $\beta$, mean over all fitted movies | 0.29 | `results/movie_params.csv` |
| $N$ correct on data movies with known $N$ | 23 / 23 | `results/n_choice.csv` |
| test movies assigned $N = 18$ | 10 / 75 | `results/n_choice.csv` |

**P22 versus 9NA** (ratio P22 / 9NA, 95 % CI)

| Matched conditions | $k_\mathrm{on}$ | $\gamma$ | Source |
|---|---|---|---|
| 6× particles (C02 vs C13) | 0.46 [0.39–0.54] | 0.64 [0.58–0.71] | `results/p22_vs_9na.csv` |
| 1/6× particles (C14 vs C07) | 0.39 [0.35–0.43] | 0.84 [0.77–0.91] | `results/p22_vs_9na.csv` |

Per condition: `results/condition_summary.csv`. Per movie: `results/movie_params.csv`, `results/params_variants.csv`.
`results/decoder_variants.csv` also lists sensitivity variants of the decoder (first model: fit, mode). Only the
row cited above is the submitted method.

## Submission files

- `results/submission/params_data.csv`, `params_test.csv`: $k_\mathrm{on}$, $k_\mathrm{off}$, $k_\mathrm{dig}$, $D_\mathrm{anchor}$, $N$ per movie
- `results/submission/bonds/<movie>.parquet`: bond number per frame (mixture-posterior median, 150 movies)

## Limitations

- **Single events are below the information limit.** A bond count lasts ~7 frames, but telling $n$ from $n+1$
  needs 19–218 frames (`results/thresholds_table.csv`, `results/resolvability.csv`). The rates still come out
  well because they average over thousands of events.
- **$k_\mathrm{off}$ and $k_\mathrm{dig}$ cannot be separated from motion.** The submission uses
  $k_\mathrm{dig} = 0$, $k_\mathrm{off} = \gamma$.
- **Hidden condition differences.** The three "standard" 9NA conditions differ ~5× in rates, so P22 and 9NA are
  compared only at matched particle concentrations.
- **Simulated data only.** The labelled examples are $N = 6$ movies at 1 s sampling.

## License

MIT, see [`LICENSE`](LICENSE).
