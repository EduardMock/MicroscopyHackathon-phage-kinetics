# Single-bond kinetics of phages from particle diffusion (Hackathon challenge 2.11)

From phage tracks (P22, 9NA) on an LPS-containing bilayer we infer the hidden bond number n(t), the
single-bond rates kon and koff + kdig, the anchor mobility D_anchor and the number of binding sites N (6 or 18),
using motion alone. The data are the organisers' simulated benchmark (75 data + 75 test movies, 15 conditions).

## Method (all in `src/`)

1. **Quantized-diffusion HMM** (`bondhmm.py`). Hidden state n = 1..N. Per-axis step variance
   2·D_n·dt + 2σ²; transitions inside a frame give the mean variance. Kinetics: n→n+1 at kon·c(t)·(N−n),
   n→n−1 at γ·n with γ = koff + kdig, 1→0 ends the track (missed frames and tracking loss modelled). Each track
   carries a per-particle D scale, integrated over a lognormal (3-point Gauss–Hermite).
   - Mobility law found in the data: D_n = D_anchor/(n+β), i.e. D_1/(1+α(n−1)) with α = 1/(1+β); the
     truth-labelled steps give α = 0.79–0.84, not pure 1/n (α = 1). The phage's own drag adds ≈ 0.3 of one
     anchor's drag, so D_1 = α·D_anchor.
   - Maximum likelihood (L-BFGS-B, numba forward algorithm), up to 100k steps per movie (50k for N = 18),
     4–8 min per fit (`fit_all.py`).
2. **Bond-fluctuation spectroscopy** (`fcs.py`, `fcs_all.py`, `fcs_calibrate.py`; first test in
   `fcs_lead_test.py`). The autocorrelation of squared steps decays as A·e^(−λτ) + B with
   λ = kon·c + koff + kdig, without event detection. The raw λ is calibrated on 40 simulations
   (`results/fcs_calibration.json`); occupancy from the HMM splits λ into kon·c and γ.
3. **Pipeline** (`solve_all.py`): parameter variants (HMM, spectroscopy, hybrid), N choice (full-data
   likelihood of N = 6 vs N = 18 fits, plus α_18 ≥ 0.55), kdig = 0 (motion identifies only γ = koff + kdig),
   per-frame bonds from a mixture posterior (`decode_mixture.py`: 7 per-track D-scale nodes × 2 rate
   multipliers, posterior median), submission files and the organisers' `score.py` on the public truth.
   The decoder comes from an independent model review; its reference implementation and score table are in
   `astra/decode.py` and `astra/summary.csv`.

## Setup and data

```
conda env create -f environment.yml && conda activate bondkin      # or micromamba
# data: Zenodo record 24957323, Phage_tracking_kinetics_hackaton.zip (md5 16cca1c05ed7f1a813003d18117a3ddb)
wget https://zenodo.org/records/24957323/files/Phage_tracking_kinetics_hackaton.zip
unzip Phage_tracking_kinetics_hackaton.zip -d data_raw
export BONDKIN_DATA=$PWD/data_raw/Phage_tracking_kinetics_hackaton/public   # folder with score.py, data/, test/
```

All scripts read the data from `$BONDKIN_DATA` (default `./data/public`) and write to `./results`.
Check the md5 after download (one of our downloads was corrupt).

## Run (from this folder)

```
python -I src/fit_all.py --testN 6,18            # HMM fits (hours; cached fits are included in results/fits)
python -I src/fcs_all.py; python -I src/fcs_calibrate.py
python -I src/eval_examples.py; python -I src/validate_synthetic.py --n 10; python -I src/score_synthetic.py
python -I src/solve_all.py                       # variants, N choice, decoding, submission, score.py
python -I src/summarize.py; python -I src/resolvability.py
python -I figures/make_figure.py                 # summary figure
python -I figures/render_compare.py; python -I figures/make_final.py   # truth-vs-model movie, slides
```

`solve_all.py` reuses the included fits in `results/fits/` and needs no refit. The figure scripts also read
`results/decoded_v2/8PXAOX_N6_hmm.parquet` (decoded labelled example, included; `solve_all.py` writes all of them).

## Results

All values are mean absolute log10 errors from the organisers' `score.py` unless noted.

| quantity | value | source |
|---|---|---|
| params on 3 example movies, HMM, kdig = 0: kon / koff / kdig / D_anchor | 0.059 / 0.280 / 1.32 / 0.032 | results/scores_params.csv |
| params, spectroscopy, kdig = 0: kon / koff / kdig / D_anchor | 0.085 / 0.354 / 1.32 / 0.032 | results/scores_params.csv |
| params, hybrid, kdig = 0: kon / koff / kdig / D_anchor | 0.050 / 0.312 / 1.32 / 0.032 | results/scores_params.csv |
| params on 10 simulated movies (HMM): kon / koff(=γ) / D_anchor | 0.044 / 0.027 / 0.017 | results/scores_params_synthetic.csv |
| spectroscopy λ, leave-one-out on 40 simulations: median / max abs log10 err | 0.055 / 0.30 | results/fcs_calibration.json |
| bonds, 3 example movies (score.py, HMM rates, posterior median): share exact / MAE | 0.564 / 0.465 | results/scores_bonds.csv |
| bonds, same decoder in the independent review: exact / within ±1 / MAE (pooled) | 0.564 / 0.971 / 0.465 | astra/summary.csv (fineRates, median) |
| single-event recall / precision (±2 frames, posterior mode) | 0.09–0.17 / 0.17–0.39 | results/examples_bonds_scores.csv |
| N choice on data movies with known N (likelihood + α_18 ≥ 0.55) | 23 of 23 | results/n_choice.csv |
| test movies assigned N = 18 | 10 of 75 | results/n_choice.csv |
| HMM fitted/true on examples_kinetics: kon / koff+kdig / D_anchor | 0.81–0.93 / 0.90–1.03 / 0.89–0.98 | results/examples_kinetics_recovery.csv |
| spectroscopy fitted/true: λ / kon / koff+kdig | 0.83–1.24 / 0.79–1.22 / 0.91–1.26 | results/fcs_examples_kinetics.csv |
| mobility law: 1/(1+β) from true-bond steps; β fitted (data mean) | 0.79–0.84; 0.30 | results/examples_true_Dn.csv, results/movie_params.csv |
| P22/9NA at 6x particles (C02 vs C13): kon ratio; koff+kdig ratio [95 % CI] | 0.46 [0.39–0.54]; 0.64 [0.58–0.71] | results/p22_vs_9na.csv |
| P22/9NA at 1/6x particles (C14 vs C07): kon ratio; koff+kdig ratio [95 % CI] | 0.39 [0.35–0.43]; 0.84 [0.77–0.91] | results/p22_vs_9na.csv |

Per condition: `results/condition_summary.csv`; per movie: `results/movie_params.csv`, `results/params_variants.csv`.
`astra/summary.csv` also lists the reviewer's sensitivity variants of the decoder; only the row cited above
is the submitted method.

## Submission files

`results/submission/params_data.csv`, `params_test.csv` (kon, koff, kdig, D_anchor, n_binders per movie) and
`results/submission/bonds/<movie>.parquet` (per-frame bond counts, mixture-posterior median, 150 movies).

## Limitations

- Per-frame bond numbers are about 56 % exact: a bond count lasts ~7 frames on average, but telling n from
  n+1 needs 19–218 frames (`results/thresholds_table.csv`, `results/resolvability.csv`). Single binding events
  are not resolved; the rates survive because they average over thousands of events.
- koff and kdig are not separately identified from motion; the submission uses kdig = 0, koff = γ.
- The three "standard" 9NA conditions differ ~5× in rates (an unstated setting difference per the organisers),
  so P22 and 9NA are compared at matched particle concentrations.
- Validated on simulated data only; the labelled examples are N = 6 movies at 1 s sampling.

## License

MIT, see `LICENSE`.
