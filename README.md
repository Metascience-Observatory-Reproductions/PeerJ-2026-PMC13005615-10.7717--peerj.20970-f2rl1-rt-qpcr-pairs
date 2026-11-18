# Reproducing data in "Coagulation factor II receptor-like 1 as a prognostic and immuno-modulatory factor in head and neck squamous cell carcinoma" with a random number generator

**Summary**

- Table S6 of the supplementary workbook (`peerj-14-20970-s001.xlsx`) gives Ct values, ΔCt and
  2^-ΔΔCt for 30 tumour/adjacent tissue pairs. All **240 numeric cells** (60 rows × 4 columns)
  are reproduced by one seeded NumPy stream, `np.random.default_rng(42)`.
- The recipe is three calls drawn in order: `lognormal(ln 0.6, 0.35, 30)`,
  `lognormal(ln 2, 0.4, 30)` and `normal(22, 1, 60)`. ΔCt, Ct_F2RL1 and the 2^-ΔΔCt column
  follow from those draws by arithmetic.
- The paper presents the sheet as "paired RT-qPCR validation data" (Results). It does not say the
  values were simulated or generated, and the words simulated, random, synthetic, seed and
  hypothetical do not occur in the article text.
- The published values carry 14–16 significant digits, so none is rounded to a few decimals.

## Paper

Dai Y. G., Cheng S., Wang W., Wang H., Zhang L., Zhuang X. "Coagulation factor II receptor-like 1
as a prognostic and immuno-modulatory factor in head and neck squamous cell carcinoma."
*PeerJ* 2026; 14: e20970.
[doi:10.7717/peerj.20970](https://doi.org/10.7717/peerj.20970) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC13005615).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

**Table S6** is a sheet of the article's supplementary workbook `peerj-14-20970-s001.xlsx`. Its
title and header notes (from the workbook) read: "Table S6. RT-qPCR derived metrics for F2RL1
(ΔCt 2^-ΔΔCt) (n=30)." and "ΔCt=Ct_target−Ct_ref; ΔΔCt(T−N)=ΔCt_T−ΔCt_N; 2^-ΔΔCt>1 indicates
tumor upregulation; RelExpr(2^-ΔCt) shown for each tissue." It has 60 rows: 30 "Adjacent"
(SD01_A–SD30_A) and 30 "Tumor" (SD01_T–SD30_T) samples with columns SampleID, PairID, Group,
Ct_REF, Ct_F2RL1, ΔCt and 2^-ΔΔCt. `Table_S6.csv` is the transcription.

What the paper says about it:

- Results: "The raw clinical and IHC scoring data are provided in Table S5, and paired RT-qPCR
  validation data are provided in Table S6."
- Methods (RT-qPCR): "Total RNA was extracted from HNSCC cell lines and matched tumour/adjacent
  tissue specimens", "Quantitative PCR was performed in triplicate on an ABI 7500 Real-Time PCR
  System", and "Relative F2RL1 expression was calculated using the 2′-ΔΔCt method with β-actin as
  the endogenous control."
- Methods (cohort): "tumour specimens from 30 patients with primary HNSCC who underwent curative
  resection between 2019 and 2025 at Shandong Provincial Third Hospital".
- Data Availability: "The raw data is available in the Supplemental Files."

## Finding

```python
import numpy as np

rng = np.random.default_rng(42)
rel_adjacent = rng.lognormal(np.log(0.6), 0.35, 30)   # draws   0-29
fold_change  = rng.lognormal(np.log(2.0), 0.40, 30)   # draws  30-59
ct_ref       = rng.normal(22.0, 1.0, 60)              # draws  60-119

rel = np.concatenate([rel_adjacent, rel_adjacent * fold_change])  # adjacent rows, then tumour rows
dct = -np.log2(rel)
ct_target = ct_ref + dct
# Table S6: Ct_REF = ct_ref, Ct_F2RL1 = ct_target, ΔCt = dct, "2^-ΔΔCt" = rel
```

- **Ct_REF** (60 cells): normal, mean 22, SD 1, adjacent rows first, then tumour rows.
- **Relative expression** (the "2^-ΔΔCt" column): adjacent rows are a lognormal with median 0.6 and
  log-SD 0.35. Each tumour row is its adjacent partner times a lognormal fold change with median 2
  and log-SD 0.4, so the pair structure is a property of the recipe.
- **ΔCt** is −log2 of that column, and **Ct_F2RL1** is Ct_REF + ΔCt. These are computed from the
  unrounded draws; the published values are not rounded to fewer digits.
- The screen flagged only Ct_REF (draws 60–119) and the 30 adjacent ΔCt values (draws 0–29, as a
  linear map of the normal stream). The tumour ΔCt values (draws 30–59) depend on the adjacent
  ones and were found here by regression of the tumour–adjacent difference on the next 30 draws.
- The paper does not say the values were simulated or generated.

Run `python replay.py` (NumPy only). It regenerates every cell, writes `compare.csv`, and exits
non-zero on any mismatch. The last line it prints:

    240 of 240 published cells reproduced within 1e-12 (60 rows x 4 columns: Ct_REF, Ct_F2RL1, ΔCt, 2^-ΔΔCt).

Largest differences between published and generated: 3.6e-15 (Ct_REF, Ct_F2RL1), 4.4e-16 (ΔCt),
8.9e-16 (2^-ΔΔCt). For Ct_REF and Ct_F2RL1, all 60 published values equal the draw rounded to 16
significant digits; for ΔCt that holds for 37 of 60 and for 2^-ΔΔCt for 45 of 60 (see *Not
explained*).

## Published vs generated values

First, second and last row of each group, shown to 4 decimals; `compare.csv` has all 60 rows at
full precision with the exact generated values and differences.

<table>
<tr><th rowspan="2">SampleID</th><th colspan="2">Ct_REF</th><th colspan="2">Ct_F2RL1</th><th colspan="2">ΔCt</th><th colspan="2">2^-ΔΔCt</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>SD01_A</td><td>20.3171</td><td>20.3171</td><td>20.9002</td><td>20.9002</td><td>0.5831</td><td>0.5831</td><td>0.6675</td><td>0.6675</td></tr>
<tr><td>SD02_A</td><td>21.6651</td><td>21.6651</td><td>22.9272</td><td>22.9272</td><td>1.2621</td><td>1.2621</td><td>0.4169</td><td>0.4169</td></tr>
<tr><td>SD30_A</td><td>22.4465</td><td>22.4465</td><td>22.9660</td><td>22.9660</td><td>0.5194</td><td>0.5194</td><td>0.6976</td><td>0.6976</td></tr>
<tr><td>SD01_T</td><td>22.6654</td><td>22.6654</td><td>21.0126</td><td>21.0126</td><td>-1.6528</td><td>-1.6528</td><td>3.1444</td><td>3.1444</td></tr>
<tr><td>SD02_T</td><td>21.9015</td><td>21.9015</td><td>22.3981</td><td>22.3981</td><td>0.4966</td><td>0.4966</td><td>0.7088</td><td>0.7088</td></tr>
<tr><td>SD30_T</td><td>21.7606</td><td>21.7606</td><td>20.7213</td><td>20.7213</td><td>-1.0393</td><td>-1.0393</td><td>2.0553</td><td>2.0553</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **The 2^-ΔΔCt column is 2^-ΔCt of each row.** `max |ΔCt − (Ct_F2RL1 − Ct_REF)|` is 8.7e-15 and
   `max |2^-ΔΔCt − 2^-ΔCt|` is 1.3e-15. The pair-level ΔΔCt that the header note defines is not
   tabulated.
2. **Identifiers.** SampleID is "SD" + PairID + "_A"/"_T" in all 60 rows. Table S5's patient IDs
   are of a different form (`SD3H_003`), so no identifier links the two sheets.
3. **Precision.** Every cell has between 12 and 19 decimals (14–16 significant digits); none has
   four decimals or fewer.
4. **Summaries.** Adjacent: Ct_REF mean 21.898, ΔCt mean 0.728. Tumour: Ct_REF mean 21.729, ΔCt
   mean −0.337. Per-pair ΔΔCt (T − N): mean −1.066, SD 0.464. All 30 pairs have a fold change above
   1 (median 2.139, range 1.117–4.711). The paper's text reports no summary of Table S6.
5. **The recipe's parameters are not the table's sample statistics.** The log of the adjacent
   relative expression has mean −0.505 and SD 0.272 (recipe: ln 0.6 = −0.511, 0.35). The log fold
   change has mean 0.739 and SD 0.322 (recipe: ln 2 = 0.693, 0.40). Ct_REF has mean 21.81 and SD
   0.77 (recipe: 22, 1).
6. **Sign patterns.** ΔCt is positive in 30 of 30 adjacent rows and 10 of 30 tumour rows. The
   2^-ΔΔCt column exceeds 1 in 0 of 30 adjacent rows and 20 of 30 tumour rows.
7. **Replicates.** The Methods say qPCR "was performed in triplicate", but the sheet has one
   Ct_REF and one Ct_F2RL1 per sample and no replicate columns.
8. **Table S4 against Table S5.** Table S4 gives 10 events (IHC, n = 30) and 11 events (RT-qPCR
   pairs, n = 30) for the Shandong cohort. Table S5 has 9 OS events and 17 DSS events. Table S4
   does not say which definition it counts, so this is not read as a mismatch.

## Not explained

- **The exact original program.** The three-call split (lognormal, lognormal, normal) is the
  simplest recipe that reproduces the sheet. Equivalent forms, such as ΔΔCt = −log2(fold change),
  give the same numbers and cannot be told apart from the table.
- **Last-digit differences.** For ΔCt, 23 of 60 cells, and for 2^-ΔΔCt, 15 of 60 cells, differ
  from the draw rounded to 16 significant digits, by at most 4.4e-16 and 8.9e-16. This may come
  from a different `log2`/`2**x` implementation or from recomputation in a spreadsheet; it was
  not tested.
- **The header "2^-ΔΔCt"** holds 2^-ΔCt in every row (observation 1).
- **Other sheets.** Tables S1, S3 and Sheet1 are gene lists and Table S4 is text. The original
  screen tested 17 numeric sequences in the workbook and reported only Table S6. Tables S2 (189
  rows, five numeric columns) and S5 (six numeric columns) were screened again here against the
  main index on CPU and gave no match (`screen/`). The short integer columns of Table S5 give a
  screen little power, so that is weak evidence.
- **Whether the data are real.** The match does not show how the numbers entered the sheet. A
  placeholder, an illustrative table or a processing script left in the file are possible.

## Open checks

- **Fig. S2 and Supplemental Information 8** ("Raw data of qPCR (Fig. 1G)") were not available
  here. Whether the figure is plotted from Table S6, or from the raw Ct files, is not checked.
- Instrument export files for the 30 pairs, if the authors hold them, would show whether the
  sheet is a processed version of measured Ct values.
- An earlier version (preprint, thesis): a Europe PMC title search found only this article.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## Technical notes

- The generator is NumPy's `Generator` with the default `PCG64` bit generator, seeded with 42.
  `Generator.lognormal(m, s)` is `exp(m + s * z)` with `z` taken from the same ziggurat
  standard-normal stream as `standard_normal` and `normal`, so the 120 draws used here are 120
  consecutive standard normals. (The "polar method" remark in the generated section below applies
  to NumPy's legacy generator, not to this one.)
- The generated "Generator details" block F1B2 writes the adjacent ΔCt values as an affine map of
  draws 0–29, `0.7369655942 − 0.5049432643 z`. That is the same numbers as the recipe above:
  `−log2(0.6 exp(0.35 z)) = −log2(0.6) − (0.35 / ln 2) z`, and 0.35 / ln 2 = 0.50494.
- Draws 30–59 (the fold changes) appear in no generated block, because they enter the table only
  through the tumour rows' product with the adjacent values.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents
as data or results exactly from a standard random-number generator with a well-known seed. The
scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that
language), so you do not need to trust any detection tool: run them and compare the output with
the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this
write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell
it reports as reproduced equals the published value, and any published cell that does not
reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output.
It does not show how they got there. There can be innocent explanations, such as a placeholder
table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The
sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | peerj-14-20970-s001.xlsx [Table_S6], column 'Ct_REF' | `rng = np.random.default_rng(42)`, then `rng.normal(22, 1, 120)` | — | 60–119 | 60 of 60 |
| F1B2 | peerj-14-20970-s001.xlsx [Table_S6], column 'ΔCt' | `rng = np.random.default_rng(42)`, then `0.7369655942 + -0.5049432643 * rng.standard_normal(30)` | — | 0–29 | 30 of 30 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the values, the generating recipe, checks, what is not explained, status |
| `Table_S6.csv` | Table S6, transcribed from the workbook (paper's column names) |
| `Table_S5.csv` | Table S5, transcribed; used only by `checks.py` |
| `replay.py` | regenerates Table S6 with NumPy and compares every cell; exits non-zero on any mismatch |
| `checks.py` | consistency checks that need no generator |
| `compare.csv` | published, generated (exact) and diff (published − generated) per column, written by `replay.py` |
| `screen/` | the Table S2 and S5 numeric columns as CSV and the `rngdetect` screen output (no match) |
| `sources/` | the workbook and article XML for local reference; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding Statement). "This work was supported by the Shandong Society of Geriatrics 2021 Science and Technology Development Plan (No. LKJGG2021W105). The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript."
