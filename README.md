# Reproducing data in "An integrated multi-factor decision model for personalized NIPT timing using BMI stratification" with a random number generator

**Summary**

- 3,596 of 3,600 cells in nine columns of the supplementary sheet `男胎检测数据` (male-fetus test records), rows 序号 683–1082, equal the output of R's default generator after `set.seed(123)` and `rnorm()`: raw read counts, aligned and duplicate read fractions, uniquely aligned read counts, and the Z-values of chromosomes 13, 18, 21, X and Y. Four further cells do not match (see "Not explained").
- Recipe: nine consecutive blocks of 400 normal draws (stream positions 3600–7199), one block per column in the sheet's column order. The Z-value columns are the draws themselves; the other four are scaled with the mean and SD of the same column's rows 1–682 (written out as constants in the code below).
- The paper says the data "were obtained from the publicly available dataset for Problem C of the 2025 “Higher Education Society Cup” National Mathematical Contest in Modeling". It does not say the values were simulated. A second paper that cites the contest as its source also reports 1,082 male-fetus tests, so the generated rows were probably already in the contest's dataset (see "Open checks").
- Rows 1–682 of the same sheet show no such match and behave differently from rows 683–1082 (for example, uniquely aligned reads correlate +0.995 with raw reads in rows 1–682, −0.009 in rows 683–1082; 71 matched rows have more uniquely aligned reads than raw reads).

## Paper

Xiaoya Luo, Jiali Wang, Yanlan Yang, Cuihua He. "An integrated multi-factor decision model for personalized NIPT timing using BMI stratification". *Scientific Reports* 16, article 17729 (2026).
DOI: [10.1038/s41598-026-48094-1](https://doi.org/10.1038/s41598-026-48094-1) · Europe PMC: [PMC13247266](https://europepmc.org/article/PMC/PMC13247266)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The file is the article's "Supplementary Material 1", `41598_2026_48094_MOESM1_ESM.xlsx`. It has two sheets, `男胎检测数据` (1,082 rows × 31 columns; transcribed in full in `Scientific-Reports-2026-PMC13247266-10.1038--s41598-026-48094-1-nipt-male-fetus-records.csv`) and `女胎检测数据` (605 rows). The paper does not describe the workbook; it describes the data (Model construction, "Source of data"):

> "The data for this study were obtained from the publicly available dataset for Problem C of the 2025 “Higher Education Society Cup” National Mathematical Contest in Modeling. The dataset spans from March 2023 to July 2024 and comprises 1,687 test records, including 1,082 from male fetuses and 605 from female fetuses."

and, in the Data availability statement: "The dataset used in this study is derived from Problem C of the 2025 Higher Education Society Cup National College Student Mathematical Modeling Competition (China). The original dataset is available in the Zenodo repository under the DOI: 10.5281/zenodo.19276819."

The matched columns (my translation of the sheet's headers) are 原始读段数 (raw read count), 在参考基因组上比对的比例 (proportion aligned to the reference genome), 重复读段的比例 (proportion of duplicate reads), 唯一比对的读段数 (uniquely aligned read count) and 13/18/21/X/Y号染色体的Z值 (Z-values). Row numbers below are the sheet's own 序号 column (Excel row = 序号 + 1). No sentence of the article describes these values as generated; its simulation and randomness sentences concern random effects, label shuffling, simulated annealing and random forests.

## Finding

```r
# Sheet 男胎检测数据, rows 序号 683-1082: nine columns of R normal draws
set.seed(123)
z <- rnorm(7200)                       # draws 1-3600 are not found in this sheet
block <- function(k) z[3600 + 400 * (k - 1) + 1:400]
# mean and SD (n - 1) of the same column in rows 1-682, as R computes them
raw      <- round(4696305.3753665686  + 957333.69073842349    * block(1))     # 原始读段数
aligned  <- round(0.79771893865982402 + 0.014946427850716088  * block(2), 9)  # 在参考基因组上比对的比例
dup      <- round(0.030474197284457476 + 0.0027610004734146963 * block(3), 9) # 重复读段的比例
unique_r <- floor(3549131.2463343106  + 724978.84557768248    * block(4))     # 唯一比对的读段数
z13 <- round(block(5), 9); z18 <- round(block(6), 9); z21 <- round(block(7), 9)
zX  <- round(block(8), 9); zY  <- round(block(9), 9)                # Z-values: the draws themselves
out <- data.frame(id = 683:1082, raw, aligned, dup, unique_r, z13, z18, z21, zX, zY)
write.csv(format(out, digits = 15), stdout(), row.names = FALSE, quote = FALSE)
```

- Every column is a normal draw. The Z-value columns use mean 0 and SD 1, although the same columns in rows 1–682 have means between −0.14 and 0.90 and SDs between 1.13 and 1.47 (`checks.py`, 8).
- Stream positions 3600–3999, 4000–4399, …, 6800–7199 (zero-based, in normals), consecutive and in the sheet's column order.
- Printed precision: counts are integers; fractions and Z-values have 9 decimals. Unique reads follow `floor()`, the others `round()`.
- No derived column was found. The other columns of rows 683–1082 (age, height, weight, BMI, gestational week, dates, GC content, Y and X concentration, chromosome GC content, filtered fraction) did not match any window of the same stream (`checks.py`, 5).
- The paper does not say that any of these values were simulated.

`python replay.py` regenerates the 3,600 cells in NumPy (R's generator re-implemented, no R needed) and prints, last line:
`3596 of 3596 claimed cells reproduced (4 further cells listed under 'Not explained' do not match).`
`Rscript replay.R` gives `3596 of 3596 claimed cells reproduced in R (4 further cells listed under 'Not explained' do not match).`

## Published vs generated values

Generated values are rounded as printed (`floor` for 唯一比对的读段数); first and last three rows of `compare.csv`, which holds all 400 rows with the unrounded draws.

<table>
<tr><th rowspan="2">序号</th><th rowspan="2">孕妇代码</th><th colspan="2">原始读段数</th><th colspan="2">在参考基因组上比对的比例</th><th colspan="2">重复读段的比例</th><th colspan="2">唯一比对的读段数</th><th colspan="2">13号染色体的Z值</th><th colspan="2">18号染色体的Z值</th><th colspan="2">21号染色体的Z值</th><th colspan="2">X染色体的Z值</th><th colspan="2">Y染色体的Z值</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>683</td><td>A168</td><td>4491797</td><td>4491797</td><td>0.800656656</td><td>0.800656656</td><td>0.030383421</td><td>0.030383421</td><td>3090427</td><td>3090427</td><td>1.067937158</td><td>1.067937158</td><td>-1.561689052</td><td>-1.561689052</td><td>-0.699228106</td><td>-0.699228106</td><td>-1.355619065</td><td>-1.355619065</td><td>0.189950552</td><td>0.189950552</td></tr>
<tr><td>684</td><td>A168</td><td>5843072</td><td>5843072</td><td>0.807435809</td><td>0.807435809</td><td>0.028331641</td><td>0.028331641</td><td>3628278</td><td>3628278</td><td>-0.267897522</td><td>-0.267897522</td><td>-1.143026361</td><td>-1.143026361</td><td>0.99645153</td><td>0.996451530</td><td>-0.06004596</td><td>-0.060045960</td><td>-0.955436017</td><td>-0.955436017</td></tr>
<tr><td>685</td><td>A168</td><td>4918218</td><td>4918218</td><td>0.807748054</td><td>0.807748054</td><td>0.031456449</td><td>0.031456449</td><td>2416310</td><td>2416310</td><td>1.011005599</td><td>1.011005599</td><td>-0.722596593</td><td>-0.722596593</td><td>-0.692745354</td><td>-0.692745354</td><td>-1.470907592</td><td>-1.470907592</td><td>0.021324204</td><td>0.021324204</td></tr>
<tr><td colspan="20" align="center">… rows 686–1079 in <code>compare.csv</code> …</td></tr>
<tr><td>1080</td><td>A267</td><td>5858993</td><td>5858993</td><td>0.792958973</td><td>0.792958973</td><td>0.02935571</td><td>0.029355710</td><td>4350296</td><td>4350296</td><td>-0.208711655</td><td>-0.208711655</td><td>0.017227413</td><td>0.017227413</td><td>0.149585783</td><td>0.149585783</td><td>-0.327269179</td><td>-0.327269179</td><td>0.938766216</td><td>0.938766216</td></tr>
<tr><td>1081</td><td>A267</td><td>4050243</td><td>4050243</td><td>0.793737351</td><td>0.793737351</td><td>0.031787129</td><td>0.031787129</td><td>4268949</td><td>4268949</td><td>1.008677811</td><td>1.008677811</td><td>0.191082074</td><td>0.191082074</td><td>1.117913382</td><td>1.117913382</td><td>-1.261521133</td><td>-1.261521133</td><td>-0.603470495</td><td>-0.603470495</td></tr>
<tr><td>1082</td><td>A267</td><td>5769497</td><td>5769497</td><td>0.773181327</td><td>0.773181327</td><td>0.027097157</td><td>0.027097157</td><td>3513035</td><td>3513035</td><td>1.435967704</td><td>1.435967704</td><td>0.818162218</td><td>0.818162218</td><td>-1.419470512</td><td>-1.419470512</td><td>-0.30143586</td><td>-0.301435860</td><td>0.203513688</td><td>0.203513688</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **A seam at 序号 683.** Rows 1–682 are 167 women (A001–A167), rows 683–1082 are 100 other women (A168–A267), with no shared codes. Median printed decimals change from 0 to 2 for 体重, 8 to 13 for 孕妇BMI and 7 to 9 for GC含量. 检测日期 is an 8-digit integer in all of rows 1–682 and in only 4 of rows 683–1082; the first date cell is at 序号 687.
2. **BMI against weight/height².** Rows 1–682: largest difference 5.4e-09. Rows 683–1082: 2.2e-03, all within the rounding of a weight printed to 2 decimals.
3. **Relations between columns break at the seam.** corr(原始读段数, 唯一比对的读段数) +0.995 vs −0.009; corr(X Z-value, X concentration) −0.469 vs +0.030; corr(Y Z-value, Y concentration) +0.142 vs −0.028. Unique/raw reads: mean 0.756, SD 0.016 (rows 1–682) vs mean 0.792, SD 0.252, range 0.278–2.061 (rows 683–1082), and 0 vs 71 rows with more uniquely aligned reads than raw reads. Ranges also differ: BMI 20.70–46.88 (SD 3.40) vs 27.88–39.14 (SD 2.03); gestational week 11.0–29.0 vs 11.0–26.4.
4. **The matched rows are in the paper's summary statistics.** Table 1 recomputed from all 1,082 rows: Y concentration 0.01/0.23/0.08/0.03, gestational age 11.00/29.00/16.85/4.08, BMI SD 2.97, correlations with Y concentration +0.13 and −0.15, all as printed. BMI maximum and mean come out 46.88 and 32.29, against 45.88 and 32.15 in Table 1 (Table 4 gives 46.88 as its maximum).
5. **No other column matches.** Over the first 60,000 normal and uniform draws, the highest |r| of any other numeric column (all of rows 1–682, or all of rows 683–1082) with any window is 0.19 and 0.25; the nine matched columns give 1.00 at the positions above. Rows 1–682 of the nine columns, in 100-row pieces, give at most 0.51. The original screen (`screen/original_screen_*.json`) reported only these nine columns for the whole workbook, including the female sheet. A CPU `rngdetect screen` (version 0.1.0, ordered, sorted and trend matchers, no `--deep`) of the 11 other numeric columns, rows 683–1082 (411 sequences) and rows 1–682 (693 sequences), against the main index, returned no hit (`screen/male_*_other_columns.csv.*.json`; inputs beside them).
6. **One cell stored with 3 significant digits.** 序号 800, 21号染色体的Z值, is stored as -3.85e-05; the draw is -3.8484e-05, which agrees to the digits stored.

## Not explained

- **The first 3,600 draws.** The block positions start at 3600, but no other column of the male sheet matches any window of the first 60,000 draws (`checks.py`, 5), and the original screen found nothing in the female sheet. Possibly another set of nine 400-value columns was drawn and not kept, or the seed was used elsewhere.
- **Four cells of 唯一比对的读段数** (序号 717, 901, 923, 1054): the scaled draw lies 0.000046 to 0.016 below the next integer and the published value is that integer, so `floor()` misses them by one. With a mean 0.005–0.01 higher and an SD of 724978.854–724978.855 instead of 724978.8456, all 400 match (`checks.py`, 7). That is a relative change of 1e-8, which fits a slightly different version of rows 1–682 having supplied the mean and SD, but this was not checked.
- **All other columns of rows 683–1082.** Their origin is unknown; they may use another generator or seed, or be measured.
- **What the generated rows are for.** The paper's male-fetus tables use Y concentration, gestational age and BMI, none of which matched. Whether the nine matched columns enter any reported result was not checked.

## Open checks

- Compare with the contest's own attachment (CUMCM 2025, Problem C), which was not downloaded here: does it contain the same seam and the same values in rows 683–1082? If so, the numbers entered before the authors' work. The Zenodo record 10.5281/zenodo.19276819 is the authors' own deposit (creators: the four authors; one file, `Raw Data.xlsx`, 481.7 kB, about the size of the supplementary workbook), not an independent copy. Ding et al., *Mathematics* 14(3):437 (2026), which names the CUMCM as its data source, reports 1,082 male-fetus tests, the row count of this sheet, which points to the contest dataset itself.
- Look for an earlier version by the authors (preprint, thesis, competition paper); none was searched for here.
- The screen of the other columns was not run with `--deep` (order-free matching against every indexed seed); VBA and Analysis ToolPak indexes were not searched.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- R's `set.seed(123)` seeds a Mersenne Twister through a linear-congruential scramble; `rnorm` (inversion) takes two 32-bit words per normal, `u = floor(2^27 * u1) + u2`, then `qnorm(u / 2^27)`. `replay.py` re-implements this with `numpy.random.RandomState` and Wichura's AS 241; `replay.R` uses base R. The two agree on all 3,596 claimed cells.
- A cell counts as reproduced when the published value is the draw rounded (or floored) at the printed step: within half a step for `round`, within one step below for `floor`. `compare.csv` holds `published`, the exact `generated` draw and `diff` for every cell, so `diff` is the rounding residual.
- The "Generator details" table below is the screen's own, with scale parameters it fitted and rounded (for example `rnorm(4400, 0.7977189389547501, ...)`). For 在参考基因组上比对的比例 and 重复读段的比例 those rounded parameters reproduce only 273 and 325 cells at 9 decimals; the mean and SD of rows 1–682 used above reproduce all 400 of each.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '原始读段数' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4000, 4696305.37, 957333.686)` | 3600–3999 | 400 of 400 |
| F1B2 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '在参考基因组上比对的比例' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4400, 0.7977189389547501, 0.01494642780401709)` | 4000–4399 | 273 of 399 |
| F1B3 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '重复读段的比例' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4800, 0.0304741973158262, 0.0027610001979176554)` | 4400–4799 | 325 of 400 |
| F1B4 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '唯一比对的读段数' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5200, 3549130.756, 724978.854)` | 4800–5199 | 400 of 400 |
| F1B5 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '13号染色体的Z值' | — (R's generator) | R: `set.seed(123)`, then `rnorm(5600, 0, 1)` | 5200–5599 | 400 of 400 |
| F1B6 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '18号染色体的Z值' | — (R's generator) | R: `set.seed(123)`, then `rnorm(6000, 0, 1)` | 5600–5999 | 400 of 400 |
| F1B7 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column '21号染色体的Z值' | — (R's generator) | R: `set.seed(123)`, then `rnorm(6400, 0, 1)` | 6000–6399 | 400 of 400 |
| F1B8 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column 'X染色体的Z值' | — (R's generator) | R: `set.seed(123)`, then `rnorm(6800, 0, 1)` | 6400–6799 | 400 of 400 |
| F1B9 | 41598_2026_48094_MOESM1_ESM.xlsx [男胎检测数据], column 'Y染色体的Z值' | — (R's generator) | R: `set.seed(123)`, then `rnorm(7200, 0, 1)` | 6800–7199 | 400 of 400 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Scientific-Reports-2026-PMC13247266-10.1038--s41598-026-48094-1-nipt-male-fetus-records.csv` | the sheet `男胎检测数据`, transcribed in full (1,082 rows) |
| `replay.py` | NumPy replay of the nine columns; writes `compare.csv`; exits non-zero on a mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | published, generated and diff for the 3,600 cells (rows 683–1082) |
| `checks.py` | the supporting observations above |
| `screen/` | the original screen's findings, the CSVs of the other columns, and the CPU `rngdetect screen` output for them |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This research was supported by the Key Research and Development Project of Sichuan Provincial Department of Science and Technology (Grant No. 2024YFFK0191) and the School-level Key Project of Chengdu Technological University (Grant No. 2023RC024)."
