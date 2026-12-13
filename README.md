# hearing-ia-asymptote-search
Code for my IB Maths AA HL IA

# Asymptote search for audiogram models (IB Maths AA HL IA)

Code and results for my IB Mathematics: Analysis and Approaches HL Internal Assessment, which models three right-ear audiograms with quartic functions and gives each model a horizontal asymptote.

## What the code does

For each audiogram the script:

1. Fits the best quartic through (0, 0): f(x) = Ax⁴ + Bx³ + Cx² + Dx, by least squares with no constant term. Here x = log₂(f ⁄ 125) is the number of octaves above 125 Hz, and y is the hearing threshold in dB HL.
2. Builds the asymptote model

   F(x) = L + (f(x) − L) ⁄ (1 + (x ⁄ x₀)ⁿ)

   where L is the plateau value (25, 25 and 15 dB HL for Scans 1, 2 and 3).
3. Searches every integer n from 4 to 60 and every x₀ from 6 to 8 in steps of 0.005 (57 × 401 = 22 857 pairs per scan).
4. Keeps only the pairs that satisfy these conditions:
   - **C1:** F differs from f by at most 0.5 dB for 0 ≤ x ≤ 6.
   - **C2:** F(x) ≥ 0 for 6 ≤ x ≤ 40.
   - **C3:** x₀ ≥ 6 (built into the search range).
5. Chooses the feasible pair with the smallest S, the sum of squared residuals over the nine data points.

## How to run it

Requires Python 3 and NumPy.

```
pip install numpy
python asymptote_search.py
```

The script prints the best pair for each scan and writes the CSV files described below.

## Files

| File | Contents |
|---|---|
| `asymptote_search.py` | The search code, including the audiogram data. |
| `scan1_feasible_pairs.csv` | Every (x₀, n) pair for Scan 1 that satisfies C1 and C2. |
| `scan2_feasible_pairs.csv` | The same for Scan 2. |
| `scan3_feasible_pairs.csv` | The same for Scan 3. |

Columns in the CSV files: `x0`, `n`, `S` (sum of squared residuals), `max_change_dB` (largest |F − f| on 0 ≤ x ≤ 6), `min_F_beyond_6` (lowest value of F for x ≥ 6). Pairs that failed C1 or C2 are not listed.

## Results

| Scan | x₀ | n | S | Largest change on the data (dB) |
|---|---|---|---|---|
| 1 | 6.54 | 16 | 6.24 | 0.50 |
| 2 | 6.37 | 10 | 56.79 | 0.50 |
| 3 | 6.00 | 12 | 23.51 | 0.27 |

## Notes

- The audiogram values are right-ear air-conduction thresholds read from clinical audiograms and rounded to 5 dB.
- The optimum is flat: many pairs give almost the same S, as the CSV files show.
- This repository supports the IA and will not be changed after submission.
