"""
Search for the constants x0 and n of the asymptote model
    F(x) = L + (f(x) - L) / (1 + (x / x0)**n)
for three right-ear audiograms.

f is the best quartic through (0, 0):  f(x) = A x^4 + B x^3 + C x^2 + D x
(fitted by least squares with no constant term).

Conditions:
  C1: |F(x) - f(x)| <= 0.5 dB for 0 <= x <= 6
  C2: F(x) >= 0 for 6 <= x <= 40
  C3: x0 >= 6
Objective: minimise S = sum of (y_i - F(x_i))^2 over the nine data points.
Run:  python asymptote_search.py
"""
import numpy as np, csv

x = np.array([0, 1, 2, 3, 4, np.log2(24), 5, np.log2(48), 6])   # x = log2(f/125)
Y = {1: np.array([0, 40, 30, 20, 20, 25, 30, 30, 25.]),
     2: np.array([0, 30, 15, 15, 15, 20, 25, 25, 25.]),
     3: np.array([0, 10, 10, 10, 5, 10, 15, 15, 15.])}
L = {1: 25, 2: 25, 3: 15}                                          # plateau values (8000 Hz readings)

xs = np.linspace(0, 6, 1201)          # grid for C1
xb = np.linspace(6, 40, 3401)         # grid for C2

for sc in (1, 2, 3):
    y = Y[sc]
    M = np.vstack([x**4, x**3, x**2, x]).T
    A, B, C, D = np.linalg.lstsq(M, y, rcond=None)[0]
    f = lambda t: A*t**4 + B*t**3 + C*t**2 + D*t
    rows = []
    for n in range(4, 61):                              # 57 values of n
        for x0 in np.arange(6.0, 8.0001, 0.005):         # 401 values of x0
            u = lambda t: (t / x0)**n
            F = lambda t: (f(t) + L[sc]*u(t)) / (1 + u(t))
            change = np.max(np.abs(F(xs) - f(xs)))
            lowest = np.min(F(xb))
            S = np.sum((y - F(x))**2)
            rows.append((x0, n, S, change, lowest, change <= 0.5 and lowest >= 0))
    ok = [r for r in rows if r[5]]
    best = min(ok, key=lambda r: r[2])
    print(f"Scan {sc}: A={A:.5f} B={B:.4f} C={C:.4f} D={D:.4f}")
    print(f"  pairs tested: {len(rows)}, feasible: {len(ok)}")
    print(f"  best: x0={best[0]:.3f}, n={best[1]}, S={best[2]:.3f}, "
          f"largest change={best[3]:.2f} dB, lowest F beyond x=6: {best[4]:.1f} dB")
    with open(f"scan{sc}_feasible_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["x0", "n", "S", "max_change_dB", "min_F_beyond_6"])
        for r in ok: w.writerow([round(r[0], 3), r[1], round(r[2], 4), round(r[3], 3), round(r[4], 2)])
