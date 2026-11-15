"""Regenerate Table S6 of PeerJ 2026, e20970 (doi:10.7717/peerj.20970) from np.random.default_rng(42).

Paper: "Coagulation factor II receptor-like 1 as a prognostic and immuno-modulatory factor in
head and neck squamous cell carcinoma". The supplementary workbook peerj-14-20970-s001.xlsx,
sheet Table_S6 ("RT-qPCR derived metrics for F2RL1 (ΔCt 2^-ΔΔCt) (n=30)"), has 60 rows: 30
"Adjacent" samples (SD01_A..SD30_A) and 30 "Tumor" samples (SD01_T..SD30_T), transcribed in
Table_S6.csv. The four numeric columns are regenerated from ONE seeded stream:

    rng = np.random.default_rng(42)
    rel_adjacent = rng.lognormal(log(0.6), 0.35, 30)   # draws   0-29  (relative expression, adjacent)
    fold_change  = rng.lognormal(log(2.0), 0.40, 30)   # draws  30-59  (tumour / adjacent, per pair)
    ct_ref       = rng.normal(22.0, 1.0, 60)           # draws  60-119 (adjacent rows, then tumour rows)

    rel_tumor = rel_adjacent * fold_change
    2^-ΔΔCt   = rel                (adjacent rows: rel_adjacent; tumour rows: rel_tumor)
    ΔCt       = -log2(rel)
    Ct_F2RL1  = Ct_REF + ΔCt

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-12     # the workbook stores 16 significant digits; the observed differences are ~1e-15

# --- the generating recipe ---------------------------------------------------------------
rng = np.random.default_rng(42)
rel_adjacent = rng.lognormal(np.log(0.6), 0.35, 30)      # draws 0-29
fold_change = rng.lognormal(np.log(2.0), 0.40, 30)       # draws 30-59
ct_ref = rng.normal(22.0, 1.0, 60)                       # draws 60-119

rel = np.concatenate([rel_adjacent, rel_adjacent * fold_change])   # adjacent rows, then tumour rows
dct = -np.log2(rel)
ct_target = ct_ref + dct

GEN = {"Ct_REF": ct_ref, "Ct_F2RL1": ct_target, "ΔCt": dct, "2^-ΔΔCt": rel}

# --- compare with the published values -----------------------------------------------------
rows = list(csv.DictReader(open(HERE / "Table_S6.csv", encoding="utf-8")))
assert len(rows) == 60

out, tally, exact = [], {c: 0 for c in GEN}, {c: 0 for c in GEN}
worst = {c: 0.0 for c in GEN}
sig16 = {c: 0 for c in GEN}     # informational: published == generated rounded to 16 significant digits
for i, r in enumerate(rows):
    rec = {"row": i + 1, "SampleID": r["SampleID"], "PairID": r["PairID"], "Group": r["Group"]}
    for col, g in GEN.items():
        pub, gen = float(r[col]), float(g[i])
        d = pub - gen
        tally[col] += abs(d) <= TOL
        exact[col] += d == 0
        sig16[col] += float(f"{gen:.16g}") == pub
        worst[col] = max(worst[col], abs(d))
        rec[f"{col}_published"] = r[col]
        rec[f"{col}_generated"] = repr(gen)
        rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

for col in GEN:
    print(f"{col}: {tally[col]} of {len(rows)} cells reproduced "
          f"(largest |published - generated| {worst[col]:.1e}; {exact[col]} bit-identical; "
          f"{sig16[col]} equal to the draw rounded to 16 significant digits)")
ok, n = sum(tally.values()), len(rows) * len(GEN)
print(f"\n{ok} of {n} published cells reproduced within {TOL:g} "
      f"(60 rows x 4 columns: Ct_REF, Ct_F2RL1, ΔCt, 2^-ΔΔCt).")
sys.exit(0 if ok == n else 1)
