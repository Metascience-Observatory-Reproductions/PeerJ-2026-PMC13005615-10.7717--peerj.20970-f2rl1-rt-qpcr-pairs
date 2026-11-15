"""Consistency checks on Table S6 (and Table S5) of doi:10.7717/peerj.20970 that need no generator.

Run:  python checks.py     (numpy only; prints numbered observations, reads Table_S6.csv / Table_S5.csv)
"""

import csv
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S6 = list(csv.DictReader(open(HERE / "Table_S6.csv", encoding="utf-8")))
S5 = list(csv.DictReader(open(HERE / "Table_S5.csv", encoding="utf-8")))
col = lambda name: np.array([float(r[name]) for r in S6])
ref, tgt, dct, rel = col("Ct_REF"), col("Ct_F2RL1"), col("ΔCt"), col("2^-ΔΔCt")
adj = np.array([r["Group"] == "Adjacent" for r in S6])
tum = ~adj
print(f"Table S6: {len(S6)} rows ({adj.sum()} Adjacent, {tum.sum()} Tumor)\n")

# 1. internal arithmetic -------------------------------------------------------------------
print("1. Arithmetic inside the table (published values only)")
print(f"   max |ΔCt - (Ct_F2RL1 - Ct_REF)| = {np.abs(dct - (tgt - ref)).max():.1e}")
print(f"   max |2^-ΔΔCt - 2^-ΔCt|          = {np.abs(rel - 2.0 ** -dct).max():.1e}")
print("   -> the 4th column, headed 2^-ΔΔCt, holds 2^-ΔCt of the row itself in every row (adjacent and tumour);")
print("      the pair-level ΔΔCt = ΔCt_T - ΔCt_N that the header note defines is not tabulated.\n")

# 2. identifiers -----------------------------------------------------------------------------
ids_ok = all(r["SampleID"] == f"SD{int(r['PairID']):02d}_{'A' if r['Group'] == 'Adjacent' else 'T'}" for r in S6)
pairs_ok = [int(r["PairID"]) for r in S6 if r["Group"] == "Adjacent"] == list(range(1, 31)) == \
           [int(r["PairID"]) for r in S6 if r["Group"] == "Tumor"]
print("2. Identifiers")
print(f"   SampleID = 'SD' + PairID + '_A'/'_T' in all rows: {ids_ok}; PairID runs 1-30 in both groups: {pairs_ok}")
s5_ids = [r["patient_id"] for r in S5]
print(f"   Table S5 patient IDs look like {s5_ids[0]} (n={len(s5_ids)}); Table S6 IDs look like {S6[0]['SampleID']}: "
      f"no shared identifier links the two sheets.\n")

# 3. precision -------------------------------------------------------------------------------
print("3. Precision of the printed numbers")
def decimals(s):
    return len(s.split(".")[1]) if "." in s else 0
d = [decimals(r[c]) for r in S6 for c in ("Ct_REF", "Ct_F2RL1", "ΔCt", "2^-ΔΔCt")]
sig = [len(r[c].replace("-", "").replace(".", "").lstrip("0")) for r in S6 for c in ("Ct_REF", "Ct_F2RL1", "ΔCt", "2^-ΔΔCt")]
print(f"   decimals per cell: min {min(d)}, max {max(d)}; significant digits: min {min(sig)}, max {max(sig)}")
print(f"   cells with at most 4 decimals: {sum(x <= 4 for x in d)} of {len(d)}\n")

# 4. summaries --------------------------------------------------------------------------------
print("4. Summaries of the published values (no summary of Table S6 is reported in the paper's text)")
for nm, m in (("Adjacent", adj), ("Tumor", tum)):
    print(f"   {nm:8s} Ct_REF mean {ref[m].mean():.3f} SD {ref[m].std(ddof=1):.3f}; "
          f"ΔCt mean {dct[m].mean():.3f} SD {dct[m].std(ddof=1):.3f}")
ddct = dct[tum] - dct[adj]           # pair-level ΔΔCt (tumour minus adjacent), rows are in PairID order
fc = 2.0 ** -ddct
print(f"   per-pair ΔΔCt (T - N): mean {ddct.mean():.3f}, SD {ddct.std(ddof=1):.3f}, "
      f"min {ddct.min():.3f}, max {ddct.max():.3f}")
print(f"   per-pair fold change 2^-ΔΔCt: median {np.median(fc):.3f}, min {fc.min():.3f}, max {fc.max():.3f}; "
      f"{(fc > 1).sum()} of 30 pairs > 1")
t = ddct.mean() / (ddct.std(ddof=1) / math.sqrt(30))
print(f"   paired t on ΔCt (T - N): t = {t:.2f} on 29 df\n")

# 5. the recipe's parameters are round numbers; the sample statistics are not --------------------
ln_rel_adj = np.log(rel[adj])
ln_fc = np.log(fc)
print("5. Parameters of the generating recipe versus the table's own sample statistics")
print(f"   ln(relative expression, adjacent): sample mean {ln_rel_adj.mean():.4f}, SD {ln_rel_adj.std(ddof=1):.4f}; "
      f"recipe: mean ln 0.6 = {math.log(0.6):.4f}, SD 0.35")
print(f"   ln(per-pair fold change):          sample mean {ln_fc.mean():.4f}, SD {ln_fc.std(ddof=1):.4f}; "
      f"recipe: mean ln 2 = {math.log(2):.4f}, SD 0.40")
print(f"   Ct_REF (all 60):                   sample mean {ref.mean():.4f}, SD {ref.std(ddof=1):.4f}; recipe: 22, 1")
print("   -> the round parameters (0.6, 0.35, 2, 0.4, 22, 1) are settings of the generating calls in replay.py,")
print("      not the sample statistics of the published values.\n")

# 6. sign patterns ------------------------------------------------------------------------------
print("6. Sign patterns")
print(f"   ΔCt > 0 in {(dct[adj] > 0).sum()} of 30 adjacent rows and {(dct[tum] > 0).sum()} of 30 tumour rows")
print(f"   2^-ΔΔCt > 1 in {(rel[adj] > 1).sum()} of 30 adjacent rows and {(rel[tum] > 1).sum()} of 30 tumour rows\n")

# 7. replicates ---------------------------------------------------------------------------------
print("7. Replicates")
print("   The Methods say qPCR was 'performed in triplicate'; Table S6 has one Ct_REF and one Ct_F2RL1 per sample,")
print("   with no replicate columns and no mean-of-triplicates label.\n")

# 8. Table S4 / S5 ------------------------------------------------------------------------------
os_ev = sum(int(r["OS_event(0/1)"]) for r in S5)
dss_ev = sum(int(r["DSS_event(0/1)"]) for r in S5)
os_t = np.array([float(r["OS_time_months"]) for r in S5])
dss_t = np.array([float(r["DSS_time_months"]) for r in S5])
print("8. Table S4 against Table S5 (the same 30-patient Shandong cohort)")
print("   Table S4 lists n = 30 with 10 events for 'Fig 8 External validation (IHC)' and n = 30 with 11 events for")
print("   'Fig S2 External validation (RT-qPCR pairs)' (Shandong Third Hospital, both).")
print(f"   Table S5 (n = {len(S5)}) has {os_ev} OS events and {dss_ev} DSS events; neither equals 10 or 11. Table S4 does not say")
print("   which event definition it counts, so this is an open question, not a mismatch finding.")
print(f"   (For information: median OS time {np.median(os_t):.1f}, median DSS time {np.median(dss_t):.1f} months; Table S4's")
print("   'median follow-up' 34.6 and 25.9 is a different statistic and is not recomputed here.)")
