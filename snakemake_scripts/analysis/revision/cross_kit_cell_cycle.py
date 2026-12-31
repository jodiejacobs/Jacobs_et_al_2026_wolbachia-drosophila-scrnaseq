#!/usr/bin/env python3
"""Does the cell-cycle signal reproduce across sequencing kits?

Each kit is analysed on its own: its own uninfected reference, its own
projection, its own marker-based cell cycle. Nothing is batch-corrected
between them and no label crosses chemistries. The question here is whether
two independent measurements agree, which is a stronger claim than one
measurement made after correcting the kits onto each other.

Only two contrasts exist in both kits, because 10X has no D7, D28 or D56:

  stable    JW18wMel-Ctrl  vs  JW18DOX-Ctrl   (3 vs 3 PIPseq, 2 vs 2 10X)
  d1        JW18wMel-SV-D1 vs  JW18DOX-SV-D1  (2 vs 2 each)

So the trajectory itself is not replicated here, only its endpoints.

Agreement is judged three ways, because a shared p-value threshold is the
weakest of them with this few libraries:
  - sign agreement: does the phase fraction move the same way in both kits
  - magnitude: the difference in each kit, and the ratio between them
  - correlation of per-condition phase fractions across the two kits
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from revision_common import bail, guard, log, setup_logging, write_table

OUTPUTS = ["cell_cycle_concordance.csv", "phase_fractions_by_kit.csv"]

PHASES = ["G1", "S", "G2M"]
CONTRASTS = {
    "stable": ("JW18wMel-Ctrl", "JW18DOX-Ctrl"),
    "d1": ("JW18wMel-SV-D1", "JW18DOX-SV-D1"),
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--phase-tables", required=True, nargs="+",
                   help="phase_by_library.csv, one per kit")
    p.add_argument("--kits", required=True, nargs="+",
                   help="kit label for each table, in the same order")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--min-effect", type=float, default=0.05,
                   help="a phase-fraction shift smaller than this in either kit "
                        "is treated as no shift. Without a floor, two kits that "
                        "both measure nothing agree on nothing and still score "
                        "as reproducing each other.")
    p.add_argument("--min-libraries", type=int, default=2,
                   help="a contrast needs this many libraries on each side")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def contrast_in_kit(df, infected, uninfected, min_n):
    """Phase-fraction difference, infected minus uninfected, within one kit."""
    a = df[df.condition == uninfected]
    b = df[df.condition == infected]
    out = {}
    for ph in PHASES:
        col = f"frac_{ph}"
        if col not in df.columns or len(a) < min_n or len(b) < min_n:
            out[ph] = {"n_uninfected": len(a), "n_infected": len(b),
                       "difference": np.nan, "p_value": np.nan,
                       "note": "too few libraries"}
            continue
        x, y = a[col].to_numpy(float), b[col].to_numpy(float)
        u = stats.mannwhitneyu(x, y, alternative="two-sided")
        out[ph] = {"n_uninfected": len(x), "n_infected": len(y),
                   "mean_uninfected": float(x.mean()),
                   "mean_infected": float(y.mean()),
                   "difference": float(y.mean() - x.mean()),
                   "p_value": float(u.pvalue), "note": ""}
    return out


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    if len(args.phase_tables) != len(args.kits):
        bail(f"{len(args.phase_tables)} tables but {len(args.kits)} kit labels",
             [out / n for n in OUTPUTS])

    frames = {}
    for kit, path in zip(args.kits, args.phase_tables):
        df = pd.read_csv(path)
        if "status" in df.columns:
            bail(f"the {kit} arm did not compute: {df['reason'].iloc[0]}",
                 [out / n for n in OUTPUTS])
        frames[kit] = df
        log.info("%s: %d libraries, conditions %s",
                 kit, len(df), sorted(df.condition.unique()))

    pooled = pd.concat([d.assign(kit=k) for k, d in frames.items()], ignore_index=True)
    write_table(pooled, out / "phase_fractions_by_kit.csv")

    kits = list(frames)
    if len(kits) < 2:
        bail(f"need two kits to compare, got {kits}", [out / n for n in OUTPUTS])

    rows = []
    for cname, (infected, uninfected) in CONTRASTS.items():
        per_kit = {k: contrast_in_kit(frames[k], infected, uninfected,
                                      args.min_libraries) for k in kits}
        for ph in PHASES:
            a, b = per_kit[kits[0]][ph], per_kit[kits[1]][ph]
            da, db = a["difference"], b["difference"]
            row = {
                "contrast": cname, "infected": infected, "uninfected": uninfected,
                "phase": ph,
                f"{kits[0]}_difference": da, f"{kits[0]}_p": a.get("p_value"),
                f"{kits[0]}_n": f"{a['n_infected']}v{a['n_uninfected']}",
                f"{kits[1]}_difference": db, f"{kits[1]}_p": b.get("p_value"),
                f"{kits[1]}_n": f"{b['n_infected']}v{b['n_uninfected']}",
            }
            if np.isfinite(da) and np.isfinite(db):
                row["same_sign"] = bool(np.sign(da) == np.sign(db) and da != 0)
                bigger = max(abs(da), abs(db))
                row["magnitude_ratio"] = (min(abs(da), abs(db)) / bigger
                                          if bigger > 0 else np.nan)
                # Reproduced means: both kits shift by at least --min-effect,
                # in the same direction, and the smaller shift is at least a
                # tenth of the larger. The size floor comes first. Two kits
                # that both measure nothing will often drift the same way by
                # chance, and without the floor that scores as agreement.
                big_enough = abs(da) >= args.min_effect and abs(db) >= args.min_effect
                row["both_above_min_effect"] = bool(big_enough)
                row["reproduced"] = bool(big_enough and row["same_sign"]
                                         and row["magnitude_ratio"] >= 0.1)
            else:
                row["same_sign"] = row["magnitude_ratio"] = np.nan
                row["both_above_min_effect"] = row["reproduced"] = np.nan
                row["note"] = a.get("note") or b.get("note")
            rows.append(row)

    res = pd.DataFrame(rows)

    # Correlation of per-condition phase fractions between the two kits, over
    # whatever conditions both measured. Tests the whole composition, not one
    # contrast.
    shared = sorted(set(frames[kits[0]].condition) & set(frames[kits[1]].condition))
    corr_rows = []
    for ph in PHASES:
        col = f"frac_{ph}"
        if col not in frames[kits[0]].columns:
            continue
        xa = [frames[kits[0]].loc[frames[kits[0]].condition == c, col].mean()
              for c in shared]
        xb = [frames[kits[1]].loc[frames[kits[1]].condition == c, col].mean()
              for c in shared]
        row = {"contrast": "across_shared_conditions", "phase": ph,
               "n_conditions": len(shared),
               "conditions": ";".join(shared)}
        if len(shared) >= 3:
            r, p = stats.pearsonr(xa, xb)
            rho, _ = stats.spearmanr(xa, xb)
            row.update({"pearson_r": float(r), "pearson_p": float(p),
                        "spearman_rho": float(rho)})
        else:
            row["note"] = f"only {len(shared)} shared conditions"
        corr_rows.append(row)

    # With 2-3 libraries a side, Mann-Whitney cannot return a small p: the
    # floor is 0.1 for 3 vs 3 and 0.333 for 2 vs 2. Significance is therefore
    # not available from these counts, and agreement in direction and size is
    # the evidence. Recorded so nobody reads a p of 0.333 as a null result.
    res["p_value_floor_note"] = ("Mann-Whitney cannot go below 0.1 at 3v3 or "
                                 "0.333 at 2v2; judge by effect and agreement")
    res = pd.concat([res, pd.DataFrame(corr_rows)], ignore_index=True)
    write_table(res, out / "cell_cycle_concordance.csv")

    done = res[res.reproduced.notna()] if "reproduced" in res else pd.DataFrame()
    if not done.empty:
        n_ok = int(done.reproduced.sum())
        log.info("%d of %d kit-shared phase shifts reproduce in both kits",
                 n_ok, len(done))
        for _, r in done.iterrows():
            log.info("  %s %s: %s %+.3f, %s %+.3f -> %s",
                     r.contrast, r.phase, kits[0], r[f"{kits[0]}_difference"],
                     kits[1], r[f"{kits[1]}_difference"],
                     "reproduced" if r.reproduced else "does NOT reproduce")
    else:
        log.warning("no contrast had enough libraries in both kits")


if __name__ == "__main__":
    guard(main, OUTPUTS)
