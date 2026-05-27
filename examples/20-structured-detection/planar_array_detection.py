"""Weak structured-signal detection on a planar sensor array.

A faint signal of KNOWN STRUCTURED SHAPE but UNKNOWN member, on a grid of
sensors (e.g. a utility / seismic / antenna array laid out as a planar lattice),
is pulled from deep noise by summing the matched response over the whole
structured family in ONE Pfaffian. It beats a single fixed-template matched
filter (which can only bet on one member) and a shape-blind energy detector.

Run:  python planar_array_detection.py
"""
import numpy as np

from holant_tools import MatchgateFamilyDetector


def auc(scores, labels):
    pos = [s for s, l in zip(scores, labels) if l == 1]
    neg = [s for s, l in zip(scores, labels) if l == 0]
    return sum((p > q) + 0.5 * (p == q) for p in pos for q in neg) / (len(pos) * len(neg))


def main():
    rng = np.random.default_rng(0)
    det = MatchgateFamilyDetector.on_grid(4, 4)               # 16 sensors
    # the KNOWN structured pulse shape (signed -> members are distinguishable):
    det.amplitudes = list(rng.uniform(-1.5, 1.5, size=len(det.edges)))
    fam = det.perfect_matchings
    m0 = fam[0]
    t0 = np.array(det.template(m0))                           # the 1-template guess

    print(f"planar sensor array: {det.n} sensors, {len(fam)} structured patterns "
          f"in the signal family\n")
    print(f"  {'a_sig':>6} | {'energy':>7} | {'1-template':>10} | {'FAMILY (holant)':>15}")
    print("  " + "-" * 48)
    for a_sig in [0.20, 0.30, 0.45, 0.60]:
        H, S, E, L = [], [], [], []
        for _ in range(300):
            present = rng.random() < 0.5
            x = rng.normal(0, 1.0, size=det.n)
            if present:
                x = x + a_sig * np.array(det.template(fam[rng.integers(len(fam))]))
            L.append(int(present)); H.append(det.score(x))
            S.append(float(x @ t0)); E.append(float(x @ x))
        print(f"  {a_sig:>6.2f} | {auc(E, L):>7.3f} | {auc(S, L):>10.3f} | {auc(H, L):>15.3f}")

    print("\n  detection AUC.  The family detector finds WHICHEVER member is present")
    print("  (one Pfaffian over the whole family); the single-template filter only")
    print("  catches the member it bet on; the energy detector is shape-blind.")
    print("  A classical matched-filter BANK would need one filter per member.")


if __name__ == "__main__":
    main()
