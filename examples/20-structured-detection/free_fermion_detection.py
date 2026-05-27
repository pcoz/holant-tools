"""Free-fermion / dimer structure detection.

Free-fermion (Gaussian fermionic) configurations are matchgate-native, and a
dimer (perfect-matching) covering is the canonical matchgate-structured object.
This certifies whether measurement data contains a member of the matchgate
(perfect-matching) family versus unstructured noise -- the Pfaffian log-evidence
log Z(x) as the detection statistic, summed over the whole exponential family in
polynomial time. Companion to the `free_fermion` module.

Run:  python free_fermion_detection.py
"""
import numpy as np

from holant_tools import MatchgateFamilyDetector


def main():
    rng = np.random.default_rng(2)
    det = MatchgateFamilyDetector.on_grid(4, 4, beta=1.0)
    det.amplitudes = list(rng.uniform(-1.5, 1.5, size=len(det.edges)))
    fam = det.perfect_matchings
    print(f"matchgate (dimer) family on a 4x4 lattice: {len(fam)} configurations\n")

    amp = 0.5
    struct, noise = [], []
    for _ in range(300):
        m = fam[rng.integers(len(fam))]
        struct.append(det.score(amp * np.array(det.template(m)) + rng.normal(0, 1, det.n)))
        noise.append(det.score(rng.normal(0, 1, det.n)))

    ms, mn = float(np.mean(struct)), float(np.mean(noise))
    sd = float(np.std(struct + noise))
    print(f"  log-evidence Z(x), matchgate-structured present : mean {ms:+.3f}")
    print(f"  log-evidence Z(x), unstructured noise           : mean {mn:+.3f}")
    print(f"  separation (in pooled SDs)                       : {(ms - mn) / sd:+.2f}")
    print("\n  A positive separation means the Pfaffian evidence detects matchgate")
    print("  (free-fermion / dimer) structure in the data without knowing which")
    print("  configuration is present -- the structured-family generalisation of a")
    print("  matched filter, computed in polynomial time via FKT. To DECIDE whether")
    print("  a non-dimer signal family is matchgate-reachable (holographically),")
    print("  use `srp_solve_multi_chart` / `hardness_candidate`.")


if __name__ == "__main__":
    main()
