"""A weak signal that persists, found in a noisy series: the chance of a
fault at each reading, and a detection score.

One sensor gives 600 readings of noise. From reading 300 on a small
constant excess is added. No single reading shows it. The script asks two
questions of `holant_tools`:

  - at which readings is the fault probably there
    (`pair_network_short_side_place_chances`);
  - do the readings so far show that anything is there at all
    (`pair_network_short_side_total_ratio`);

and sets the second beside two rules of thumb, on one series and then on
twenty. It ends with a row of six sensors.

The modelling choices, all of them the caller's and none the library's:

  Noise       the size (absolute value) of a standard normal draw. The
              score is told this. The rules of thumb are not: they take
              their levels from the first 200 readings.
  Excess      2.5 dB of the noise scale, 10**(2.5/20) - 1 = 0.3335, added
              to every reading while the fault is there. The score is told
              the size, and not when it begins or whether it is there.
  Agreement   a pair of neighbouring readings weighs 599 when alike (both
              fault or both sound) and 1 when they differ, so the state
              changes with chance 1/600 at each step: about one change is
              expected in a series of 600.
  Prior       the first reading is sound. Nothing else is assumed.
  Alarm       the score is passed at 100 to 1. If there is no fault, the
              chance that a score of this kind ever reaches 100 is at most
              1 in 100, however long it is watched. (With no fault, and
              noise as stated, the score starts at 1 and its expected next
              value is always its present one; the bound is Ville's
              inequality.) The level is the 1 in 100 turned over.

Run:  python persistent_signal.py
"""

import math
import statistics
import time
from fractions import Fraction

import numpy as np

from holant_tools import (
    pair_network_route,
    pair_network_short_side_place_chances,
    pair_network_short_side_total_ratio,
)

EXCESS = 10 ** (2.5 / 20) - 1
READINGS, ONSET = 600, 300
AGREE = (READINGS - 1, 1)             # alike, different
ALARM = 100
SOUND_AT_FIRST = {0: (0, 1)}          # (weight when fault, when sound)


# ---------------------------------------------------------------------------
# The signal and the model
# ---------------------------------------------------------------------------

def one_sensor(seed, onset=ONSET):
    """600 readings of noise, with the excess added from `onset` on."""
    x = np.abs(np.random.default_rng(seed).normal(0, 1, READINGS))
    if onset is not None:
        x[onset:] += EXCESS
    return x


def evidence(x):
    """How many times more probable the reading x is with the fault than
    without, to four decimal places, as a fraction.

    With the fault x is EXCESS plus the size of a normal draw, so x cannot
    be below EXCESS, and a single reading below it rules the fault out at
    that reading."""
    if x < EXCESS:
        return Fraction(0)
    return Fraction(round(10000 * math.exp(EXCESS * x - EXCESS ** 2 / 2)), 10000)


def evidence_per_reading():
    """(all, floor): the mean logarithm of `evidence` for a reading with the
    fault, and the part of it that comes from the floor alone, that is from
    readings below EXCESS never being seen while the fault is there."""
    everything = EXCESS * math.sqrt(2 / math.pi) + EXCESS ** 2 / 2
    floor = -math.log(math.erfc(EXCESS / math.sqrt(2)))
    return everything, floor


def log(ratio):
    """The natural logarithm of a fraction of any size."""
    return math.log(ratio.numerator) - math.log(ratio.denominator)


# ---------------------------------------------------------------------------
# The detection score
# ---------------------------------------------------------------------------

def score_so_far(e, n):
    """The exact score on the first n readings: one call of the library."""
    row = {k: [j for j in (k - 1, k + 1) if 0 <= j < n] for k in range(n)}
    readings = {k: (e[k], 1) for k in range(n)}
    readings[0] = SOUND_AT_FIRST[0]
    return pair_network_short_side_total_ratio(
        row, AGREE, readings, SOUND_AT_FIRST, order=range(n))


def running_scores(e):
    """The same score at every reading, in floating point, for one sensor
    only: along a single row the table has two entries, and they can be
    carried from one reading to the next."""
    alike, different = AGREE
    fault, sound = 0.0, 1.0
    out = [1.0]
    for k in range(1, len(e)):
        fault, sound = (
            float(e[k]) * (alike * fault + different * sound) / (alike + different),
            (different * fault + alike * sound) / (alike + different))
        out.append(fault + sound)
    return out


def first_at(scores, level):
    return next((k for k, s in enumerate(scores) if s >= level), None)


# ---------------------------------------------------------------------------
# The rules of thumb
# ---------------------------------------------------------------------------

LEARN, HOLD, LEAK = 200, 5, 25


def held_over_the_mark(x):
    """The reading at which x has been over the mark for five readings in a
    row. The mark is the mean plus three standard deviations of the first
    200 readings, so the rule is read from reading 200 on."""
    mark = x[:LEARN].mean() + 3 * x[:LEARN].std()
    run = 0
    for k in range(LEARN, len(x)):
        run = run + 1 if x[k] > mark else 0
        if run == HOLD:
            return k
    return None


def leaky_sum(x, start):
    v = np.empty(len(x))
    v[0] = start
    for k in range(1, len(x)):
        v[k] = v[k - 1] + (x[k] - v[k - 1]) / LEAK
    return v


RULES = [
    ("exact score at 100 to 1", None),
    ("five readings in a row over the mark", held_over_the_mark),
    ("leaky sum, started at 0", lambda x: held_over_the_mark(leaky_sum(x, 0.0))),
    ("leaky sum, started at the mean",
     lambda x: held_over_the_mark(leaky_sum(x, x[:LEARN].mean()))),
]


def fired(x):
    """{rule: the reading at which it fires, or None}"""
    out = {}
    for name, rule in RULES:
        out[name] = (first_at(running_scores([evidence(v) for v in x]), ALARM)
                     if rule is None else rule(x))
    return out


# ---------------------------------------------------------------------------
# The parts of the example
# ---------------------------------------------------------------------------

def part_1(seed=42):
    x = one_sensor(seed)
    e = [evidence(v) for v in x]
    print(f"1. One sensor: {READINGS} readings, an excess of {EXCESS:.4f} from reading {ONSET} on "
          f"(seed {seed})")
    print(f"   mean of readings 0 to 299: {x[:ONSET].mean():.3f};  300 to 599: {x[ONSET:].mean():.3f};  "
          f"standard deviation of the noise: {x[:ONSET].std():.3f}")
    print()

    everything, floor = evidence_per_reading()
    print(f"   Each reading with the fault adds {everything:.3f} to the logarithm of the score on average;")
    print(f"   {floor:.3f} of that is because the fault leaves no reading below {EXCESS:.4f}.")
    print()

    row = [(k, k + 1) for k in range(READINGS - 1)]
    readings = {k: (e[k], 1) for k in range(READINGS)}
    readings[0] = SOUND_AT_FIRST[0]
    t0 = time.perf_counter()
    chance = pair_network_short_side_place_chances(row, AGREE, readings)
    seconds = {"chances, one sensor": time.perf_counter() - t0}
    print("   The chance of a fault at a reading, given all 600 readings")
    print("   reading   chance")
    for k in (0, 100, 200, 250, 280, 290, 295, 300, 305, 310, 320, 350, 400, 500, 599):
        print(f"   {k:>7}   {float(chance[k]):.4f}")
    over = [k for k in range(READINGS) if chance[k] > Fraction(1, 2)]
    print(f"   readings at which a fault is more probable than not: {len(over)}, "
          f"the first {over[0]}, the last {over[-1]}")
    print(f"   of the readings before {ONSET}, {sum(k < ONSET for k in over)} are among them; "
          f"from {ONSET} on, {sum(k >= ONSET for k in over)} of {READINGS - ONSET}")
    print()

    t0 = time.perf_counter()
    exact = [score_so_far(e, n) for n in range(1, READINGS + 1)]
    seconds["600 scores, one sensor"] = time.perf_counter() - t0
    quick = running_scores(e)
    assert all(math.isclose(float(a), b, rel_tol=1e-9) for a, b in zip(exact, quick))
    print("   The score on the readings so far")
    print("   reading      score    its logarithm")
    for k in (0, 100, 200, 299, 310, 320, 330, 340, 350, 400, 500, 599):
        print(f"   {k:>7}   {float(exact[k]):>8.3g}   {log(exact[k]):>8.2f}")
    print()
    print("   The reading at which each rule fires (the excess begins at 300)")
    found = fired(x)
    assert found[RULES[0][0]] == first_at(exact, ALARM)
    for name, k in found.items():
        print(f"   {name:<38} {'never' if k is None else k}")
    print()
    return seconds


def part_2(seeds=range(20)):
    print(f"2. Twenty series with the excess from reading {ONSET} on (seeds 0 to 19)")
    results = [fired(one_sensor(s)) for s in seeds]
    print("   seed   " + "   ".join(f"{c:>10}" for c in ("score", "five in row", "leaky, 0", "leaky, mean")))
    for s, found in zip(seeds, results):
        print(f"   {s:>4}   " + "   ".join(
            f"{'never' if found[n] is None else found[n]:>10}" for n, _ in RULES))
    print()
    print("   rule                                   before 300   never   readings after 300: "
          "median (least to most)")
    for name, _ in RULES:
        when = [r[name] for r in results]
        late = sorted(k - ONSET for k in when if k is not None and k >= ONSET)
        spread = (f"{statistics.median(late):g} ({late[0]} to {late[-1]})" if late else "-")
        print(f"   {name:<38} {sum(k is not None and k < ONSET for k in when):>10}   "
              f"{sum(k is None for k in when):>5}   {spread}")
    print()
    both = [(r[RULES[0][0]], r[RULES[2][0]], r[RULES[3][0]]) for r in results]
    for label, column in (("started at 0", 1), ("started at the mean", 2)):
        pairs = [(b[0], b[column]) for b in both
                 if b[0] is not None and b[0] >= ONSET and (b[column] is None or b[column] >= ONSET)]
        earlier = sum(b is None or a < b for a, b in pairs)
        later = sum(b is not None and a > b for a, b in pairs)
        print(f"   Against the leaky sum {label}, on the {len(pairs)} series where neither fires before 300:")
        print(f"     the score is earlier on {earlier}, later on {later}, "
              f"at the same reading on {len(pairs) - earlier - later}")
    print()

    print("   The same twenty series with no excess at all: how many times each rule fires")
    quiet = [fired(one_sensor(s, onset=None)) for s in seeds]
    for name, _ in RULES:
        print(f"   {name:<38} {sum(r[name] is not None for r in quiet)} of {len(quiet)}")
    print()


SENSORS, LENGTH = 6, 200
SOURCE, STARTS = 3, {3: 120, 2: 130, 4: 130}


def row_of_sensors(seed):
    """Six sensors side by side, 200 readings each. The excess begins at
    sensor 3 at reading 120 and at its neighbours 2 and 4 at reading 130."""
    x = np.abs(np.random.default_rng(seed).normal(0, 1, (SENSORS, LENGTH)))
    for sensor, start in STARTS.items():
        x[sensor - 1, start:] += EXCESS
    return x


def grid_model(x):
    """The network, its pair weights, and the place weights with and
    without the readings. A place is (sensor, reading)."""
    pairs = {}
    for s in range(1, SENSORS + 1):
        for k in range(LENGTH):
            if k + 1 < LENGTH:
                pairs[((s, k), (s, k + 1))] = (LENGTH - 1, 1)
            if s < SENSORS:
                pairs[((s, k), (s + 1, k))] = (Fraction(11, 10), 1)
    prior = {(s, 0): (0, 1) for s in range(1, SENSORS + 1)}
    readings = {(s, k): (evidence(x[s - 1, k]), 1)
                for s in range(1, SENSORS + 1) for k in range(1, LENGTH)}
    readings.update(prior)
    order = [(s, k) for k in range(LENGTH) for s in range(1, SENSORS + 1)]
    return pairs, readings, prior, order


def located(chance):
    """For each sensor the expected number of readings with the fault, and
    the first reading at which the fault is more probable than not."""
    expected = {s: float(sum(chance[(s, k)] for k in range(LENGTH)))
                for s in range(1, SENSORS + 1)}
    begins = {s: next((k for k in range(LENGTH) if chance[(s, k)] > Fraction(1, 2)), None)
              for s in range(1, SENSORS + 1)}
    return expected, begins


def part_3(seed=42, seeds=range(20)):
    print(f"3. A row of {SENSORS} sensors, {LENGTH} readings each: {SENSORS * LENGTH} places (seed {seed})")
    print("   The excess begins at sensor 3 at reading 120, and at sensors 2 and 4 at reading 130.")
    pairs, readings, prior, order = grid_model(row_of_sensors(seed))
    neighbours = {}
    for u, v in pairs:
        neighbours.setdefault(u, []).append(v)
        neighbours.setdefault(v, []).append(u)
    print(f"   places carried at once: {pair_network_route(neighbours).short_side_width}")
    t0 = time.perf_counter()
    chance = pair_network_short_side_place_chances(list(pairs), pairs, readings, order=order)
    seconds = {"chances, six sensors": time.perf_counter() - t0}
    t0 = time.perf_counter()
    ratio = pair_network_short_side_total_ratio(list(pairs), pairs, readings, prior, order=order)
    seconds["score, six sensors"] = time.perf_counter() - t0
    print(f"   logarithm of the score on all the readings: {log(ratio):.1f}")
    print()
    print("   The chance of a fault, sensor by sensor")
    at = list(range(90, 200, 10)) + [199]
    print("   reading  " + "".join(f"{k:>6}" for k in at))
    for s in range(1, SENSORS + 1):
        print(f"   sensor {s} " + "".join(f"{float(chance[(s, k)]):>6.2f}" for k in at))
    print()
    expected, begins = located(chance)
    print("   sensor   expected readings with the fault   first more probable than not   truth")
    for s in range(1, SENSORS + 1):
        print(f"   {s:>6}   {expected[s]:>32.1f}   {str(begins[s]):>28}   {STARTS.get(s, 'none')}")
    print()

    first, most, exactly, false = 0, 0, 0, 0
    for s in seeds:
        p, r, _, o = grid_model(row_of_sensors(s))
        e, b = located(pair_network_short_side_place_chances(list(p), p, r, order=o))
        faulty = {i for i, k in b.items() if k is not None}
        earliest = min(faulty, key=lambda i: b[i]) if faulty else None
        first += earliest == SOURCE
        most += max(e, key=e.get) == SOURCE
        exactly += faulty == set(STARTS)
        false += bool(faulty - set(STARTS))
    print(f"   {len(seeds)} such rows (seeds {seeds[0]} to {seeds[-1]}):")
    print(f"   the sensors found faulty are exactly 2, 3 and 4 on     {exactly}")
    print(f"   a sound sensor is among those found faulty on          {false}")
    print(f"   the first to be found faulty is sensor 3 on            {first}")
    print(f"   sensor 3 has the most expected readings with fault on  {most}")
    return seconds


if __name__ == "__main__":
    timings = part_1()
    part_2()
    timings.update(part_3())
    print()
    print("   [on this machine: " + "; ".join(f"{k} {v:.2f} s" for k, v in timings.items()) + "]")
