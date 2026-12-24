# Example 25 — A weak signal that persists

This example shows `pair_network_short_side_place_chances`, the exact chance that each place of a network is 1, and `pair_network_short_side_total_ratio`, the exact ratio of two totals, used here as a detection score.

## Problem

A sensor gives a reading at each step. Most of what it gives is noise. At some point a fault begins, and from then on every reading is a little higher: by 2.5 dB of the noise scale, about a third of it. No single reading shows the fault. What gives it away is that it persists.

Each reading is a place that is 1 where the fault is present and 0 where it is not. Neighbours in time are joined by a pair that weighs more when the two are alike. The reading itself gives the place its two weights.

**Question:** At which of 600 readings was the fault probably there?

**Answer:** With the fault put in from reading 300 on, the chance is above one half at 299 readings, 301 to 599, and at none before 300. The chance at a reading uses all 600 readings, later ones included.

**Question:** Do the readings so far show that a fault is there at all, and how soon?

**Answer:** On this series the score first passes 100 to 1 at reading 330. Over twenty series it passes between 20 and 37 readings after the fault begins, 27 at the median, and never before it begins.

**Question:** Is that sooner than a rule of thumb?

**Answer:** Sooner than two of the three tried, and no sooner than the third, which pays for its speed in false alarms.

| Rule, over twenty series | Fires before the fault | Never fires | Readings after the fault begins: median (least to most) | Fires on twenty series with no fault |
|---|---|---|---|---|
| Exact score at 100 to 1 | 0 | 0 | 27 (20 to 37) | 0 |
| Five readings in a row over the mark | 0 | 20 | – | 0 |
| Leaky sum, started at 0 | 0 | 9 | 113 (41 to 266) | 0 |
| Leaky sum, started at the mean | 3 | 0 | 26 (14 to 49) | 8 |

On the 17 series where neither fires early, the leaky sum started at the mean is ahead of the score on 10 and behind it on 6. The score is also told more than the rules are: see "The model".

**Question:** In a row of six sensors, where is the fault?

**Answer:** With the fault put in at sensor 3 from reading 120 and at its neighbours 2 and 4 from reading 130, sensors 2, 3 and 4 are the ones found faulty, from readings 130, 119 and 129. Over twenty such rows exactly those three are found on 19, and sensor 3 is the first of them on 19.

## Run

```bash
python persistent_signal.py
```

It takes a minute or two. Most of that is the 600 separate scores of part 1 and the twenty rows of sensors of part 3.

```
1. One sensor: 600 readings, an excess of 0.3335 from reading 300 on (seed 42)
   mean of readings 0 to 299: 0.733;  300 to 599: 1.151;  standard deviation of the noise: 0.572

   Each reading with the fault adds 0.322 to the logarithm of the score on average;
   0.303 of that is because the fault leaves no reading below 0.3335.

   The chance of a fault at a reading, given all 600 readings
   reading   chance
         0   0.0000
       100   0.0005
       200   0.0000
       250   0.0028
       280   0.0000
       290   0.0000
       295   0.0000
       300   0.3587
       305   0.8596
       310   0.9793
       320   0.9990
       350   1.0000
       400   0.9999
       500   1.0000
       599   0.9965
   readings at which a fault is more probable than not: 299, the first 301, the last 599
   of the readings before 300, 0 are among them; from 300 on, 299 of 300

   The score on the readings so far
   reading      score    its logarithm
         0          1       0.00
       100      0.877      -0.13
       200      0.721      -0.33
       299      0.613      -0.49
       310      0.781      -0.25
       320       4.38       1.48
       330        155       5.04
       340   4.73e+03       8.46
       350   1.68e+05      12.03
       400   7.74e+11      27.37
       500   5.74e+25      59.31
       599   1.05e+40      92.15

   The reading at which each rule fires (the excess begins at 300)
   exact score at 100 to 1                330
   five readings in a row over the mark   never
   leaky sum, started at 0                352
   leaky sum, started at the mean         251

2. Twenty series with the excess from reading 300 on (seeds 0 to 19)
   seed        score   five in row     leaky, 0   leaky, mean
      0          337        never        never          242
      1          337        never          414          329
      2          325        never          445          235
      3          329        never        never          329
      4          331        never          393          319
      5          323        never          566          320
      6          328        never          394          329
      7          336        never          413          254
      8          326        never        never          322
      9          329        never          457          325
     10          330        never        never          349
     11          326        never          362          319
     12          326        never          364          314
     13          326        never        never          333
     14          320        never          431          348
     15          331        never        never          324
     16          328        never        never          326
     17          326        never        never          330
     18          326        never          341          320
     19          326        never        never          337

   rule                                   before 300   never   readings after 300: median (least to most)
   exact score at 100 to 1                         0       0   27 (20 to 37)
   five readings in a row over the mark            0      20   -
   leaky sum, started at 0                         0       9   113 (41 to 266)
   leaky sum, started at the mean                  3       0   26 (14 to 49)

   Against the leaky sum started at 0, on the 20 series where neither fires before 300:
     the score is earlier on 20, later on 0, at the same reading on 0
   Against the leaky sum started at the mean, on the 17 series where neither fires before 300:
     the score is earlier on 6, later on 10, at the same reading on 1

   The same twenty series with no excess at all: how many times each rule fires
   exact score at 100 to 1                0 of 20
   five readings in a row over the mark   0 of 20
   leaky sum, started at 0                0 of 20
   leaky sum, started at the mean         8 of 20

3. A row of 6 sensors, 200 readings each: 1200 places (seed 42)
   The excess begins at sensor 3 at reading 120, and at sensors 2 and 4 at reading 130.
   places carried at once: 7
   logarithm of the score on all the readings: 46.9

   The chance of a fault, sensor by sensor
   reading      90   100   110   120   130   140   150   160   170   180   190   199
   sensor 1   0.00  0.00  0.00  0.00  0.00  0.00  0.00  0.01  0.00  0.00  0.00  0.00
   sensor 2   0.00  0.00  0.00  0.00  0.62  0.99  1.00  1.00  1.00  1.00  1.00  0.98
   sensor 3   0.00  0.01  0.00  0.65  0.97  1.00  1.00  1.00  1.00  1.00  1.00  0.99
   sensor 4   0.00  0.00  0.00  0.00  0.59  0.99  1.00  1.00  1.00  1.00  1.00  0.98
   sensor 5   0.00  0.00  0.00  0.00  0.00  0.00  0.03  0.00  0.00  0.00  0.00  0.01
   sensor 6   0.00  0.01  0.00  0.00  0.00  0.00  0.00  0.00  0.00  0.00  0.00  0.12

   sensor   expected readings with the fault   first more probable than not   truth
        1                                0.2                           None   none
        2                               69.2                            130   130
        3                               80.4                            119   120
        4                               69.4                            129   130
        5                                0.3                           None   none
        6                                0.8                           None   none

   20 such rows (seeds 0 to 19):
   the sensors found faulty are exactly 2, 3 and 4 on     19
   a sound sensor is among those found faulty on          1
   the first to be found faulty is sensor 3 on            19
   sensor 3 has the most expected readings with fault on  19
```

The script ends with the times the calls took on your machine. On one laptop, with other work running: 0.3 to 0.6 seconds for the 600 chances of one sensor; 5 seconds for the 1,200 chances of the row of sensors and 0.9 seconds for its score.

## Steps

```python
import math
from fractions import Fraction
from holant_tools import (
    pair_network_short_side_place_chances,
    pair_network_short_side_total_ratio,
)

# How many times more probable each reading is with the fault than without.
evidence = [Fraction(1), Fraction(1, 2), Fraction(3), Fraction(4), Fraction(3)]

row = [(k, k + 1) for k in range(len(evidence) - 1)]
agree = (9, 1)                                     # alike, different
prior = {0: (0, 1)}                                # the first reading is sound
readings = {k: (e, 1) for k, e in enumerate(evidence)}
readings[0] = prior[0]

# 1. The chance of a fault at each reading.
chance = pair_network_short_side_place_chances(row, agree, readings)

# 2. The evidence that there is a fault at all, and its logarithm.
ratio = pair_network_short_side_total_ratio(row, agree, readings, prior)
log = math.log(ratio.numerator) - math.log(ratio.denominator)
```

Write the logarithm this way and not as `math.log(ratio)`: the ratio of a long series can be too large for a float.

## The model

The library chooses none of this. Each choice is the example's, and the answers are exact for these choices and no better than them.

- **The noise.** The size (absolute value) of a standard normal draw. The score is told this. The rules of thumb take their levels from the first 200 readings.
- **The excess.** 10^(2.5/20) − 1 = 0.3335, added to every reading while the fault is there. The score is told the size. It is not told when the fault begins, or whether there is one.
- **The weights of a reading.** With the fault a reading x has the density of the noise at x − 0.3335; without it, at x. The first over the second is the weight of the place when 1, against 1 when 0. It is rounded to four decimal places to keep the fractions short.
- **The strength of agreement.** A pair in time weighs 599 when alike and 1 when not, so the state changes with chance 1/600 at each step: about one change is expected in 600 readings. For the row of sensors it is 199 to 1, by the same reasoning over 200 readings.
- **Neighbouring sensors.** A pair weighs 11 when alike and 10 when not. The strength is kept low for a reason. A fault at one sensor alone disagrees with both neighbours at every reading, which costs 2 log(1.1) = 0.19 each time, and a reading with the fault brings 0.32 on average. A pair weight of 1.2 or more would cost more than that and hide such a fault.
- **The prior.** The first reading is sound at every sensor. Nothing else is assumed.
- **The alarm level.** 100 to 1. If there is no fault and the noise is as stated, the chance that the score of one sensor ever reaches 100 is at most 1 in 100, however long it is watched (Ville's inequality). Choose the chance of a false alarm you can accept and turn it over.
- **The rules of thumb.** The mark is the mean plus three standard deviations of the first 200 readings, and a rule fires at the fifth reading in a row over it, from reading 200 on. The leaky sum is `v = v + (x − v) / 25`, held to the same rule with a mark of its own. Started at 0, it spends its first readings climbing, which widens the spread its mark is taken from and makes it slow. Started at the mean of the first 200 readings it has a tighter mark, is quick, and gives false alarms.

**The noise model matters more here than anything else.** Because the noise is never below zero, a reading with the fault is never below 0.3335, and one reading below that rules the fault out at that reading. Of the 0.322 that a reading with the fault adds to the logarithm of the score on average, 0.303 comes from that floor alone. A real sensor whose readings can stray below the floor would break this model, and the score would then be slow or wrong. Use a noise model you have checked against readings known to be sound.

## Method

The table of [example 24](../24-sum-along-the-short-side/) is carried along the network once forward and once back. The forward table holds the weight of what has been taken, the backward one the weight of what is to come, each for every pattern of the places carried. Their product gives the share of the total in which a carried place is 1. Every place is read this way from the one pair of passes. The score is two totals, one with the readings and one without.

[Example 20](../20-structured-detection/) gives the same kind of evidence for a different family of patterns, the perfect matchings of a flat network. There a pattern is a pairing of the sensors; here it is any pattern, and the ones that persist weigh more.

## Limits

- **Width.** The limit of example 24 holds: `max_width` is 20 by default, and the cost doubles with each place carried. A row of six sensors carries 7. A wide grid with a reading on every place is out of reach.
- **Memory.** The chances need more memory than a total, because some forward tables are kept until the pass back reaches them.
- **The chances are of single places.** Taking each place at its more probable value need not give a probable pattern.
- **A chance uses every reading given.** For a chance at the latest reading with nothing after it, give the readings so far.

What it is good for: a condition that comes on and stays, in a series or a narrow row of series, where each reading alone says little and you have a noise model you trust.

See [`docs/programmers-guide.md`](../../docs/programmers-guide.md) §3.12 and [`ROADMAP.md`](../../ROADMAP.md).
