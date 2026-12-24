# Roadmap

What is planned for `holant-tools`, why, what each item will do, and where it stands. Items are listed in the order they are to be built.

Released changes are recorded in [`CHANGELOG.md`](CHANGELOG.md). This file looks forward.

## States

| State | Meaning |
|---|---|
| Planned | Accepted. Not yet started. |
| In progress | Accepted. Partly built. |
| Built | In the source tree, with tests and a section in the guide. Not yet in a release. |
| Released | In a release, which is named. |
| Proposed | Not yet accepted. It may change or be dropped. |

## Background: networks of two-valued places joined in pairs

Several items concern one kind of problem. A set of places each take the value 0 or 1. Some pairs of places carry two weights, one for when the two are alike and one for when they differ. A place may carry two weights of its own. The weight of a pattern of values is the product of its pair weights and place weights. The total is the sum over all patterns.

This is the partition function of an Ising-type model, and the normalising constant of a pairwise model of dependent two-valued risks. It has 2^n terms for n places.

Two exact methods avoid listing the terms.

- **The matching route.** For a network drawn flat (planar), with no weight on any single place, the total is one Pfaffian (Kasteleyn, Fisher). The library already has the parts: an orientation, an exact Pfaffian, and the sum over a surface with handles. Until now the caller had to build the matching network by hand.
- **A sum along the short side.** The places are taken one at a time and the values of the frontier are carried. The cost doubles with each place of width, and is small for a narrow network whatever weights it has.

Neither covers everything. The items below make each route a call of the library and say plainly where it stops.

## Accepted

### 1. A diagnostic that names the route

**State: Released in 0.8.0.** `pair_network_route(rotation, weighted_places)`.

**Why.** Whether the matching route applies depends on the drawing and on where the weighted places sit, and a caller cannot see that from the signatures alone. The library's promise is to say when it cannot help.

**What it does.** For a given network it reports:

- whether the drawing is flat, and how many handles it needs if not;
- how many places with a weight of their own lie off the outer face;
- the number of handles that implies, and the number of Pfaffians (4 to the power of the handles);
- the size of the matching network;
- how many places a sum along the short side would have to carry at once, and whether that sum would be cheaper by a count of steps.

It gives one of three verdicts: one evaluation, at a cost, or not flat. It evaluates nothing.

**Limits.** It judges the drawing it is given and does not look for a better one. The number of handles is what a greedy choice of faces needs; fewer may do. The width of the short side is the best of a few orders tried. The comparison of costs is a count of steps, not a timing.

### 2. The exact total of a flat network of two-valued places joined in pairs

**State: Released in 0.8.0.** `pair_network_total(rotation, pair_weights)`.

**Why.** The matching network is about two hundred lines of careful construction, and it is where a mistake would be made. It belongs in the library, once, with tests.

**What it does.** It takes the places, the drawing as a rotation system, and a weight for "alike" and for "different" on each pair. It builds the matching network, orients it, evaluates one Pfaffian for each connected piece, and returns the exact total as a fraction. Weights may be whole numbers or fractions.

**Limits.** Flat drawings only. Weights of zero or more only. No weight on a place that is off the outer face (see item 3, item 7 for a narrow network, and the proposed items).

### 3. Weights on single places of the outer face

**State: Released in 0.8.0.** `pair_network_total(rotation, pair_weights, place_weights=...)`.

**Why.** A model with no weight on any place gives every place the value 1 exactly half the time. Real models have odds on the places. Odds on places of one face can be carried at no extra cost.

**What it does.** The same call takes two weights for any place, for when it is 1 and when it is 0. One further place is put outside the network and joined to each weighted place. The total is still one Pfaffian for each piece.

**Limits.** Within each piece, the weighted places must all lie on one face of the drawing. Any face may serve as the outer one. Places off that face are refused, with a count of how many.

### 4. The distribution of a sum over the places

**State: Released in 0.8.0.** `pair_network_sum_distribution(rotation, pair_weights, amounts, place_weights=...)`.

**Why.** Many questions are about a sum: how many places are 1, or the total of an amount carried by each place that is 1. The probability of each value of the sum is the answer wanted, not one total.

**What it does.** Each place with an amount is given a marker, a power of a variable t. The total is then a polynomial in t whose coefficients are the weights of the values of the sum. The polynomial is evaluated at whole-number values of t and its coefficients are rebuilt by exact interpolation in fractions. The result maps each value of the sum to its exact weight.

**Limits.** The reach of items 2 and 3: the marked places must lie on one face with the weighted places. Amounts are whole numbers of zero or more. The number of evaluations is the sum of the amounts, divided by their greatest common divisor, plus one; large amounts in small units are costly.

### 7. An exact sum along the short side of a narrow network

**State: Released in 0.9.0.** `pair_network_short_side_total(network, pair_weights, place_weights=None, *, order=None, max_width=20)` and `pair_network_short_side_sum_distribution(network, pair_weights, amounts, place_weights=None, *, order=None, max_width=20)`.

**Why.** On a narrow network it is far cheaper than the matching route, and it takes weights and amounts on every place, inside or not. It is the method that works for the common case that items 2 to 4 refuse: a map with odds on every site.

**What it does.** It takes the same network, weights and amounts as items 2 to 4 and returns the same exact total or distribution, as fractions. The places are taken one at a time and a table is carried over the values of the places that still have a neighbour to come. It puts no condition on the drawing: the network may be a rotation system or a plain list of pairs, and need not be flat. Weights below zero are taken. The order is the caller's, or the best of a few the library tries, which is the order item 1 reports with its width.

**Limits, as measured.** The table has 2 to the power of the width entries, so time and memory double with each place carried. The calls refuse above `max_width`, 20 by default, with an error that states the width, the size of the table and the entries the sum would visit. On one laptop (Python 3.13, numpy 2.2), with whole-number tables of some 1,400 binary places: a 19 by 19 grid with weights on every place (width 20) took 48 seconds and 340 MB; a 20 by 20 grid (width 21) took 148 seconds and 640 MB; a 6 by 200 grid (width 7) took under a second. The library's order is not always the narrowest. The distribution multiplies time and memory by the number of values the sum can take.

### 9. The chance of each place, and a detection score

**State: Released in 0.10.0.** `pair_network_short_side_place_chances(network, pair_weights, place_weights=None, *, order=None, max_width=20)` and `pair_network_short_side_total_ratio(network, pair_weights, place_weights, reference_weights, *, order=None, max_width=20)`.

**Why.** Items 2 to 7 give the total and the distribution of a sum. Two questions come up as often and are not answered by either. Which places are probably 1? And does a set of readings show that something is there at all? The second is the question the detector for matchings already answers for its own family of patterns; this item answers it for a pattern that persists, where neighbouring places tend to agree.

**What it does.** Along the short side, with a weight on every place:

- returns, for every place at once, the exact chance that it is 1, by one pass forward and one back;
- returns the exact ratio between the total under one set of place weights and the total under another. With the weights that the readings give set against the weights of no signal, that ratio is the evidence that a signal is present.

A worked example (`examples/25-a-weak-signal-that-persists/`) finds a weak signal that persists in a noisy series, for one sensor and for a row of sensors, and compares the score with rules of the kind "over the mark for five readings in a row".

**Limits, as measured.** It does not choose a model of the noise, a strength of agreement between neighbours or an alarm level: those are the caller's. The chances took two to four times one total on grids with short weights, and up to about ten times with weights of many digits on a long network. They need more memory than a total: 2.4 GB for a 19 by 19 grid (width 20), against 360 MB. It keeps the limit of item 7, a width of 20 by default, so a wide grid with a reading on every place stays out of reach.

## Proposed, not yet accepted

### 5. Weights on places off the outer face, at a stated cost

**Why it is wanted.** A map with places inside it and odds on every place is the common case, and items 2 to 4 refuse it. Item 7 takes it where the map is narrow; this item is for a wide map with a few weighted faces.

**What it would do.** Reach the weighted places of each further face by a link that crosses the drawing. Each such link puts the network on a surface with one more handle. The total is then a signed sum of 4 to the power of the handles Pfaffians, evaluated one at a time with `iter_kasteleyn_orient_genus_g` and `holant_genus_g`, with the number stated beforehand by item 1.

**What it would not do.** It would not make the cost small. Two handles are 16 evaluations and eight are 65,536. It serves a few such faces, not many.

### 6. Signed weights and the one-way rule

**Why it is wanted.** One hidden place and one negative weight build the rule "A requires B" out of pairs. That turns a network of symmetric pairs into one that can carry a one-way condition, exactly.

**What it would do.** Accept negative weights, return the total with its sign, and offer the one-way rule as a named construction. The orientation calls already return a weighted count with its sign.

**What it would not do.** It would not reach a hidden place that is off the outer face, beyond what item 5 allows. It would not promise a positive total: with negative weights the total is no longer a sum of probabilities until the construction is complete.

### 8. One entry point that chooses between the two routes

**Why it is wanted.** A caller should not have to know which method suits a network.

**What it would do.** Given a network, use the sum along the short side (item 7) where the network is narrow, the matching route where it is wide and flat with weights on one face only, and item 5 where a few handles suffice. Where none applies, say so plainly and give the figures of item 1.

**What it would not do.** It would not answer a wide network with weights on many places inside it. No exact method in this library reaches that case.
