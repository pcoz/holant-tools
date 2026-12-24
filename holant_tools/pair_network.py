"""Exact totals for networks of two-valued places joined in pairs.

A *pair network* is a set of places, each taking the value 0 or 1, and a set
of pairs of places. Each pair carries two weights: one for when its two
places are alike, one for when they differ. A place may carry two weights
of its own: one for when it is 1, one for when it is 0. A *pattern* gives
every place a value. Its weight is the product of the weights of its pairs
and of its places. The *total* is the sum of the weights of all patterns.

Statistical mechanics knows this as the partition function of an
Ising-type model (the pair weights are the couplings, the place weights
the field). Probability knows it as the normalising constant of a pairwise
model of dependent two-valued risks.

The total has 2^n terms for n places. Two exact methods avoid listing
them, and this module has both.

*The matching route.* Where the network is *flat* (planar, drawn with no
pair crossing another) and no place has a weight of its own, the total is
one Pfaffian, after Kasteleyn and Fisher. The module builds that Pfaffian
from the network and evaluates it in exact arithmetic. Its cost grows as
the cube of the size of the network.

*The sum along the short side.* The places are taken one at a time and a
table is kept over the values of the places that still have a neighbour
to come. It takes any network and weights on every place. Its cost doubles
with each place the table must carry, so it serves narrow networks.

What is here:

  `pair_network_route`             says which route applies to a network,
                                   and what it would cost, before any
                                   evaluation.
  `pair_network_total`             the exact total of a flat network, with
                                   weights on single places of one face
                                   (the matching route).
  `pair_network_sum_distribution`  the exact distribution of a sum over the
                                   places (an amount for each place that
                                   is 1), by the matching route.
  `pair_network_short_side_total`  the exact total of a narrow network,
                                   flat or not, with weights on every
                                   place (the sum along the short side).
  `pair_network_short_side_sum_distribution`
                                   the exact distribution of a sum over the
                                   places, by the sum along the short side.
  `pair_network_short_side_place_chances`
                                   the exact chance that each place is 1,
                                   for every place at once.
  `pair_network_short_side_total_ratio`
                                   the exact ratio of the totals under two
                                   sets of place weights: a detection score.

For the matching route the network is given as a *rotation system*, as
elsewhere in the library: a dict from each place to the list of its
neighbours in anticlockwise order. The drawing matters: the same network
drawn differently may or may not be flat, and may put different places on
a common face. The sum along the short side needs no drawing; it takes a
rotation system or a plain list of pairs.

## The construction

1. A pair weighing A when alike and D when not is written
   (A + D)/2 + s t (A - D)/2, with s, t = +1 or -1 for its two places.
   Multiplied out over all pairs and summed over all patterns, only those
   sets of pairs remain in which every place appears an even number of
   times. So

       total = 2^places * sum over such sets C of
               prod_{pair in C} (A - D)/2 * prod_{pair not in C} (A + D)/2.

2. Each place is replaced by a small cluster of points with one point (a
   terminal) for each pair the place belongs to: a single point, two
   points joined, a triangle, or a chain of triangles. The cluster is flat,
   its terminals lie round it in the order of the place's pairs, and for
   every even-sized set of its terminals it has exactly one way of pairing
   off that set together with its inner points.

3. Each pair becomes a line between the two facing terminals, of weight
   A + D. The cluster lines at one terminal of the pair are multiplied by
   A - D.

4. The perfect matchings of this network correspond one for one with the
   sets C of step 1 (C is the set of pairs whose line is not used), so

       total = 2^(places - pairs) * (weighted count of perfect matchings).

5. The weighted count is the size of the Pfaffian of the Kasteleyn matrix
   of the network, which `exact_planar_pfaffian` gives as an exact whole
   number. Weights that are fractions are scaled to whole numbers pair by
   pair first, and the scale is divided out at the end.

## Weights on single places

A place's own weights break the symmetry that step 1 relies on. They are
restored by one further place, put *outside* the network and joined to
each weighted place by a pair that weighs the place's weight-when-1 when
the two are alike and its weight-when-0 when they differ. With the outside
place at 1 this is the wanted total; with it at 0 it is the same total,
because turning every place over changes no pair. So the wanted total is
half the total of the enlarged network.

The enlarged network is flat only if the outside place can be joined to
every weighted place without crossing a pair. That holds exactly when all
the weighted places lie on one face of the drawing. For a map, that is its
outer edge. Any face will do: every face of a drawing on the sphere can be
taken as the outer one.

## The sum along the short side

The places are put in an order. Before a place is taken, a table holds one
entry for each pattern of values of the places *carried*: those already
taken that still have a neighbour to come. The entry is the sum of the
weights of every way of filling the places taken and let go. Taking a
place doubles the table (its two values), multiplies each entry by the
place's own weight and by the weight of each pair that joins it to a
carried place, and then adds together the entries that differ only in a
place whose last neighbour has now been taken. When every place has been
taken the table has one entry, the total.

The most places carried at once is the *width* of the order. The table
has 2^width entries at its largest. For a grid the width is one more than
its short side when the places are taken along the short side; hence the
name. For the distribution of a sum the table has a further index, the
sum so far.

For the chance of each place the table is carried once forward and once
back along the same order. The forward table holds the weight of what has
been taken, the backward one the weight of what is to come, each for every
pattern of the places carried. Multiplied together entry by entry they give
the weight of all patterns, from which the share with a carried place at 1
is read.

Weights are scaled to whole numbers pair by pair and place by place, the
table is kept in whole numbers of any size, and the scale is divided out
at the end, so the result is exact.

## What this module does not do

- **Weights on places that do not share a face, by the matching route.**
  Such a network can be evaluated on a surface with handles, at 4^handles
  evaluations, with `kasteleyn_orient_genus_g` and `holant_genus_g`. This
  module does not build that network. `pair_network_route` says how many
  handles it would take; `pair_network_total` refuses. Where the network
  is narrow, `pair_network_short_side_total` takes it.
- **Drawings that are not flat, by the matching route.** The same.
- **Negative weights, by the matching route.** Every weight must be zero
  or more: with weights of mixed sign the total itself may be negative and
  the size of a Pfaffian no longer settles it. The sum along the short
  side takes weights of either sign.
- **Wide networks with weights on many places inside them.** The matching
  route refuses the weights and the sum along the short side refuses the
  width. No exact method here reaches that case.
- **Choose between the two routes for you.** `pair_network_route` reports
  the cost of each; the caller makes the call.
- **Places of more than two values, and weights on three or more places
  together.**
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd
from typing import Any, Dict, Hashable, Iterable, List, Mapping, Optional, Sequence, Tuple

from .genus import _validate_rotation_system, genus_from_rotation_system

__all__ = [
    "PairNetworkRoute",
    "pair_network_route",
    "pair_network_total",
    "pair_network_sum_distribution",
    "pair_network_short_side_total",
    "pair_network_short_side_sum_distribution",
    "pair_network_short_side_place_chances",
    "pair_network_short_side_total_ratio",
    "SHORT_SIDE_MAX_WIDTH",
]


# ---------------------------------------------------------------------------
# Exact numbers
# ---------------------------------------------------------------------------

def _exact(value, what: str) -> Fraction:
    """`value` as an exact fraction, by the library's one rule for weights
    (`exact_number` in `holant_tools._exact`). A symbol is not a weight
    here and is refused."""
    from ._exact import exact_number
    return exact_number(value, what, symbols=False)


def _weight_pair(value, what: str, signed: bool = False) -> Tuple[Fraction, Fraction]:
    """Two weights as exact fractions. Each must be zero or more unless
    `signed` is True."""
    try:
        first, second = value
    except (TypeError, ValueError):
        raise ValueError(f"{what}: expected two weights, got {value!r}")
    a = _exact(first, what)
    b = _exact(second, what)
    if not signed and (a < 0 or b < 0):
        raise ValueError(
            f"{what}: weights must be zero or more, got {value!r}. Weights "
            f"of mixed sign are not taken."
        )
    return a, b


# ---------------------------------------------------------------------------
# The network: components, faces
# ---------------------------------------------------------------------------

def _components(rotation: Mapping[Hashable, Sequence[Hashable]]) -> List[List[Hashable]]:
    """The connected pieces of the network, each a list of places in the
    order of `rotation`, the pieces in the order of their first place."""
    number: Dict[Hashable, int] = {}
    count = 0
    for start in rotation:
        if start in number:
            continue
        number[start] = count
        stack = [start]
        while stack:
            u = stack.pop()
            for v in rotation[u]:
                if v not in number:
                    number[v] = count
                    stack.append(v)
        count += 1
    out: List[List[Hashable]] = [[] for _ in range(count)]
    for p in rotation:                       # one pass, in the given order
        out[number[p]].append(p)
    return out


def _face_corners(sub: Dict[Hashable, List[Hashable]]) -> Tuple[int, List[List[Tuple[Hashable, Hashable]]]]:
    """The genus of a connected piece and its faces.

    Each face is a list of corners (u, v): the face is entered at place v
    along the pair from u, and lies at v between u and the neighbour that
    follows u in v's rotation.
    """
    result = genus_from_rotation_system(sub)
    faces = [list(face) for face in result.face_cycles if face]
    return result.genus, faces


def _greedy_face_cover(
    faces: List[List[Tuple[Hashable, Hashable]]],
    wanted: List[Hashable],
) -> List[int]:
    """Indices of faces that together hold every place in `wanted`: first
    the face that holds most, then the face that holds most of what is
    left, and so on. Ties go to the earlier face."""
    on_face = [set(v for _, v in face) for face in faces]
    left = set(wanted)
    chosen: List[int] = []
    while left:
        best, best_n = None, 0
        for i, places in enumerate(on_face):
            n = len(places & left)
            if n > best_n:
                best, best_n = i, n
        if best is None:
            break                       # a place on no face: it has no pairs
        chosen.append(best)
        left -= on_face[best]
    return chosen


# ---------------------------------------------------------------------------
# The matching network of one connected piece
# ---------------------------------------------------------------------------

class _MatchingNetwork:
    """The points, lines and drawing of the matching network of one piece.

    Points are numbered from 0. `lines` holds (i, j, pair, kind): `kind` is
    "pair" for the line of a pair, "cluster" for a line inside a place's
    cluster, and `pair` names what its weight is made of (see `weigh`).
    """

    def __init__(self, places: List[Hashable], sub: Dict[Hashable, List[Hashable]]):
        self.places = places
        self.rotation: Dict[int, List[int]] = {}
        self.lines: List[Tuple[int, int, tuple]] = []
        self.pairs: List[Tuple[Hashable, Hashable]] = []
        self._count = 0

        terminal: Dict[Tuple[Hashable, Hashable], int] = {}
        for u in places:
            for v in sub[u]:
                terminal[(u, v)] = self._new()
        # One line for each pair, between its two facing terminals. The
        # pair's factor (A - D) sits at the terminal of its first place.
        factor_of: Dict[int, Tuple[Hashable, Hashable]] = {}
        seen: set = set()
        for u in places:
            for v in sub[u]:
                if (v, u) in seen:
                    continue
                seen.add((u, v))
                self.pairs.append((u, v))
                self.lines.append((terminal[(u, v)], terminal[(v, u)], ("line", (u, v))))
                factor_of[terminal[(u, v)]] = (u, v)
        self._factor_of = factor_of

        for u in places:
            ring = [terminal[(u, v)] for v in sub[u]]
            outward = [terminal[(v, u)] for v in sub[u]]
            self._cluster(ring, outward)

    def _new(self) -> int:
        i = self._count
        self._count += 1
        self.rotation[i] = []
        return i

    def _join(self, i: int, j: int) -> None:
        """A cluster line. Its weight is the product of the factors at its
        ends that are terminals carrying a factor."""
        factors = tuple(self._factor_of[t] for t in (i, j) if t in self._factor_of)
        self.lines.append((i, j, ("cluster", factors)))

    def _cluster(self, o: List[int], ext: List[int]) -> None:
        """Join the terminals `o` of one place, given anticlockwise, each
        with its line `ext` leading outward.

        Picture the terminals on a horizontal line, o[0] at the right and
        o[-1] at the left, their outward lines going up and the cluster
        below. Going anticlockwise round the place is then going from
        right to left. The rotations below are read off that picture.
        """
        d = len(o)
        rot = self.rotation
        if d == 0:
            return
        if d == 1:
            rot[o[0]] = [ext[0]]
            return
        if d == 2:
            rot[o[0]] = [ext[0], o[1]]
            rot[o[1]] = [o[0], ext[1]]
            self._join(o[0], o[1])
            return
        if d == 3:
            rot[o[0]] = [ext[0], o[1], o[2]]
            rot[o[1]] = [o[0], ext[1], o[2]]
            rot[o[2]] = [o[1], ext[2], o[0]]
            self._join(o[0], o[1])
            self._join(o[1], o[2])
            self._join(o[0], o[2])
            return
        # A chain of triangles. The first holds o[0] and o[1], the last
        # o[d-2] and o[d-1], and each of the others one terminal. Links
        # of weight 1 join each triangle to the next.
        x = self._new()                                  # below o[0], o[1]
        rot[o[0]] = [ext[0], o[1], x]
        rot[o[1]] = [o[0], ext[1], x]
        self._join(o[0], o[1])
        self._join(o[0], x)
        self._join(o[1], x)
        previous = x
        pending_rotation = [o[0], o[1]]                  # of x, before its link
        for k in range(2, d - 2):
            enter = self._new()
            leave = self._new()
            rot[previous] = pending_rotation + [enter]
            self._join(previous, enter)
            rot[o[k]] = [ext[k], leave, enter]
            rot[enter] = [previous, o[k], leave]
            self._join(enter, o[k])
            self._join(o[k], leave)
            self._join(enter, leave)
            previous = leave
            pending_rotation = [enter, o[k]]
        last = self._new()                               # below o[d-2], o[d-1]
        rot[previous] = pending_rotation + [last]
        self._join(previous, last)
        rot[last] = [previous, o[d - 2], o[d - 1]]
        rot[o[d - 2]] = [ext[d - 2], o[d - 1], last]
        rot[o[d - 1]] = [o[d - 2], ext[d - 1], last]
        self._join(last, o[d - 2])
        self._join(last, o[d - 1])
        self._join(o[d - 2], o[d - 1])

    @property
    def points(self) -> int:
        return self._count

    def orient(self) -> None:
        """Give every line a direction (a Kasteleyn orientation), once.
        The directions do not depend on the weights."""
        from .kasteleyn import base_kasteleyn_orientation_genus_g

        found = genus_from_rotation_system(self.rotation)
        if found.genus != 0:
            raise RuntimeError(
                f"pair network: the matching network built from a flat "
                f"network is not flat (genus {found.genus}). This is a "
                f"fault in the construction."
            )
        vertices = list(range(self._count))
        edges = [(i, j) for i, j, _ in self.lines]
        base = base_kasteleyn_orientation_genus_g(vertices, edges, self.rotation)
        if base.root_face_parity != 1:
            raise RuntimeError(
                "pair network: the orientation left a face even. This is a "
                "fault in the construction."
            )
        self.sign = [int(base.matrix[i, j]) for i, j, _ in self.lines]

    def weighted_count(self, line_weight: Dict[Tuple[Hashable, Hashable], int],
                       factor: Dict[Tuple[Hashable, Hashable], int]) -> int:
        """The weighted count of perfect matchings, a whole number: the
        size of the Pfaffian of the Kasteleyn matrix with these weights."""
        from .kasteleyn import _pfaffian_of_rows

        n = self._count
        rows = [[0] * n for _ in range(n)]
        for (i, j, (kind, what)), sign in zip(self.lines, self.sign):
            if kind == "line":
                w = line_weight[what]
            else:
                w = 1
                for pair in what:
                    w *= factor[pair]
            rows[i][j] = sign * w
            rows[j][i] = -sign * w
        return abs(_pfaffian_of_rows(rows))


class _Outside:
    """The place put outside a piece to carry the weights of single places.
    One instance for each piece; it equals nothing but itself."""

    __slots__ = ("piece",)

    def __init__(self, piece: int):
        self.piece = piece

    def __repr__(self) -> str:
        return f"<outside place of piece {self.piece}>"


class _Piece:
    """One connected piece of a pair network, made ready for evaluation.

    `special` lists the places of the piece that carry a weight of their
    own or a marker. They must lie on one face. The outside place is joined
    to each of them once, here, and the matching network is built and
    oriented once. `total` can then be called for any weights.
    """

    def __init__(self, index: int, places: List[Hashable],
                 rotation: Mapping[Hashable, Sequence[Hashable]],
                 special: List[Hashable]):
        self.places = places
        self.special = special
        self.outside: Optional[_Outside] = None
        sub: Dict[Hashable, List[Hashable]] = {p: list(rotation[p]) for p in places}
        self.own_pairs = sum(len(nb) for nb in sub.values()) // 2
        self.isolated = (len(places) == 1 and not sub[places[0]])
        if self.isolated:
            self.network = None
            return

        genus, faces = _face_corners(sub)
        if genus != 0:
            raise ValueError(
                f"pair network: the drawing is not flat. The piece that "
                f"holds place {places[0]!r} needs {genus} handle(s). "
                f"`pair_network_total` takes flat drawings only; see "
                f"`pair_network_route`."
            )
        if special:
            wanted = set(special)
            face = None
            for candidate in faces:
                if wanted <= set(v for _, v in candidate):
                    face = candidate
                    break
            if face is None:
                cover = _greedy_face_cover(faces, special)
                on_first = set(v for _, v in faces[cover[0]])
                off = [p for p in special if p not in on_first]
                raise ValueError(
                    f"pair network: the places with a weight or an amount "
                    f"of their own do not all lie on one face of the "
                    f"drawing. {len(off)} of {len(special)} lie off the "
                    f"face that holds most of them (the first is "
                    f"{off[0]!r}). Weights on places off the outer face are "
                    f"not taken by this call; `pair_network_route` gives "
                    f"the cost of the route over a surface with handles."
                )
            # Join the outside place to each special place, at the first
            # corner of the face where the place appears.
            outside = _Outside(index)
            self.outside = outside
            order: List[Hashable] = []
            used: set = set()
            for u, v in face:
                if v in wanted and v not in used:
                    used.add(v)
                    order.append(v)
                    slot = sub[v].index(u) + 1       # between u and its successor
                    sub[v].insert(slot, outside)
            # The face is walked with its inside on the right, which is
            # clockwise as seen from a point inside it. The outside place
            # sits inside the face, so its anticlockwise order is the
            # reverse of the walk.
            sub[outside] = list(reversed(order))
            places = places + [outside]

        self.all_places = places
        self.network = _MatchingNetwork(places, sub)
        self.network.orient()

    def total(self, pair_weight, place_weight) -> Fraction:
        """The exact total of the piece. `pair_weight(u, v)` and
        `place_weight(p)` each return two exact fractions."""
        if self.isolated:
            one, zero = place_weight(self.places[0])
            return one + zero

        net = self.network
        line_weight: Dict[Tuple[Hashable, Hashable], int] = {}
        factor: Dict[Tuple[Hashable, Hashable], int] = {}
        scale = 1
        for u, v in net.pairs:
            if u is self.outside:
                alike, different = place_weight(v)
            elif v is self.outside:
                alike, different = place_weight(u)
            else:
                alike, different = pair_weight(u, v)
            common = alike.denominator * different.denominator // gcd(
                alike.denominator, different.denominator)
            a = int(alike * common)
            d = int(different * common)
            scale *= common
            line_weight[(u, v)] = a + d
            factor[(u, v)] = a - d
        count = net.weighted_count(line_weight, factor)

        n_places = len(self.all_places)
        n_pairs = len(net.pairs)
        total = Fraction(count, scale) * Fraction(2) ** (n_places - n_pairs)
        if self.outside is not None:
            total /= 2
        return total


# ---------------------------------------------------------------------------
# Reading the caller's network
# ---------------------------------------------------------------------------

def _read_rotation(rotation) -> Dict[Hashable, List[Hashable]]:
    if not isinstance(rotation, dict):
        raise TypeError(
            f"rotation must be a dict from each place to the list of its "
            f"neighbours in anticlockwise order, got {type(rotation).__name__}"
        )
    _validate_rotation_system(rotation)
    return {p: list(nb) for p, nb in rotation.items()}


def _read_pair_weights(rotation, pair_weights, signed: bool = False):
    """A function (u, v) -> (alike, different) for the pairs of `rotation`.

    `pair_weights` is one pair of weights for every pair of the network,
    or a mapping that names every pair, written (u, v) or (v, u). Weights
    below zero are refused unless `signed` is True.
    """
    pairs = set()
    for u, nb in rotation.items():
        for v in nb:
            pairs.add(frozenset((u, v)))
    if isinstance(pair_weights, Mapping):
        table: Dict[frozenset, Tuple[Fraction, Fraction]] = {}
        for key, value in pair_weights.items():
            try:
                u, v = key
                edge = frozenset((u, v))
            except (TypeError, ValueError):
                raise ValueError(f"pair_weights: {key!r} is not a pair of places")
            if edge not in pairs:
                raise ValueError(
                    f"pair_weights: {key!r} is not a pair of the network"
                )
            w = _weight_pair(value, f"pair_weights[{key!r}]", signed)
            if edge in table and table[edge] != w:
                raise ValueError(
                    f"pair_weights: the pair {key!r} is given twice with "
                    f"different weights"
                )
            table[edge] = w
        missing = [e for e in pairs if e not in table]
        if missing:
            example = tuple(missing[0])
            raise ValueError(
                f"pair_weights: {len(missing)} pair(s) of the network have "
                f"no weights, for example {example!r}"
            )
        return lambda u, v: table[frozenset((u, v))]
    same = _weight_pair(pair_weights, "pair_weights", signed)
    return lambda u, v: same


def _read_place_weights(rotation, place_weights, signed: bool = False,
                        what: str = "place_weights"
                        ) -> Dict[Hashable, Tuple[Fraction, Fraction]]:
    out: Dict[Hashable, Tuple[Fraction, Fraction]] = {}
    if place_weights is None:
        return out
    if not isinstance(place_weights, Mapping):
        raise ValueError(
            f"{what} must be a mapping from a place to its two "
            "weights (when 1, when 0)"
        )
    for place, value in place_weights.items():
        if place not in rotation:
            raise ValueError(f"{what}: {place!r} is not a place of the network")
        w = _weight_pair(value, f"{what}[{place!r}]", signed)
        if w != (Fraction(1), Fraction(1)):
            out[place] = w
    return out


def _read_amounts(rotation, amounts) -> Dict[Hashable, int]:
    out: Dict[Hashable, int] = {}
    if not isinstance(amounts, Mapping):
        raise ValueError("amounts must be a mapping from a place to a whole number")
    for place, value in amounts.items():
        if place not in rotation:
            raise ValueError(f"amounts: {place!r} is not a place of the network")
        exact = _exact(value, f"amounts[{place!r}]")
        if exact.denominator != 1 or exact < 0:
            raise ValueError(
                f"amounts[{place!r}]: {value!r} is not a whole number of "
                f"zero or more. Scale the amounts to whole units first."
            )
        if exact:
            out[place] = int(exact)
    return out


# ---------------------------------------------------------------------------
# The total
# ---------------------------------------------------------------------------

def pair_network_total(rotation, pair_weights, place_weights=None) -> Fraction:
    """The exact total of a flat network of two-valued places joined in
    pairs.

    Each place takes the value 0 or 1. A pattern gives every place a value.
    Its weight is the product, over the pairs, of the pair's weight for
    "alike" or for "different", times the product, over the places with
    weights of their own, of the place's weight for 1 or for 0. The total
    is the sum of the weights of all 2^n patterns. It is returned as an
    exact fraction, from one Pfaffian for each connected piece of the
    network; the patterns are never listed.

    Args:
        rotation: the drawing of the network. A dict from each place to
            the list of its neighbours in anticlockwise order, as taken by
            `genus_from_rotation_system`. A place with no pairs maps to an
            empty list. The network may be in several pieces. No place is
            paired with itself, and no two places are paired twice.
        pair_weights: the weights of the pairs. Either one pair of weights
            `(alike, different)` used for every pair, or a mapping that
            gives `(alike, different)` for every pair of the network, the
            pair written `(u, v)` or `(v, u)`.
        place_weights: optional mapping from a place to its own two
            weights `(when 1, when 0)`. A place it does not name has
            `(1, 1)`. Within each piece of the network, the places named
            must all lie on one face of the drawing.

    Weights follow the library's one rule for weights (`exact_number` in
    `holant_tools._exact`; the guide, section 3.7): whole numbers and
    fractions exactly; a float of any kind as the exact value it stores
    (0.1 is 3602879701896397/36028797018963968, not 1/10), with an
    `InexactInputWarning` if that is not whole; a `Decimal` as its own
    value; nan, infinities, strings, booleans and `None` refused with
    ValueError. Each weight must be zero or more.

    A place given the weights `(1, 1)` is a place with no weight of its
    own: it is left out of the test that the weighted places lie on one
    face.

    Returns:
        `fractions.Fraction`, exact. For the empty network, 1.

    Examples:
        Two places joined by one pair that weighs 2 when they are alike
        and 1 when they differ: the patterns 00 and 11 weigh 2 each, and
        01 and 10 weigh 1 each.

        >>> pair_network_total({"a": ["b"], "b": ["a"]}, (2, 1))
        Fraction(6, 1)

        The same with place "a" weighing 3 when it is 1:

        >>> pair_network_total({"a": ["b"], "b": ["a"]}, (2, 1),
        ...                    place_weights={"a": (3, 1)})
        Fraction(12, 1)

    What it does not do:
        - Weights on places that do not lie on one face. For a map, that
          is places inside it together with places on its edge. The call
          raises ValueError and names how many lie off the face.
          `pair_network_route` gives the cost of the route over a surface
          with handles, which this call does not take.
        - Drawings that are not flat. ValueError.
        - Negative weights. ValueError.
        - Choose a cheaper method. On a narrow network a sum along the
          short side is cheaper; `pair_network_route` says when, and
          `pair_network_short_side_total` gives it. That call also takes
          the first three cases above where the network is narrow.

    Cost. One exact Pfaffian for each piece, of a matrix with about two
    rows for each pair and two more for each pair beyond three at a place.
    The Pfaffian is cubic in that size.

    Raises:
        ValueError as above, and for a rotation system that is not
            symmetric, a pair with no weights, or a weight or place that
            is not of the network.
        TypeError if `rotation` is not a dict.
    """
    rotation = _read_rotation(rotation)
    pair_weight = _read_pair_weights(rotation, pair_weights)
    own = _read_place_weights(rotation, place_weights)
    unit = (Fraction(1), Fraction(1))

    total = Fraction(1)
    for index, places in enumerate(_components(rotation)):
        special = [p for p in places if p in own]
        piece = _Piece(index, places, rotation, special)
        total *= piece.total(pair_weight, lambda p: own.get(p, unit))
    return total


# ---------------------------------------------------------------------------
# The distribution of a sum
# ---------------------------------------------------------------------------

def _interpolate(values: List[Fraction]) -> List[Fraction]:
    """The coefficients c[0..m] of the polynomial of degree at most m with
    P(k) = values[k] for k = 0..m, in exact fractions.

    Newton's forward differences give P(x) = sum_k D_k * C(x, k), with D_k
    the k-th difference at 0 and C(x, k) = x (x-1) ... (x-k+1) / k!. The
    binomials are multiplied out one factor at a time.
    """
    m = len(values) - 1
    differences = []
    row = list(values)
    for _ in range(m + 1):
        differences.append(row[0])
        row = [row[i + 1] - row[i] for i in range(len(row) - 1)]

    coefficients = [Fraction(0)] * (m + 1)
    falling = [Fraction(1)]                 # x (x-1) ... (x-k+1), lowest power first
    factorial = 1
    for k in range(m + 1):
        if k > 0:
            # multiply `falling` by (x - (k - 1))
            shifted = [Fraction(0)] + falling
            for i, c in enumerate(falling):
                shifted[i] -= (k - 1) * c
            falling = shifted
            factorial *= k
        if differences[k]:
            scale = differences[k] / factorial
            for i, c in enumerate(falling):
                coefficients[i] += scale * c
    return coefficients


def pair_network_sum_distribution(rotation, pair_weights, amounts,
                                  place_weights=None) -> Dict[int, Fraction]:
    """The exact distribution of a sum over the places of a flat network
    of two-valued places joined in pairs.

    Each place has an amount, a whole number of zero or more. The sum of a
    pattern is the total of the amounts of the places that are 1. The
    result gives, for each value s of the sum, the total weight of the
    patterns whose sum is s. Divided by the grand total it is the
    probability that the sum is s.

    How. Give each place with an amount a marker: multiply its weight for
    1 by t^amount. The total of the network is then a polynomial in t
    whose coefficient of t^s is the weight wanted. The polynomial is
    evaluated by `pair_network_total`'s method at the whole numbers
    t = 0, 1, ..., m, where m is its degree, and its coefficients are
    rebuilt from those values by exact interpolation in fractions. No
    evaluation carries more than one value of the marker, so entries stay
    small: the largest marker is m^(largest amount).

    Args:
        rotation, pair_weights, place_weights: as in `pair_network_total`.
        amounts: mapping from a place to its amount. A place it does not
            name has amount 0.

    Within each piece of the network, the places with an amount and the
    places with weights of their own must all lie on one face of the
    drawing.

    Returns:
        A dict from each value s of the sum that has a weight above zero
        to that weight, a `fractions.Fraction`. The weights add up to
        `pair_network_total(rotation, pair_weights, place_weights)`.

    Example:
        Two places joined by a pair weighing 2 when alike and 1 when not,
        each with amount 1. Sum 0 comes from 00 (weight 2), sum 1 from 01
        and 10 (weight 1 each), sum 2 from 11 (weight 2).

        >>> pair_network_sum_distribution(
        ...     {"a": ["b"], "b": ["a"]}, (2, 1), {"a": 1, "b": 1})
        {0: Fraction(2, 1), 1: Fraction(2, 1), 2: Fraction(2, 1)}

    What it does not do:
        - Amounts on places that do not lie on one face with the other
          marked and weighted places of their piece. ValueError, as in
          `pair_network_total`.
        - Amounts that are not whole numbers, or are negative. Scale to
          whole units first.
        - Everything `pair_network_total` does not do.
          `pair_network_short_side_sum_distribution` takes amounts and
          weights on every place where the network is narrow.

    Cost. For each piece, (S / g) + 1 evaluations of the piece's Pfaffian,
    where S is the sum of the piece's amounts and g their greatest common
    divisor. The network is built and oriented once for all of them. With
    amounts in large units S is large and so is the cost; take the coarsest
    unit that serves.
    """
    rotation = _read_rotation(rotation)
    pair_weight = _read_pair_weights(rotation, pair_weights)
    own = _read_place_weights(rotation, place_weights)
    amount = _read_amounts(rotation, amounts)
    unit = (Fraction(1), Fraction(1))

    distribution: Dict[int, Fraction] = {0: Fraction(1)}
    for index, places in enumerate(_components(rotation)):
        special = [p for p in places if p in own or p in amount]
        piece = _Piece(index, places, rotation, special)
        marked = {p: amount[p] for p in places if p in amount}
        if not marked:
            part = {0: piece.total(pair_weight, lambda p: own.get(p, unit))}
        else:
            step = 0
            for a in marked.values():
                step = gcd(step, a)
            degree = sum(marked.values()) // step
            values: List[Fraction] = []
            for t in range(degree + 1):
                def weights_at(p, t=t):
                    one, zero = own.get(p, unit)
                    if p in marked:
                        one = one * t ** (marked[p] // step)
                    return one, zero
                values.append(piece.total(pair_weight, weights_at))
            coefficients = _interpolate(values)
            part = {}
            for k, c in enumerate(coefficients):
                if c < 0:
                    raise RuntimeError(
                        "pair network: a weight of the distribution came "
                        "out negative. This is a fault in the routine."
                    )
                if c:
                    part[k * step] = c
        combined: Dict[int, Fraction] = {}
        for s1, w1 in distribution.items():
            for s2, w2 in part.items():
                combined[s1 + s2] = combined.get(s1 + s2, Fraction(0)) + w1 * w2
        distribution = combined
    return {s: w for s, w in sorted(distribution.items()) if w}


# ---------------------------------------------------------------------------
# The sum along the short side
# ---------------------------------------------------------------------------

#: The most places the short-side calls carry at once unless the caller
#: raises `max_width`. A measured figure: see `pair_network_short_side_total`.
SHORT_SIDE_MAX_WIDTH = 20


def _read_network(network) -> Dict[Hashable, List[Hashable]]:
    """Each place and its neighbours, from a rotation system or from a
    list of pairs. No drawing is read from either."""
    if isinstance(network, Mapping):
        return _read_rotation(network)
    if isinstance(network, (str, bytes)):
        raise TypeError(
            "network must be a dict from each place to the list of its "
            "neighbours, or a list of pairs of places, got a string"
        )
    try:
        items = list(network)
    except TypeError:
        raise TypeError(
            f"network must be a dict from each place to the list of its "
            f"neighbours, or a list of pairs of places, got "
            f"{type(network).__name__}"
        )
    adjacency: Dict[Hashable, List[Hashable]] = {}
    seen: set = set()
    for item in items:
        if isinstance(item, (str, bytes)):
            raise ValueError(f"network: {item!r} is not a pair of places")
        try:
            u, v = item
        except (TypeError, ValueError):
            raise ValueError(f"network: {item!r} is not a pair of places")
        if u == v:
            raise ValueError(f"network: the place {u!r} is paired with itself")
        key = frozenset((u, v))
        if key in seen:
            raise ValueError(f"network: the pair {item!r} is given twice")
        seen.add(key)
        adjacency.setdefault(u, []).append(v)
        adjacency.setdefault(v, []).append(u)
    return adjacency


def _read_order(adjacency: Dict[Hashable, List[Hashable]], order) -> List[Hashable]:
    """The caller's order, checked: every place of the network once."""
    if isinstance(order, (str, bytes)):
        raise ValueError("order must be a list of every place of the network")
    try:
        order = list(order)
    except TypeError:
        raise ValueError("order must be a list of every place of the network")
    seen: set = set()
    for p in order:
        try:
            known = p in adjacency
        except TypeError:
            known = False
        if not known:
            raise ValueError(f"order: {p!r} is not a place of the network")
        if p in seen:
            raise ValueError(f"order: the place {p!r} is given twice")
        seen.add(p)
    if len(order) != len(adjacency):
        missing = [p for p in adjacency if p not in seen]
        raise ValueError(
            f"order: {len(missing)} place(s) of the network are left out, "
            f"for example {missing[0]!r}"
        )
    return order


def _short_side_order(adjacency: Dict[Hashable, List[Hashable]], order,
                      max_width, sums: int = 1) -> List[Hashable]:
    """The order to follow, the caller's or the library's, after the test
    of its width against `max_width`. `sums` is how many values of the
    sum the table carries beside the places (1 for a total)."""
    import numbers

    if (isinstance(max_width, bool) or not isinstance(max_width, numbers.Integral)
            or max_width < 1):
        raise ValueError(f"max_width must be a whole number of 1 or more, got {max_width!r}")
    max_width = int(max_width)
    if order is None:
        width, states, order = _short_side_plan(adjacency, _components(adjacency))
        whose = "the best order the library found"
    else:
        order = _read_order(adjacency, order)
        width, states = _frontier_cost(adjacency, order)
        whose = "the order given"
    if width > max_width:
        terms = states * sums
        extra = "" if sums == 1 else f" for each of up to {sums} values of the sum"
        raise ValueError(
            f"pair network: the sum along the short side would carry {width} "
            f"places at once in {whose}, and max_width is {max_width}. The "
            f"table would have 2^{width} = {2 ** width} entries at its "
            f"largest{extra}, and the sum would visit {terms} entries in all. "
            f"Pass max_width={width} to run it, or an order that carries "
            f"fewer places."
        )
    return order


def _whole(weights: Tuple[Fraction, Fraction]) -> Tuple[int, int, int]:
    """Two fractions as two whole numbers over one denominator."""
    first, second = weights
    common = first.denominator * second.denominator // gcd(
        first.denominator, second.denominator)
    return int(first * common), int(second * common), common


def _short_side_sum(adjacency: Dict[Hashable, List[Hashable]], order: List[Hashable],
                    pair_weight, own: Dict[Hashable, Tuple[Fraction, Fraction]],
                    amount: Dict[Hashable, int],
                    keep: Optional[Dict[int, Any]] = None) -> Dict[int, Fraction]:
    """{sum: weight} by taking the places in `order`.

    `table` has one row for each value of the sum so far (in units of the
    greatest common divisor of the amounts) and one column for each
    pattern of values of the places carried, the first place carried
    being the most significant binary place of the column's number. Its
    entries are Python whole numbers of any size, held in a numpy array
    of objects so that the loops over the table run inside numpy. With no
    amounts there is one row, and its one entry at the end is the total.

    Taking a place p. The carried places paired with p are brought to the
    front of the column number, so that each pattern of their values is
    one unbroken block of columns. Each block is multiplied by one whole
    number for each value of p (the weight of p times the weights of its
    pairs with those places) and written to the new table. Blocks that
    differ only in a place whose last neighbour is p are added together
    as they are written, so that place is let go in the same pass.

    `keep`, if given, has steps of the order as its keys. For each of them
    it is filled with the places carried before that step and the table as
    it then stood. A table is never changed once it is complete.
    """
    import numpy as np

    unit = (Fraction(1), Fraction(1))
    position = {p: i for i, p in enumerate(order)}
    last = {p: max([position[p]] + [position[q] for q in adjacency[p]]) for p in order}
    step = 0
    for a in amount.values():
        step = gcd(step, a)

    scale = 1
    table = np.empty((1, 1), dtype=object)
    table[0, 0] = 1
    carried: List[Hashable] = []
    for i, p in enumerate(order):
        if keep is not None and i in keep:
            keep[i] = (carried, table)
        one, zero, common = _whole(own.get(p, unit))
        scale *= common
        own_weight = (zero, one)

        # The carried places paired with p, brought to the front.
        c = len(carried)
        slot = {q: a for a, q in enumerate(carried)}
        front = [slot[q] for q in adjacency[p] if position[q] < i]
        k = len(front)
        rows = table.shape[0]
        if front != list(range(k)):
            taken = set(front)
            axes = front + [a for a in range(c) if a not in taken]
            table = np.ascontiguousarray(
                table.reshape((rows,) + (2,) * c).transpose([0] + [a + 1 for a in axes]))
            carried = [carried[a] for a in axes]
        blocks = table.reshape(rows, 1 << k, 1 << (c - k))
        paired = carried[:k]
        weights = []
        for q in paired:
            alike, different, common = _whole(pair_weight(p, q))
            scale *= common
            weights.append((alike, different))

        # The new table: the paired places that stay, then p if it stays,
        # then the other carried places.
        stays = [j for j in range(k) if last[paired[j]] != i]
        p_stays = last[p] != i
        units = amount[p] // step if p in amount else 0
        new = np.zeros((rows + units, 1 << len(stays), 2 if p_stays else 1, 1 << (c - k)),
                       dtype=object)
        written: set = set()
        for e in range(1 << k):
            values = [(e >> (k - 1 - j)) & 1 for j in range(k)]
            kept = 0
            for j in stays:
                kept = 2 * kept + values[j]
            for x in (0, 1):
                factor = own_weight[x]
                for j in range(k):
                    factor *= weights[j][0] if values[j] == x else weights[j][1]
                if factor == 0:
                    continue
                term = blocks[:, e, :] if factor == 1 else blocks[:, e, :] * factor
                low = units if x else 0          # a place that is 1 adds its amount
                column = x if p_stays else 0
                if (kept, column) in written:
                    target = new[low:low + rows, kept, column, :]
                    np.add(target, term, out=target)
                else:
                    new[low:low + rows, kept, column, :] = term
                    written.add((kept, column))
        carried = [paired[j] for j in stays] + ([p] if p_stays else []) + carried[k:]
        table = new.reshape(rows + units, -1)

    return {k * step: Fraction(int(c), scale) for k, c in enumerate(table[:, 0])}


def pair_network_short_side_total(network, pair_weights, place_weights=None, *,
                                  order=None,
                                  max_width: int = SHORT_SIDE_MAX_WIDTH) -> Fraction:
    """The exact total of a network of two-valued places joined in pairs,
    by a sum along the short side.

    The total is the one `pair_network_total` returns: the sum, over all
    2^n patterns of values, of the product of the pair weights and place
    weights of the pattern. This call reaches it by another method, which
    puts no condition on the drawing and takes weights on every place.

    How. The places are taken one at a time. A table holds one entry for
    each pattern of values of the places carried: those already taken
    that still have a neighbour to come. Taking a place doubles the table,
    multiplies in the place's weight and the weights of its pairs with
    carried places, and adds together the entries that differ only in a
    place whose last neighbour has now been taken. The patterns are never
    listed. The most places carried at once is the width of the order, and
    the cost doubles with each place of width.

    Args:
        network: the places and their pairs. Either a dict from each place
            to the list of its neighbours (a rotation system as taken by
            `pair_network_total`, or the same dict with the neighbours in
            any order: no drawing is read), or a list of pairs `(u, v)`.
            In a list of pairs the places are those the pairs name; a
            place with no pairs can be given only in the dict form. No
            place is paired with itself, and no two places are paired
            twice.
        pair_weights: as in `pair_network_total`: one `(alike, different)`
            for every pair, or a mapping that gives one for each pair,
            written `(u, v)` or `(v, u)`.
        place_weights: optional mapping from a place to its own two
            weights `(when 1, when 0)`. Any place may be named, wherever
            it lies. A place not named has `(1, 1)`.
        order: optional list of every place, the order in which to take
            them. Left out, the library tries the order of the network as
            given and greedy orders from five starting places within each
            connected piece, and follows the one that visits the fewest
            table entries. That is the order `pair_network_route` reports
            as `short_side_order`, at the width it reports as
            `short_side_width`. It is not always the narrowest order that
            exists; a caller who knows the short side of the network can
            do better by giving the order along it.
        max_width: the most places the call will carry at once. If the
            order is wider the call refuses before any arithmetic.

    Weights follow the library's one rule for weights (`exact_number` in
    `holant_tools._exact`; the guide, section 3.7): whole numbers and
    fractions exactly; a float as the exact value it stores, with an
    `InexactInputWarning` if that is not whole; a `Decimal` as its own
    value; nan, infinities, strings, booleans and `None` refused with
    ValueError.

    Signed weights. Weights below zero are taken, here and in
    `pair_network_short_side_sum_distribution`: the method is sums and
    products alone, so a sign costs nothing. The total may then be zero
    or negative, and it is no longer a sum of probabilities. The matching
    route (`pair_network_total`) refuses such weights.

    Returns:
        `fractions.Fraction`, exact. For the empty network, 1.

    Examples:
        Four places joined in a ring, each pair weighing 2 when alike and
        1 when not, and every place weighing 3 when it is 1. The network
        is given as a list of pairs.

        >>> ring = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")]
        >>> pair_network_short_side_total(
        ...     ring, (2, 1), place_weights={p: (3, 1) for p in "abcd"})
        Fraction(1954, 1)

        Five places every two of which are joined cannot be drawn flat,
        and `pair_network_total` refuses any drawing of them. This call
        takes them.

        >>> every_two = [(i, j) for i in range(5) for j in range(i)]
        >>> pair_network_short_side_total(every_two, (2, 1))
        Fraction(3008, 1)

    What it does not do:
        - Wide networks. The table has 2^width entries at its largest,
          and a network that must carry many places at once is refused.
          For a grid the width is one more than its short side. A wide
          flat network with weights on one face only is for
          `pair_network_total`.
        - Find the narrowest order. See `order` above.
        - Places of more than two values, and weights on three or more
          places together.

    Cost and the limit. The call visits, for each place, twice as many
    table entries as there are patterns of the places then carried:
    `short_side_states` of `pair_network_route`. Each visit is a few
    multiplications and additions of whole numbers that grow with the
    size of the network. The default `max_width` of 20
    (`SHORT_SIDE_MAX_WIDTH`) is a measured figure, from one laptop running
    Python 3.13 with numpy 2.2: a square grid 19 places across (361
    places, width 20) with weights on every place took 48 seconds and
    340 MB, and one 20 across (width 21) took 148 seconds and 640 MB.
    Each further place of width doubles both. A grid 6 places by 200
    (width 7) took under a second. Raise `max_width` to go further on a
    shorter network or a larger machine.

    Raises:
        ValueError if the order carries more than `max_width` places at
            once; the message gives the width, the size of the table and
            the entries the sum would visit. ValueError also for a
            network that is not symmetric or names a pair twice, a pair
            with no weights, a weight or place that is not of the network,
            an `order` that is not every place once, and a `max_width`
            that is not a whole number of 1 or more.
        TypeError if `network` is neither a dict nor a list of pairs.
    """
    adjacency = _read_network(network)
    pair_weight = _read_pair_weights(adjacency, pair_weights, signed=True)
    own = _read_place_weights(adjacency, place_weights, signed=True)
    order = _short_side_order(adjacency, order, max_width)
    return _short_side_sum(adjacency, order, pair_weight, own, {})[0]


def pair_network_short_side_sum_distribution(network, pair_weights, amounts,
                                             place_weights=None, *, order=None,
                                             max_width: int = SHORT_SIDE_MAX_WIDTH
                                             ) -> Dict[int, Fraction]:
    """The exact distribution of a sum over the places of a network of
    two-valued places joined in pairs, by a sum along the short side.

    The result is the one `pair_network_sum_distribution` returns: for
    each value s of the sum of the amounts of the places that are 1, the
    total weight of the patterns whose sum is s. Divided by the grand
    total it is the probability that the sum is s. This call puts no
    condition on the drawing and takes amounts and weights on every place.

    How. As `pair_network_short_side_total`, with one more index on the
    table: the sum so far. A place with an amount moves the entries of
    its value 1 up that index by the amount. Nothing is interpolated.

    Args:
        network, pair_weights, place_weights, order, max_width: as in
            `pair_network_short_side_total`.
        amounts: mapping from a place to its amount, a whole number of
            zero or more. A place it does not name has amount 0.

    Returns:
        A dict from each value s of the sum whose weight is not zero to
        that weight, a `fractions.Fraction`, in increasing order of s.
        The weights add up to `pair_network_short_side_total(network,
        pair_weights, place_weights)`. With weights below zero (see that
        call) an entry may be negative.

    Example:
        Three places in a row, each pair weighing 2 when alike and 1 when
        not, the middle place weighing 3 when it is 1, and an amount of 1
        on every place: the weight of each number of places that are 1.

        >>> row = [("a", "b"), ("b", "c")]
        >>> pair_network_short_side_sum_distribution(
        ...     row, (2, 1), {"a": 1, "b": 1, "c": 1},
        ...     place_weights={"b": (3, 1)})
        {0: Fraction(4, 1), 1: Fraction(7, 1), 2: Fraction(13, 1), 3: Fraction(12, 1)}

    What it does not do:
        - Wide networks, as `pair_network_short_side_total`.
        - Amounts that are not whole numbers, or are negative. Scale to
          whole units first.

    Cost. That of `pair_network_short_side_total` multiplied by the
    number of values the sum so far can take, which grows to S / g + 1,
    where S is the sum of the amounts and g their greatest common
    divisor. Memory grows by the same factor. With amounts in small units
    S is large; take the coarsest unit that serves. `max_width` limits
    the places carried and takes no account of this factor; the refusal
    message states it.

    Raises:
        ValueError and TypeError as `pair_network_short_side_total`, and
        ValueError for an amount that is not a whole number of zero or
        more or names a place that is not of the network.
    """
    adjacency = _read_network(network)
    pair_weight = _read_pair_weights(adjacency, pair_weights, signed=True)
    own = _read_place_weights(adjacency, place_weights, signed=True)
    amount = _read_amounts(adjacency, amounts)
    step = 0
    for a in amount.values():
        step = gcd(step, a)
    sums = sum(amount.values()) // step + 1 if step else 1
    order = _short_side_order(adjacency, order, max_width, sums)
    found = _short_side_sum(adjacency, order, pair_weight, own, amount)
    return {s: w for s, w in sorted(found.items()) if w}


def _short_side_place_shares(adjacency: Dict[Hashable, List[Hashable]],
                             order: List[Hashable], pair_weight,
                             own: Dict[Hashable, Tuple[Fraction, Fraction]]
                             ) -> Optional[Dict[Hashable, Fraction]]:
    """{place: (weight of the patterns with the place at 1) / total}, or
    None if the total is zero.

    Forward. `_short_side_sum` runs once in `order`. Its table before place
    i is taken holds, for each pattern of the places then carried, the
    weight of everything already taken.

    Backward. The places are gone through again from the last to the first
    with a table of the opposite kind: for each pattern of the places
    carried before place i, the weight of everything from i on. Before the
    two values of place i are added together this table, `ahead`, still has
    an index for them.

    Meeting. The forward table times `ahead` gives the weight of all
    patterns for each pattern of the places carried and place i. Adding up
    the entries in which one of those places is 1 gives that place's
    weight, and adding up all entries gives the total.

    One meeting serves every place in its index, so the two tables are
    brought together only at chosen steps, and only the forward tables of
    those steps are kept. A place is in the index from the step that takes
    it to the step of its last neighbour. Going through the places by the
    end of that stretch, and choosing the end whenever no step chosen so
    far lies in it, gives the fewest steps that meet every place.

    Both tables are in whole numbers. Their scales are the same for the
    part and for the whole at each meeting, and cancel.
    """
    import numpy as np

    unit = (Fraction(1), Fraction(1))
    position = {p: i for i, p in enumerate(order)}
    last = {p: max([position[p]] + [position[q] for q in adjacency[p]]) for p in order}

    meets: Dict[int, List[Hashable]] = {}
    step = -1
    for p in sorted(order, key=lambda p: last[p]):
        if position[p] > step:
            step = last[p]
        meets.setdefault(step, []).append(p)

    keep: Dict[int, Any] = dict.fromkeys(meets)
    if _short_side_sum(adjacency, order, pair_weight, own, {}, keep=keep)[0] == 0:
        return None

    shares: Dict[Hashable, Fraction] = {}
    table = np.empty(1, dtype=object)
    table[0] = 1
    carried: List[Hashable] = []             # the places the table is indexed by
    for i in range(len(order) - 1, -1, -1):
        p = order[i]
        one, zero, _ = _whole(own.get(p, unit))
        own_weight = (zero, one)
        paired = [q for q in adjacency[p] if position[q] < i]
        k = len(paired)
        weights = [_whole(pair_weight(p, q))[:2] for q in paired]

        # The table's index brought to: the paired places that are still
        # carried after p, then p if it is, then the other places.
        stays = [j for j in range(k) if last[paired[j]] != i]
        p_stays = last[p] != i
        front = [paired[j] for j in stays] + ([p] if p_stays else [])
        ahead_of_rest = set(front)
        others = [q for q in carried if q not in ahead_of_rest]
        slot = {q: a for a, q in enumerate(carried)}
        blocks = np.ascontiguousarray(
            table.reshape((2,) * len(carried)).transpose([slot[q] for q in front + others])
        ).reshape(1 << len(stays), 2 if p_stays else 1, 1 << len(others))

        # `ahead` is indexed by the paired places, p, and the others.
        ahead = np.zeros((1 << k, 2, 1 << len(others)), dtype=object)
        for e in range(1 << k):
            values = [(e >> (k - 1 - j)) & 1 for j in range(k)]
            kept = 0
            for j in stays:
                kept = 2 * kept + values[j]
            for x in (0, 1):
                factor = own_weight[x]
                for j in range(k):
                    factor *= weights[j][0] if values[j] == x else weights[j][1]
                if factor:
                    ahead[e, x] = blocks[kept, x if p_stays else 0] * factor
        carried = paired + others

        if i in meets:
            before, behind = keep.pop(i)
            slot = {q: a for a, q in enumerate(before)}
            behind = behind.reshape((2,) * len(before)).transpose([slot[q] for q in carried])
            met = (ahead * behind.reshape(1 << k, 1, -1)).reshape((2,) * (len(carried) + 1))
            # The places not read here are added away first; what is left
            # is a small table over the places that are.
            axis = {q: a for a, q in enumerate(paired + [p] + others)}
            read = meets[i]
            read_axes = [axis[q] for q in read]
            other_axes = [a for a in range(met.ndim) if a not in read_axes]
            met = met.transpose(read_axes + other_axes).reshape((2,) * len(read) + (-1,))
            met = np.add.reduce(met, axis=-1)
            whole = int(np.sum(met))
            for a, q in enumerate(read):
                part = met[(slice(None),) * a + (1,)]
                shares[q] = Fraction(int(np.sum(part)), whole)
        table = (ahead[:, 0] + ahead[:, 1]).reshape(-1)
    return shares


def pair_network_short_side_place_chances(network, pair_weights, place_weights=None, *,
                                          order=None,
                                          max_width: int = SHORT_SIDE_MAX_WIDTH
                                          ) -> Dict[Hashable, Fraction]:
    """The exact chance that each place of a network of two-valued places
    joined in pairs is 1, for every place at once, by a sum along the short
    side.

    The chance of a place is the weight of all patterns in which it is 1,
    divided by the total weight of all patterns. It takes into account the
    weights of every place and pair, not only the place's own. In the
    language of probability it is the marginal of the place; for an
    Ising-type model it gives the local magnetisation.

    How. The table of `pair_network_short_side_total` is carried along the
    order once forward and once back. Where the two meet, the weight of
    everything before and of everything after is known for each pattern of
    the places carried, and the chance of each of those places is read off.
    That is two passes whatever the number of places; holding each place
    at 1 in turn would cost one total for each.

    Args:
        network, pair_weights, place_weights, order, max_width: as in
            `pair_network_short_side_total`.

    Returns:
        A dict from each place, in the order of the network, to its chance,
        a `fractions.Fraction`, exact. For the empty network, an empty
        dict.

    Example:
        Three places in a row, each pair weighing 2 when alike and 1 when
        not, and the middle place weighing 3 when it is 1. The weight on
        the middle place moves its neighbours too.

        >>> row = [("a", "b"), ("b", "c")]
        >>> pair_network_short_side_place_chances(
        ...     row, (2, 1), place_weights={"b": (3, 1)})
        {'a': Fraction(7, 12), 'b': Fraction(3, 4), 'c': Fraction(7, 12)}

    Signed weights. Weights below zero are taken, and the same ratio is
    returned exactly. It is a chance only where no weight is negative: with
    weights of both signs it may lie below 0 or above 1.

    What it does not do:
        - Wide networks, as `pair_network_short_side_total`.
        - Say which whole pattern is the most probable. The places taken
          each at its more probable value need not together make a probable
          pattern, or even a possible one.
        - Give the chance of two places together. Hold one of them with
          the weights `(w, 0)` and call again for that.
        - Judge the weights. The chances are exact for the weights given
          and no better than they are.

    Cost. Time: two passes, and the products where they meet; as measured,
    two to four times one total on grids with short weights. With weights
    of many digits on a long network it is more, up to about ten times,
    because the exact fractions are themselves long. Memory: the forward
    pass keeps some of its tables until the pass back has reached them,
    the fewest that let every place be read. Memory is therefore the limit
    sooner than it is for a total. On one laptop (Python 3.13, numpy 2.2,
    other work running), with weights on every place: a grid 6 places by
    200 (width 7) took about a second; 16 by 16 (width 17) 7 to 11 seconds
    and 280 MB; 19 by 19 (width 20, the default limit) 128 seconds and
    2.4 GB, against 46 seconds and 360 MB for the total alone.

    Raises:
        ValueError if the total is zero, since nothing can then be divided
            by it: every pattern weighs nothing, or weights of both signs
            cancel. ValueError and TypeError also as
            `pair_network_short_side_total`.
    """
    adjacency = _read_network(network)
    pair_weight = _read_pair_weights(adjacency, pair_weights, signed=True)
    own = _read_place_weights(adjacency, place_weights, signed=True)
    order = _short_side_order(adjacency, order, max_width)
    shares = _short_side_place_shares(adjacency, order, pair_weight, own)
    if shares is None:
        raise ValueError(
            "pair network: the total is zero, so no place has a chance of "
            "being 1. Either every pattern weighs nothing, or weights of "
            "both signs cancel."
        )
    return {p: shares[p] for p in adjacency}


def pair_network_short_side_total_ratio(network, pair_weights, place_weights,
                                        reference_weights, *, order=None,
                                        max_width: int = SHORT_SIDE_MAX_WIDTH
                                        ) -> Fraction:
    """The exact ratio of two totals of one network of two-valued places
    joined in pairs: the total with one set of place weights over the total
    with another, by a sum along the short side.

    What it is for: a detection score. Let each place be a reading, 1 where
    a signal is present and 0 where it is not, and let the pair weights say
    that neighbouring places tend to agree, so that a signal persists. Give
    as `place_weights` the weights the readings give and as
    `reference_weights` the weights of no signal. The ratio is then the
    evidence that a signal is present: how many times more probable the
    readings are if a signal of this kind may be there, at whatever places,
    than if there is none. It is a sum over every pattern a signal could
    take, and none has to be picked out.

    `MatchgateFamilyDetector` gives the same kind of evidence for another
    family of patterns, the perfect matchings of a flat network. Its
    `score` is a logarithm, of a total that is not divided by the total of
    no signal. The logarithm of the ratio here is

        math.log(ratio.numerator) - math.log(ratio.denominator)

    which also serves where the ratio is too large or too small for a
    float. (It needs a ratio above zero.)

    The two sets of weights. Suppose a place has prior odds a to b of being
    1, and its reading has likelihood f1 if the signal is there and f0 if
    it is not. Then give `(a * f1, b * f0)` in `place_weights` and
    `(a * f0, b * f0)` in `reference_weights`: with no signal the reading
    has the likelihood f0 whatever the place. Dividing both by f0 changes
    nothing, so `(a * f1 / f0, b)` and `(a, b)` serve as well, and
    `reference_weights` is then the prior alone.

    Args:
        network, pair_weights, order, max_width: as in
            `pair_network_short_side_total`.
        place_weights: the place weights of the total above the line, a
            mapping as in that call, or `None` for none.
        reference_weights: the place weights of the total below the line,
            in the same form, or `None` for none.

    Returns:
        `fractions.Fraction`, exact: 1 when the two sets of weights are the
        same, above 1 when the readings speak for a signal, below 1 when
        they speak against it.

    Example:
        Four readings in a row, neighbours three times as likely to agree
        as not. The second and third are each four times as probable with a
        signal as without; the first and last are half as probable.

        >>> row = [(0, 1), (1, 2), (2, 3)]
        >>> readings = {0: (Fraction(1, 2), 1), 1: (4, 1), 2: (4, 1),
        ...             3: (Fraction(1, 2), 1)}
        >>> pair_network_short_side_total_ratio(row, (3, 1), readings, None)
        Fraction(1627, 512)

    What it does not do:
        - Choose a model of the noise, a strength of agreement or an alarm
          level. The score is exact for the model given and no better than
          the model.
        - Say where the signal is: `pair_network_short_side_place_chances`
          with the same `place_weights` does.
        - Wide networks, as `pair_network_short_side_total`.

    Signed weights are taken, as there; the ratio is then not evidence of
    anything.

    Cost. Two totals. The order is found once.

    Raises:
        ValueError if the total under `reference_weights` is zero.
            ValueError and TypeError also as
            `pair_network_short_side_total`.
    """
    adjacency = _read_network(network)
    pair_weight = _read_pair_weights(adjacency, pair_weights, signed=True)
    own = _read_place_weights(adjacency, place_weights, signed=True)
    reference = _read_place_weights(adjacency, reference_weights, signed=True,
                                    what="reference_weights")
    order = _short_side_order(adjacency, order, max_width)
    below = _short_side_sum(adjacency, order, pair_weight, reference, {})[0]
    if below == 0:
        raise ValueError(
            "pair network: the total under reference_weights is zero, so "
            "the ratio of the two totals does not exist."
        )
    return _short_side_sum(adjacency, order, pair_weight, own, {})[0] / below


# ---------------------------------------------------------------------------
# The route
# ---------------------------------------------------------------------------

@dataclass
class PairNetworkRoute:
    """What `pair_network_route` found. Every figure is a count; none is a
    timing.

    Attributes:
        places: places in the network.
        pairs: pairs in the network.
        pieces: connected pieces.
        flat: True if the drawing given is flat (every piece has genus 0).
        handles_of_drawing: handles the drawing itself needs (the sum of
            the genus of the pieces). 0 for a flat drawing.
        weighted_places: places said to carry a weight or an amount of
            their own.
        off_outer_face: how many of those lie off the outer face. In each
            piece the outer face is taken to be the face that holds most
            of the piece's weighted places.
        handles_for_weights: handles needed to reach the weighted places
            off the outer face: one for each further face used, the faces
            being chosen greedily (most uncovered weighted places first).
            A fewer number may exist; this many always suffice.
        handles: handles_of_drawing + handles_for_weights.
        evaluations: Pfaffians the matching route needs for one total:
            4^handles. For a flat network in several pieces with
            handles = 0 this is 1 for each piece, and is given as 1.
        matching_points: points in the matching network, which is the
            size of the matrix of each Pfaffian, the outside places
            included (all pieces together). For a network that is not
            taken at one evaluation it is the size the same construction
            would have with one outside place for each piece; a network
            built over a surface would differ by a few points.
        matching_route: one of
            "one evaluation": the drawing is flat and, in each piece, the
                weighted places lie on one face. `pair_network_total` and
                `pair_network_sum_distribution` take the network.
            "at a cost": the drawing is flat but weighted places lie off
                the outer face. The matching route exists over a surface
                with `handles` handles, at `evaluations` Pfaffians.
                `pair_network_total` does not take the network.
            "not flat": the drawing given needs handles. The flat-network
                route does not apply to it. `pair_network_total` does not
                take the network. `handles` and `evaluations` say what a
                route over a surface would need.
        applies: True only for "one evaluation". See `pair_network_route`
            for the one case in which the total call succeeds although
            `applies` is False (a place named as weighted whose weights
            are (1, 1) or whose amount is 0).
        short_side_width: the most places whose values must be carried at
            once when the places are taken one at a time, in the best
            order found. An upper bound on the least possible. It is the
            width `pair_network_short_side_total` works at when it is
            given no order, and the figure its `max_width` is compared
            with.
        short_side_states: table entries a sum along the short side would
            visit in that order: the sum, over the places, of 2 to the
            power (places carried + 1).
        short_side_order: that order, a list of every place. It is the
            order `pair_network_short_side_total` follows when it is
            given none.
        matching_steps: a count of the same kind for the matching route:
            evaluations * matching_points^3 / 3, the multiplications of
            one elimination for each Pfaffian. It is given for every
            network, whether or not the route applies at one evaluation.
        short_side_cheaper: True if short_side_states < matching_steps.
            The two counts are rough; within a factor of a hundred of
            each other either method may be the quicker. It compares
            costs only: read `applies` to learn whether the matching
            route is to be had from this library at all, and compare
            `short_side_width` with `SHORT_SIDE_MAX_WIDTH` to learn
            whether the sum along the short side runs without a raised
            limit.
        notes: the findings as sentences; `str()` joins them.
    """

    places: int
    pairs: int
    pieces: int
    flat: bool
    handles_of_drawing: int
    weighted_places: int
    off_outer_face: int
    handles_for_weights: int
    handles: int
    evaluations: int
    matching_points: int
    matching_route: str
    applies: bool
    short_side_width: int
    short_side_states: int
    matching_steps: int
    short_side_cheaper: bool
    notes: List[str] = field(default_factory=list)
    short_side_order: List[Hashable] = field(default_factory=list)

    def __str__(self) -> str:
        return "\n".join(self.notes)


def _frontier_cost(rotation: Dict[Hashable, List[Hashable]],
                   order: List[Hashable]) -> Tuple[int, int]:
    """(width, states) of taking the places in `order`: the most places
    carried at once, and the sum over the places of 2^(carried + 1)."""
    position = {p: i for i, p in enumerate(order)}
    last_use = {p: max([position[p]] + [position[q] for q in rotation[p]]) for p in order}
    carried = 0
    width = 0
    states = 0
    leaving: Dict[int, int] = {}
    for p in order:
        leaving[last_use[p]] = leaving.get(last_use[p], 0) + 1
    for i, p in enumerate(order):
        states += 2 ** (carried + 1)
        carried += 1
        width = max(width, carried)
        carried -= leaving.get(i, 0)
    return width, states


def _greedy_order(rotation: Dict[Hashable, List[Hashable]], places: List[Hashable],
                  start: Hashable) -> List[Hashable]:
    """An order of one piece that tries to keep few places carried: start
    at `start`, then always take the place next to those taken whose
    taking leaves the fewest carried. Ties go to the earlier place."""
    index = {p: i for i, p in enumerate(places)}
    taken = {start}
    order = [start]
    open_count = {p: len(rotation[p]) for p in places}    # neighbours not yet taken
    for q in rotation[start]:
        open_count[q] -= 1
    candidates = set(rotation[start])
    while len(order) < len(places):
        best, best_key = None, None
        for c in candidates:
            # taking c: it is carried unless all its neighbours are taken;
            # each taken neighbour whose last open neighbour is c is let go.
            released = sum(1 for q in rotation[c] if q in taken and open_count[q] == 1)
            stays = 1 if open_count[c] > 0 else 0
            key = (stays - released, index[c])
            if best_key is None or key < best_key:
                best, best_key = c, key
        taken.add(best)
        order.append(best)
        candidates.discard(best)
        for q in rotation[best]:
            open_count[q] -= 1
            if q not in taken:
                candidates.add(q)
    return order


def _short_side_plan(rotation: Dict[Hashable, List[Hashable]],
                     pieces: List[List[Hashable]]) -> Tuple[int, int, List[Hashable]]:
    """The best (width, states, order) found over a few orders of each
    piece: the order as given, and greedy orders from five starting
    places. The pieces are taken one after another, so the width is the
    largest of theirs and the states are added. `pair_network_route`
    reports this plan and the sum along the short side follows it."""
    width = 0
    states = 0
    whole: List[Hashable] = []
    for places in pieces:
        trials = [places]
        starts = sorted({0, len(places) - 1, len(places) // 2,
                         len(places) // 4, (3 * len(places)) // 4})
        if len(places) <= 4000:
            for s in starts:
                trials.append(_greedy_order(rotation, places, places[s]))
        best = None
        best_order = places
        for order in trials:
            cost = _frontier_cost(rotation, order)
            if best is None or (cost[1], cost[0]) < (best[1], best[0]):
                best = cost
                best_order = order
        width = max(width, best[0])
        states += best[1]
        whole.extend(best_order)
    return width, states, whole


def pair_network_route(rotation, weighted_places: Iterable[Hashable] = ()) -> PairNetworkRoute:
    """Say which route applies to a network of two-valued places joined in
    pairs, and what it would cost, before any evaluation.

    The answer depends on the drawing and on which places carry a weight
    or an amount of their own. It does not depend on what the weights are.

    Args:
        rotation: the drawing of the network, as in `pair_network_total`.
        weighted_places: the places that carry a weight of their own, or
            an amount in `pair_network_sum_distribution`.

    Returns:
        A `PairNetworkRoute`. Its `matching_route` is "one evaluation",
        "at a cost" or "not flat"; `applies` is True only for the first.
        `str()` of the result gives the findings as sentences.

    What it guarantees. If `applies` is True, `pair_network_total` takes
    the network with weights on those places (given weights that are zero
    or more). If `applies` is False, the call refuses the network when
    every place named here truly carries a weight or an amount.

    Where the two can differ. This routine sees names, not weights. The
    total and distribution calls leave out of their test any place whose
    weights are `(1, 1)` and any place whose amount is 0, because such a
    place carries nothing. So if `weighted_places` names such a place and
    it lies off the face of the others, `applies` is False while the call
    succeeds and is right. Name here only the places whose weights differ
    from `(1, 1)` or whose amount is above 0, and the two agree exactly.

    What it does not do:
        - It does not look for a different drawing. A network drawn with a
          crossing is reported as not flat even where another drawing of
          it would be flat, and weighted places are reported off the
          outer face even where another drawing would bring them onto one
          face.
        - `handles_for_weights` is the number a greedy choice of faces
          needs. It always suffices; fewer may do.
        - `short_side_width` is the best of a few orders tried, not the
          least possible. The comparison of costs is a count of steps, not
          a timing.
        - It evaluates nothing. For the sum along the short side call
          `pair_network_short_side_total` or
          `pair_network_short_side_sum_distribution`; given no order they
          follow `short_side_order` and work at `short_side_width`.
        - It needs a drawing. A network known only as a list of pairs can
          be given to the short-side calls directly.

    Raises:
        ValueError for a rotation system that is not symmetric, or a
            weighted place that is not of the network.
        TypeError if `rotation` is not a dict.
    """
    rotation = _read_rotation(rotation)
    weighted = []
    seen: set = set()
    for p in weighted_places:
        if p not in rotation:
            raise ValueError(f"weighted_places: {p!r} is not a place of the network")
        if p not in seen:
            seen.add(p)
            weighted.append(p)

    pieces = _components(rotation)
    n_places = len(rotation)
    n_pairs = sum(len(nb) for nb in rotation.values()) // 2

    handles_of_drawing = 0
    off_outer = 0
    handles_for_weights = 0
    matching_points = 0
    for index, places in enumerate(pieces):
        sub = {p: list(rotation[p]) for p in places}
        special = [p for p in places if p in seen]
        if len(places) == 1 and not sub[places[0]]:
            continue                                   # one place, no pairs
        genus, faces = _face_corners(sub)
        handles_of_drawing += genus
        if special:
            cover = _greedy_face_cover(faces, special)
            on_first = set(v for _, v in faces[cover[0]])
            off_outer += sum(1 for p in special if p not in on_first)
            handles_for_weights += len(cover) - 1
        # Points of the matching network: one for each end of each pair,
        # and 2 (d - 3) inner points at a place of d >= 4 pairs. The
        # outside place adds one pair for each weighted place.
        degrees = [len(sub[p]) + (1 if p in seen else 0) for p in places]
        if special:
            degrees.append(len(special))
        matching_points += sum(degrees) + sum(2 * (d - 3) for d in degrees if d >= 4)

    flat = handles_of_drawing == 0
    handles = handles_of_drawing + handles_for_weights
    evaluations = 4 ** handles
    if not flat:
        route = "not flat"
    elif off_outer:
        route = "at a cost"
    else:
        route = "one evaluation"
    applies = route == "one evaluation"
    points = matching_points
    matching_steps = evaluations * points ** 3 // 3

    width, states, order = _short_side_plan(rotation, pieces)
    cheaper = states < matching_steps

    notes: List[str] = []
    notes.append(f"The network has {n_places} places and {n_pairs} pairs, in {len(pieces)} piece(s).")
    if flat:
        notes.append("The drawing is flat.")
    else:
        notes.append(f"The drawing is not flat: it needs {handles_of_drawing} handle(s).")
    if weighted:
        notes.append(
            f"{len(weighted)} place(s) carry a weight or an amount of their own; "
            f"{off_outer} of them lie off the outer face."
        )
    else:
        notes.append("No place carries a weight or an amount of its own.")
    if route == "one evaluation":
        notes.append(
            f"The matching route applies: one Pfaffian for each piece, "
            f"{points} points in all. `pair_network_total` takes this network."
        )
    elif route == "at a cost":
        notes.append(
            f"The matching route applies only at a cost: the weighted places off the "
            f"outer face need {handles_for_weights} handle(s), which is {evaluations} "
            f"Pfaffians for one total. `pair_network_total` does not take this network."
        )
    else:
        notes.append(
            f"The flat-network matching route does not apply to this drawing. Over a "
            f"surface with {handles} handle(s) a total would take {evaluations} "
            f"Pfaffians. `pair_network_total` does not take this network."
        )
    if width <= SHORT_SIDE_MAX_WIDTH:
        short_side_call = "`pair_network_short_side_total` takes this network."
    else:
        short_side_call = (
            f"`pair_network_short_side_total` takes this network only if its "
            f"`max_width` is raised from {SHORT_SIDE_MAX_WIDTH} to {width}."
        )
    notes.append(
        f"A sum along the short side would carry at most {width} place(s) at once "
        f"and visit {states} table entries. {short_side_call}"
    )
    notes.append(
        f"The matching route would take about {matching_steps} multiplications "
        f"({evaluations} Pfaffian(s) of {points} points)."
    )
    if cheaper:
        notes.append("By that count the sum along the short side is the cheaper of the two.")
    elif applies:
        notes.append("By that count the matching route is the cheaper of the two.")
    else:
        notes.append(
            "By that count the matching route over a surface would be the cheaper of "
            "the two, and `pair_network_total` does not take it."
        )

    return PairNetworkRoute(
        places=n_places,
        pairs=n_pairs,
        pieces=len(pieces),
        flat=flat,
        handles_of_drawing=handles_of_drawing,
        weighted_places=len(weighted),
        off_outer_face=off_outer,
        handles_for_weights=handles_for_weights,
        handles=handles,
        evaluations=evaluations,
        matching_points=points,
        matching_route=route,
        applies=applies,
        short_side_width=width,
        short_side_states=states,
        matching_steps=matching_steps,
        short_side_cheaper=cheaper,
        notes=notes,
        short_side_order=order,
    )
