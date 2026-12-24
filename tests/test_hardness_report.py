"""The hardness screen says what a realising basis gives: the count itself
where the basis is over the algebraic closure of Q, the count modulo p and
nothing more where it is over a finite field alone."""

from sympy import Rational

from holant_tools import examples, from_symmetric, hardness_candidate


def _pairs_with_odds():
    """A pair of neighbours weighing 2 when alike and 1 when not, places
    that take part in 2 and 3 pairs, and one place of 4 pairs with its own
    weight of 1/9."""
    return [
        from_symmetric([2, 1, 2], "pair"),
        from_symmetric([1, 0, 1], "place of 2"),
        from_symmetric([1, 0, 0, 1], "place of 3"),
        from_symmetric([1, 0, 0, 0, Rational(1, 9)], "place of 4, weighted"),
    ]


def test_finite_field_only_is_said_plainly():
    report = hardness_candidate(_pairs_with_odds())
    assert report.is_matchgate_realizable_anywhere_tried
    assert not report.is_hardness_candidate
    assert report.realizable_over_q_bar is False
    assert report.finite_fields_only == [5]
    assert "modulo 5 only" in report.notes
    assert "does not give the count itself" in report.notes
    assert "route applies." not in report.notes
    assert "modulo 5 only" in repr(report)


def test_mod_7_family_is_reported_as_modulo_7_only():
    report = hardness_candidate([examples.EQUALITY_2_REC, examples.OR_k_GEN(3)])
    assert not report.is_hardness_candidate
    assert report.realizable_over_q_bar is False
    assert report.finite_fields_only == [7]
    assert "modulo 7 only" in report.notes


def test_basis_over_q_bar_keeps_the_plain_message():
    report = hardness_candidate([examples.EQUALITY_2_REC])
    assert report.realizable_over_q_bar is True
    assert report.finite_fields_only == []
    assert report.notes.endswith("route applies.")
    assert "only" not in repr(report)


def test_q_bar_not_tried_is_said():
    report = hardness_candidate(
        [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)],
        include_algebraic_closure=False,
    )
    assert report.realizable_over_q_bar is None
    assert report.finite_fields_only == [7]
    assert "was not tried" in report.notes


def test_candidate_and_short_circuit_reports_are_as_before():
    report = hardness_candidate(
        [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)], primes_to_try=[2, 3, 5])
    assert report.is_hardness_candidate
    assert report.finite_fields_only == []
    assert report.realizable_over_q_bar is False
    short = hardness_candidate([examples.NON_REALIZABLE_EXAMPLE])
    assert short.individual_infeasibility
    assert short.finite_fields_only == []
