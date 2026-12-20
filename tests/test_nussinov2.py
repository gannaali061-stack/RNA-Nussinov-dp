"""Test suite (owner: M3).  Run from the repo root:   pytest -v

Covers: the 6 correctness cases, edge cases, input validation, FASTA parsing,
structural invariants, the step log contract, and a random stress test
against the independent brute-force solver.
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from core.nussinov import solve                                   # noqa: E402  (M2)
from core.validation import (InvalidSequenceError, clean_sequence,  # noqa: E402  (M3)
                             parse_fasta)
from brute_force import (is_valid_structure, max_pairs_exhaustive,  # noqa: E402
                         max_pairs_memo)
from main import records_from_json                             # noqa: E402

CASES = json.loads((Path(__file__).parent / "test_cases.json").read_text())
STEP_ACTIONS = {"skip_i", "skip_j", "pair", "split", "stop"}


def check_result(res, seq, min_loop, allow_wobble):
    """Invariants every Result must satisfy, whatever the sequence."""
    n = len(seq)
    assert res.seq == seq
    assert res.min_loop == min_loop and res.allow_wobble == allow_wobble
    assert len(res.table) == n and all(len(r) == n for r in res.table)
    assert res.max_pairs == res.table[0][n - 1] == len(res.pairs)
    ok, why = is_valid_structure(seq, res.pairs, min_loop, allow_wobble)
    assert ok, why
    assert list(res.pairs) == sorted(res.pairs)
    # dot-bracket consistent with the pairs
    assert len(res.dot_bracket) == n
    assert res.dot_bracket.count("(") == res.dot_bracket.count(")") == len(res.pairs)
    for i, j in res.pairs:
        assert res.dot_bracket[i] == "(" and res.dot_bracket[j] == ")"
    # table properties: values never shrink when the interval grows
    for i in range(n):
        for j in range(i, n):
            assert res.table[i][j] >= 0
            if i + 1 <= j:
                assert res.table[i][j] >= res.table[i + 1][j]
                assert res.table[i][j] >= res.table[i][j - 1]
            if j - i <= min_loop:
                assert res.table[i][j] == 0


# ---------------------------------------------------------------- correctness
@pytest.mark.parametrize("case", CASES["correctness"], ids=lambda c: c["id"])
def test_correctness_cases(case):
    res = solve(case["seq"], case["min_loop"], case["allow_wobble"])
    check_result(res, case["seq"], case["min_loop"], case["allow_wobble"])
    assert res.max_pairs == case["max_pairs"]
    if case["unique"]:
        assert res.dot_bracket == case["dot_bracket"]


def test_wobble_effect_T1_vs_T5():
    seq = "GGGAAAUCC"
    assert solve(seq, 3, True).max_pairs == solve(seq, 3, False).max_pairs + 1


def test_min_loop_effect_T6():
    seq = "GCGCGCGCGC"
    assert solve(seq, 0, True).max_pairs > solve(seq, 3, True).max_pairs


# ------------------------------------------------------------------ edge cases
def test_single_nucleotide():
    res = solve("A")
    assert res.table == [[0]] and res.pairs == [] and res.dot_bracket == "."
    assert res.max_pairs == 0


@pytest.mark.parametrize("seq", ["GC", "GCG", "GCGC", "GGAC", "GAUC"])
def test_too_short_for_default_min_loop(seq):
    # n <= min_loop + 1: no pair (i, j) with j - i > 3 can exist
    assert solve(seq, 3, True).max_pairs == 0


def test_shortest_foldable_sequence():
    res = solve("GAAAC", 3, True)          # G(0)-C(4): j - i = 4 > 3
    assert res.max_pairs == 1 and res.dot_bracket == "(...)"


@pytest.mark.parametrize("seq", ["AAAA", "CCCCCC", "GGGGGGGG", "UUUUUUU", "ACACACAC"])
def test_no_possible_pairs(seq):
    assert solve(seq).max_pairs == 0


def test_longest_allowed_sequence_runs():
    seq = ("GGGAAACCC" * 56)[:500]
    res = solve(seq)
    assert res.max_pairs == max(0, res.table[0][499])
    ok, why = is_valid_structure(seq, res.pairs)
    assert ok, why


def test_all_parameter_combinations_valid():
    seq = "GGCAUCGGAUCCGAUUGCAAGCUU"
    for ml in (0, 1, 3, 4, 6):
        for wob in (True, False):
            check_result(solve(seq, ml, wob), seq, ml, wob)


# ---------------------------------------------------------------- step log
def test_step_log_contract():
    seq = "GGGGAAACCCCAGGGAAACCC"
    res = solve(seq)
    n = len(seq)
    for s in res.steps:
        assert s.action in STEP_ACTIONS
        assert 0 <= s.i <= n and 0 <= s.j <= n
        if s.action == "split":
            assert s.k is not None and s.i < s.k < s.j
    if res.steps:
        assert sum(s.action == "pair" for s in res.steps) == len(res.pairs)


# ------------------------------------------------------------------ validation
@pytest.mark.parametrize("c", CASES["cleaning_ok"], ids=lambda c: repr(c["raw"])[:20])
def test_clean_ok(c):
    seq, warnings = clean_sequence(c["raw"])
    assert seq == c["expected"] and len(warnings) == c["warnings"]


@pytest.mark.parametrize("c", CASES["cleaning_error"], ids=lambda c: repr(c["raw"])[:20])
def test_clean_errors(c):
    with pytest.raises(InvalidSequenceError, match=c["match"]):
        clean_sequence(c["raw"])


def test_clean_too_long_and_limit():
    assert clean_sequence("A" * 500)[0] == "A" * 500
    with pytest.raises(InvalidSequenceError, match="too long"):
        clean_sequence("A" * 501)
    with pytest.raises(InvalidSequenceError, match="too long"):
        clean_sequence("ACGU" * 5, max_len=10)


def test_clean_not_a_string():
    for bad in (None, 123, ["ACGU"]):
        with pytest.raises(InvalidSequenceError, match="text"):
            clean_sequence(bad)


def test_clean_error_message_names_bad_position():
    with pytest.raises(InvalidSequenceError) as exc:
        clean_sequence("ACGUXACGU")
    assert "5" in str(exc.value) and "X" in str(exc.value)


def test_fasta_multi_record():
    text = ">hairpin one\nGGGAAA\nUCC\n\n; comment\n>two\nacgt\n"
    assert parse_fasta(text) == [("hairpin one", "GGGAAAUCC"), ("two", "ACGU")]


def test_fasta_without_header():
    assert parse_fasta("GGG\nAAA\n") == [("sequence", "GGGAAA")]


def test_fasta_errors_name_the_record():
    with pytest.raises(InvalidSequenceError, match="Record 'bad'"):
        parse_fasta(">ok\nACGU\n>bad\nAC?U\n")
    for empty in ("", "\n\n", ">only_header\n"):
        with pytest.raises(InvalidSequenceError):
            parse_fasta(empty)


@pytest.mark.parametrize("value", [-1, 1.5, True, "3"])
def test_json_rejects_invalid_min_loop(value):
    with pytest.raises(ValueError, match="non-negative integer"):
        records_from_json(json.dumps([{"seq": "ACGU", "min_loop": value}]))


@pytest.mark.parametrize("value", ["false", 0, 1])
def test_json_rejects_non_boolean_wobble(value):
    with pytest.raises(ValueError, match="true or false"):
        records_from_json(json.dumps([{"seq": "ACGU", "allow_wobble": value}]))


def test_json_accepts_valid_per_case_parameters():
    cases = records_from_json(json.dumps([
        {"seq": "ACGU", "min_loop": 0, "allow_wobble": False}
    ]))
    assert cases[0]["min_loop"] == 0
    assert cases[0]["allow_wobble"] is False


def test_real_sequences_if_present():
    """Every FASTA file M5 puts in data/sequences/ must be accepted and solvable."""
    files = sorted((ROOT / "data" / "sequences").glob("*.fasta")) if (ROOT / "data" / "sequences").exists() else []
    for f in files:
        for name, seq in parse_fasta(f.read_text()):
            res = solve(seq)
            check_result(res, seq, 3, True)


# ----------------------------------------------------- independent cross-checks
def test_brute_force_solvers_agree_with_each_other():
    """Validates the checker itself: two different methods, same answer."""
    rng = random.Random(7)
    for _ in range(150):
        n = rng.randint(1, 11)
        seq = "".join(rng.choice("ACGU") for _ in range(n))
        for ml in (0, 3):
            for wob in (True, False):
                assert max_pairs_memo(seq, ml, wob) == max_pairs_exhaustive(seq, ml, wob), (seq, ml, wob)


def test_stress_random_vs_brute_force():
    rng = random.Random(2026)
    for _ in range(500):
        n = rng.randint(1, 14)
        seq = "".join(rng.choice("ACGU") for _ in range(n))
        ml = rng.choice([0, 1, 3])
        wob = rng.choice([True, False])
        res = solve(seq, ml, wob)
        check_result(res, seq, ml, wob)
        assert res.max_pairs == max_pairs_memo(seq, ml, wob), (seq, ml, wob)


@pytest.mark.parametrize("seed", range(5))
def test_stress_medium_lengths_vs_memo(seed):
    rng = random.Random(100 + seed)
    for _ in range(20):
        n = rng.randint(30, 60)
        seq = "".join(rng.choice("ACGU") for _ in range(n))
        res = solve(seq, 3, True)
        check_result(res, seq, 3, True)
        assert res.max_pairs == max_pairs_memo(seq, 3, True)
