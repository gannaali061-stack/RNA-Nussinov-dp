"""Command-line program: RNA secondary structure prediction (Nussinov DP). Owner: M1.

Examples
    python main.py --seq GGGAAAUCC
    python main.py --seq GGGAAAUCC --no-wobble
    python main.py --seq GCGCGCGCGC --min-loop 0
    python main.py --file data/sequences/hsa_mir21_hairpin.fasta
    python main.py --file tests/test_cases.json
    python main.py --gui

For each sequence it prints the DP table, the backtracking steps, the base pairs
and the fold in dot-bracket notation. Bad input gives a clear message, never a traceback.
"""
import argparse
import json
import sys

DEFAULT_MIN_LOOP = 3
MAX_TABLE_PRINT = 40   # larger tables are not printed (use --show-table to force)
WRAP = 60              # characters per line for sequence / dot-bracket output
LEGAL_PAIRS = {frozenset("AU"), frozenset("GC")}
WOBBLE_PAIR = frozenset("GU")


# --------------------------------------------------------------------------- #
# Loading the solver and the validation code
# --------------------------------------------------------------------------- #
def load_backends(use_mock):
    """Return (solve, clean_sequence, parse_fasta, InvalidSequenceError)."""
    if use_mock:
        from tools import mock_backend as backend
        print("[mock mode] using tools/mock_backend.py, NOT the real core/", file=sys.stderr)
        return (backend.solve, backend.clean_sequence,
                backend.parse_fasta, backend.InvalidSequenceError)
    try:
        from core.nussinov import solve
        from core.validation import clean_sequence, parse_fasta, InvalidSequenceError
    except ImportError as exc:
        sys.exit(f"Error: cannot load the core code ({exc}).\n"
                 "core/nussinov.py (M2) or core/validation.py (M3) is not merged yet.\n"
                 "To test the command line meanwhile, add the --mock flag.")
    return solve, clean_sequence, parse_fasta, InvalidSequenceError


# --------------------------------------------------------------------------- #
# Reading --file input
# --------------------------------------------------------------------------- #
def records_from_json(text):
    """Read test cases from JSON.

    Accepted: a list of strings / dicts, a dict with a list under "cases", "tests",
    "test_cases" or "correctness" (other sections such as "cleaning_ok" are for
    pytest and are ignored here), or a plain {name: sequence} map.
    A dict case may carry min_loop, allow_wobble and the expected max_pairs /
    dot_bracket (dot_bracket is compared only when "unique" is true).
    """
    data = json.loads(text)
    if isinstance(data, dict):
        for key in ("cases", "tests", "test_cases", "correctness"):
            if isinstance(data.get(key), list):
                data = data[key]
                break
        else:
            data = [{"name": k, "seq": v} for k, v in data.items()
                    if not k.startswith("_") and isinstance(v, str)]
    records = []
    for idx, item in enumerate(data, 1):
        if isinstance(item, str):
            records.append({"name": f"case{idx}", "seq": item})
        elif isinstance(item, dict):
            seq = item.get("seq", item.get("sequence"))
            if seq is None:
                raise ValueError(f"JSON case {idx} has no 'seq' / 'sequence' field")
            wobble = item.get("allow_wobble", item.get("wobble"))
            min_loop = item.get("min_loop")
            if min_loop is not None and (
                    isinstance(min_loop, bool) or not isinstance(min_loop, int) or min_loop < 0):
                raise ValueError(
                    f"JSON case {idx} has invalid 'min_loop': expected a non-negative integer")
            if wobble is not None and not isinstance(wobble, bool):
                raise ValueError(
                    f"JSON case {idx} has invalid 'allow_wobble': expected true or false")
            records.append({"name": str(item.get("name", item.get("id", f"case{idx}"))),
                            "seq": str(seq),
                            "min_loop": min_loop,
                            "allow_wobble": wobble,
                            "expect_pairs": item.get("max_pairs"),
                            "expect_db": item.get("dot_bracket") if item.get("unique") else None})
        else:
            raise ValueError(f"JSON case {idx} must be a string or an object")
    return records


def read_records(path, parse_fasta):
    """Read a FASTA, JSON, or one-sequence-per-line text file into a list of dicts."""
    try:
        with open(path, encoding="utf-8-sig") as handle:
            text = handle.read()
    except OSError as exc:
        sys.exit(f"Error: cannot read file '{path}': {exc.strerror or exc}")
    try:
        if path.lower().endswith(".json"):
            return records_from_json(text)
        if ">" in text:
            return [{"name": name, "seq": seq} for name, seq in parse_fasta(text)]
    except (ValueError, KeyError) as exc:      # bad JSON, bad FASTA
        sys.exit(f"Error: file '{path}' could not be read: {exc}")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return [{"name": f"line{i}", "seq": ln} for i, ln in enumerate(lines, 1)]


# --------------------------------------------------------------------------- #
# Printing
# --------------------------------------------------------------------------- #
def format_table(seq, table):
    """Upper triangle of the DP table with sequence labels on both axes."""
    n = len(seq)
    width = max(2, len(str(max(max(row) for row in table)))) + 1
    lines = ["     " + "".join(f"{j:>{width}}" for j in range(n)),
             "      " + "".join(f"{c:>{width}}" for c in seq)]
    for i in range(n):
        cells = "".join(f"{table[i][j]:>{width}}" if j >= i else " " * width
                        for j in range(n))
        lines.append(f"{i:>3} {seq[i]} {cells}")
    return "\n".join(lines)


def print_wrapped(seq, dot_bracket):
    """Print sequence and dot-bracket together, WRAP characters per block."""
    for start in range(0, len(seq), WRAP):
        end = min(start + WRAP, len(seq))
        print(f"  {start:>4}  {seq[start:end]}")
        print(f"        {dot_bracket[start:end]}")


def describe_step(step):
    if step.text:
        return step.text
    extra = f", k={step.k}" if step.k is not None else ""
    return f"{step.action}{extra}"


def check_result(res):
    """Integration check of a Result against CONTRACT.md. Returns a list of problems."""
    problems, n = [], len(res.seq)
    if res.max_pairs != len(res.pairs):
        problems.append(f"max_pairs={res.max_pairs} but len(pairs)={len(res.pairs)}")
    if res.table[0][n - 1] != res.max_pairs:
        problems.append(f"table[0][n-1]={res.table[0][n - 1]} != max_pairs={res.max_pairs}")
    if len(res.dot_bracket) != n:
        problems.append(f"dot_bracket length {len(res.dot_bracket)} != n={n}")
    if list(res.pairs) != sorted(res.pairs):
        problems.append("pairs are not sorted")
    used = set()
    for i, j in res.pairs:
        if not (0 <= i < j < n):
            problems.append(f"pair ({i},{j}) is out of range or i >= j")
            continue
        if j - i <= res.min_loop:
            problems.append(f"pair ({i},{j}) violates min_loop={res.min_loop}")
        kind = frozenset((res.seq[i], res.seq[j]))
        if kind not in LEGAL_PAIRS and not (res.allow_wobble and kind == WOBBLE_PAIR):
            problems.append(f"pair ({i},{j}) {res.seq[i]}-{res.seq[j]} is not a legal pair")
        if i in used or j in used:
            problems.append(f"base used twice in pair ({i},{j})")
        used.update((i, j))
    for a, (i, j) in enumerate(res.pairs):
        for k, l in res.pairs[a + 1:]:
            if i < k < j < l:
                problems.append(f"pairs ({i},{j}) and ({k},{l}) cross")
    return problems


def run_case(name, raw, min_loop, allow_wobble, backends, opts,
             expect_pairs=None, expect_db=None):
    """Fold one sequence and print everything. Returns True on success."""
    solve, clean_sequence, _, InvalidSequenceError = backends
    print("=" * 72)
    print(f"Case: {name}")
    try:
        seq, warnings = clean_sequence(raw)
    except InvalidSequenceError as exc:
        print(f"  Input error: {exc}")
        return False
    for warning in warnings:
        print(f"  Warning: {warning}")
    n = len(seq)
    print(f"  Length: {n}   min_loop: {min_loop}   "
          f"G-U wobble pairs: {'on' if allow_wobble else 'off'}")

    res = solve(seq, min_loop=min_loop, allow_wobble=allow_wobble)

    if opts.show_table or (not opts.no_table and n <= MAX_TABLE_PRINT):
        print("\nDP table N[i][j] = max pairs in seq[i..j] (upper triangle)")
        print(format_table(res.seq, res.table))
    elif not opts.no_table:
        print(f"\n(DP table not printed: n={n} > {MAX_TABLE_PRINT}; use --show-table to print it)")

    if not opts.no_steps:
        print("\nBacktracking steps")
        for number, step in enumerate(res.steps, 1):
            print(f"  {number:>3}. {describe_step(step)}")

    print(f"\nMaximum number of base pairs: {res.max_pairs}")
    if res.pairs:
        print("Pairs: " + ", ".join(f"({i},{j}) {res.seq[i]}-{res.seq[j]}" for i, j in res.pairs))
    else:
        print("Pairs: none")
    print("Structure (dot-bracket):")
    print_wrapped(res.seq, res.dot_bracket)

    problems = check_result(res)
    for problem in problems:
        print(f"  INTEGRATION CHECK FAILED: {problem}")

    mismatches = []   # only for test cases that carry expected values
    if expect_pairs is not None and res.max_pairs != expect_pairs:
        mismatches.append(f"expected {expect_pairs} pairs, got {res.max_pairs}")
    if expect_db is not None and res.dot_bracket != expect_db:
        mismatches.append(f"expected {expect_db}, got {res.dot_bracket}")
    for text in mismatches:
        print(f"  TEST MISMATCH: {text}")
    if expect_pairs is not None and not mismatches and not problems:
        print(f"  Test OK: matches the expected result ({expect_pairs} pairs)")
    return not problems and not mismatches


# --------------------------------------------------------------------------- #
# Entry point
# --------------------------------------------------------------------------- #
def build_parser():
    parser = argparse.ArgumentParser(
        description="RNA secondary structure prediction with the Nussinov algorithm "
                    "(dynamic programming).")
    source = parser.add_argument_group("input (choose one)")
    source.add_argument("--seq", help="RNA sequence typed on the command line")
    source.add_argument("--file", help="FASTA (.fasta/.fa), JSON test-case file, "
                                       "or text file with one sequence per line")
    parser.add_argument("--min-loop", type=int, default=DEFAULT_MIN_LOOP,
                        help=f"minimum unpaired bases inside a hairpin loop "
                             f"(default {DEFAULT_MIN_LOOP})")
    parser.add_argument("--no-wobble", action="store_true",
                        help="do not allow G-U (wobble) pairs")
    parser.add_argument("--gui", action="store_true", help="open the graphical interface")
    parser.add_argument("--no-table", action="store_true", help="do not print the DP table")
    parser.add_argument("--show-table", action="store_true",
                        help=f"print the DP table even if n > {MAX_TABLE_PRINT}")
    parser.add_argument("--no-steps", action="store_true",
                        help="do not print the backtracking steps")
    parser.add_argument("--mock", action="store_true",
                        help="development only: use tools/mock_backend.py instead of core/")
    return parser


def launch_gui():
    try:
        from gui import app
    except ImportError as exc:
        sys.exit(f"Error: the GUI could not be loaded ({exc}).")
    entry = getattr(app, "run_gui", None) or getattr(app, "main", None)
    if entry is None:
        sys.exit("Error: gui/app.py must define run_gui() or main().")
    entry()


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.gui:
        launch_gui()
        return 0
    if (args.seq is None) == (args.file is None):
        parser.error("give exactly one of --seq or --file (or use --gui)")
    if args.min_loop < 0:
        parser.error("--min-loop must be 0 or larger")

    backends = load_backends(args.mock)
    allow_wobble = not args.no_wobble

    if args.seq is not None:
        cases = [{"name": "command line", "seq": args.seq}]
    else:
        cases = read_records(args.file, backends[2])
        if not cases:
            sys.exit(f"Error: no sequences found in '{args.file}'")

    failures = 0
    for case in cases:
        # a case from a JSON file may carry its own parameters; they win over the flags
        min_loop = case.get("min_loop")
        wobble = case.get("allow_wobble")
        ok = run_case(case["name"], case["seq"],
                      args.min_loop if min_loop is None else min_loop,
                      allow_wobble if wobble is None else bool(wobble),
                      backends, args,
                      case.get("expect_pairs"), case.get("expect_db"))
        failures += 0 if ok else 1

    if len(cases) > 1:
        print("=" * 72)
        print(f"Done: {len(cases) - failures} of {len(cases)} sequences processed without problems.")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
