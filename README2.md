# RNA Secondary Structure Prediction

This project uses the Nussinov dynamic programming algorithm to predict an RNA
secondary structure with the largest number of non-crossing base pairs. It is
the SBEG 207 Project 2 implementation.

## What it does

- Accepts RNA sequences as command-line input, FASTA, JSON test cases, or one
  sequence per line in a text file.
- Allows Watson-Crick pairs (A-U and G-C), with optional G-U wobble pairs.
- Applies a configurable minimum loop length (default: 3 unpaired bases).
- Returns the maximum pair count, DP table, paired positions, and dot-bracket
  structure.
- Provides a Tkinter interface with a DP heatmap, step-by-step traceback, and
  an arc diagram.

The algorithm runs in O(n^3) time and O(n^2) space. The model maximizes pair
count; it does not calculate thermodynamic free energy or predict pseudoknots.

## Results

The runtime experiment shows approximately cubic growth as sequence length
increases, consistent with the algorithm's O(n^3) time complexity.

![Measured runtime and normalized runtime by sequence length](experiments/results/runtime_vs_n.png)

The parameter experiment compares the maximum pair count with three minimum
loop settings and with G-U wobble pairing enabled or disabled.

![Effect of minimum loop length and G-U wobble settings](experiments/results/parameter_comparison.png)

## GUI screenshots

The GUI shows the DP table and the predicted base pairs. During traceback,
orange outlines mark visited table cells and the red outline marks the current
step.

![GUI traceback step for GGGAAAUCC](docs/figures/gui-step-through.png)

The table can also be viewed on its own:

![Nussinov DP table for GGGAAAUCC](docs/figures/dp-table.png)

The arc diagram displays the nested base pairs in the predicted structure:

![Arc diagram for GGGAAAUCC](docs/figures/arc-diagram.png)

## Requirements

Python 3.10 or newer. Install the Python dependencies from the project root:

```bash
python -m pip install -r requirements.txt
```

The GUI also requires Tkinter, which is included with many Python installations.

## Run the program

```bash
# Fold a sequence
python main.py --seq GGGAAAUCC

# Disable G-U wobble pairs
python main.py --seq GGGAAAUCC --no-wobble

# Change the minimum loop length
python main.py --seq GCGCGCGCGC --min-loop 0

# Read one or more sequences from FASTA or JSON
python main.py --file data/sequences/hsa_mir21_hairpin.fasta
python main.py --file tests/test_cases.json

# Open the graphical interface
python main.py --gui
```

For `GGGAAAUCC` with default settings, the program finds 3 pairs and prints
`(((...)))`. Input is cleaned of whitespace and converted to uppercase; DNA T
is converted to U with a warning. Invalid sequences are reported clearly.

### Command-line options

| Option | Description |
| --- | --- |
| `--seq SEQUENCE` | Fold one sequence given on the command line. |
| `--file PATH` | Read FASTA, JSON, or one sequence per line. |
| `--min-loop N` | Minimum number of unpaired bases inside a pair (default 3). |
| `--no-wobble` | Disallow G-U wobble pairs. |
| `--no-table` | Hide the DP table. |
| `--show-table` | Print the table even for sequences longer than 40 bases. |
| `--no-steps` | Hide traceback steps. |
| `--gui` | Open the graphical interface. |

In JSON cases, `min_loop` must be a non-negative integer and `allow_wobble`
must be `true` or `false`.

## Verify and reproduce

Run the automated tests:

```bash
python -m pytest
```

Run parameter and runtime experiments (results are written to
`experiments/results/`):

```bash
python experiments/run_experiments.py
```

Use `--quick` for a shorter runtime experiment. The included FASTA examples are
in `data/sequences/`.

## Project layout

```text
core/                 Nussinov solver, input validation, result models
data/sequences/       Example RNA sequences in FASTA format
experiments/          Reproducible parameter and runtime experiments
gui/                  Tkinter visualization
tests/                Correctness, validation, and brute-force cross-checks
tools/                Optional mock backend for development
main.py               Command-line entry point
CONTRACT.md           Module interface and algorithm conventions
```

The report and presentation are separate submission deliverables; they are not
stored in this code repository.
