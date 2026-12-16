# Nonogram Blitz Exact Solver

[![make.fun · u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83](https://make.fun/badge/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83.svg)](https://make.fun/bounty/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83)
[![rank](https://make.fun/badge/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83/Past-Tang/algo-nonogram-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83)
[![reward](https://make.fun/badge/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83/Past-Tang/algo-nonogram-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83)

Pure Python 3.13 exact solver for [Nonogram Blitz: Fastest Exact Solver Wins](https://make.fun/bounty/u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83) on [make.fun](https://make.fun/?ref=e6t2yqk1&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-nonogram-blitz-fastest-exact-solver-wins-5ac70d83).

## Architecture

- **Single-file, standard library only** (`main.py`, preloaded `os` module only, raw fd I/O + `os._exit(0)`).
- **Exact Transposed `M`-Bit Line-Pattern Bitsets**: For `1 <= R, C <= 15`, every line has at most `C(12, 4) = 495` valid run placements. Each line's surviving placements are stored as a single `M`-bit Python integer with precomputed cell incidence masks `has1[j]` and `has0[j]`, eliminating all DP loops during search.
- **Reversed-Lane Single-Pass DP Bitset Construction**: Builds `has1`/`has0` directly in `O(k * L)` big-int lane shifts (with `k == 0`, `k == 1`, and branchless unconstrained fast paths plus row-before-column forced propagation and per-puzzle clue caching), avoiding `O(M * L)` per-pattern enumeration.
- **Conflict-Directed Constraint-Density Orthogonal Search**: Selects the line minimizing `dom_count / (wdeg * unk_count^2)`, intersects with the tightest orthogonal line in `O(R + C)` time, orders binary guesses by Bayes-posterior survival product, and uses lazy second-branch iterative DFS.

## Usage

Reads the single `.in` puzzle file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes `<id>.out` to `MAKEFUN_OUTPUT_DIR` (default `/output`):

```bash
python3.13 -P -s main.py
```

## License

MIT — see [LICENSE](LICENSE).
