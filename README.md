# Exact Set Cover Benchmark (Python)

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/pimeen-cloud/setcover-20261225-entry/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/pimeen-cloud/setcover-20261225-entry/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty
[u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918):
given a batch of set-cover instances (T up to 64, universe U up to 40,
subsets M up to 64), print the exact minimum number of subsets covering
the universe for each instance, or -1 when some element is in no subset.
Least CPU time among exact entries wins.

## How it works

`main.py` (Python 3 standard library only) solves each instance exactly:

- Subsets become bit masks over the universe. Elements are relabelled by
  increasing degree, so the lowest set bit of the uncovered mask is always
  a least-covered element.
- A lower bound is the best of three: the fewest largest subsets whose
  sizes reach U; a greedy packing of elements no two of which share a
  subset; and a dual weighting of the elements (every subset's total
  weight at most 1) fitted by projected gradient ascent on the packing
  LP and scaled to feasibility, so its sum is a sound bound.
- A depth-first decision search then asks "coverable with k subsets?" for
  k = bound, bound+1, ..., branching on the subsets holding the
  least-covered uncovered element, heaviest new part first. Every node is
  pruned by the size bound, the remaining-weight bound, the packing bound,
  and a memo of uncovered masks already proved uncoverable. The first k
  that succeeds is the exact minimum.

The program reads the batch from the single file in `/input` and writes
answers to the matching file in `/output`, as the grader provides them.
With no `/input` file it reads standard input and writes standard output,
so locally:

```bash
python3 main.py < sample_in.txt
```

## Verification

- All four public examples from the bounty kit reproduce the reference
  outputs byte for byte.
- 3,000 small random instances (U up to 12, M up to 14, including empty
  and duplicate subsets) agree with brute-force enumeration, as do
  hand-picked edge cases (single element, whole-universe subset, 40
  singletons, all-empty subsets, impossible instances).
- Timings on the development machine (best of 5 runs, interpreter start
  included, per-test cap 1.7 s): brief example 29 ms, edge batch 128 ms,
  practice batch 308 ms, large batch 318 ms. A synthetic spec-maximum
  batch (T=64, U=40, M=64, fixed subset sizes 3-8) took 667 ms.

## License

MIT, see `LICENSE`.
