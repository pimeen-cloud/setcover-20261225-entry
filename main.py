"""Exact minimum set cover for batches of small instances.

Per instance (universe U <= 40, subsets M <= 64):

* Subsets become bit masks over the universe; one Python int holds a
  whole subset.  Elements are relabelled by increasing degree (how
  many subsets hold them), so the lowest set bit of the still
  uncovered mask is always a least-covered element -- the cheapest
  element to branch on, and a good first pick for a packing bound.

* A lower bound is the best of three: the fewest largest subsets
  whose sizes reach U; a greedy packing (elements no two of which
  share a subset each need their own subset); and a dual weighting
  of the elements in which every subset's total weight is at most 1,
  so the weight sum bounds any cover from below.  The weights are
  fitted by projected gradient ascent on that packing LP: repeatedly
  nudge every weight up, then project back by trimming any subset
  whose load passes 1, and finally scale to feasibility.  Any
  feasible weighting gives a valid bound, however it was fitted.

* Then a depth-first decision search asks "coverable with k
  subsets?" for k = bound, bound+1, ...  It branches on the subsets
  holding the least-covered uncovered element, trying first those
  covering the most new weight, and prunes at every node with the
  size bound (k subsets cover at most the sum of the k largest
  sizes), the weight bound (the uncovered weight must fit in k
  subsets of weight at most 1 each), the packing bound, and a memo
  of uncovered masks already proved uncoverable with a given k.
  The first k that succeeds is the exact minimum, so no greedy
  upper bound is ever needed.

Input is the batch file the grader places in /input (one file), and
the answers go to the matching file in /output.  With no /input file
the batch is read from standard input and answers written to
standard output, which is handy for local checks.
"""

import os
import sys


def dual_weights(universe, masks, holding, sizes):
    """Feasible element weights with a large sum (a cover lower bound).

    Projected gradient ascent on: maximise sum(w) subject to every
    subset's weight load at most 1 and w >= 0.  The projection is
    approximated by cyclically trimming overloaded subsets; a final
    scaling makes the result exactly feasible, so the returned total
    is a sound lower bound regardless of convergence.
    """
    set_elements = []
    for mask in masks:
        elements = []
        rest = mask
        while rest:
            low = rest & -rest
            elements.append(low.bit_length() - 1)
            rest ^= low
        set_elements.append(elements)
    # Start from the inverse average size of the subsets holding
    # each element: already near-feasible on regular instances.
    weight = []
    for element in range(universe):
        holders = holding[element]
        average = sum(sizes[i] for i in holders) / len(holders)
        weight.append(1.0 / average)
    step = 0.5 / universe
    for _ in range(30):
        weight = [value + step for value in weight]
        for elements in set_elements:
            load = 0.0
            for element in elements:
                load += weight[element]
            if load > 1.0:
                cut = (load - 1.0) / len(elements)
                for element in elements:
                    weight[element] -= cut
        weight = [value if value > 0.0 else 0.0 for value in weight]
    worst = 0.0
    for elements in set_elements:
        load = sum(weight[element] for element in elements)
        if load > worst:
            worst = load
    if worst > 0.0:
        weight = [value / worst for value in weight]
    return weight, sum(weight)


def solve_instance(universe, masks):
    """Exact minimum cover size, or -1 when some element is uncovered."""
    full = (1 << universe) - 1
    union = 0
    for mask in masks:
        union |= mask
    if union != full:
        return -1
    masks = [mask for mask in set(masks) if mask]
    if full in masks:
        return 1

    # Relabel elements by increasing degree.
    degree = [0] * universe
    for mask in masks:
        rest = mask
        while rest:
            low = rest & -rest
            degree[low.bit_length() - 1] += 1
            rest ^= low
    order = sorted(range(universe), key=degree.__getitem__)
    new_bit = [0] * universe
    for rank, element in enumerate(order):
        new_bit[element] = 1 << rank
    relabelled = []
    for mask in masks:
        moved = 0
        rest = mask
        while rest:
            low = rest & -rest
            moved |= new_bit[low.bit_length() - 1]
            rest ^= low
        relabelled.append(moved)
    masks = relabelled
    masks.sort(key=int.bit_count, reverse=True)
    sizes = [mask.bit_count() for mask in masks]

    # prefix[k]: most elements k subsets can cover, ignoring overlap.
    prefix = [0]
    for size in sizes:
        prefix.append(prefix[-1] + size)

    # Per element: indices of subsets holding it, and the union of
    # those subsets (its neighbourhood, for the packing bound).
    holding = [[] for _ in range(universe)]
    neighbour = [0] * universe
    for index, mask in enumerate(masks):
        rest = mask
        while rest:
            low = rest & -rest
            element = low.bit_length() - 1
            holding[element].append(index)
            neighbour[element] |= mask
            rest ^= low
    neighbour_of_bit = {1 << e: neighbour[e] for e in range(universe)}
    candidates = [tuple(masks[i] for i in holding[e]) for e in range(universe)]

    # Lower bounds: largest sizes, then greedy packing.
    bound = 1
    while prefix[bound] < universe:
        bound += 1
    rest = full
    packing = 0
    while rest:
        packing += 1
        rest &= ~neighbour_of_bit[rest & -rest]
    if packing > bound:
        bound = packing

    # Dual weighting bound (skipped on tiny instances, where the
    # search is already trivial and uniform weights suffice).
    if universe >= 16 and len(masks) >= 16:
        weight, total_weight = dual_weights(universe, masks, holding, sizes)
    else:
        weight = [1.0 / sizes[0]] * universe
        total_weight = universe / sizes[0]
    dual_bound = int(total_weight - 1e-9)
    if total_weight - dual_bound > 1e-9:
        dual_bound += 1
    if dual_bound > bound:
        bound = dual_bound

    failed = {}  # uncovered mask -> largest k proved uncoverable

    def coverable(uncovered, k, remaining_weight):
        if not uncovered:
            return True
        count = uncovered.bit_count()
        if count > prefix[k] or remaining_weight > k + 1e-9:
            return False
        element = (uncovered & -uncovered).bit_length() - 1
        if k == 1:
            for mask in candidates[element]:
                if mask & uncovered == uncovered:
                    return True
            return False
        if failed.get(uncovered, -1) >= k:
            return False
        # Packing bound at this node.
        rest = uncovered
        picked = 0
        while rest:
            picked += 1
            if picked > k:
                failed[uncovered] = k
                return False
            rest &= ~neighbour_of_bit[rest & -rest]
        # Branch on subsets holding the least-covered uncovered
        # element.  A pick must add at least `need` new elements and
        # `need_weight` new weight, or the rest cannot fit in k-1
        # subsets; try the heaviest new part first.
        need = count - prefix[k - 1]
        need_weight = remaining_weight - (k - 1)
        options = []
        seen = set()
        for mask in candidates[element]:
            fresh = mask & uncovered
            gain = fresh.bit_count()
            if gain < need or fresh in seen:
                continue
            seen.add(fresh)
            fresh_weight = 0.0
            rest = fresh
            while rest:
                low = rest & -rest
                fresh_weight += weight[low.bit_length() - 1]
                rest ^= low
            if fresh_weight < need_weight - 1e-9:
                continue
            options.append((fresh_weight + 0.01 * gain, fresh_weight, fresh))
        if len(options) > 1:
            options.sort(reverse=True)
        for _, fresh_weight, fresh in options:
            if coverable(uncovered ^ fresh, k - 1,
                         remaining_weight - fresh_weight):
                return True
        failed[uncovered] = k
        return False

    k = bound
    while not coverable(full, k, total_weight):
        k += 1
    return k


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        universe = numbers[pos]
        subsets = numbers[pos + 1]
        pos += 2
        masks = []
        for _ in range(subsets):
            take = numbers[pos]
            pos += 1
            mask = 0
            for element in numbers[pos:pos + take]:
                mask |= 1 << element
            pos += take
            masks.append(mask)
        answers.append(str(solve_instance(universe, masks)))
    return "\n".join(answers) + "\n"


def main():
    names = []
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "rb") as handle:
            data = handle.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as handle:
            handle.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
