"""Exact minimum set cover, least CPU.

Subsets are Python integer bitmasks.  Each instance is reduced first
(duplicate and dominated subsets dropped, redundant elements removed),
bounded above by a greedy cover and below by a ceiling bound, a
packing bound and a primal-dual fractional-packing bound, then solved
by iterative deepening: a depth-first
decision search "can the remaining elements be covered with k subsets?"
for k = lower bound, lower bound + 1, ...  The search branches on the
uncovered element with the fewest covering subsets, tries those subsets
in decreasing gain order with disjoint branching (later branches exclude
the subsets tried before them), forces essential elements, prunes with
the packing bound, and memoises failures.
"""

import math
import os


def solve_instance(universe_size, raw_masks):
    full = (1 << universe_size) - 1
    masks = sorted(set(m for m in raw_masks if m), key=int.bit_count, reverse=True)
    if not masks:
        return -1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if masks[0] == full:
        return 1

    # Drop dominated subsets (contained in another subset).
    kept = []
    for m in masks:
        for other in kept:
            if m & other == m:
                break
        else:
            kept.append(m)
    masks = kept

    # support[e] = bitmask of subsets containing e.
    support = [0] * universe_size
    for j, m in enumerate(masks):
        b = m
        while b:
            bit = b & -b
            support[bit.bit_length() - 1] |= 1 << j
            b ^= bit

    # Element a is redundant if every subset containing some other
    # element b also contains a: covering b then covers a for free.
    redundant = 0
    for a in range(universe_size):
        sa = support[a]
        for b in range(universe_size):
            if a != b:
                sb = support[b]
                if sa & sb == sb and (sa != sb or a > b):
                    redundant |= 1 << a
                    break
    universe = full & ~redundant
    if not universe:
        return 1

    masks = sorted(
        set(m & universe for m in masks if m & universe),
        key=int.bit_count,
        reverse=True,
    )
    kept = []
    for m in masks:
        for other in kept:
            if m & other == m:
                break
        else:
            kept.append(m)
    masks = kept

    covering = [0] * universe_size
    for j, m in enumerate(masks):
        b = m
        while b:
            bit = b & -b
            covering[bit.bit_length() - 1] |= 1 << j
            b ^= bit

    # conflict[e] = elements sharing a subset with e (packing bound).
    conflict = [0] * universe_size
    elements = []
    b = universe
    while b:
        bit = b & -b
        e = bit.bit_length() - 1
        elements.append(e)
        c = 0
        cov = covering[e]
        while cov:
            cbit = cov & -cov
            c |= masks[cbit.bit_length() - 1]
            cov ^= cbit
        conflict[e] = c
        b ^= bit
    elements.sort(key=lambda e: covering[e].bit_count())
    pack_order = [(1 << e, conflict[e]) for e in elements]

    max_size = masks[0].bit_count()

    # Greedy upper bound.
    uncovered = universe
    greedy = 0
    while uncovered:
        best = 0
        best_gain = 0
        for m in masks:
            gain = (m & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best = m
        uncovered &= ~best
        greedy += 1

    def packing(rem, limit, pack_order=pack_order):
        blocked = 0
        count = 0
        for bit, conf in pack_order:
            if rem & bit and not blocked & bit:
                count += 1
                if count > limit:
                    return count
                blocked |= conf
        return count

    lower = (universe.bit_count() + max_size - 1) // max_size
    packed = packing(universe, greedy)
    if packed > lower:
        lower = packed
    if lower >= greedy:
        return greedy

    # Primal-dual fractional packing bound: raise element weights at
    # rate 1/degree until a subset's weight reaches 1, freeze its
    # elements, repeat.  The weights are a fractional packing, so any
    # cover needs at least their total weight in subsets.
    elems = []
    for m in masks:
        es = []
        b = m
        while b:
            bit = b & -b
            es.append(bit.bit_length() - 1)
            b ^= bit
        elems.append(es)
    rate = [0.0] * universe_size
    for e in elements:
        rate[e] = 1.0 / covering[e].bit_count()
    weight = [0.0] * universe_size
    load = [0.0] * len(masks)
    rate_sum = [sum(rate[e] for e in es) for es in elems]
    remaining = universe
    while remaining:
        best = -1
        best_dt = 1e18
        for j in range(len(masks)):
            r = rate_sum[j]
            if r > 1e-15:
                dt = (1.0 - load[j]) / r
                if dt < best_dt:
                    best_dt = dt
                    best = j
        if best < 0:
            break
        b = remaining
        while b:
            bit = b & -b
            e = bit.bit_length() - 1
            weight[e] += rate[e] * best_dt
            b ^= bit
        for j in range(len(masks)):
            load[j] += best_dt * rate_sum[j]
        for e in elems[best]:
            if remaining >> e & 1:
                remaining &= ~(1 << e)
                cov = covering[e]
                while cov:
                    bit = cov & -cov
                    rate_sum[bit.bit_length() - 1] -= rate[e]
                    cov ^= bit
    pd_bound = math.ceil(sum(weight[e] for e in elements) - 1e-9)
    if pd_bound > lower:
        lower = pd_bound
        if lower >= greedy:
            return greedy

    failed = {}

    def search(rem, excluded, slots, masks=masks, covering=covering, max_size=max_size, failed=failed, packing=packing):
        while True:
            if not rem:
                return True
            if slots <= 0:
                return False
            if (rem.bit_count() + max_size - 1) // max_size > slots:
                return False
            if packing(rem, slots) > slots:
                return False
            # Branch element: fewest available covering subsets;
            # a single available subset is forced.
            best_avail = 0
            best_len = 999
            forced = -1
            b = rem
            while b:
                bit = b & -b
                avail = covering[bit.bit_length() - 1] & ~excluded
                length = avail.bit_count()
                if length == 0:
                    return False
                if length == 1:
                    forced = avail.bit_length() - 1
                    break
                if length < best_len:
                    best_len = length
                    best_avail = avail
                b ^= bit
            if forced < 0:
                break
            rem &= ~masks[forced]
            slots -= 1

        key = (rem, excluded)
        if failed.get(key, -1) >= slots:
            return False

        choices = []
        avail = best_avail
        while avail:
            bit = avail & -avail
            j = bit.bit_length() - 1
            new_mask = masks[j] & rem
            choices.append((new_mask.bit_count(), j, new_mask))
            avail ^= bit
        choices.sort(reverse=True)

        tried = []
        excl = excluded
        for gain, j, new_mask in choices:
            dominated = False
            for other in tried:
                if new_mask & other == new_mask:
                    dominated = True
                    break
            if not dominated:
                tried.append(new_mask)
                if search(rem & ~new_mask, excl, slots - 1):
                    return True
            excl |= 1 << j

        if failed.get(key, -1) < slots:
            failed[key] = slots
        return False

    for count in range(lower, greedy):
        if search(universe, 0, count):
            return count
    return greedy


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    input_name = next(name for name in os.listdir(input_dir) if name.endswith(".in"))
    with open(os.path.join(input_dir, input_name), "rb") as source:
        values = list(map(int, source.read().split()))

    position = 1
    answers = []
    for _ in range(values[0]):
        universe_size = values[position]
        subset_count = values[position + 1]
        position += 2
        masks = []
        for _ in range(subset_count):
            size = values[position]
            position += 1
            mask = 0
            for _ in range(size):
                mask |= 1 << values[position]
                position += 1
            masks.append(mask)
        answers.append(str(solve_instance(universe_size, masks)))

    output_name = input_name[:-3] + ".out"
    with open(
        os.path.join(output_dir, output_name), "w", encoding="ascii", newline="\n"
    ) as destination:
        destination.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
