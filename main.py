"""Exact minimum set cover for a batch of instances, least CPU.

Input (one batch): T, then per instance "U M" and M lines "k e1 ... ek".
Output: one line per instance, the fewest subsets covering all U elements,
or -1 when some element is in no subset.

On the grader the batch is the single file in /input and the answers go to
the matching file in /output; with no /input file the program reads stdin
and writes stdout, as in the brief. Standard library only, no network.

Method per instance:
  * bitmask subsets, duplicates and dominated subsets dropped, elements
    relabelled by ascending degree;
  * a fractional packing (dual) lower bound: weights w_e >= 0 with every
    subset's weight sum <= 1, built by coordinate ascent from several
    starts and improved by swap local search, so ceil(sum w) bounds the
    optimum from below and sum of w over uncovered elements bounds any
    partial cover in the search;
  * a greedy upper bound with redundant-subset pruning and randomized
    restarts (deterministic LCG noise);
  * if the bounds meet, done; otherwise an iterative-deepening decision
    search for a cover of lb, lb+1, ... subsets: branch on a low-degree
    uncovered element (fewest candidates among the first few), sibling
    branches exclude earlier candidates, candidates ordered by covered
    weight, forward checking with viable subsets when the overlap slack
    is tight.
"""
import math
import os
import sys
from operator import itemgetter

sys.setrecursionlimit(10000)


def solve_one(U, masks_in):
    full = (1 << U) - 1
    union = 0
    seen = set()
    uniq = []
    for m in masks_in:
        union |= m
        if m and m not in seen:
            seen.add(m)
            uniq.append(m)
    if union != full:
        return -1
    if full in seen:
        return 1
    # Drop dominated subsets: if a is a proper subset of b, a is never
    # needed (replace it by b in any cover).
    uniq.sort(key=int.bit_count, reverse=True)
    masks = []
    sizes = []
    for m in uniq:
        s = m.bit_count()
        for k, ks in zip(masks, sizes):
            if ks > s and m & ~k == 0:
                break
        else:
            masks.append(m)
            sizes.append(s)
    M = len(masks)
    max_size = sizes[0]

    # Relabel elements by ascending degree: the lowest uncovered bit is
    # then a most-constrained element.
    deg0 = [0] * U
    elems0 = []
    for m in masks:
        els = []
        x = m
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            deg0[e] += 1
            els.append(e)
            x ^= lsb
        elems0.append(els)
    relabel = [0] * U
    for new, old in enumerate(sorted(range(U), key=lambda e: deg0[e])):
        relabel[old] = new
    elems_of = [[relabel[e] for e in els] for els in elems0]
    masks = []
    for els in elems_of:
        m = 0
        for e in els:
            m |= 1 << e
        masks.append(m)
    elem_subs = [0] * U
    subs_of = [[] for _ in range(U)]
    for i, els in enumerate(elems_of):
        bit = 1 << i
        for e in els:
            elem_subs[e] |= bit
            subs_of[e].append(i)
    degrees = [len(s) for s in subs_of]

    # Dual weights by coordinate ascent: raise each w_e until some subset
    # containing e is tight. Feasibility (subset weight sums <= 1) is
    # preserved, so sum(w) is a lower bound on any cover.
    getters = [
        itemgetter(*els) if len(els) > 1 else (lambda w, e=els[0]: (w[e],))
        for els in elems_of
    ]

    def ascent(order, w):
        w = w[:]
        slack = [1.0 - sum(g(w)) for g in getters]
        for e in order:
            d = min(map(slack.__getitem__, subs_of[e]))
            if d > 1e-12:
                w[e] += d
                for i in subs_of[e]:
                    slack[i] -= d
        return w

    order_deg = list(range(U))
    starts = [[1.0 / max_size] * U]
    for power in (0.5, 1.0):
        w0 = [1.0 / (degrees[e] ** power) for e in range(U)]
        mx = max(sum(g(w0)) for g in getters)
        starts.append([x / mx for x in w0])
    best_w = None
    best_sum = -1.0
    for s0 in starts:
        for o in (order_deg, order_deg[::-1]):
            w = ascent(o, s0)
            sm = sum(w)
            if sm > best_sum:
                best_sum = sm
                best_w = w
    lb = math.ceil(best_sum - 1e-9)

    # Greedy upper bound, pruned of redundant subsets, with randomized
    # restarts. Noise scores come from a fixed LCG: deterministic output.
    def greedy(scores):
        unc = full
        chosen = []
        while unc:
            best = 0
            best_score = -1
            for i, m in enumerate(masks):
                score = (m & unc).bit_count() * 4 + scores[i]
                if score > best_score:
                    best_score = score
                    best = i
            chosen.append(best)
            unc &= ~masks[best]
        counts = [0] * U
        for i in chosen:
            for e in elems_of[i]:
                counts[e] += 1
        kept = 0
        for i in reversed(chosen):
            els = elems_of[i]
            if all(counts[e] >= 2 for e in els):
                for e in els:
                    counts[e] -= 1
            else:
                kept += 1
        return kept

    ub = greedy([0] * M)
    if lb >= ub:
        return ub
    for run in range(16 if ub - lb == 1 else 8):
        state = 12345 + run * 99991
        scores = []
        for _ in range(M):
            state = (state * 6364136223846793005 + 1442695040888963407) & (
                (1 << 64) - 1
            )
            scores.append(state >> 62)
        cand_ub = greedy(scores)
        if cand_ub < ub:
            ub = cand_ub
            if ub <= lb:
                return ub

    # Swap local search on the dual weights: zero one weight, re-ascend,
    # keep the change when the bound improves. Two rounds cut the search
    # tree by roughly an eighth on the practice batches; stops as soon as
    # the bound proves the greedy cover optimal or a round gains nothing.
    for _ in range(2):
        if best_sum > ub - 1:
            break
        improved = False
        for e0 in range(U):
            w2 = best_w[:]
            w2[e0] = 0.0
            o = [e for e in order_deg if e != e0] + [e0]
            w2 = ascent(o, w2)
            sm = sum(w2)
            if sm > best_sum + 1e-9:
                best_sum = sm
                best_w = w2
                improved = True
                if best_sum > ub - 1:
                    break
        if not improved:
            break
    w = best_w
    lb = math.ceil(best_sum - 1e-9)
    if lb >= ub:
        return ub

    cand_list = [sorted(subs_of[e], key=lambda i: -sizes[i]) for e in range(U)]

    def dfs(unc, excluded, budget, wsum):
        if not unc:
            return True
        if budget == 0 or wsum > budget + 1e-9:
            return False
        pop = unc.bit_count()
        if pop > budget * max_size:
            return False
        # A subset used in a budget-cover must gain at least this many
        # new elements (the remaining budget-1 subsets gain at most
        # max_size each).
        need = pop - (budget - 1) * max_size
        if need >= max_size - 1 and budget > 1:
            # Tight overlap slack: forward-check with viable subsets.
            viable = 0
            gains = [0] * M
            for i in range(M):
                if not (excluded >> i) & 1:
                    g = (masks[i] & unc).bit_count()
                    gains[i] = g
                    if g >= need and g:
                        viable |= 1 << i
            best_e = -1
            best_cnt = 100
            x = unc
            while x:
                lsb = x & -x
                e = lsb.bit_length() - 1
                x ^= lsb
                cnt = (elem_subs[e] & viable).bit_count()
                if cnt == 0:
                    return False
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_e = e
            cands = [i for i in cand_list[best_e] if (viable >> i) & 1]
        else:
            # Branch on the uncovered element with the fewest candidates
            # among the first few (lowest degree first, by relabelling).
            best_e = (unc & -unc).bit_length() - 1
            best_cnt = (elem_subs[best_e] & ~excluded).bit_count()
            x = unc & (unc - 1)
            scanned = 1
            while x and scanned < 8 and best_cnt > 1:
                lsb = x & -x
                e = lsb.bit_length() - 1
                x ^= lsb
                scanned += 1
                cnt = (elem_subs[e] & ~excluded).bit_count()
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_e = e
            cands = [
                i
                for i in cand_list[best_e]
                if not (excluded >> i) & 1
                and (masks[i] & unc).bit_count() >= need
            ]
            if not cands:
                return False
        if budget == 1:
            for i in cands:
                if masks[i] & unc == unc:
                    return True
            return False
        # Order candidates by covered dual weight; drop any whose weight
        # gain cannot meet the bound (child wsum would exceed budget-1).
        scored = []
        for i in cands:
            gw = 0.0
            g = masks[i] & unc
            while g:
                lsb = g & -g
                gw += w[lsb.bit_length() - 1]
                g ^= lsb
            if gw >= wsum - budget + 1 - 1e-9:
                scored.append((-gw, i))
        scored.sort()
        excl = excluded
        for neg_gw, i in scored:
            if dfs(unc & ~masks[i], excl, budget - 1, wsum + neg_gw):
                return True
            excl |= 1 << i
        return False

    for k in range(lb, ub):
        if dfs(full, 0, k, best_sum):
            return k
    return ub


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = sorted(os.listdir("/input"))
    except OSError:
        names = []
    names = [n for n in names if n.endswith(".in")] or names
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve(data)
        out_name = name[:-2] + "out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
