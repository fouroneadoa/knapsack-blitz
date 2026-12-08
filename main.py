"""Exact 0/1 knapsack solver — make.fun "0/1 Knapsack Blitz".

Reads the single batch file in /input, writes one optimal value per case
to /output/<same id>.out. Python 3.13, standard library only.

Method per case (every method exact, never heuristic):
  * drop items heavier than W and zero-value items (they cannot help);
  * if every usable item fits, the answer is the value sum;
  * drop dominated items (some other item is no heavier and no less
    valuable — swapping it in never hurts an optimum) — REMOVED, see
    the per-weight cap below: naive dominance is wrong, because a
    dominated item can still join its dominator in the optimum
    (e.g. (1,100) + (2,99) with W = 3 gives 199, not 100);
  * then the cheapest exact method for what is left: a packed-field
    (SWAR) DP over capacities, a plain DP over capacities, a packed-
    field (SWAR) DP over values, a plain DP over values, or meet-in-
    the-middle. The choice is by measured cost.
"""

import os
from bisect import bisect_right

# Cost model, calibrated on local benchmarks (nanoseconds per unit).
_NS_PER_CELL = 55            # one cell of a slice-comprehension DP
_NS_PER_MITM_FIXED = 4000    # fixed overhead of one meet-in-the-middle
_NS_PER_SUBSET = 300         # one MITM subset, generation+sort+bisect
_MAX_CELLS = 2_000_000       # DP only under the bound the rules guarantee
_MAX_MITM_N = 34


def swar_weight(items, W, total_value):
    """DP over capacities with the dp array packed into one big int.

    Field c holds the best value with total weight at most c. Each field
    is F bits wide; values stay below 2**(F-1) and the top bit of every
    field is a guard bit for the packed max: for fields a, b,
    ((a | H) - (b & ~H)) keeps the guard bit exactly where a >= b, with
    no borrow between fields, so the guard mask expands to a select
    mask and one xor/and/xor picks the element-wise maximum.
    """
    f = total_value.bit_length() + 2
    allbits = (1 << (f * (W + 1))) - 1
    rep = allbits // ((1 << f) - 1)          # 1 in every field
    guard = rep << (f - 1)                   # guard bit of every field
    not_guard = allbits ^ guard
    field_mask = (1 << f) - 1
    shift_guard = f - 1
    dp = 0
    for w, v in items:
        cand = (dp + v * rep) << (w * f)
        diff = (dp | guard) - (cand & not_guard)
        m = diff & guard
        sel = m | (m - (m >> shift_guard))
        dp = (cand ^ ((dp ^ cand) & sel)) & allbits
    return (dp >> (W * f)) & field_mask


def slice_weight(items, W):
    """Plain DP over capacities, list-comprehension inner loop."""
    dp = [0] * (W + 1)
    for w, v in items:
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[W]


def slice_value(items, W, total_value):
    """DP over values: dp[v] = least weight reaching exactly value v."""
    inf = 1 << 62
    dp = [inf] * (total_value + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b + w else b + w for a, b in zip(dp[v:], dp)]
    for val in range(total_value, -1, -1):
        if dp[val] <= W:
            return val
    return 0


def swar_value(items, W, total_value, total_weight, max_weight):
    """DP over values with the dp array packed into one big int.

    Field v holds the least weight reaching exactly value v, or INF
    when unreachable. Same packed-min construction as swar_weight:
    the guard bit of each field marks where dp >= cand, and the select
    mask keeps the smaller. Fields below an item's value are forced
    to INF (they cannot use the item), and field values stay below
    2**(F-1) because INF + max_weight fits there by construction.
    """
    inf = total_weight + 1
    f = (inf + max_weight).bit_length() + 1
    allbits = (1 << (f * (total_value + 1))) - 1
    rep = allbits // ((1 << f) - 1)          # 1 in every field
    guard = rep << (f - 1)                   # guard bit of every field
    not_guard = allbits ^ guard
    field_mask = (1 << f) - 1
    shift_guard = f - 1
    inf_rep = inf * rep
    dp = inf_rep - inf                       # every field INF, field 0 = 0
    for w, v in items:
        s = v * f
        cand = (dp + w * rep) << s
        cand |= inf_rep & ((1 << s) - 1)     # fields below v: INF
        diff = (dp | guard) - (cand & not_guard)
        m = diff & guard
        sel = m | (m - (m >> shift_guard))
        dp = (cand ^ ((dp ^ cand) & (allbits ^ sel))) & allbits
    for val in range(total_value, -1, -1):
        if (dp >> (val * f)) & field_mask <= W:
            return val
    return 0


def meet_in_middle(items, W):
    """Exact meet-in-the-middle for small n (large W and values).

    The left half is pruned to its Pareto frontier (for increasing
    weight, strictly increasing value); any left subset a frontier
    point dominates can never improve the combine.
    """
    n = len(items)
    half = n // 2
    first = items[:half]
    second = items[half:]

    left = [(0, 0)]
    for w, v in first:
        left += [(sw + w, sv + v) for sw, sv in left if sw + w <= W]
    left.sort()
    ws = []
    vs = []
    best_v = -1
    for w, v in left:
        if v > best_v:
            ws.append(w)
            vs.append(v)
            best_v = v

    right = [(0, 0)]
    for w, v in second:
        right += [(sw + w, sv + v) for sw, sv in right if sw + w <= W]
    # ws[0] is 0 (the empty subset), so bisect always finds an index.
    br = bisect_right
    best = 0
    for wb, vb in right:
        tot = vb + vs[br(ws, W - wb) - 1]
        if tot > best:
            best = tot
    return best


def solve_case(items, W, total_value, total_weight, max_weight):
    """Exact optimum for one capped case (items sorted by weight)."""
    n = len(items)
    cells_w = n * W
    cells_v = n * total_value

    # Weight DP: packed-field (SWAR) vs plain slice DP.
    est_w = None
    use_swar_w = False
    if cells_w <= _MAX_CELLS:
        f = total_value.bit_length() + 2
        digits = (W * f) // 30 + 1
        est_swar = n * (digits * 14 + 1400)
        est_slice = cells_w * _NS_PER_CELL
        if est_swar < est_slice:
            est_w, use_swar_w = est_swar, True
        else:
            est_w = est_slice
    # Value DP: packed-field (SWAR) vs plain slice DP.
    est_v = None
    use_swar_v = False
    if cells_v <= _MAX_CELLS:
        fv = (total_weight + 1 + max_weight).bit_length() + 1
        digits_v = ((total_value + 1) * fv) // 30 + 1
        est_swar_v = n * (digits_v * 18 + 1800)
        est_slice_v = cells_v * _NS_PER_CELL
        if est_swar_v < est_slice_v:
            est_v, use_swar_v = est_swar_v, True
        else:
            est_v = est_slice_v
    est_m = None
    if n <= _MAX_MITM_N:
        est_m = _NS_PER_MITM_FIXED + (1 << (n // 2 + 1)) * _NS_PER_SUBSET

    # Cheapest applicable method wins; ties prefer weight DP, then
    # value DP, then meet-in-the-middle.
    if est_w is not None and (est_v is None or est_w <= est_v) \
            and (est_m is None or est_w <= est_m):
        if use_swar_w:
            return swar_weight(items, W, total_value)
        return slice_weight(items, W)
    if est_v is not None and (est_m is None or est_v <= est_m):
        if use_swar_v:
            return swar_value(items, W, total_value, total_weight,
                              max_weight)
        return slice_value(items, W, total_value)
    if est_m is not None:
        return meet_in_middle(items, W)
    # No bound applies (outside the rules' guarantee): fall back to a
    # Pareto-frontier DP, exact but unbounded in the worst case.
    return pareto_dp(items, W)


def pareto_dp(items, W):
    """Exact DP over the Pareto frontier of achievable (weight, value).

    Only a fallback for cases outside the rules' four bounds: a state
    is kept only when no lighter state reaches at least its value.
    """
    states = [(0, 0)]
    for w, v in items:
        new = [(sw + w, sv + v) for sw, sv in states if sw + w <= W]
        merged = sorted(states + new)
        pruned = []
        best_v = -1
        for sw, sv in merged:
            if sv > best_v:
                pruned.append((sw, sv))
                best_v = sv
        states = pruned
    return states[-1][1] if states else 0


def solve_all(nums):
    """Solve every case in the flat int list; return answer strings."""
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n_in, cap = nums[p], nums[p + 1]
        p += 2
        if n_in == 0 or cap == 0:
            p += 2 * n_in
            out.append("0")
            continue
        seg = nums[p:p + 2 * n_in]
        p += 2 * n_in
        items = [(w, v) for w, v in zip(seg[0::2], seg[1::2])
                 if w <= cap and v]
        if not items:
            out.append("0")
            continue
        ws, vs = zip(*items)
        sum_w = sum(ws)
        sum_v = sum(vs)
        if sum_w <= cap:
            out.append(str(sum_v))
            continue
        # Per-weight cap (exact): at most W // w items of weight w can
        # ever be taken together, so keep only the most valuable that
        # many of each weight. (Naive "dominance" pruning is WRONG here:
        # a dominated item can still belong to the optimum together
        # with its dominator, e.g. (1,100) + (2,99) with W = 3.)
        items.sort()
        capped = []
        pw = 0
        pv = 0
        i = 0
        n_items = len(items)
        while i < n_items:
            w = items[i][0]
            j = i
            while j < n_items and items[j][0] == w:
                j += 1
            keep = cap // w
            if keep >= j - i:
                capped.extend(items[i:j])
            else:
                capped.extend(items[j - keep:j])
            i = j
        for w, v in capped:
            pw += w
            pv += v
        items = capped
        if pw <= cap:
            out.append(str(pv))
            continue
        out.append(str(solve_case(items, cap, pv, pw, items[-1][0])))
    return out


def main():
    names = sorted(os.listdir("/input"))
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    answers = solve_all(nums)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
