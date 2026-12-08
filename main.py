import os
import sys
from bisect import bisect_right
from functools import cmp_to_key

# Packed-DP limb patterns, cached by (dimension, limb width): the small-case
# suites repeat the same shapes hundreds of times.
_patterns = {}


def _pattern(dim, L):
    key = (dim, L)
    pat = _patterns.get(key)
    if pat is None:
        ones = ((1 << (L * dim)) - 1) // ((1 << L) - 1)
        pat = (ones, ones << (L - 1), (1 << L) - 1, (1 << (L * dim)) - 1)
        _patterns[key] = pat
    return pat


def swar_capacity(items, W, total_v):
    # dp packed into one big int: limb c (L bits) = best value with weight
    # at most c. L leaves a guard bit above every possible value, so the
    # per-limb compare never borrows into the neighbouring limb. Adding
    # v * ones before the shift keeps the low limbs at 0, as they must be.
    L = total_v.bit_length() + 1
    ones, high, limb, mask_all = _pattern(W + 1, L)
    dp = 0
    for w, v in items:
        cand = ((dp + v * ones) << (w * L)) & mask_all
        diff = (dp | high) - cand
        m = ((diff >> (L - 1)) & ones) * limb
        dp = cand ^ ((dp ^ cand) & m)
    return (dp >> (W * L)) & limb


def swar_value(items, W, total_v):
    # dp packed into one big int: limb x = least weight achieving value x,
    # or W + 1 when unreachable. Candidate limbs stay below 2**(L-1)
    # because dp <= W + 1 and every weight is at most W.
    L = (2 * W + 1).bit_length() + 1
    ones, high, limb, mask_all = _pattern(total_v + 1, L)
    inf = W + 1
    dp = inf * ones - inf
    low_masks = {}
    for w, v in items:
        # Low limbs of the shifted candidate must read as unreachable,
        # not as weight 0, so fill them with all-ones limbs.
        low = low_masks.get(v)
        if low is None:
            low = low_masks[v] = (1 << (v * L)) - 1
        cand = (((dp + w * ones) << (v * L)) | low) & mask_all
        diff = (cand | high) - dp
        m = ((diff >> (L - 1)) & ones) * limb
        dp = cand ^ ((dp ^ cand) & m)
    best = 0
    x = 0
    while dp:
        if dp & limb <= W:
            best = x
        dp >>= L
        x += 1
    return best


def branch_and_bound(items, W, budget):
    # Exact DFS in density order with the fractional-knapsack bound.
    # Returns None if the deterministic node budget runs out, so the
    # caller can fall back to a packed DP. The bound is computed in
    # exact integer arithmetic (floored), and the density order is
    # verified exactly after the float sort, so pruning is safe.
    it = sorted(items, key=lambda x: x[1] / x[0], reverse=True)
    swaps = 0
    for i in range(1, len(it)):
        while i > 0 and it[i][1] * it[i - 1][0] > it[i - 1][1] * it[i][0]:
            it[i], it[i - 1] = it[i - 1], it[i]
            i -= 1
            swaps += 1
        if swaps > 8 * len(it):
            # Densities too close for float order to be nearly exact;
            # redo the sort with exact comparisons.
            it.sort(key=cmp_to_key(
                lambda a, b: (b[1] * a[0] > a[1] * b[0])
                - (b[1] * a[0] < a[1] * b[0])))
            break
    n = len(it)
    ws = [w for w, v in it]
    vs = [v for w, v in it]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    room = W
    best = 0
    for w, v in it:
        if w <= room:
            room -= w
            best += v
    stack = [(0, W, 0)]
    nodes = 0
    while stack:
        i, room, val = stack.pop()
        nodes += 1
        if nodes > budget:
            return None
        j = bisect_right(pw, pw[i] + room, i, n + 1) - 1
        bound = val + pv[j] - pv[i]
        if j < n:
            bound += vs[j] * (room - pw[j] + pw[i]) // ws[j]
        if bound <= best:
            continue
        if i == n:
            best = val
            continue
        stack.append((i + 1, room, val))
        if ws[i] <= room:
            stack.append((i + 1, room - ws[i], val + vs[i]))
    return best


def meet_in_middle(items, W):
    # Subsets encoded as single ints: weight in the high bits, inverted
    # value in the low 35 (total value is below 2**35 when n <= 30), so
    # sorting orders by weight ascending, then value descending.
    M = (1 << 35) - 1
    half = len(items) // 2
    left = [M]
    for wi, vi in items[:half]:
        d = (wi << 35) - vi
        left += [k + d for k in left if (k >> 35) + wi <= W]
    right = [M]
    for wi, vi in items[half:]:
        d = (wi << 35) - vi
        right += [k + d for k in right if (k >> 35) + wi <= W]
    left.sort()
    weights = []
    values = []
    best_v = -1
    for k in left:
        v = M - (k & M)
        if v > best_v:
            weights.append(k >> 35)
            values.append(v)
            best_v = v
    best = 0
    for k in right:
        cand = M - (k & M) + values[bisect_right(weights, W - (k >> 35)) - 1]
        if cand > best:
            best = cand
    return best


def solve_case(nums, p):
    n = nums[p]
    W = nums[p + 1]
    p += 2
    ws = nums[p:p + 2 * n:2]
    vs = nums[p + 1:p + 2 * n:2]
    p += 2 * n
    if n == 0 or W == 0:
        return 0, p
    if sum(ws) <= W:
        return sum(vs), p
    items = [(w, v) for w, v in zip(ws, vs) if w <= W and v]
    if not items:
        return 0, p
    total_w = sum(w for w, v in items)
    total_v = sum(v for w, v in items)
    if total_w <= W:
        return total_v, p
    # Many items sharing a weight: only the W//w most valuable of each
    # weight can ever be taken together.
    if len(items) > 8 * W:
        groups = {}
        for w, v in items:
            groups.setdefault(w, []).append(v)
        items = []
        for w, group in groups.items():
            group.sort(reverse=True)
            items += [(w, v) for v in group[:W // w]]
        total_w = sum(w for w, v in items)
        total_v = sum(v for w, v in items)
        if total_w <= W:
            return total_v, p
    cap_cost = len(items) * (W + 1) * (total_v.bit_length() + 1)
    val_cost = len(items) * (total_v + 1) * ((2 * W + 1).bit_length() + 1)
    best_cost = cap_cost if cap_cost <= val_cost else val_cost
    if len(items) <= 30 and best_cost > 4000000:
        ans = branch_and_bound(items, W, 150000)
        if ans is None:
            ans = meet_in_middle(items, W)
        return ans, p
    if best_cost > 250000 and len(items) <= 2000:
        ans = branch_and_bound(items, W, min(20000, best_cost // 3000))
        if ans is not None:
            return ans, p
    if cap_cost <= val_cost:
        return swar_capacity(items, W, total_v), p
    # Many items sharing a value: only the lightest ones whose combined
    # weight fits can ever be taken together.
    if len(items) > 8 * total_v:
        groups = {}
        for w, v in items:
            groups.setdefault(v, []).append(w)
        items = []
        for v, group in groups.items():
            group.sort()
            room = W
            for w in group:
                if w > room:
                    break
                room -= w
                items.append((w, v))
        total_w = sum(w for w, v in items)
        total_v = sum(v for w, v in items)
        if total_w <= W:
            return total_v, p
    return swar_value(items, W, total_v), p


def main():
    if len(sys.argv) > 2:
        src, dst = sys.argv[1], sys.argv[2]
    else:
        name = os.listdir("/input")[0]
        src = "/input/" + name
        dst = "/output/" + name.rsplit(".", 1)[0] + ".out"
    with open(src, "rb") as f:
        nums = list(map(int, f.read().split()))
    answers = []
    p = 1
    for _ in range(nums[0]):
        ans, p = solve_case(nums, p)
        answers.append(str(ans))
    with open(dst, "w") as f:
        f.write("\n".join(answers) + "\n")


main()
