import gc
import math
import os
import sys
from functools import reduce
from itertools import accumulate
from operator import itemgetter, or_

POW = [1 << i for i in range(41)]


class _Abort(Exception):
    pass


def _lp_weights(n, sub_elems, elem_get, max_iter=400):
    """Dual simplex for the fractional cover LP.

    Returns (weights, bound): weights are feasible for the fractional
    packing LP (clipped and scaled), bound is their sum. Every iterate
    gives a valid bound, so an iteration cap is safe.
    """
    M = len(sub_elems)
    Binv = [[-1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    basis = [M + e for e in range(n)]
    inbasis = [False] * (M + n)
    for b in basis:
        inbasis[b] = True
    best_w = [0.0] * n
    best_bound = 0.0
    for _ in range(max_iter):
        xb = [sum(row) for row in Binv]
        r = -1
        worst = -1e-9
        for i, v in enumerate(xb):
            if v < worst:
                worst = v
                r = i
        pi = [0.0] * n
        for i, b in enumerate(basis):
            if b < M:
                row = Binv[i]
                pi = [a + bb for a, bb in zip(pi, row)]
        w = [v if v > 0.0 else 0.0 for v in pi]
        sw = sum(w)
        if sw > 0:
            mx = 1.0
            for es in sub_elems:
                load = sum(map(w.__getitem__, es))
                if load > mx:
                    mx = load
            bound = sw / mx
            if bound > best_bound:
                best_bound = bound
                best_w = [v / mx for v in w]
        if r < 0:
            break
        brow = Binv[r]
        enter = -1
        best_ratio = None
        for idx, es in enumerate(sub_elems):
            if inbasis[idx] or not es:
                continue
            alpha = sum(map(brow.__getitem__, es))
            if alpha < -1e-11:
                rc = 1.0 - sum(map(pi.__getitem__, es))
                ratio = rc / -alpha
                if best_ratio is None or ratio < best_ratio - 1e-12:
                    best_ratio = ratio
                    enter = idx
        for e in range(n):
            if inbasis[M + e]:
                continue
            alpha = -brow[e]
            if alpha < -1e-11:
                ratio = pi[e] / -alpha
                if best_ratio is None or ratio < best_ratio - 1e-12:
                    best_ratio = ratio
                    enter = M + e
        if enter < 0:
            break
        if enter < M:
            es = sub_elems[enter]
            col = [sum(map(row.__getitem__, es)) for row in Binv]
        else:
            e = enter - M
            col = [-row[e] for row in Binv]
        piv = col[r]
        prow = [v / piv for v in Binv[r]]
        for i in range(n):
            if i != r and col[i] != 0.0:
                f = col[i]
                Binv[i] = [a - f * bb for a, bb in zip(Binv[i], prow)]
        Binv[r] = prow
        inbasis[basis[r]] = False
        basis[r] = enter
        inbasis[enter] = True
    return best_w, best_bound


def solve(U, masks_in):
    """Exact minimum set cover size, or -1 if uncoverable."""
    full = (1 << U) - 1
    uni = 0
    for s in masks_in:
        uni |= s
    if uni != full:
        return -1
    masks = list({s for s in masks_in if s})
    if full in masks:
        return 1
    forced = 0
    # Drop dominated subsets (a subset of another is never needed).
    masks.sort(key=int.bit_count, reverse=True)
    kept = []
    kept_sz = []
    for s in masks:
        sc = s.bit_count()
        dom = False
        for t, tc in zip(kept, kept_sz):
            if tc <= sc:
                break
            if s | t == t:
                dom = True
                break
        if not dom:
            kept.append(s)
            kept_sz.append(sc)
    masks = kept
    # Essential subsets: an element in exactly one subset forces it.
    freq = None
    while True:
        freq = [0] * U
        last = [-1] * U
        for idx, s in enumerate(masks):
            m = s
            while m:
                b = m & -m
                e = b.bit_length() - 1
                freq[e] += 1
                last[e] = idx
                m ^= b
        ess = {last[e] for e in range(U)
               if freq[e] == 1 and (full >> e) & 1}
        if not ess:
            break
        forced += len(ess)
        covered = 0
        for idx in ess:
            covered |= masks[idx]
        if covered & full == full:
            return forced
        masks = list(dict.fromkeys(
            [s & ~covered for i, s in enumerate(masks)
             if i not in ess and s & ~covered]))
        full &= ~covered
        freq = None
    if full == 0:
        return forced
    if freq is None:
        freq = [0] * U
        for s in masks:
            m = s
            while m:
                b = m & -m
                freq[b.bit_length() - 1] += 1
                m ^= b
    # Reindex remaining elements by ascending frequency, so the lowest
    # set bit of an uncovered mask is a rarest element.
    elems = [e for e in range(U) if (full >> e) & 1]
    elems.sort(key=freq.__getitem__)
    remap = [0] * U
    for i, e in enumerate(elems):
        remap[e] = i
    n = len(elems)
    full = (1 << n) - 1
    elem_subs = [[] for _ in range(n)]
    sub_elems = []
    nm = []
    for idx, s in enumerate(masks):
        es = []
        m = s
        while m:
            b = m & -m
            e = remap[b.bit_length() - 1]
            es.append(e)
            elem_subs[e].append(idx)
            m ^= b
        sub_elems.append(es)
        nm.append(sum(map(POW.__getitem__, es)))
    masks = nm
    M = len(masks)
    # Split disconnected components and solve each on its own.
    if n > 1:
        comp = 1
        frontier = 1
        while frontier:
            new = 0
            for s in masks:
                if s & frontier:
                    new |= s
            new &= ~comp
            comp |= new
            frontier = new
        if comp != full:
            total = forced
            remaining = full
            while remaining:
                seed = remaining & -remaining
                comp = seed
                frontier = seed
                while frontier:
                    new = 0
                    for s in masks:
                        if s & frontier:
                            new |= s
                    new &= ~comp
                    comp |= new
                    frontier = new
                elems_c = []
                m = comp
                while m:
                    b = m & -m
                    elems_c.append(b.bit_length() - 1)
                    m ^= b
                remap_c = {e: i for i, e in enumerate(elems_c)}
                sub_masks = []
                for s in masks:
                    t = s & comp
                    if t:
                        u = 0
                        while t:
                            b = t & -t
                            u |= 1 << remap_c[b.bit_length() - 1]
                            t ^= b
                        sub_masks.append(u)
                total += solve(len(elems_c), sub_masks)
                remaining &= ~comp
            return total
    # not_co_comp[e]: elements sharing no subset with e (packing bound).
    not_co_comp = [full ^ reduce(or_, map(masks.__getitem__, elem_subs[e]), 0)
                   for e in range(n)]
    sizes = [len(es) for es in sub_elems]
    elem_get = [itemgetter(*ss) if len(ss) > 1 else None
                for ss in elem_subs]
    ge0 = [max(sizes[idx] for idx in elem_subs[e]) for e in range(n)]
    pack_order = sorted(range(n), key=lambda e: (ge0[e], e))
    # Greedy upper bound with redundancy elimination.
    gains = bytearray(sizes)
    unc = full
    chosen = []
    while unc:
        bi = gains.index(max(gains))
        chosen.append(bi)
        g = masks[bi] & unc
        unc &= ~masks[bi]
        m = g
        while m:
            b = m & -m
            ee = b.bit_length() - 1
            m ^= b
            for sidx in elem_subs[ee]:
                gains[sidx] -= 1
    cnt = [0] * n
    for c in chosen:
        for e in sub_elems[c]:
            cnt[e] += 1
    ub = 0
    for c in reversed(chosen):
        if all(cnt[e] >= 2 for e in sub_elems[c]):
            for e in sub_elems[c]:
                cnt[e] -= 1
        else:
            ub += 1
    # Water-filling dual weights: raise all active element weights at an
    # equal rate until some subset is tight, freeze its elements, repeat.
    # Feasible for the fractional packing LP, so ceil(sum w) bounds below.
    w = [0.0] * n
    active = [True] * n
    load = [0.0] * M
    rate = sizes[:]
    nactive = n
    while nactive:
        best = 1e18
        best_idx = -1
        ts = [0.0] * M
        for idx in range(M):
            r = rate[idx]
            if r:
                t = (1.0 - load[idx]) / r
                ts[idx] = t
                if t < best:
                    best = t
                    best_idx = idx
        if best_idx < 0:
            break
        w = [wi + best if a else wi for wi, a in zip(w, active)]
        load = [l + best * r if r else l for l, r in zip(load, rate)]
        lim = best + 1e-12
        for idx in range(M):
            if idx == best_idx or (rate[idx] and ts[idx] <= lim):
                for e in sub_elems[idx]:
                    if active[e]:
                        active[e] = False
                        nactive -= 1
                        for j in elem_subs[e]:
                            rate[j] -= 1
    W = sum(w)
    # Root lower bound: packing, capacity, dual.
    p = 0
    rest = full
    while rest:
        b = rest & -rest
        p += 1
        rest &= not_co_comp[b.bit_length() - 1]
    gs = sorted(sizes, reverse=True)
    cap = 0
    acc = 0
    while acc < n:
        acc += gs[cap]
        cap += 1
    lb = max(p, cap, math.ceil(W - 1e-9))
    if lb >= ub:
        return forced + ub

    def search(lb, w, W, budget):
        """Decision DFS for k = lb..ub-1; returns k found or ub.

        Raises _Abort if the node budget is exceeded.
        """
        memo = {}
        nodes = [0]

        def dfs(unc, rem, wsum, gains, gmax_b,
                masks=masks, elem_subs=elem_subs, sub_elems=sub_elems,
                not_co=not_co_comp, w=w, memo=memo, elem_get=elem_get,
                pack_order=pack_order, nodes=nodes, budget=budget,
                pow_=POW):
            nodes[0] += 1
            if nodes[0] > budget:
                raise _Abort()
            if unc == 0:
                return True
            nn = unc.bit_count()
            if rem >= nn:
                return True
            if rem == 0 or wsum > rem + 1e-9:
                return False
            mf = memo.get(unc)
            if mf is not None and mf >= rem:
                return False
            if rem == 1:
                if max(gains) >= nn:
                    return True
                memo[unc] = 1
                return False
            # Capacity bound: the rem largest gains must reach nn.
            # Gains are a bytearray, so top-rem comes from byte counts.
            sg = []
            sg_sum = 0
            need = rem
            v = gmax_b if gmax_b < nn else nn
            while need and v >= 0:
                c = gains.count(v)
                if c:
                    if c >= need:
                        sg.extend([v] * need)
                        sg_sum += v * need
                        need = 0
                        break
                    sg.extend([v] * c)
                    sg_sum += v * c
                    need -= c
                v -= 1
            if sg_sum < nn:
                if mf is None or mf < rem:
                    memo[unc] = rem
                return False
            # Packing bound plus hybrid: packing elements need distinct
            # subsets, each covering at most g_e new elements; the other
            # subsets cover at most the largest remaining gains in total.
            p = 0
            rest = unc
            pack_elems = []
            while rest:
                b = rest & -rest
                p += 1
                if p > rem:
                    if mf is None or mf < rem:
                        memo[unc] = rem
                    return False
                ee = b.bit_length() - 1
                pack_elems.append(ee)
                rest &= not_co[ee]
            ges = []
            for ee in pack_elems:
                g_ = elem_get[ee]
                ges.append(max(g_(gains)) if g_
                           else gains[elem_subs[ee][0]])
            ges.sort()
            pref = [0] + list(accumulate(sg))
            acc = 0
            for j in range(1, p + 1):
                acc += ges[j - 1]
                if acc + pref[rem - j] < nn:
                    if mf is None or mf < rem:
                        memo[unc] = rem
                    return False
            # Second packing in a static order, only when the first
            # hybrid bound is close to pruning.
            if acc + pref[rem - p] < nn + 2:
                rest2 = unc
                p2 = 0
                ges2 = []
                for ee in pack_order:
                    if rest2 & pow_[ee]:
                        p2 += 1
                        if p2 > rem:
                            if mf is None or mf < rem:
                                memo[unc] = rem
                            return False
                        g_ = elem_get[ee]
                        ges2.append(max(g_(gains)) if g_
                                    else gains[elem_subs[ee][0]])
                        rest2 &= not_co[ee]
                        if not rest2:
                            break
                ges2.sort()
                acc2 = 0
                for j in range(1, p2 + 1):
                    acc2 += ges2[j - 1]
                    if acc2 + pref[rem - j] < nn:
                        if mf is None or mf < rem:
                            memo[unc] = rem
                        return False
            # Branch on a rarest uncovered element; near the root, scan
            # the rarest few for the fewest maximal candidates.
            e = (unc & -unc).bit_length() - 1
            if rem >= 8:
                best_mc = 99
                rest = unc
                c = 0
                while rest and c < 6:
                    b = rest & -rest
                    ee = b.bit_length() - 1
                    rest ^= b
                    c += 1
                    kept = []
                    for idx in sorted(elem_subs[ee],
                                      key=gains.__getitem__, reverse=True):
                        g = masks[idx] & unc
                        if not any(g | mg == mg for mg in kept):
                            kept.append(g)
                    if len(kept) < best_mc:
                        best_mc = len(kept)
                        e = ee
                        if best_mc <= 1:
                            break
            # Maximal candidates only, ordered by dual gain weight.
            kept_masks = []
            ordered = []
            for idx in sorted(elem_subs[e], key=gains.__getitem__,
                              reverse=True):
                g = masks[idx] & unc
                dominated = False
                for mg in kept_masks:
                    if g | mg == mg:
                        dominated = True
                        break
                if dominated:
                    continue
                kept_masks.append(g)
                ge = [ee for ee in sub_elems[idx] if unc & pow_[ee]]
                gw = sum(map(w.__getitem__, ge))
                ordered.append((-gw, idx, g, ge))
            ordered.sort()
            child_gmax = sg[0] if sg else 0
            if rem == 2:
                for neggw, idx, g, ge in ordered:
                    gn = bytearray(gains)
                    for ee in ge:
                        for sidx in elem_subs[ee]:
                            gn[sidx] -= 1
                    if max(gn) >= nn - len(ge):
                        return True
                memo[unc] = 2
                return False
            for neggw, idx, g, ge in ordered:
                gn = bytearray(gains)
                for ee in ge:
                    for sidx in elem_subs[ee]:
                        gn[sidx] -= 1
                if dfs(unc & ~masks[idx], rem - 1, wsum + neggw, gn,
                       child_gmax):
                    return True
            if mf is None or mf < rem:
                memo[unc] = rem
            return False

        k = lb
        while k < ub:
            if dfs(full, k, W, bytearray(sizes), max(sizes)):
                return k
            k += 1
        return ub

    try:
        return forced + search(lb, w, W, 6000)
    except _Abort:
        # Hard instance: exact LP dual bound, then search again with
        # the stronger weights and no budget.
        lp_w, lp_bound = _lp_weights(n, sub_elems, elem_get)
        if lp_bound > W:
            w = lp_w
            W = lp_bound
            lb = max(lb, math.ceil(lp_bound - 1e-7))
            if lb >= ub:
                return forced + ub
        return forced + search(lb, w, W, 1 << 62)


def run(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    t = ints[0]
    i = 1
    out = []
    for _ in range(t):
        U = ints[i]
        M = ints[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = ints[i]
            i += 1
            masks.append(sum(map(POW.__getitem__, ints[i:i + k])))
            i += k
        out.append(str(solve(U, masks)))
    return "\n".join(out) + "\n"


def main():
    # Short-lived batch process: the search allocates many transient
    # lists/bytearrays but creates no reference cycles worth collecting,
    # so generational GC passes are pure overhead here.
    gc.disable()
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = run(data)
        out_path = "/output/" + name[:-3] + ".out"
        try:
            with open(out_path, "w") as fh:
                fh.write(result)
        except FileNotFoundError:
            os.makedirs("/output", exist_ok=True)
            with open(out_path, "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
