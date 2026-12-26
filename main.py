import os
import sys
from math import ceil, exp


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    append = out.append
    for _ in range(nums[0]):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        freq = [0] * U
        wfreq = [0] * U
        subs = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            sub = nums[pos:pos + k]
            pos += k
            subs.append(sub)
            for e in sub:
                freq[e] += 1
                wfreq[e] += k
        if 0 in freq:
            append("-1")
            continue
        # Renumber elements so the lowest set bit of an uncovered mask is
        # a rare element in small subsets: it is the branching element
        # and the first element of the packing bound.
        order = sorted(range(U), key=lambda e: freq[e] * wfreq[e])
        bits = [0] * U
        mp = [0] * U
        for n, o in enumerate(order):
            bits[o] = 1 << n
            mp[o] = n
        md = {}
        for sub in subs:
            m = 0
            for e in sub:
                m |= bits[e]
            if m and m not in md:
                md[m] = [mp[e] for e in sub]
        sets = sorted(md, key=int.bit_count, reverse=True)
        neigh = [0] * U
        elem = [[] for _ in range(U)]
        emask = [0] * U
        for i, m in enumerate(sets):
            bit = 1 << i
            for e in md[m]:
                neigh[e] |= m
                elem[e].append(m)
                emask[e] |= bit
        # Drop dominated subsets: m is useless when another subset holds
        # every element of m, i.e. the intersection of the subset-index
        # masks of its elements contains another index besides its own.
        dominated = set()
        for i, m in enumerate(sets):
            inter = None
            for e in md[m]:
                inter = emask[e] if inter is None else inter & emask[e]
                if inter == (1 << i):
                    break
            if inter != (1 << i):
                dominated.add(m)
        if dominated:
            sets = [m for m in sets if m not in dominated]
            elem = [[m for m in lst if m not in dominated] for lst in elem]
        idx = {m: i for i, m in enumerate(sets)}
        elem_i = [[idx[m] for m in lst] for lst in elem]
        set_elems = [md[m] for m in sets]
        nsets = len(sets)
        full = (1 << U) - 1
        maxsz = sets[0].bit_count()
        # Greedy upper bound; sets are size-sorted so the scan can stop
        # once no later subset can beat the best gain found.
        unc = full
        ub = 0
        while unc:
            best = 0
            bg = -1
            for m in sets:
                if m.bit_count() <= bg:
                    break
                g = (m & unc).bit_count()
                if g > bg:
                    bg = g
                    best = m
            unc &= ~best
            ub += 1
        # Approximate the fractional-cover dual by multiplicative weights
        # on a smoothed packing objective.  The resulting weights w are
        # scaled to be dual feasible (every subset's weight sum <= 1),
        # so sum(w) is a lower bound and the weight of any uncovered set
        # bounds the subsets still needed.  xacc approximates the primal
        # fractional cover and guides greedy choices and branch order.
        iters = 10
        alpha = 0.2
        eta = 16.0
        C = U / maxsz
        w = [1.0 / maxsz] * U
        xacc = [0.0] * nsets
        for _ in range(iters):
            loads = [sum(map(w.__getitem__, se)) for se in set_elems]
            mx = max(loads)
            z = [exp(eta * (l - mx)) for l in loads]
            inv = C / sum(z)
            grad = [sum(map(z.__getitem__, lst)) * inv for lst in elem_i]
            w = [we * exp(alpha * (1.0 - g)) for we, g in zip(w, grad)]
            xacc = [a + zz * inv for a, zz in zip(xacc, z)]
        loads = [sum(map(w.__getitem__, se)) for se in set_elems]
        mx = max(loads)
        if mx > 1.0:
            w = [we / mx for we in w]
        xacc = [a / iters for a in xacc]
        lb = ceil(sum(w) - 1e-7)
        if lb >= ub:
            append(str(ub))
            continue
        # Fractional-guided greedy covers may tighten the upper bound.
        for coef in (0.5, 2.0):
            unc = full
            cnt = 0
            while unc:
                bi = max(range(nsets),
                         key=lambda i: (sets[i] & unc).bit_count()
                         * (coef + xacc[i]))
                if not (sets[bi] & unc):
                    break
                unc &= ~sets[bi]
                cnt += 1
            if not unc and cnt < ub:
                ub = cnt
        if lb >= ub:
            append(str(ub))
            continue
        for lst in elem_i:
            lst.sort(key=lambda i: -sets[i].bit_count() - xacc[i])
        # Chunk tables for the weight of an uncovered mask.
        tables = []
        for c in range(5):
            tab = [0.0]
            base = c * 8
            for b in range(8):
                wb = w[base + b] if base + b < U else 0.0
                tab += [x + wb for x in tab]
            tables.append(tab)
        t0, t1, t2, t3, t4 = tables

        def dfs(unc, avail, d, pc):
            # Can the uncovered elements be covered by d available
            # subsets?  Branch on the rarest uncovered element; the
            # branch taking its i-th covering subset excludes the
            # earlier ones, so no cover is generated twice.
            if not unc:
                return True
            if d <= 0 or pc > d * maxsz:
                return False
            ws = (t0[unc & 255] + t1[(unc >> 8) & 255]
                  + t2[(unc >> 16) & 255] + t3[(unc >> 24) & 255]
                  + t4[(unc >> 32) & 255])
            if ws > d + 1e-9:
                return False
            # Packing bound: elements no two of which share a subset
            # each need a distinct subset.
            rest = unc
            pk = 0
            while rest:
                pk += 1
                if pk > d:
                    return False
                rest &= ~neigh[(rest & -rest).bit_length() - 1]
            e = (unc & -unc).bit_length() - 1
            excluded = 0
            for i in elem_i[e]:
                bit = 1 << i
                if not avail & bit:
                    continue
                if dfs(unc & ~sets[i], avail & ~bit & ~excluded, d - 1,
                       pc - (sets[i] & unc).bit_count()):
                    return True
                excluded |= bit
            return False

        ans = ub
        for d in range(lb, ub):
            if dfs(full, (1 << nsets) - 1, d, U):
                ans = d
                break
        append(str(ans))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        pass
    if name is None:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    result = solve(data)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()
