#!/usr/bin/env python3
"""Finite checks for critical planar Potts dynamics. Python 3.9+.

The verifier checks finite identities and small geometries. The limits and the
infinite-volume arguments in the manuscript are analytical proofs.
"""
import itertools as it
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise SystemExit("Run without -O so assertions are enabled.")


def canon(xs):
    lut = {}
    return tuple(lut.setdefault(x, len(lut)) for x in xs)


def merge(p, a, b):
    if p[a] == p[b]:
        return p
    x, y = p[a], p[b]
    return canon(x if i == y else i for i in p)


def join(p, r):
    for i, x in enumerate(r):
        if x in r[:i]:
            p = merge(p, i, r.index(x))
    return p


def partitions(n):
    def walk(p):
        if len(p) == n:
            if not any(p[a] == p[c] != p[b] == p[d]
                       for a, b, c, d in it.combinations(range(n), 4)):
                yield p
            return
        for x in range(max(p) + 2):
            yield from walk(p + (x,))
    yield from walk((0,))


def test_torus(w, h):
    # Each directed positive lattice edge labels one undirected edge.
    # Incrementally compute component counts in the primal and dual by DP.
    n = w*h
    def idx(x, y):
        return (x % w) + w*(y % h)
    edges, dual = [], []
    for y in range(h):
        for x in range(w):
            a = idx(x, y)
            edges.extend([(a, idx(x+1, y), int(x == w-1)),
                          (a, idx(x, y+1), 2*int(y == h-1))])
            dual.extend([(a, idx(x, y-1)), (a, idx(x-1, y))])
    # Independent rank from F_2 winding potentials on each primal component.
    # In this embedded torus a second independent mod-2 period has rank two.
    def rank_and_k(mask):
        p = list(range(n))
        path = [0]*n
        k, seen = n, 0
        while mask:
            j = (mask & -mask).bit_length()-1
            mask &= mask-1
            a, b, period = edges[j]
            u, v = p[a], p[b]
            off = path[a] ^ path[b] ^ period
            if u == v:
                if off:
                    seen |= 1 << off
            else:
                k -= 1
                for i in range(n):
                    if p[i] == v:
                        p[i] = u
                        path[i] ^= off
        return k, min(2, bin(seen).count("1"))
    def components(mask):
        p = list(range(n))
        k = n
        while mask:
            j = (mask & -mask).bit_length()-1
            mask &= mask-1
            a, b = dual[j]
            while a != p[a]:
                a = p[a]
            while b != p[b]:
                b = p[b]
            if a != b:
                p[a] = b
                k -= 1
        return k
    total = 1 << len(edges)
    counts = [0]*3
    masses = [0]*3  # q = 25/4, scaled by 2**(4*n)
    ranks = bytearray(total)
    powers = bytearray(total)
    dual_powers = bytearray(total)
    for m in range(total):
        k, r = rank_and_k(m)
        ks = components((total-1) ^ m)
        assert ks == 1 + bin(m).count("1") - n + k - r
        counts[r] += 1
        power = bin(m).count('1') + 2*k
        ranks[m], powers[m] = r, power
        dual_powers[m] = 2*n-bin(m).count("1")+2*ks
        masses[r] += 5**power << (4*n-power)
    # Check the local odds around all rank-zero configurations whose
    # one-edge neighbors still have rank zero, as in the exit argument.
    interior = 0
    for m, r in enumerate(ranks):
        if r or any(ranks[m ^ (1 << j)] for j in range(2*n)):
            continue
        interior += 1
        for j in range(2*n):
            t = m ^ (1 << j)
            assert powers[t]-powers[m] == dual_powers[t]-dual_powers[m]
    assert interior > 0
    assert 4*masses[2] == 25*masses[0]
    assert counts[0] == counts[2] and all(counts)
    print("torus %dx%d, ranks 0,1,2" % (w, h), counts)


def matrix_product(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def positive_definite(a):
    assert a == list(map(list, zip(*a)))
    while a:
        g = a[0][0]
        assert g > 0
        a = [[a[i][j] - F(a[i][0]*a[0][j], g)
              for j in range(1, len(a))] for i in range(1, len(a))]


def trace_transfer(d, h, v):
    q = v*v
    parts = list(partitions(d))
    assert len(parts) == comb(2*d, d)//(d+1)
    gram = [[q**max(join(a, b)) for b in parts] for a in parts]
    positive_definite(gram)
    # Column-vector convention, the zeroth position is the common base.
    def apply(f):
        return [[f(p, r) for r in parts] for p in parts]
    def check_layer(layer):
        positive_definite(matrix_product(gram, layer))
        return layer
    T = apply(lambda a, b: (1+v)**2 if a == b else 0)
    for i in range(1, d):
        def vert(a, b):
            out = canon(b[:i] + (-1,) + b[i+1:])
            return v*(a == b) + (q if b.count(b[i]) == 1 else 1)*(a == out)
        T = matrix_product(check_layer(apply(vert)), T)
    for i in range(d):
        def horiz(a, b):
            return (a == b) + v*(merge(b, i, (i+1) % d) == a)
        T = matrix_product(check_layer(apply(horiz)), T)
    power = T
    for _ in range(h-1):
        power = matrix_product(T, power)
    return sum(row[i] for i, row in enumerate(power))


def strip(d, h, caps=False):
    # Index (d+1)*rows is available for an extra boundary vertex.
    rows = h+1 if caps else h
    def ix(x, y):
        return (d+1)*(y % rows)+x
    edges = []
    for y in range(rows):
        if not caps or y not in (0, h):
            edges += [(ix(x, y), ix(x+1, y)) for x in range(d)]
    for y in range(h):
        edges += [(ix(x, y), ix(x, y+1)) for x in range(d+1)]
    left = [ix(0, y) for y in range(rows)]
    right = [ix(d, y) for y in range(rows)]
    if caps:
        left += [ix(x, y) for y in (0, h) for x in range(1, d+1)]
    return rows*(d+1), edges, left, right


def enum_graph(n, edges, wire_groups, v, prune=True):
    # Sum over subsets by merging equal partitions of remaining vertices.
    # Variable elimination is independent of the transfer in Appendix A.
    q = v*v
    init = tuple(range(n))
    for group in wire_groups:
        for x in group:
            init = merge(init, group[0], x)
    verts = list(range(n))
    table = {init: F(1)}
    for step, (a, b) in enumerate(edges):
        i, j = verts.index(a), verts.index(b)
        keep = set(verts)
        if prune:
            keep = {k for e in edges[step+1:] for k in e}
        inds = [i for i, z in enumerate(verts) if z in keep]
        nxt = {}
        for part, weight in table.items():
            for pp, mult in ((part, 1), (merge(part, i, j), v)):
                sub = tuple(pp[k] for k in inds)
                factor = q**(len(set(pp))-len(set(sub)))
                key = canon(sub)
                nxt[key] = nxt.get(key, 0)+weight*mult*factor
        table = nxt
        verts = [verts[i] for i in inds]
    return sum(t*q**len(set(p)) for p, t in table.items())


def Z(d, h, mode, v, caps=False):
    """Cylinder or capped sum with one q removed for any wired geometry.

    In mode 'sep' the two hubs are distinct. This helper still removes
    only one q, just as for the joint base in '11'. Multiply its result
    by q for the unsuppressed sum in Section 6.3, or divide it by q for
    the convention suppressing one factor per hub. These factors are
    fixed even when the two hubs are physically connected.
    """
    n, edges, a, b = strip(d, h, caps)
    groups = {"00": [], "10": [a], "11": [a+b], "sep": [a, b]}[mode]
    # Interleave to keep the elimination frontier small.
    edges.sort(key=lambda pair: max(pair))
    return enum_graph(n, edges, groups, v)/(v*v if groups else 1)


def test_pressures(v):
    q = v*v
    # Planar duality with the ghost and loop factors retained.
    for d, h in ((2, 3), (3, 3), (2, 4)):
        z11 = Z(d, h, "11", v)
        z00 = Z(d, h, "00", v)
        z10 = Z(d, h, "10", v)
        tr = trace_transfer(d, h, v)
        assert 0 < tr <= z11
        assert Z(d, 2*h, "11", v) <= z11*z11
        dual = Z(d+1, h, "sep", v)*q/(1+v)**(2*h)
        assert z00 == v**(h-2)*dual
        # Splitting the base multiplies the weight on avoidance by q.
        # x is the probability of avoidance under the joint-end law.
        separate = Z(d, h, "sep", v)
        x = (separate/z11-1)/(q-1)
        B = z10*z10/(z00*z11)
        assert 0 < x < 1
        assert x <= B <= (1+(q-1)*x)/q <= 1
    def R(d, h, caps=False):
        return Z(d, h, "10", v, caps)/Z(d, h, "11", v, caps)
    for d in (2, 3):
        assert 1 <= R(d, 2, True)*R(d, 3, True) <= R(d, 5, True)
        assert R(d, 3, True) <= R(d, 3) <= R(d+1, 3)
        assert R(d, 3, True) <= R(d+1, 3, True)
    fs = [Z(i, 3, "sep", v) for i in (1, 2, 3, 4)]
    assert all(b*b <= a*c for a, b, c in zip(fs, fs[1:], fs[2:]))
    print("pressure, transfer, wiring, cylinder duality, q =", q)


def test_continuation():
    """Check the conditional comparison in (13) for every prefix partition."""
    for d, h, k in ((2, 3, 1), (3, 3, 2), (2, 4, 1)):
        n, edges, left, _ = strip(d, h)
        prefix = [(i, j) for i, j in edges if min(i % (d+1), j % (d+1)) < k]
        initial = tuple(range(n))
        for i in left:
            initial = merge(initial, 0, i)
        parts = {initial}
        for i, j in prefix:
            parts |= {merge(p, i, j) for p in parts}
        # Keep the left hub and the exposed partition of column k.
        rim = [0] + [k+(d+1)*y for y in range(h)]
        boundary = {canon(p[i] for i in rim) for p in parts}
        width = d-k
        base, suffix, first, right = strip(width, h)
        for v in (F(2), F(5, 2), F(3)):
            lower = Z(width, h, "10", v)/Z(width, h, "11", v)
            ratios = []
            for p in boundary:
                groups = [[i for i, block in zip([base]+first, p) if block == c]
                          for c in range(max(p)+1)]
                free = enum_graph(base+1, suffix, groups, v)
                joint = enum_graph(base+1, suffix, groups+[[base]+right], v)
                ratios.append(free/joint)
            assert min(ratios) == lower
        print("conditional strip comparison %dx%d," % (d, h),
              len(boundary), "boundary partitions per parameter")


def test_pattern_trace(d, h):
    # Exhaustive configurations with base loops omitted. Check the number
    # of fixed returns and the number of paid components separately.
    parts = list(partitions(d))
    edges = []
    for t in range(h):
        def idx(x, y):
            return 0 if x in (0, d) else 1 + (d-1)*(y % h) + x-1
        edges.extend((idx(x, t-1), idx(x, t), int(t == 0))
                     for x in range(1, d))
        edges.extend((idx(x, t), idx(x+1, t), 0) for x in range(d))
    n = 1+(d-1)*h
    block = 2*d-1
    trans = {}
    for p in parts:
        for mask in range(1 << block):
            r, paid = p, 0
            for i in range(1, d):
                if not (mask >> (i-1)) & 1:
                    paid += int(r.count(r[i]) == 1)
                    r = canon(r[:i]+(-1,)+r[i+1:])
            for i in range(d):
                if (mask >> (d-1+i)) & 1:
                    r = merge(r, i, (i+1) % d)
            assert r in parts
            trans[p, mask] = r, paid
    maxfix = 0
    for m in range(1 << len(edges)):
        labels = list(range(n))
        flux = [0]*n
        winds = [False]*n
        for j, (a, b, y) in enumerate(edges):
            if (m >> j) & 1:
                u, v = labels[a], labels[b]
                off = flux[a] ^ flux[b] ^ y
                if u == v:
                    winds[u] |= bool(off)
                else:
                    winds[u] |= winds[v]
                    for k in range(n):
                        if labels[k] == v:
                            labels[k] = u
                            flux[k] ^= off
        nonbase = set(labels)-{labels[0]}
        hw = sum(winds[j] for j in nonbase)
        fixed = 0
        for p in parts:
            r = p
            paid = 0
            for t in range(h):
                r, add = trans[r, (m >> (t*block)) & ((1 << block)-1)]
                paid += add
            if r == p:
                assert paid == len(nonbase)-hw, (d, h, m, p)
                fixed += 1
        assert 1 <= fixed <= comb(2*hw+2, hw+1)//(hw+2) <= 4**hw
        maxfix = max(fixed, maxfix)
    print("fixed partitions %dx%d," % (d, h), 1 << len(edges),
          "patterns, maximum", maxfix)


def test_join_loss():
    # d=2,H=4. Column zero wired. Bands are rows {0,1} and {2,3}.
    # An independent bitset component computation ignores the base loops.
    edges = []
    for y in range(4):
        a, b = 1+2*y, 2+2*y
        edges.extend([(0, a), (a, b), (a, 1+(a+1) % 8), (b, 1+(b+1) % 8)])
    def signature(nodes, subset, rims=None):
        comps = [{i} for i in nodes]
        for j in subset:
            x, y = edges[j]
            one = next(c for c in comps if x in c)
            if y not in one:
                two = next(c for c in comps if y in c)
                comps.remove(two)
                one.update(two)
        k = len(comps)-1
        if rims is None:
            return k
        return k, sum(bool(c & rims[0]) and bool(c & rims[1])
                      for c in comps if 0 not in c)
    full = set(range(9))
    u, v = set(range(6)), set(range(8, 14))
    a, b = u | v | {6, 7}, u | v | {14, 15}
    maxloss = 0
    tab = []
    for j in range(64):
        sub = {i for i in range(6) if (j >> i) & 1}
        tab.append(signature(set(range(5)), sub, ({1, 2}, {3, 4})))
    for m in range(1 << 16):
        sub = {i for i in range(16) if (m >> i) & 1}
        ku, nu = tab[m & 63]
        kv, nv = tab[(m >> 8) & 63]
        loss = (signature(full, sub) - signature(full, sub & a)
                - signature(full, sub & b) + ku + kv)
        assert 0 <= loss <= nu+nv
        maxloss = max(maxloss, loss)
    assert maxloss > 0
    print("overlap component inequality, 65536 patterns, maximum loss", maxloss)


def test_active_components():
    """Compare full forms on a triangle, including a possible wired vertex."""
    edges = ((0, 1), (1, 2), (2, 0))
    states = range(8)
    def component_ids(x):
        part = (0, 1, 2)
        for j, (a, b) in enumerate(edges):
            if x >> j & 1:
                part = merge(part, a, b)
        return part

    def check_psd(mat):
        # Eliminate exact pivots, allowing zero rows.
        assert mat == list(map(list, zip(*mat)))
        while mat:
            row, rest = mat[0], mat[1:]
            if row[0] == 0:
                assert not any(row)
                mat = [r[1:] for r in rest]
            else:
                assert row[0] > 0
                mat = [[a-b*r[0]/row[0] for a, b in zip(r[1:], row[1:])]
                       for r in rest]

    parts = [component_ids(x) for x in states]
    for v, active in ((F(2), 4), (F(5, 2), 1), (F(5, 2), 2), (F(3), 1)):
        q = v*v
        p = v/(1+v)
        weights = [v**bin(x).count("1")*q**len(set(parts[x])) for x in states]
        hb, cm = ([[F(0) for _ in states] for _ in states] for _ in range(2))
        for x in states:
            for i in range(3):
                y = x ^ (1 << i)
                for z in (x, y):
                    hb[x][z] += weights[z]/(weights[x]+weights[y])/3
            for labels in it.product(range(active+1), repeat=len(set(parts[x]))):
                mass = (q-active)**labels.count(0)/q**len(labels)
                vertex = [labels[j] for j in parts[x]]
                free = sum(1 << i for i, (a, b) in enumerate(edges)
                           if vertex[a] and vertex[a] == vertex[b])
                for y in states:
                    if (x ^ y) & ~free:
                        continue
                    cm[x][y] += (mass*p**bin(y & free).count("1")
                                 * (1-p)**bin(~y & free).count("1"))
            assert sum(hb[x]) == sum(cm[x]) == 1

        def form(kernel):
            return [[weights[x]*(int(x == y)-kernel[x][y])
                     for y in states] for x in states]
        local, cluster = form(hb), form(cm)
        for a, b in ((-active/(q*v), 1), (3*active/q, -1)):
            check_psd([[a*local[i][j]+b*cluster[i][j] for j in states]
                       for i in states])
    print("active-component and heat-bath forms on a triangle passed")


def test_spin_indicators():
    # q=9, v=3. A path, plus three fixed leaves, one at each site.
    # Enumerate its spin weights for every equality type of leaf colors.
    # Local fields deliberately need not have a uniform sign.
    q, v = 9, 3
    one = 0
    def table(pins):
        wt = [0]*8
        for x in it.product(range(q), repeat=3):
            matches = (int(x[0] == x[1])+int(x[1] == x[2])
                       +sum(a == b for a, b in zip(x, pins)))
            wt[sum((c == one) << i for i, c in enumerate(x))] += (1+v)**matches
        return wt
    cnt = 0
    for pins in it.product(range(4), repeat=3):
        real = table(pins)
        for fixed in range(8):
            if any((fixed >> i) & 1 and pins[i] != one for i in range(3)):
                continue
            low = table(tuple(one if (fixed >> i) & 1 else 1 for i in range(3)))
            for i in range(3):
                bit = 1 << i
                for a in range(8):
                    if a & bit:
                        continue
                    for b in range(8):
                        if (b & bit) or (a & b) != a:
                            continue
                        assert real[b | bit]*low[a] >= real[b]*low[a | bit]
                        cnt += 1
    print("spin indicator ordered local comparisons", cnt)


def test_site_barriers():
    w, h = 4, 4
    full = (1 << (w*h))-1
    bottom = (1 << w)-1
    top = bottom << (w*(h-1))
    left = sum(1 << (i*w) for i in range(h))
    right = left << (w-1)
    def flood(sites, seed, diagonals):
        z = sites & seed
        while True:
            horiz = z | ((z & ~right) << 1) | ((z & ~left) >> 1)
            source = horiz if diagonals else z
            nxt = sites & (horiz | (source << w) | (source >> w))
            if nxt == z:
                return z
            z = nxt
    hits = 0
    for m in range(full+1):
        vertical = bool(flood(m, bottom, False) & top)
        across = bool(flood(full ^ m, left, True) & right)
        assert vertical != across
        hits += vertical
    print("4x4 color-1 versus star barriers,", hits, "vertical patterns")


def test_avoidance():
    # Exact capped rectangle comparison in Section 8.2 using weights
    # with separately identified color terminals and with all identified.
    q, v = 9, 3
    def Q(d, h):
        inside = {(x, y): (y-1)*(d-1)+x-1
                  for y in range(1, h) for x in range(1, d)}
        root = len(inside)
        edges = []
        for (x, y), i in inside.items():
            for xy in ((x-1,y), (x,y-1), (x+1,y), (x,y+1)):
                j = inside.get(xy, root+int(xy[0] == d))
                if j > i:
                    edges.append((i, j))
        same = enum_graph(root+2, edges, [[root, root+1]], v)
        sep = enum_graph(root+2, edges, [], v)
        return F(sep-same, (q-1)*same)
    for d in (2, 3):
        for h in (2, 3, 4):
            assert 0 < Q(d,h) <= Q(d+1,h) <= 1
        assert Q(d,5) >= Q(d,2)*Q(d,3)/(1+v)
    print("fixed-color avoidance ratios passed")


def test_block_lemma():
    # Four-state reversible Metropolis example, cells {0,1} and {2,3}.
    # Exact positivity of the grounded Dirichlet-minus-variance matrix.
    for weights in ((1, 2, 3, 5), (10**6, 1, 1000, 10**6), (5, 2, 1, 13)):
        z = sum(weights)
        mu = [F(x, z) for x in weights]
        c = [min(a,b)/2 for a,b in zip(mu, mu[1:])]
        s = sum(mu[:2])
        a = c[1]/(s*(1-s))
        g = min(c[0]*(1/mu[0]+1/mu[1]), c[2]*(1/mu[2]+1/mu[3]))
        r = max(c[1]/mu[1], c[1]/mu[2])
        bound = a*g/(a+g+2*r)
        mat = [[bound*(mu[i]*mu[j]-int(i == j)*mu[i])
                for j in range(3)] for i in range(3)]
        for j in range(3):
            mat[j][j] += c[j]
            if j+1 < 3:
                mat[j+1][j+1] += c[j]
                mat[j][j+1] -= c[j]
                mat[j+1][j] -= c[j]
        positive_definite(mat)
    print("three exact phase-partition inequalities passed")


def test_free_square():
    # The 3x3 vertex patch has one interior vertex. If the outer circuit is
    # prescribed open, the four interior absent spokes are exactly the four
    # edges of a surrounding open cycle on the free 2x2 dual vertex patch.
    # Count both via independent subset sums. Also check the face deficit.
    outer = (0, 1, 2, 5, 8, 7, 6, 3)
    edges = list(zip(outer, outer[1:]+outer[:1]))+[(4, j) for j in (1, 3, 5, 7)]
    edge_index = {frozenset(e): i for i, e in enumerate(edges)}
    face_bits = []
    alt = []
    for z in (0, 1, 3, 4):
        corners = (z, z+1, z+4, z+3)
        face_bits.append(sum(1 << edge_index[frozenset(e)] for e in
                             zip(corners, corners[1:]+corners[:1])))
        alt.append(tuple(sum(1 << edge_index[frozenset((corners[i], corners[(i+1) % 4]))]
                             for i in (j, j+2)) for j in (0, 1)))
    for v in (F(2), F(5, 2), F(3)):
        q = v*v
        outside = nested = total = little = 0
        for mask in range(1 << 12):
            p = tuple(range(9))
            for i, (a, b) in enumerate(edges):
                if mask & (1 << i):
                    p = merge(p, a, b)
            k, size = len(set(p)), bin(mask).count("1")
            bad = sum(0 < mask & bits < bits for bits in face_bits)
            alternating = sum((mask & bits) in pair for bits, pair in zip(face_bits, alt))
            assert 4*(9-k)-2*size >= bad+alternating
            weight = v**size * q**k
            total += weight
            if mask & 255 == 255:
                outside += weight
                if mask == 255:
                    nested += weight
            if mask & face_bits[3] == face_bits[3]:
                little += weight
        cycle4 = enum_graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)], [], v)
        assert nested*cycle4 == outside*v**4*q
        assert nested*total <= outside*little
    print("nested circuit conditioning and deficit, 4096 patterns at each q")


def test_killed_mean():
    # Lazy complete refresh on three states, killed on the third. Solve the
    # two-state survival recurrence exactly, including its time-zero weight.
    for m in (3, 101, 10007):
        s, gap = F(1, m), F(2, 7)
        alpha = s*gap
        mu = [(1-s)*F(1, 3), (1-s)*F(2, 3)]
        killed = [[(1-gap)*(i == j)+gap*mu[j] for j in range(2)]
                  for i in range(2)]
        mass = [mu]
        for t in range(19):
            assert sum(mass[0]) == (1-alpha/gap)*(1-alpha)**t
            mass = matrix_product(mass, killed)
        means = [[1/alpha], [1/alpha]]
        assert matrix_product(killed, means) == [[1/alpha-1], [1/alpha-1]]
        assert matrix_product([mu], means)[0][0] == (1-s)/alpha
    print("killed refresh chain passed (zero residual weight)")


def test_nonzero_residual():
    """Kill a reversible three-state path at its third state (Sections 10 and 11)."""
    p, r = F(1, 8), F(1, 4)
    for n in (1, 2, 5, 17, 100, 10007, 10**6):
        a = F(n, n+1)
        b = p*(1/a-a)
        w = r/(2*r+b)
        assert w*b == (1-2*w)*r
        killed = [[1-p, p], [p, 1-p-b]]
        lam, nu = 1-p+p*a, 1-p-p/a
        alpha = 1-lam
        top = w*(1+a)**2/(1+a*a)
        residual = w*(1-a)**2/(1+a*a)
        assert 0 < nu < lam < 1 and residual > 0
        # Product divided by sum of the two nonzero Laplacian eigenvalues.
        gap_lower = p*(2*r+b)/(2*p+b+r)
        mass = [[w, w]]
        for t in range(50):
            survival = sum(mass[0])
            assert survival == top*lam**t+residual*nu**t
            assert (1-alpha/gap_lower)*lam**t <= survival <= lam**t
            mass = matrix_product(mass, killed)
        # Independent first-step equations for the two starting means.
        means = [[1/p+2/b], [2/b]]
        assert matrix_product(killed, means) == [[m-1] for [m] in means]
        mean = matrix_product([[w, w]], means)[0][0]
        rest = residual/(1-nu)
        assert mean == top/alpha+rest
        assert 0 < alpha*rest <= alpha/gap_lower
        assert 1-alpha/gap_lower <= alpha*mean <= 1
        assert alpha*mean == F(2*n, 2*n+1)
        if n == 1:
            assert rest == F(32, 165)
    print("killed path survival and means passed (positive residual weight)")


def test_bad_face_rows():
    # Count the ordinary and alternating patterns separately.
    for bottom in (0, 1):
        for left, right in it.product((0, 1), repeat=2):
            simple = alt = 0
            for top in (0, 1):
                if left == right == top == bottom:
                    continue
                if left == right and top == bottom:
                    alt += 1
                else:
                    simple += 1
            assert simple == 1 + (left != right)
            assert alt == int(left == right != bottom)
    print("weighted bad-face row matrices passed")


def main():
    test_bad_face_rows()
    test_block_lemma()
    test_free_square()
    test_killed_mean()
    test_nonzero_residual()
    test_site_barriers()
    test_spin_indicators()
    test_active_components()
    test_avoidance()
    for v in (F(2), F(5, 2), F(3)):
        test_pressures(v)
    test_continuation()
    test_pattern_trace(2, 4)
    test_pattern_trace(3, 3)
    test_pattern_trace(4, 2)
    test_join_loss()
    test_torus(2, 3)
    test_torus(3, 3)
    print("PASS. Exact finite checks only. The limiting arguments are in the paper.")


if __name__ == "__main__":
    main()
