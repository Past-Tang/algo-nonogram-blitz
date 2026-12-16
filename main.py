import os


def _gen_line(L, clue, k1, k0):
    if not clue:
        return (1, [0] * L, [1] * L, 0, (1 << L) - 1) if not k1 else (0, None, None, 0, 0)
    k = len(clue)
    s_cl = sum(clue)
    n = L - s_cl + 1
    rr = k if k < n - k else n - k
    S = 1
    for i in range(1, rr + 1):
        S = S * (n - rr + i) // i
    nxt_c = [0] * (L + 2)
    nxt_H = [0] * (L + 2)
    for p in range(k1.bit_length(), L + 1):
        nxt_c[p] = 1
    rem = 0
    pre = s_cl + k
    for idx in range(k - 1, -1, -1):
        run = clue[idx]
        rem += run + (1 if idx < k - 1 else 0)
        pre -= run + 1
        rb = (1 << run) - 1
        cur_c = [0] * (L + 2)
        cur_H = [0] * (L + 2)
        c_prev = H_prev = 0
        for pos in range(L - rem, pre - 1, -1):
            if k1 & (1 << pos):
                c_prev = H_prev = 0
            end = pos + run
            if not (k0 & (rb << pos)) and (end == L or not (k1 & (1 << end))):
                np = end + 1 if end < L else L
                cB = nxt_c[np]
                if cB:
                    res = m = (1 << cB) - 1
                    for _ in range(run - 1):
                        res = (res << S) | m
                    H_prev |= (nxt_H[np] | (res << ((L - end) * S))) << c_prev
                    c_prev += cB
            cur_c[pos] = c_prev
            cur_H[pos] = H_prev
        nxt_c = cur_c
        nxt_H = cur_H
    tot = nxt_c[0]
    if not tot:
        return 0, None, None, 0, 0
    H0 = nxt_H[0]
    all_m = (1 << tot) - 1
    has1 = [0] * L
    has0 = [0] * L
    f1 = f0 = 0
    for j in range(L - 1, -1, -1):
        h = H0 & all_m
        has1[j] = h
        has0[j] = all_m ^ h
        if h == all_m:
            f1 |= 1 << j
        elif not h:
            f0 |= 1 << j
        H0 >>= S
    return all_m, has1, has0, f1, f0


def solve(R, C, clues):
    N = R + C
    M = N if N > 15 else 15
    BITS = tuple(1 << i for i in range(M))
    BL = {b: i for i, b in enumerate(BITS)}
    lens = [C] * R + [R] * C
    offs = [R] * R + [0] * C
    lpos = list(range(R)) + list(range(C))
    lbit = [BITS[i] for i in lpos]
    k1 = [0] * N
    k0 = [0] * N

    for i in range(N):
        L = lens[i]
        full = (1 << L) - 1
        cl = clues[i]
        m1 = m0 = 0
        if not cl:
            m0 = full
        else:
            sl = L - (sum(cl) + len(cl) - 1)
            pos = 0
            for run in cl:
                if run > sl:
                    m1 |= ((1 << (run - sl)) - 1) << (pos + sl)
                pos += run + 1
            if not sl:
                m0 = full ^ m1
        if m1 or m0:
            k1[i] |= m1
            k0[i] |= m0
            off = offs[i]
            ib = lbit[i]
            for m, arr in ((m1, k1), (m0, k0)):
                while m:
                    b = m & -m
                    m ^= b
                    arr[off + BL[b]] |= ib

    unk = [((1 << lens[i]) - 1) ^ (k1[i] | k0[i]) for i in range(N)]
    if not any(unk[:R]):
        return k1[:R]

    cache = {}
    dom = [0] * N
    h1 = [None] * N
    h0 = [None] * N
    dirty = 0
    for i in range(N):
        u = unk[i]
        if u:
            L = lens[i]
            cl = clues[i]
            key = (L, tuple(cl), k1[i], k0[i])
            v = cache.get(key)
            if v is None:
                v = cache[key] = _gen_line(L, cl, k1[i], k0[i])
            am, m1l, m0l, f1, f0 = v
            if not am:
                return None
            dom[i] = am
            h1[i] = m1l
            h0[i] = m0l
            n1 = f1 & u
            n0 = f0 & u
            if n1 or n0:
                unk[i] = u ^ (n1 | n0)
                k1[i] |= n1
                k0[i] |= n0
                off = offs[i]
                lp = lpos[i]
                ib = lbit[i]
                for m, is1 in ((n1, 1), (n0, 0)):
                    while m:
                        b = m & -m
                        m ^= b
                        o = off + BL[b]
                        unk[o] ^= ib
                        if is1:
                            k1[o] |= ib
                        else:
                            k0[o] |= ib
                        if i >= R:
                            nd = dom[o] & (h1[o][lp] if is1 else h0[o][lp])
                            if not nd:
                                return None
                            dom[o] = nd
                            dirty |= BITS[o]
        if i == R - 1 and not any(unk[:R]):
            return k1[:R]

    w = [1] * N

    def prop(dm, uk, rv, q):
        while q:
            qb = q & -q
            q ^= qb
            i = BL[qb]
            u = uk[i]
            if not u:
                continue
            d = dm[i]
            hi1 = h1[i]
            hi0 = h0[i]
            off = offs[i]
            lp = lpos[i]
            ib = lbit[i]
            u_rem = u
            x = u
            while x:
                b = x & -x
                x ^= b
                j = BL[b]
                o = off + j
                if not (d & hi0[j]):
                    if i < R:
                        rv[i] |= b
                    else:
                        rv[o] |= ib
                    hm = h1[o][lp]
                elif not (d & hi1[j]):
                    hm = h0[o][lp]
                else:
                    continue
                u_rem ^= b
                uo = uk[o] ^ ib
                uk[o] = uo
                do = dm[o]
                nd = do & hm
                if not nd:
                    w[i] += 1
                    w[o] += 1
                    return False
                if nd != do:
                    dm[o] = nd
                    if uo:
                        q |= BITS[o]
            uk[i] = u_rem
        return True

    def assign(dm, uk, rv, r, c, val):
        o = R + c
        rb = BITS[r]
        cb = BITS[c]
        uk[r] ^= cb
        uk[o] ^= rb
        if val:
            rv[r] |= cb
            nr, nc = dm[r] & h1[r][c], dm[o] & h1[o][r]
        else:
            nr, nc = dm[r] & h0[r][c], dm[o] & h0[o][r]
        if nr and nc:
            dm[r] = nr
            dm[o] = nc
            return prop(dm, uk, rv, rb | BITS[o])
        w[r] += 1
        w[o] += 1
        return False

    r_val = k1[:R]
    if dirty and not prop(dom, unk, r_val, dirty):
        return None

    cur = (dom, unk, r_val)
    stack = []
    while True:
        if cur is None:
            if not stack:
                return None
            dm, uk, rv, br, bc, val = stack.pop()
            if not assign(dm, uk, rv, br, bc, val):
                continue
            cur = (dm, uk, rv)
        dm, uk, rv = cur
        cnts = [0] * N
        sc_arr = [0.0] * N
        best_sc = 1e18
        bi = -1
        for i in range(N):
            u = uk[i]
            if u:
                cnt = dm[i].bit_count()
                cnts[i] = cnt
                uc = u.bit_count()
                sc = cnt / (w[i] * uc * uc)
                sc_arr[i] = sc
                if sc < best_sc:
                    best_sc = sc
                    bi = i
        if bi == -1:
            return rv
        off = offs[bi]
        u = uk[bi]
        bsc = 1e18
        bj = -1
        while u:
            b = u & -u
            u ^= b
            j = BL[b]
            sc = sc_arr[off + j]
            if sc < bsc:
                bsc = sc
                bj = j
        br, bc = (bi, bj) if bi < R else (bj, bi - R)
        o = R + bc
        r1v = (dm[br] & h1[br][bc]).bit_count()
        c1v = (dm[o] & h1[o][br]).bit_count()
        fv = 1 if r1v * c1v >= (cnts[br] - r1v) * (cnts[o] - c1v) else 0
        dm1, uk1, rv1 = dm[:], uk[:], rv[:]
        if assign(dm1, uk1, rv1, br, bc, fv):
            stack.append((dm, uk, rv, br, bc, 1 - fv))
            cur = (dm1, uk1, rv1)
        elif assign(dm, uk, rv, br, bc, 1 - fv):
            cur = (dm, uk, rv)
        else:
            cur = None


def _run():
    o_bin = getattr(os, "O_BINARY", 0)
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_name = name
            break
    fd = os.open(in_dir + "/" + in_name, os.O_RDONLY | o_bin)
    data = os.read(fd, 65536)
    os.close(fd)
    lines = data.splitlines()
    R, C = map(int, lines[0].split())
    clues = [[] if lines[i] == b"0" else [int(x) for x in lines[i].split()] for i in range(1, 1 + R + C)]
    r_val = solve(R, C, clues)
    out = b"\n".join(bytes(35 if (v >> c) & 1 else 46 for c in range(C)) for v in r_val) + b"\n"
    ofd = os.open(out_dir + "/" + in_name[:-3] + ".out", os.O_WRONLY | os.O_CREAT | os.O_TRUNC | o_bin, 0o666)
    os.write(ofd, out)
    os.close(ofd)
    os._exit(0)


if __name__ == "__main__":
    _run()
