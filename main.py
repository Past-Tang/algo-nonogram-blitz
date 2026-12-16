import os

_BL = {1 << i: i for i in range(15)}
_BITS = tuple(1 << i for i in range(15))
_UC2 = tuple(i * i for i in range(16))


def _simple_boxes(length, clue):
    full = (1 << length) - 1
    if not clue:
        return 0, full
    k = len(clue)
    s_tot = sum(clue) + k - 1
    if s_tot == length:
        mask = 0
        pos = 0
        for run in clue:
            mask |= ((1 << run) - 1) << pos
            pos += run + 1
        return mask, full ^ mask
    slack = length - s_tot
    m1 = 0
    pos = 0
    for run in clue:
        if run > slack:
            m1 |= ((1 << (run - slack)) - 1) << (pos + slack)
        pos += run + 1
    return m1, 0


def _gen_line_bitsets(length, clue, k1, k0):
    """Reversed-lane single-pass DP directly producing (all_m, has1, has0, f1, f0)."""
    full = (1 << length) - 1
    if not clue:
        if k1:
            return 0, None, None, 0, 0
        return 1, [0] * length, [1] * length, 0, full

    k = len(clue)
    if k == 1:
        run = clue[0]
        rb = (1 << run) - 1
        has1 = [0] * length
        if not (k1 | k0):
            cnt = length - run + 1
            for s in range(cnt):
                bit = 1 << s
                for j in range(s, s + run):
                    has1[j] |= bit
            all_m = (1 << cnt) - 1
            return all_m, has1, [all_m ^ h for h in has1], 0, 0
        cnt = 0
        for s in range(length - run + 1):
            m = rb << s
            if not (k0 & m) and not (k1 & (full ^ m)):
                bit = 1 << cnt
                for j in range(s, s + run):
                    has1[j] |= bit
                cnt += 1
        if not cnt:
            return 0, None, None, 0, 0
        all_m = (1 << cnt) - 1
        has0 = [0] * length
        f1 = 0
        f0 = 0
        for j in range(length):
            h = has1[j]
            has0[j] = all_m ^ h
            if h == all_m:
                f1 |= 1 << j
            elif not h:
                f0 |= 1 << j
        return all_m, has1, has0, f1, f0

    s_clue = 0
    for c in clue:
        s_clue += c
    n = length - s_clue + 1
    rr = k if k < n - k else n - k
    stride = 1
    for i in range(1, rr + 1):
        stride = stride * (n - rr + i) // i

    min_rem = [0] * (k + 1)
    for i in range(k - 1, -1, -1):
        min_rem[i] = clue[i] + (min_rem[i + 1] + 1 if i + 1 < k else 0)
    min_pre = [0] * k
    acc = 0
    for i in range(k):
        min_pre[i] = acc
        acc += clue[i] + 1

    if not (k1 | k0):
        run = clue[k - 1]
        r1_m = 1
        for _ in range(run - 1):
            r1_m = (r1_m << stride) | 1
        nxt_c = [0] * (length + 2)
        nxt_H = [0] * (length + 2)
        c_prev = 0
        H_prev = 0
        sh_cur = 0
        for pos in range(length - run, min_pre[k - 1] - 1, -1):
            H_prev |= r1_m << (sh_cur + c_prev)
            c_prev += 1
            sh_cur += stride
            nxt_c[pos] = c_prev
            nxt_H[pos] = H_prev

        for idx in range(k - 2, 0, -1):
            run = clue[idx]
            cur_c = [0] * (length + 2)
            cur_H = [0] * (length + 2)
            c_prev = 0
            H_prev = 0
            start_pos = length - min_rem[idx]
            sh_cur = (length - start_pos - run) * stride
            for pos in range(start_pos, min_pre[idx] - 1, -1):
                np = pos + run + 1
                cB = nxt_c[np]
                m = (1 << cB) - 1
                if run == 1:
                    b_val = nxt_H[np] | (m << sh_cur)
                elif run == 2:
                    b_val = nxt_H[np] | ((m | (m << stride)) << sh_cur)
                elif run == 3:
                    b_val = nxt_H[np] | ((m | (m << stride) | (m << (stride + stride))) << sh_cur)
                else:
                    res = 0
                    cur_m = m
                    r_rem = run
                    sh = stride
                    while r_rem:
                        if r_rem & 1:
                            res = (res << sh) | cur_m
                        r_rem >>= 1
                        if r_rem:
                            cur_m |= cur_m << sh
                            sh <<= 1
                    b_val = nxt_H[np] | (res << sh_cur)
                H_prev |= b_val << c_prev
                c_prev += cB
                sh_cur += stride
                cur_c[pos] = c_prev
                cur_H[pos] = H_prev
            nxt_c = cur_c
            nxt_H = cur_H

        run = clue[0]
        c_prev = 0
        H_prev = 0
        start_pos = length - min_rem[0]
        sh_cur = (length - start_pos - run) * stride
        for pos in range(start_pos, -1, -1):
            np = pos + run + 1
            cB = nxt_c[np]
            m = (1 << cB) - 1
            if run == 1:
                b_val = nxt_H[np] | (m << sh_cur)
            elif run == 2:
                b_val = nxt_H[np] | ((m | (m << stride)) << sh_cur)
            elif run == 3:
                b_val = nxt_H[np] | ((m | (m << stride) | (m << (stride + stride))) << sh_cur)
            else:
                res = 0
                cur_m = m
                r_rem = run
                sh = stride
                while r_rem:
                    if r_rem & 1:
                        res = (res << sh) | cur_m
                    r_rem >>= 1
                    if r_rem:
                        cur_m |= cur_m << sh
                        sh <<= 1
                b_val = nxt_H[np] | (res << sh_cur)
            H_prev |= b_val << c_prev
            c_prev += cB
            sh_cur += stride

        all_m = (1 << c_prev) - 1
        H0 = H_prev
        has1 = [0] * length
        has0 = [0] * length
        for j in range(length - 1, -1, -1):
            h = H0 & all_m
            has1[j] = h
            has0[j] = all_m ^ h
            H0 >>= stride
        return all_m, has1, has0, 0, 0

    last1 = k1.bit_length()
    run = clue[k - 1]
    rb = (1 << run) - 1
    r1_m = 1
    for _ in range(run - 1):
        r1_m = (r1_m << stride) | 1
    nxt_c = [0] * (length + 2)
    nxt_H = [0] * (length + 2)
    c_prev = 0
    H_prev = 0
    for pos in range(length - run, min_pre[k - 1] - 1, -1):
        if k1 & (1 << pos):
            c_prev = 0
            H_prev = 0
        end = pos + run
        if end >= last1 and not (k0 & (rb << pos)):
            b_val = r1_m << ((length - end) * stride)
            if c_prev:
                H_prev |= b_val << c_prev
                c_prev += 1
            else:
                H_prev = b_val
                c_prev = 1
        nxt_c[pos] = c_prev
        nxt_H[pos] = H_prev

    for idx in range(k - 2, 0, -1):
        run = clue[idx]
        rb = (1 << run) - 1
        cur_c = [0] * (length + 2)
        cur_H = [0] * (length + 2)
        c_prev = 0
        H_prev = 0
        for pos in range(length - min_rem[idx], min_pre[idx] - 1, -1):
            if k1 & (1 << pos):
                c_prev = 0
                H_prev = 0
            end = pos + run
            if not (k0 & (rb << pos)) and not (k1 & (1 << end)):
                np = end + 1
                cB = nxt_c[np]
                if cB:
                    m = (1 << cB) - 1
                    base_sh = (length - end) * stride
                    if run == 1:
                        b_val = nxt_H[np] | (m << base_sh)
                    elif run == 2:
                        b_val = nxt_H[np] | ((m | (m << stride)) << base_sh)
                    elif run == 3:
                        b_val = nxt_H[np] | ((m | (m << stride) | (m << (stride + stride))) << base_sh)
                    else:
                        res = 0
                        cur_m = m
                        r_rem = run
                        sh = stride
                        while r_rem:
                            if r_rem & 1:
                                res = (res << sh) | cur_m
                            r_rem >>= 1
                            if r_rem:
                                cur_m |= cur_m << sh
                                sh <<= 1
                        b_val = nxt_H[np] | (res << base_sh)
                    if c_prev:
                        H_prev |= b_val << c_prev
                        c_prev += cB
                    else:
                        H_prev = b_val
                        c_prev = cB
            cur_c[pos] = c_prev
            cur_H[pos] = H_prev
        nxt_c = cur_c
        nxt_H = cur_H

    run = clue[0]
    rb = (1 << run) - 1
    c_prev = 0
    H_prev = 0
    for pos in range(length - min_rem[0], -1, -1):
        if k1 & (1 << pos):
            c_prev = 0
            H_prev = 0
        end = pos + run
        if not (k0 & (rb << pos)) and not (k1 & (1 << end)):
            np = end + 1
            cB = nxt_c[np]
            if cB:
                m = (1 << cB) - 1
                base_sh = (length - end) * stride
                if run == 1:
                    b_val = nxt_H[np] | (m << base_sh)
                elif run == 2:
                    b_val = nxt_H[np] | ((m | (m << stride)) << base_sh)
                elif run == 3:
                    b_val = nxt_H[np] | ((m | (m << stride) | (m << (stride + stride))) << base_sh)
                else:
                    res = 0
                    cur_m = m
                    r_rem = run
                    sh = stride
                    while r_rem:
                        if r_rem & 1:
                            res = (res << sh) | cur_m
                        r_rem >>= 1
                        if r_rem:
                            cur_m |= cur_m << sh
                            sh <<= 1
                    b_val = nxt_H[np] | (res << base_sh)
                if c_prev:
                    H_prev |= b_val << c_prev
                    c_prev += cB
                else:
                    H_prev = b_val
                    c_prev = cB

    tot = c_prev
    if not tot:
        return 0, None, None, 0, 0
    H0 = H_prev
    all_m = (1 << tot) - 1
    has1 = [0] * length
    has0 = [0] * length
    f1 = 0
    f0 = 0
    for j in range(length - 1, -1, -1):
        h = H0 & all_m
        has1[j] = h
        has0[j] = all_m ^ h
        if h == all_m:
            f1 |= 1 << j
        elif not h:
            f0 |= 1 << j
        H0 >>= stride
    return all_m, has1, has0, f1, f0


def solve(R, C, row_clues, col_clues):
    BL = _BL
    BITS = _BITS
    full_r = (1 << C) - 1
    full_c = (1 << R) - 1
    r1 = [0] * R
    r0 = [0] * R
    c1 = [0] * C
    c0 = [0] * C

    for r in range(R):
        m1, m0 = _simple_boxes(C, row_clues[r])
        if m1 or m0:
            r1[r] |= m1
            r0[r] |= m0
            rb = BITS[r]
            x = m1
            while x:
                b = x & -x
                x ^= b
                c1[BL[b]] |= rb
            x = m0
            while x:
                b = x & -x
                x ^= b
                c0[BL[b]] |= rb

    for c in range(C):
        m1, m0 = _simple_boxes(R, col_clues[c])
        if m1 or m0:
            c1[c] |= m1
            c0[c] |= m0
            cb = BITS[c]
            x = m1
            while x:
                b = x & -x
                x ^= b
                r1[BL[b]] |= cb
            x = m0
            while x:
                b = x & -x
                x ^= b
                r0[BL[b]] |= cb

    r_unk = [full_r ^ (r1[r] | r0[r]) for r in range(R)]
    if not any(r_unk):
        return r1

    cache = {}
    rdom = [0] * R
    rh1 = [None] * R
    rh0 = [None] * R
    for r in range(R):
        u = r_unk[r]
        if not u:
            continue
        key = (C, tuple(row_clues[r]), r1[r], r0[r])
        v = cache.get(key)
        if v is None:
            v = _gen_line_bitsets(C, row_clues[r], r1[r], r0[r])
            cache[key] = v
        am, h1, h0, f1, f0 = v
        if not am:
            return None
        rdom[r] = am
        rh1[r] = h1
        rh0[r] = h0
        n1 = f1 & u
        n0 = f0 & u
        if n1 or n0:
            r_unk[r] = u ^ (n1 | n0)
            r1[r] |= n1
            r0[r] |= n0
            rb = BITS[r]
            x = n1
            while x:
                b = x & -x
                x ^= b
                c1[BL[b]] |= rb
            x = n0
            while x:
                b = x & -x
                x ^= b
                c0[BL[b]] |= rb

    if not any(r_unk):
        return r1

    c_unk = [full_c ^ (c1[c] | c0[c]) for c in range(C)]
    cdom = [0] * C
    ch1 = [None] * C
    ch0 = [None] * C
    dirty_r = 0
    for c in range(C):
        u = c_unk[c]
        if not u:
            continue
        key = (R, tuple(col_clues[c]), c1[c], c0[c])
        v = cache.get(key)
        if v is None:
            v = _gen_line_bitsets(R, col_clues[c], c1[c], c0[c])
            cache[key] = v
        am, h1, h0, f1, f0 = v
        if not am:
            return None
        cdom[c] = am
        ch1[c] = h1
        ch0[c] = h0
        n1 = f1 & u
        n0 = f0 & u
        if n1 or n0:
            c_unk[c] = u ^ (n1 | n0)
            cb = BITS[c]
            x = n1
            while x:
                b = x & -x
                x ^= b
                r = BL[b]
                r_unk[r] ^= cb
                r1[r] |= cb
                nd = rdom[r] & rh1[r][c]
                if not nd:
                    return None
                rdom[r] = nd
                dirty_r |= b
            x = n0
            while x:
                b = x & -x
                x ^= b
                r = BL[b]
                r_unk[r] ^= cb
                nd = rdom[r] & rh0[r][c]
                if not nd:
                    return None
                rdom[r] = nd
                dirty_r |= b

    wr = [1] * R
    wc = [1] * C

    def prop(rd, cd, ru, cu, rv, dr, dc):
        while dr or dc:
            while dr:
                rb = dr & -dr
                dr ^= rb
                r = BL[rb]
                u = ru[r]
                if not u:
                    continue
                d = rd[r]
                h1 = rh1[r]
                h0 = rh0[r]
                u_rem = u
                rv_r = rv[r]
                x = u
                while x:
                    b = x & -x
                    x ^= b
                    c = BL[b]
                    if not (d & h0[c]):
                        u_rem ^= b
                        rv_r |= b
                        cu_c = cu[c] ^ rb
                        cu[c] = cu_c
                        cdc = cd[c]
                        nd = cdc & ch1[c][r]
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return False
                        if nd != cdc:
                            cd[c] = nd
                            if cu_c:
                                dc |= b
                    elif not (d & h1[c]):
                        u_rem ^= b
                        cu_c = cu[c] ^ rb
                        cu[c] = cu_c
                        cdc = cd[c]
                        nd = cdc & ch0[c][r]
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return False
                        if nd != cdc:
                            cd[c] = nd
                            if cu_c:
                                dc |= b
                ru[r] = u_rem
                rv[r] = rv_r
            while dc:
                cb = dc & -dc
                dc ^= cb
                c = BL[cb]
                u = cu[c]
                if not u:
                    continue
                d = cd[c]
                h1 = ch1[c]
                h0 = ch0[c]
                u_rem = u
                x = u
                while x:
                    b = x & -x
                    x ^= b
                    r = BL[b]
                    if not (d & h0[r]):
                        u_rem ^= b
                        ru_r = ru[r] ^ cb
                        ru[r] = ru_r
                        rv[r] |= cb
                        rdr = rd[r]
                        nd = rdr & rh1[r][c]
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return False
                        if nd != rdr:
                            rd[r] = nd
                            if ru_r:
                                dr |= b
                    elif not (d & h1[r]):
                        u_rem ^= b
                        ru_r = ru[r] ^ cb
                        ru[r] = ru_r
                        rdr = rd[r]
                        nd = rdr & rh0[r][c]
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return False
                        if nd != rdr:
                            rd[r] = nd
                            if ru_r:
                                dr |= b
                cu[c] = u_rem
        return True

    r_val = r1
    if dirty_r:
        if not prop(rdom, cdom, r_unk, c_unk, r_val, dirty_r, 0):
            return None

    UC2 = _UC2
    cur = (rdom, cdom, r_unk, c_unk, r_val)
    stack = []
    while True:
        if cur is None:
            if not stack:
                return None
            rd, cd, ru, cu, rv, br, bc, val = stack.pop()
            rb = BITS[br]
            cb = BITS[bc]
            ru[br] ^= cb
            cu[bc] ^= rb
            if val:
                rv[br] |= cb
                nr = rd[br] & rh1[br][bc]
                nc = cd[bc] & ch1[bc][br]
            else:
                nr = rd[br] & rh0[br][bc]
                nc = cd[bc] & ch0[bc][br]
            if not (nr and nc):
                wr[br] += 1
                wc[bc] += 1
                continue
            rd[br] = nr
            cd[bc] = nc
            if not prop(rd, cd, ru, cu, rv, rb, cb):
                continue
            cur = (rd, cd, ru, cu, rv)

        rd, cd, ru, cu, rv = cur
        rcnt = [0] * R
        rs = [0.0] * R
        best_sc = 1e18
        is_r = True
        bi = -1
        for r in range(R):
            u = ru[r]
            if u:
                cnt = rd[r].bit_count()
                rcnt[r] = cnt
                sc = cnt / (wr[r] * UC2[u.bit_count()])
                rs[r] = sc
                if sc < best_sc:
                    best_sc = sc
                    is_r = True
                    bi = r
        if bi == -1:
            return rv

        ccnt = [0] * C
        cs = [0.0] * C
        for c in range(C):
            u = cu[c]
            if u:
                cnt = cd[c].bit_count()
                ccnt[c] = cnt
                sc = cnt / (wc[c] * UC2[u.bit_count()])
                cs[c] = sc
                if sc < best_sc:
                    best_sc = sc
                    is_r = False
                    bi = c

        if is_r:
            br = bi
            u = ru[br]
            bsc = 1e18
            bc = -1
            while u:
                b = u & -u
                u ^= b
                c = BL[b]
                sc = cs[c]
                if sc < bsc:
                    bsc = sc
                    bc = c
        else:
            bc = bi
            u = cu[bc]
            bsc = 1e18
            br = -1
            while u:
                b = u & -u
                u ^= b
                r = BL[b]
                sc = rs[r]
                if sc < bsc:
                    bsc = sc
                    br = r

        r1v = (rd[br] & rh1[br][bc]).bit_count()
        r0v = rcnt[br] - r1v
        c1v = (cd[bc] & ch1[bc][br]).bit_count()
        c0v = ccnt[bc] - c1v
        fv = 1 if r1v * c1v >= r0v * c0v else 0

        rd1, cd1, ru1, cu1, rv1 = rd[:], cd[:], ru[:], cu[:], rv[:]
        rb = BITS[br]
        cb = BITS[bc]
        ru1[br] ^= cb
        cu1[bc] ^= rb
        if fv:
            rv1[br] |= cb
            nr = rd1[br] & rh1[br][bc]
            nc = cd1[bc] & ch1[bc][br]
        else:
            nr = rd1[br] & rh0[br][bc]
            nc = cd1[bc] & ch0[bc][br]
        if nr and nc:
            rd1[br] = nr
            cd1[bc] = nc
            if prop(rd1, cd1, ru1, cu1, rv1, rb, cb):
                stack.append((rd, cd, ru, cu, rv, br, bc, 1 - fv))
                cur = (rd1, cd1, ru1, cu1, rv1)
                continue
        else:
            wr[br] += 1
            wc[bc] += 1

        ru[br] ^= cb
        cu[bc] ^= rb
        if not fv:
            rv[br] |= cb
            nr = rd[br] & rh1[br][bc]
            nc = cd[bc] & ch1[bc][br]
        else:
            nr = rd[br] & rh0[br][bc]
            nc = cd[bc] & ch0[bc][br]
        if nr and nc:
            rd[br] = nr
            cd[bc] = nc
            if prop(rd, cd, ru, cu, rv, rb, cb):
                cur = (rd, cd, ru, cu, rv)
                continue
        else:
            wr[br] += 1
            wc[bc] += 1
        cur = None


def _run():
    o_bin = getattr(os, "O_BINARY", 0)
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = ""
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_name = name
            break
    fd = os.open(in_dir + "/" + in_name, os.O_RDONLY | o_bin)
    chunks = []
    while True:
        chunk = os.read(fd, 65536)
        if not chunk:
            break
        chunks.append(chunk)
    os.close(fd)
    lines = b"".join(chunks).split(b"\n")
    p0 = lines[0].split()
    R = int(p0[0])
    C = int(p0[1])
    row_clues = []
    for i in range(1, 1 + R):
        s = lines[i].strip()
        row_clues.append([] if s == b"0" else [int(x) for x in s.split()])
    col_clues = []
    for i in range(1 + R, 1 + R + C):
        s = lines[i].strip()
        col_clues.append([] if s == b"0" else [int(x) for x in s.split()])

    r_val = solve(R, C, row_clues, col_clues)
    out = bytearray(R * (C + 1))
    idx = 0
    for r in range(R):
        v = r_val[r]
        for c in range(C):
            out[idx] = 35 if (v >> c) & 1 else 46
            idx += 1
        out[idx] = 10
        idx += 1

    out_path = out_dir + "/" + in_name[:-3] + ".out"
    ofd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | o_bin, 0o666)
    os.write(ofd, out)
    os.close(ofd)
    os._exit(0)


if __name__ == "__main__":
    _run()
