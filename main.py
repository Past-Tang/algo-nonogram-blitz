import os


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
    full = (1 << length) - 1
    if not clue:
        if k1:
            return 0, None, None
        return 1, [0] * length, [1] * length
    k = len(clue)
    min_rem = [0] * (k + 1)
    for i in range(k - 1, -1, -1):
        min_rem[i] = clue[i] + (min_rem[i + 1] + 1 if i + 1 < k else 0)
    pats = []

    def rec(idx, pos, cur):
        if idx == k:
            if not (k1 & (full ^ ((1 << pos) - 1))):
                pats.append(cur)
            return
        run = clue[idx]
        max_s = length - min_rem[idx]
        rb = (1 << run) - 1
        for s in range(pos, max_s + 1):
            if s > pos and (k1 & (((1 << s) - 1) ^ ((1 << pos) - 1))):
                break
            m = rb << s
            if not (k0 & m):
                nxt = s + run
                if nxt < length:
                    if not (k1 & (1 << nxt)):
                        rec(idx + 1, nxt + 1, cur | m)
                else:
                    rec(idx + 1, nxt, cur | m)

    rec(0, 0, 0)
    cnt = len(pats)
    if not cnt:
        return 0, None, None
    all_m = (1 << cnt) - 1
    has1 = [0] * length
    for idx, p in enumerate(pats):
        bit = 1 << idx
        x = p
        while x:
            b = x & -x
            has1[b.bit_length() - 1] |= bit
            x ^= b
    has0 = [all_m ^ h for h in has1]
    return all_m, has1, has0


def solve(R, C, row_clues, col_clues):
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
            rb = 1 << r
            x = m1
            while x:
                b = x & -x
                x ^= b
                c1[b.bit_length() - 1] |= rb
            x = m0
            while x:
                b = x & -x
                x ^= b
                c0[b.bit_length() - 1] |= rb

    for c in range(C):
        m1, m0 = _simple_boxes(R, col_clues[c])
        if m1 or m0:
            c1[c] |= m1
            c0[c] |= m0
            cb = 1 << c
            x = m1
            while x:
                b = x & -x
                x ^= b
                r1[b.bit_length() - 1] |= cb
            x = m0
            while x:
                b = x & -x
                x ^= b
                r0[b.bit_length() - 1] |= cb

    r_unk = [full_r ^ (r1[r] | r0[r]) for r in range(R)]
    if not any(r_unk):
        return r1
    c_unk = [full_c ^ (c1[c] | c0[c]) for c in range(C)]

    rdom = [0] * R
    rh1 = [None] * R
    rh0 = [None] * R
    for r in range(R):
        if r_unk[r]:
            am, h1, h0 = _gen_line_bitsets(C, row_clues[r], r1[r], r0[r])
            if not am:
                return None
            rdom[r] = am
            rh1[r] = h1
            rh0[r] = h0

    cdom = [0] * C
    ch1 = [None] * C
    ch0 = [None] * C
    for c in range(C):
        if c_unk[c]:
            am, h1, h0 = _gen_line_bitsets(R, col_clues[c], c1[c], c0[c])
            if not am:
                return None
            cdom[c] = am
            ch1[c] = h1
            ch0[c] = h0

    def prop(rd, cd, ru, cu, rv, dr, dc):
        while dr or dc:
            while dr:
                rb = dr & -dr
                dr ^= rb
                r = rb.bit_length() - 1
                u = ru[r]
                if not u:
                    continue
                d = rd[r]
                h1 = rh1[r]
                h0 = rh0[r]
                x = u
                while x:
                    b = x & -x
                    x ^= b
                    c = b.bit_length() - 1
                    if not (d & h0[c]):
                        ru[r] ^= b
                        rv[r] |= b
                        cu[c] ^= rb
                        nd = cd[c] & ch1[c][r]
                        if not nd:
                            return False
                        if nd != cd[c]:
                            cd[c] = nd
                            dc |= b
                    elif not (d & h1[c]):
                        ru[r] ^= b
                        cu[c] ^= rb
                        nd = cd[c] & ch0[c][r]
                        if not nd:
                            return False
                        if nd != cd[c]:
                            cd[c] = nd
                            dc |= b
            while dc:
                cb = dc & -dc
                dc ^= cb
                c = cb.bit_length() - 1
                u = cu[c]
                if not u:
                    continue
                d = cd[c]
                h1 = ch1[c]
                h0 = ch0[c]
                x = u
                while x:
                    b = x & -x
                    x ^= b
                    r = b.bit_length() - 1
                    if not (d & h0[r]):
                        cu[c] ^= b
                        ru[r] ^= cb
                        rv[r] |= cb
                        nd = rd[r] & rh1[r][c]
                        if not nd:
                            return False
                        if nd != rd[r]:
                            rd[r] = nd
                            dr |= b
                    elif not (d & h1[r]):
                        cu[c] ^= b
                        ru[r] ^= cb
                        nd = rd[r] & rh0[r][c]
                        if not nd:
                            return False
                        if nd != rd[r]:
                            rd[r] = nd
                            dr |= b
        return True

    r_val = r1
    if not prop(rdom, cdom, r_unk, c_unk, r_val, full_c, full_r):
        return None

    stack = [(rdom, cdom, r_unk, c_unk, r_val)]
    while stack:
        rd, cd, ru, cu, rv = stack.pop()
        best_cnt = 10**9
        best_is_r = True
        best_i = -1
        for r in range(R):
            if ru[r]:
                cnt = rd[r].bit_count()
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_is_r = True
                    best_i = r
        for c in range(C):
            if cu[c]:
                cnt = cd[c].bit_count()
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_is_r = False
                    best_i = c
        if best_i == -1:
            return rv

        if best_is_r:
            r = best_i
            d = rd[r]
            rb = 1 << r
            while d:
                pb = d & -d
                d ^= pb
                rd2, cd2, ru2, cu2, rv2 = rd[:], cd[:], ru[:], cu[:], rv[:]
                rd2[r] = pb
                if prop(rd2, cd2, ru2, cu2, rv2, rb, 0):
                    stack.append((rd2, cd2, ru2, cu2, rv2))
        else:
            c = best_i
            d = cd[c]
            cb = 1 << c
            while d:
                pb = d & -d
                d ^= pb
                rd2, cd2, ru2, cu2, rv2 = rd[:], cd[:], ru[:], cu[:], rv[:]
                cd2[c] = pb
                if prop(rd2, cd2, ru2, cu2, rv2, 0, cb):
                    stack.append((rd2, cd2, ru2, cu2, rv2))
    return None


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


if __name__ == "__main__":
    _run()
