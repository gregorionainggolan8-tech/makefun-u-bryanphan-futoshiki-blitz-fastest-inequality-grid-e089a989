"""Futoshiki Blitz solver.

Approach: bitmask candidate domains with queue-driven propagation.
When a cell's domain shrinks we push it on a work queue; processing it
removes a singleton value from its row/column peers and pushes each
inequality's bound through the neighbouring (possibly empty) cell:
a < b trims a below max(b) and b above min(a).  Every value a cell
loses also triggers a hidden-single check for that value in the
affected row/column (a value with one remaining home is forced, a
value with none is a contradiction).  Row/column units and peers are
precomputed per grid size and cached across puzzles.  Search branches
on the cell with the fewest candidates left (MRV, ties by inequality
degree).
"""
import os
import sys

# Keep-masks for inequality bounds, indexed by a value v (1..8):
# GT[v] keeps values > v, LT[v] keeps values < v.
GT = [0] + [((1 << 9) - 1) ^ ((1 << (v + 1)) - 1) for v in range(1, 9)]
LT = [0] + [(1 << v) - 2 for v in range(1, 9)]

_cache = {}


def _geometry(n):
    """Row/column peers and units for an n x n grid (cached)."""
    g = _cache.get(n)
    if g is None:
        rows = [tuple(r * n + c for c in range(n)) for r in range(n)]
        cols = [tuple(r * n + c for r in range(n)) for c in range(n)]
        row_peers = []
        col_peers = []
        row_unit = []
        col_unit = []
        for r in range(n):
            for c in range(n):
                row_peers.append(rows[r][:c] + rows[r][c + 1:])
                col_peers.append(cols[c][:r] + cols[c][r + 1:])
                row_unit.append(rows[r])
                col_unit.append(cols[c])
        g = (row_unit, col_unit, row_peers, col_peers)
        _cache[n] = g
    return g


def solve_one(n, givens, ineqs):
    """Return the solved grid as a flat list of values 1..n."""
    m = n * n
    full = (1 << (n + 1)) - 2
    row_unit, col_unit, row_peers, col_peers = _geometry(n)
    gt = [[] for _ in range(m)]  # gt[i]: cells that must exceed i
    lt = [[] for _ in range(m)]  # lt[i]: cells that must be below i
    degree = [0] * m
    for a, b in ineqs:
        gt[a].append(b)
        lt[b].append(a)
        degree[a] += 1
        degree[b] += 1

    def propagate(dom, stack, hidden):
        """Propagate to a fixed point in place; False on contradiction.

        stack: cells whose domain just shrank.
        hidden: (cell, removed_mask, mode) events; mode 0 checks the
        removed values in both the row and column, 1 row only,
        2 column only (used when the other unit already holds the
        value as a singleton).
        """
        inq = bytearray(m)
        queue = []
        for i in stack:
            if not inq[i]:
                inq[i] = 1
                queue.append(i)
        while queue or hidden:
            while hidden:
                cell, removed, mode = hidden.pop()
                units = (row_unit[cell], col_unit[cell]) if mode == 0 else \
                    (row_unit[cell],) if mode == 1 else (col_unit[cell],)
                rem = removed
                while rem:
                    bit = rem & -rem
                    rem ^= bit
                    for unit in units:
                        cand = -1
                        cnt = 0
                        for q in unit:
                            if dom[q] & bit:
                                cnt += 1
                                cand = q
                                if cnt > 1:
                                    break
                        if cnt == 0:
                            return False
                        if cnt == 1 and dom[cand] != bit:
                            lost = dom[cand] ^ bit
                            dom[cand] = bit
                            if not inq[cand]:
                                inq[cand] = 1
                                queue.append(cand)
                            hidden.append((cand, lost, 0))
            while queue:
                i = queue.pop()
                inq[i] = 0
                d = dom[i]
                if d & (d - 1) == 0:  # singleton: leave row and column
                    for p in row_peers[i]:
                        old = dom[p]
                        if old & d:
                            new = old ^ d
                            if not new:
                                return False
                            dom[p] = new
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                            hidden.append((p, d, 2))
                    for p in col_peers[i]:
                        old = dom[p]
                        if old & d:
                            new = old ^ d
                            if not new:
                                return False
                            dom[p] = new
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                            hidden.append((p, d, 1))
                if gt[i]:
                    keep = GT[(d & -d).bit_length() - 1]
                    for j in gt[i]:
                        old = dom[j]
                        new = old & keep
                        if new != old:
                            if not new:
                                return False
                            dom[j] = new
                            if not inq[j]:
                                inq[j] = 1
                                queue.append(j)
                            hidden.append((j, old ^ new, 0))
                if lt[i]:
                    keep = LT[d.bit_length() - 1]
                    for j in lt[i]:
                        old = dom[j]
                        new = old & keep
                        if new != old:
                            if not new:
                                return False
                            dom[j] = new
                            if not inq[j]:
                                inq[j] = 1
                                queue.append(j)
                            hidden.append((j, old ^ new, 0))
                if hidden:
                    break
        return True

    def search(dom, stack, hidden):
        if not propagate(dom, stack, hidden):
            return None
        # MRV: fewest candidates, tie-break on inequality degree.
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i, d in enumerate(dom):
            cnt = d.bit_count()
            if cnt > 1 and (cnt < best_cnt or
                            (cnt == best_cnt and degree[i] > best_deg)):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
                if cnt == 2 and degree[i] >= 4:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            res = search(nd, [best], [(best, dom[best] ^ bit, 0)])
            if res is not None:
                return res
        return None

    dom = [full] * m
    stack = []
    hidden = []
    for i, v in enumerate(givens):
        if v:
            bit = 1 << v
            dom[i] = bit
            stack.append(i)
            hidden.append((i, full ^ bit, 0))
    for a, b in ineqs:
        stack.append(a)
        stack.append(b)
    solved = search(dom, stack, hidden)
    return [d.bit_length() - 1 for d in solved]


def solve_all(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        grid = solve_one(n, givens, ineqs)
        for r in range(n):
            out_lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve_all(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.buffer.write(solve_all(data))


if __name__ == "__main__":
    main()
