#!/usr/bin/env python3
"""Check the finite inputs to the Coxeter quotient theorem.
Reduction modulo two gives a 120-vertex graph. A squared lies in the
kernel and (A^(2h))[0,0] = 1 + 6h, so the order modulo 2k is at least
120*k/gcd(k,3). Check the canonical matching in matrix coordinates,
all 16,110 deletions, and the lifted cubic complement modulo four.
"""
if not __debug__:
    raise SystemExit("Run with assertions enabled.")
import json, math, os
from collections import deque

#  Step 1: Exact integer matrices of W(K_4) in GL(4, Z) 
def make_s(i):
    # s_i(x) = x + (sum_{j!=i} x_j - 2 x_i) e_i
    M = [[1 if r == c else 0 for c in range(4)] for r in range(4)]
    for c in range(4):
        M[i][c] = -1 if c == i else 1
    return M

def matmul(A, B, mod=None):
    R = [[0]*4 for _ in range(4)]
    for r in range(4):
        for c in range(4):
            s = sum(A[r][k] * B[k][c] for k in range(4))
            R[r][c] = s % mod if mod is not None else s
    return R

def mat_key(A):
    return tuple(A[r][c] for r in range(4) for c in range(4))

I4 = [[1 if r == c else 0 for c in range(4)] for r in range(4)]
S = [make_s(i) for i in range(4)]

print("=== 1. Exact Integer Coxeter Relations in GL(4, Z) ===")
for i in range(4):
    assert matmul(S[i], S[i]) == I4, f"s_{i}^2 != I"
    for j in range(i + 1, 4):
        P = matmul(S[i], S[j])
        P3 = matmul(matmul(P, P), P)
        assert P3 == I4, f"(s_{i} s_{j})^3 != I"
print("  Verified s_i^2 = I and (s_i s_j)^3 = I over Z for all 0 <= i < j <= 3!")

# Step 2: Unbounded order proof A = (s_0 s_1 s_2)^2 = I + B
P012 = matmul(matmul(S[0], S[1]), S[2])
A = matmul(P012, P012)
B = [[A[r][c] - I4[r][c] for c in range(4)] for r in range(4)]
assert any(v % 2 for row in B for v in row)
assert all((v-i) % 2 == 0 for row,unit in zip(matmul(A,A),I4) for v,i in zip(row,unit))
B2 = matmul(B, B)
B3 = matmul(B2, B)
assert B3 == [[0]*4 for _ in range(4)], "B^3 != 0"
assert B[0][0] == 3 and B2[0][0] == 0, f"Unexpected B[0][0]={B[0][0]}, B2[0][0]={B2[0][0]}"
print("  Verified A = (s_0 s_1 s_2)^2 = I + B has B^3 = 0, B[0][0] = 3, (B^2)[0][0] = 0 => (A^h)[0][0] = 1 + 3h (order -> inf)!")

#  Step 3: Build W(K_4) mod 2 from scratch 
def build_wk4_mod(mod):
    S_mod = [[[x % mod for x in row] for row in M] for M in S]
    id_key = mat_key([[x % mod for x in row] for row in I4])
    idx = {id_key: 0}
    mats = [[[x % mod for x in row] for row in I4]]
    adj = []
    q = deque([0])
    while q:
        u = q.popleft()
        Mu = mats[u]
        row_adj = [-1]*4
        for c in range(4):
            Mv = matmul(Mu, S_mod[c], mod=mod)
            kv = mat_key(Mv)
            if kv not in idx:
                idx[kv] = len(mats)
                mats.append(Mv)
                q.append(idx[kv])
            row_adj[c] = idx[kv]
        adj.append(row_adj)
    edges = []
    for u in range(len(mats)):
        for c in range(4):
            v = adj[u][c]
            assert adj[v][c] == u and u != v
            if u < v:
                edges.append((u, v, c))
    return len(mats), mats, adj, edges

n2, mats2, adj2, edges2 = build_wk4_mod(2)
assert n2 == 120 and len(edges2) == 240, f"Unexpected W2 size: n={n2}, m={len(edges2)}"
print(f"\n=== 2. Built W(K_4) mod 2 from scratch: n={n2}, m={len(edges2)} ===")

# Verify bipartiteness and girth 6 of W(K_4) mod 2
color_bip = [-1]*n2
color_bip[0] = 0
q = deque([0])
while q:
    u = q.popleft()
    for c in range(4):
        v = adj2[u][c]
        if color_bip[v] == -1:
            color_bip[v] = 1 - color_bip[u]
            q.append(v)
        else:
            assert color_bip[v] == 1 - color_bip[u], "Not bipartite!"
# Check girth >= 6: BFS to depth 2 from every vertex has no collisions
for s in range(n2):
    dist = {s: 0}
    parent = {s: -1}
    q = deque([s])
    while q:
        u = q.popleft()
        if dist[u] == 3:
            continue
        for c in range(4):
            v = adj2[u][c]
            if v == parent[u]:
                continue
            if v in dist:
                assert dist[u] + dist[v] + 1 >= 6, f"Short cycle of length {dist[u]+dist[v]+1}!"
            else:
                dist[v] = dist[u] + 1
                parent[v] = u
                q.append(v)
print("  Verified W(K_4) mod 2 is bipartite and has girth exactly 6!")

# Enumerate all 120 Coxeter hexagons (s_i s_j)^3 = 1
e2id = {(min(u, v), max(u, v), c): i for i, (u, v, c) in enumerate(edges2)}
hexagons = []
for c1 in range(4):
    for c2 in range(c1 + 1, 4):
        vis = [False]*n2
        for s in range(n2):
            if vis[s]: continue
            cyc_e = []
            cur = s
            for step in range(6):
                vis[cur] = True
                cc = c1 if step % 2 == 0 else c2
                nxt = adj2[cur][cc]
                cyc_e.append(e2id[(min(cur, nxt), max(cur, nxt), cc)])
                cur = nxt
            assert cur == s
            hexagons.append(tuple(cyc_e))
assert len(hexagons) == 120
edge_to_hex = [[] for _ in range(len(edges2))]
for hid, h in enumerate(hexagons):
    for eid in h:
        edge_to_hex[eid].append(hid)
assert all(len(x) == 3 for x in edge_to_hex)
print("  Verified all 120 Coxeter hexagons (each edge on exactly 3 hexagons)!")

#  Step 4: Verify C_4-free bipartite shore edge upper bounds for 7 <= a <= 12 
print("\n=== 3. Exact C_4-Free Bipartite Shore Bounds (7 <= a <= 12) ===")
for a in range(7, 13):
    max_e = 0
    for x in range(1, a):
        y = a - x
        # Max edges z in C_4-free bipartite graph with parts (x, y) and max degree <= 4
        for z in range(min(4 * x, 4 * y), -1, -1):
            # Minimum sum_{u in X} C(d_u, 2) for sum d_u = z is achieved by balanced degrees
            q_x, r_x = divmod(z, x)
            sum_c2_x = r_x * (q_x + 1) * q_x // 2 + (x - r_x) * q_x * (q_x - 1) // 2
            q_y, r_y = divmod(z, y)
            sum_c2_y = r_y * (q_y + 1) * q_y // 2 + (y - r_y) * q_y * (q_y - 1) // 2
            if sum_c2_x <= y * (y - 1) // 2 and sum_c2_y <= x * (x - 1) // 2:
                if z > max_e:
                    max_e = z
                break
    bdry = 4 * a - 2 * max_e
    assert bdry >= 14, f"Shore bound failed at a={a}: bdry={bdry}"
    print(f"  a={a:2d}: max internal edges e <= {max_e:2d} => boundary 4a - 2e >= {bdry} >= 14 (PASS)")

#  Step 5: Load canonical matrix-coordinate certificate & certify 3-EC + 16,110/16,110 percolation 
print("\n=== 4. Exact Certification of Perfect Matching M on W(K_4) mod 2 ===")
here = os.path.dirname(os.path.abspath(__file__))
canon_cert_path = os.path.join(here, "W2_percolating_M_canonical.json")
with open(canon_cert_path) as f:
    canon = json.load(f)

idx2 = {mat_key(mats2[u]): u for u in range(n2)}
M_eids = []
for k1, k2, c in canon["M_matrix_edges"]:
    u = idx2[tuple(k1)]
    v = idx2[tuple(k2)]
    assert adj2[u][c] == v, f"Certificate edge ({u}, {v}, {c}) not in W(K_4) mod 2!"
    M_eids.append(e2id[(min(u, v), max(u, v), c)])
M_eids = sorted(M_eids)
assert len(M_eids) == 60 and len(set(M_eids)) == 60
M_set = set(M_eids)

# Decode the short matching printed in the theorem in breadth-first order.
digits = iter("0030210003 2332130033 0202223031 1332311300 0032130200 1011221001".replace(" ", ""))
matched, decoded = set(), set()
for u in range(n2):
    if u in matched:
        continue
    c = int(next(digits))
    v = adj2[u][c]
    assert v not in matched and u < v
    matched.update((u, v))
    decoded.add(e2id[(u, v, c)])
assert next(digits, None) is None and decoded == M_set and len(matched) == n2
print("  Printed matching agrees with the matrix certificate.")
K_eids = [i for i in range(240) if i not in M_set]
assert len(K_eids) == 180

# Check M is a perfect matching
degM = [0]*n2
for eid in M_eids:
    u, v, _ = edges2[eid]
    degM[u] += 1; degM[v] += 1
assert all(d == 1 for d in degM), "M is not a perfect matching!"
print("  Verified M is a valid 60-edge perfect matching on from-scratch W(K_4) mod 2!")

# Check K_2 is 3-edge-connected (exact Tarjan bridge check over ALL 180 single-edge deletions!)
K_adj = [[] for _ in range(n2)]
for eid in K_eids:
    u, v, _ = edges2[eid]
    K_adj[u].append((v, eid)); K_adj[v].append((u, eid))

def has_bridge(n_v, adj_list, ban):
    tin = [-1]*n_v; low = [0]*n_v
    timer = 1; visited = 1
    tin[0] = low[0] = 0
    stack = [(0, -1, 0)]
    while stack:
        u, pe, i = stack[-1]
        if i < len(adj_list[u]):
            stack[-1] = (u, pe, i + 1)
            v, e = adj_list[u][i]
            if e == ban or e == pe: continue
            if tin[v] != -1:
                if tin[v] < low[u]: low[u] = tin[v]
            else:
                tin[v] = low[v] = timer; timer += 1; visited += 1
                stack.append((v, e, 0))
        else:
            stack.pop()
            if stack:
                pu = stack[-1][0]
                if low[u] < low[pu]: low[pu] = low[u]
                if low[u] > tin[pu]: return True
    return visited < n_v

assert not has_bridge(n2, K_adj, -1), "K_2 has a bridge!"
for eid in K_eids:
    assert not has_bridge(n2, K_adj, eid), f"K_2 has a 2-edge cut containing edge {eid}!"
print("  CERTIFIED: K_2 = (W(K_4) mod 2) - M is 3-EDGE-CONNECTED (0 bridges across all 180 edge deletions)!")

# Check ALL C(180, 2) = 16,110 edge-pair deletions percolate via Coxeter hexagons to all 240 edges!
def percolate(present_mask):
    present = bytearray(present_mask)
    cnt = sum(present)
    missing = [0]*120
    q = deque()
    for hid, h in enumerate(hexagons):
        mc = 0
        for eid in h:
            if not present[eid]: mc += 1
        missing[hid] = mc
        if mc == 1: q.append(hid)
    while q:
        hid = q.popleft()
        if missing[hid] != 1: continue
        for eid in hexagons[hid]:
            if not present[eid]:
                present[eid] = 1; cnt += 1
                for h2 in edge_to_hex[eid]:
                    missing[h2] -= 1
                    if missing[h2] == 1: q.append(h2)
                break
    return cnt

base = bytearray(240)
for eid in K_eids: base[eid] = 1
assert percolate(base) == 240
checked_pairs = 0
for i in range(len(K_eids)):
    f1 = K_eids[i]
    base[f1] = 0
    for j in range(i + 1, len(K_eids)):
        f2 = K_eids[j]
        base[f2] = 0
        assert percolate(base) == 240, f"Percolation failed for pair ({f1}, {f2})!"
        checked_pairs += 1
        base[f2] = 1
    base[f1] = 1
assert checked_pairs == 180 * 179 // 2 == 16110
print(f"  CERTIFIED: ALL {checked_pairs}/{checked_pairs} pairs {{f_1, f_2}} in E(K_2) percolate to ALL 240 edges of W(K_4) mod 2 (0 failures)!")

#  Step 6: Independent Direct Audit on W(K_4) mod 4 (n = 3,840) 
print("\n=== 5. Independent Direct Audit on W(K_4) mod 4 (n = 3,840) ===")
n4, mats4, adj4, edges4 = build_wk4_mod(4)
assert n4 == 3840 and len(edges4) == 7680
idx2 = {mat_key(mats2[u]): u for u in range(n2)}
pi = [idx2[mat_key([[x % 2 for x in row] for row in M])] for M in mats4]
K4_adj = [[] for _ in range(n4)]
degM4 = [0]*n4
k4_e = 0
for u, v, c in edges4:
    pu, pv = pi[u], pi[v]
    eid2 = e2id[(min(pu, pv), max(pu, pv), c)]
    if eid2 in M_set:
        degM4[u] += 1; degM4[v] += 1
    else:
        K4_adj[u].append((v, k4_e)); K4_adj[v].append((u, k4_e))
        k4_e += 1
assert all(d == 1 for d in degM4) and k4_e == 5760
# Build a spanning tree of K4 and verify 0 bridges after deleting every tree edge!
seen = [False]*n4; seen[0] = True
tree_edges = []
q = deque([0])
while q:
    u = q.popleft()
    for v, e in K4_adj[u]:
        if not seen[v]:
            seen[v] = True; tree_edges.append(e); q.append(v)
assert len(tree_edges) == n4 - 1
assert not has_bridge(n4, K4_adj, -1)
for te in tree_edges:
    assert not has_bridge(n4, K4_adj, te), f"K4 2-cut at tree edge {te}!"
print(f"  CERTIFIED: From-scratch W(K_4) mod 4 (n={n4}) lifted K_4 is 3-EDGE-CONNECTED (0 bridges across all {len(tree_edges)} tree-edge deletions)!")
print("\nALL CHECKS FOR INFINITE COXETER FAMILY W(K_4) MOD 2k (ALL k >= 1) PASSED 100%!")
