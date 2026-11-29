import numpy as np

N = 15
# Undirected interaction counts, read from Figure 1.26.  Each pair is listed once.
WEIGHTED_EDGES = [
    (1, 2, 10), (1, 3, 3), (1, 5, 6), (1, 6, 10),
    (2, 3, 6), (2, 5, 4), (3, 5, 3), (3, 6, 15), (3, 7, 13),
    (4, 6, 13), (5, 7, 12), (5, 8, 7), (6, 8, 13),
    (7, 9, 1), (7, 10, 1), (7, 11, 1), (7, 13, 9), (7, 14, 5),
    (9, 11, 11), (9, 13, 8), (10, 13, 6), (10, 14, 3),
    (11, 13, 11), (11, 15, 10), (12, 13, 15), (12, 14, 12),
    (12, 15, 15), (13, 14, 10), (14, 15, 14),
]


def matrices(edges):
    W = np.zeros((N, N), dtype=float)
    for i, j, w in edges:
        W[i - 1, j - 1] = W[j - 1, i - 1] = w
    L = np.diag(W.sum(axis=1)) - W
    return W, L


def fiedler(L):
    vals, vecs = np.linalg.eigh(L)
    x = vecs[:, 1].copy()
    if x[0] > 0:
        x *= -1
    return vals, x


W, L = matrices(WEIGHTED_EDGES)
vals, x = fiedler(L)
left = [i + 1 for i, z in enumerate(x) if z < 0]
right = [i + 1 for i, z in enumerate(x) if z >= 0]
cut = [(i, j, w) for i, j, w in WEIGHTED_EDGES
       if (i in left) != (j in left)]

print("Exercise 8: weighted 15-marmot graph")
print("total edge weight =", int(W.sum() / 2))
print("weighted Laplacian =\n", L.astype(int))
print(f"lambda_2 = {vals[1]:.6f}; lambda_3 = {vals[2]:.6f}")
print("unit Fiedler vector =", np.array2string(x, precision=6))
print("sign partition =", left, "|", right)
print("cut edges =", cut, "; cut weight =", sum(w for _, _, w in cut))

# Sensitivity example described in the report: double the three weight-1 ties.
perturbed = [(i, j, w + 1 if (i, j) in {(7, 9), (7, 10), (7, 11)} else w)
             for i, j, w in WEIGHTED_EDGES]
_, Lp = matrices(perturbed)
vp, xp = fiedler(Lp)
print(f"after doubling (7,9),(7,10),(7,11), x_7 = {xp[6]:.6f}")

def sweep(edges, vector):
    order = np.argsort(vector)
    best = None
    for q in range(1, N):
        S = set((order[:q] + 1).tolist())
        crossing = sum(w for i, j, w in edges if (i in S) != (j in S))
        record = (crossing / (q * (N - q)), q, crossing, sorted(S))
        if best is None or record[0] < best[0]:
            best = record
    return best


def best_product_cut(edges):
    """Exhaustively minimize cut_weight/(|S||Sbar|), fixing vertex 1 in S."""
    best = None
    for mask in range((1 << (N - 1)) - 1):
        S = {1} | {i + 2 for i in range(N - 1) if (mask >> i) & 1}
        q = len(S)
        cut_weight = sum(w for i, j, w in edges if (i in S) != (j in S))
        record = (cut_weight / (q * (N - q)), q, cut_weight, sorted(S))
        if best is None or record[0] < best[0]:
            best = record
    return best


print("best weighted product-ratio sweep cut =", sweep(WEIGHTED_EDGES, x))
print("best product-ratio threshold after the three weight changes =",
      sweep(perturbed, xp))
print("exhaustive weighted product-ratio minimum =", best_product_cut(WEIGHTED_EDGES))
print("exhaustive unweighted product-ratio minimum =",
      best_product_cut([(i, j, 1) for i, j, _ in WEIGHTED_EDGES]))