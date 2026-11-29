import numpy as np

EDGES = [
    (1, 2), (1, 3), (1, 5), (1, 6), (2, 3), (2, 5), (3, 5), (3, 6),
    (3, 7), (4, 6), (5, 7), (5, 8), (6, 8), (7, 9), (7, 10), (7, 11),
    (7, 13), (7, 14), (9, 11), (9, 13), (10, 13), (10, 14), (11, 13),
    (11, 15), (12, 13), (12, 14), (12, 15), (13, 14), (14, 15),
]
N = 15
A = np.zeros((N, N), dtype=int)
for i, j in EDGES:
    A[i - 1, j - 1] = A[j - 1, i - 1] = 1


def fiedler(vertices):
    """Return lambda_2 and a unit Fiedler vector in the supplied vertex order."""
    idx = np.asarray(vertices, dtype=int) - 1
    B = A[np.ix_(idx, idx)]
    L = np.diag(B.sum(axis=1)) - B
    vals, vecs = np.linalg.eigh(L)
    x = vecs[:, 1].copy()
    if x[0] > 0:  # orient consistently with the report
        x *= -1
    return vals[1], x


def split(vertices):
    value, x = fiedler(vertices)
    left = [v for v, xi in zip(vertices, x) if xi < 0]
    right = [v for v, xi in zip(vertices, x) if xi >= 0]
    return value, x, left, right


print("Exercise 6: 15-marmot graph")
print("degree sequence =", A.sum(axis=1).tolist())
reach2 = (np.eye(N, dtype=int) + A + A @ A) > 0
reach3 = reach2 | ((A @ A) @ A > 0)
print("vertices reaching all vertices within <=2 steps =",
      [i + 1 for i, row in enumerate(reach2) if row.all()])
print("vertices reaching all vertices within <=3 steps =",
      [i + 1 for i, row in enumerate(reach3) if row.all()])
print("reachable counts within <=3 steps =", reach3.sum(axis=1).tolist())

vertices = list(range(1, N + 1))
lam, x, V1, V2 = split(vertices)
print(f"lambda_2(G) = {lam:.6f}")
print("Fiedler vector =", np.array2string(x, precision=6))
print("first split =", V1, "|", V2)
for group in (V1, V2):
    sublam, subx, left, right = split(group)
    print(f"lambda_2(G[{group}]) = {sublam:.6f}")
    print("  vector =", np.array2string(subx, precision=6))
    print("  split =", left, "|", right)