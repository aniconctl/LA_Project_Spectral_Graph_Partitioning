import numpy as np

A = np.array([
    [0, 1, 0, 0, 0, 0, 1, 1, 0, 0],
    [1, 0, 1, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 1, 0, 1, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 1, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 1, 0, 0, 0],
    [1, 0, 0, 0, 0, 1, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 0, 0, 0, 1, 0, 1],
    [0, 0, 0, 0, 0, 0, 0, 1, 1, 0],
], dtype=float)

L = np.diag(A.sum(axis=1)) - A
values, vectors = np.linalg.eigh(L)
vector = vectors[:, 1].copy()
if vector[0] < 0:
    vector *= -1

print("Exercise 4")
print(f"lambda_2 = {values[1]:.6f}")
print("unit Fiedler vector =", np.array2string(vector, precision=6))
print("negative/positive sign sets =",
      [i + 1 for i, x in enumerate(vector) if x < 0], "|",
      [i + 1 for i, x in enumerate(vector) if x >= 0])