import numpy as np

A = np.array([
    [0, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 1, 0, 1, 1, 0],
    [0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0],
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0],
    [0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1],
    [0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0],
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0],
], dtype=int)


def reachability_matrices(adj, max_steps=3):
    """Compute R_k = 1[I + A + ... + A^k > 0] for k = 1, ..., max_steps."""
    n = adj.shape[0]
    cumulative_walks = np.eye(n, dtype=int)
    power = np.eye(n, dtype=int)
    results = {}
    for k in range(1, max_steps + 1):
        power = power @ adj
        cumulative_walks = cumulative_walks + power
        results[k] = (cumulative_walks > 0).astype(int)
    return results


def print_matrix(title, matrix):
    n = matrix.shape[0]
    labels = [f"v{i + 1}" for i in range(n)]
    print(f"\n=== {title} ===")
    header = f"{'':>4} | " + " ".join(f"{lbl:>3}" for lbl in labels) + " | Sum"
    print(header)
    print("-" * len(header))
    for lbl, row in zip(labels, matrix):
        row_str = " ".join(f"{val:>3}" for val in row)
        print(f"{lbl:>4} | {row_str} | {int(row.sum()):>3}")

R = reachability_matrices(A, max_steps=3)

for k in (1, 2, 3):
    row_sums = tuple(int(s) for s in R[k].sum(axis=1))
    full_reach = [f"v{i + 1}" for i, s in enumerate(row_sums) if s == len(A)]
    print_matrix(f"Reachability Matrix R_{k} (at most {k} step{'s' if k > 1 else ''})", R[k])
    print("Row sums:", row_sums)
    print("Reaches all 15 vertices:", ", ".join(full_reach) if full_reach else "None")