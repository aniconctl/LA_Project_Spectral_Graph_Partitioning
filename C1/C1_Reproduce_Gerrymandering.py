"""
Build the book's 16-block census graph and apply Fiedler splitting
to reproduce the partitions in Figures 1.22 and 1.23.
Rows and columns follow ascending block IDs, 2000 through 2015.
"""

import numpy as np

"""
Book erratum: the prose for Figure 1.22 includes block 2016,
but the sample graph contains only block IDs 2000 through 2015.
"""

BLOCKS = list(range(2000, 2016))
EDGE_PAIRS = [
    (2000, 2001), (2000, 2002), (2000, 2003), (2000, 2004),
    (2001, 2002), (2001, 2004), (2001, 2012),
    (2002, 2003), (2002, 2013),
    (2003, 2013),
    (2004, 2005), (2004, 2006), (2004, 2011), (2004, 2012),
    (2005, 2006), (2005, 2009), (2005, 2010),
    (2006, 2007),
    (2007, 2008), (2007, 2009),
    (2010, 2011), (2010, 2014),
    (2011, 2012), (2011, 2013), (2011, 2015),
    (2012, 2013),
    (2013, 2015),
    (2014, 2015),
]

index = {block: i for i, block in enumerate(BLOCKS)}
A = np.zeros((len(BLOCKS), len(BLOCKS)), dtype=int)

for block_i, block_j in EDGE_PAIRS:
    i, j = index[block_i], index[block_j]
    A[i, j] = A[j, i] = 1

degrees = A.sum(axis=1)
L = np.diag(degrees) - A

def fiedler_eigenpair(laplacian):
    """Return the pair {lambda_2; its unit Fiedler vector}"""
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    vector = eigenvectors[:, 1].copy()
    # Choose the first listed vertex positive.
    if vector[0] < 0:
        vector *= -1
    return float(eigenvalues[1]), vector

def sign_partition(labels, vector, positive_name, negative_name):
    """Split vertices at zero and return groups plus label assignments"""
    positive = [label for label, value in zip(labels, vector) if value >= 0]
    negative = [label for label, value in zip(labels, vector) if value < 0]
    assignments = {label: positive_name for label in positive}
    assignments.update({label: negative_name for label in negative})
    return positive, negative, assignments

def print_labeled_matrix(title, labels, matrix):
    """Print a matrix to the terminal with block IDs as row and column labels"""
    print(f"\n{title}")
    header = f"{'block_id':>8} " + " ".join(f"{label:>5}" for label in labels)
    print(header)
    for block_id, row in zip(labels, matrix):
        row_str = " ".join(f"{val:>5}" for val in row.tolist())
        print(f"{block_id:>8} {row_str}")

def print_edge_list(title, edges):
    """Print an edge list cleanly to the terminal"""
    print(f"\n{title} ({len(edges)} edges)")
    for idx in range(0, len(edges), 4):
        chunk = "  ".join(f"({u}, {v})" for u, v in edges[idx:idx + 4])
        print(f"  {chunk}")


def print_fiedler_table(title, labels, vector, assignments):
    """Print Fiedler vector components and cluster assignments"""
    print(f"\n{title}")
    print(f"{'block_id':>8} {'fiedler_component':>18} {'cluster':>8}")
    for block, value in zip(labels, vector):
        print(f"{block:>8} {value:>18.3f} {assignments[block]:>8}")

# First split: calculate G1 and G2 from the full graph's Fiedler vector
lambda2_full, fiedler_full = fiedler_eigenpair(L)
g1_blocks, g2_blocks, full_assignments = sign_partition(BLOCKS, fiedler_full, "G1", "G2")

# Second-stage split: build the induced subgraph from the calculated G1
g1_indices = [index[block] for block in g1_blocks]
g1_adjacency = A[np.ix_(g1_indices, g1_indices)]

g1_set = set(g1_blocks)
g1_edge_pairs = [(i, j) for i, j in EDGE_PAIRS if i in g1_set and j in g1_set]

# Recompute degrees and the Laplacian within G1
g1_degrees = g1_adjacency.sum(axis=1)
g1_laplacian = np.diag(g1_degrees) - g1_adjacency

lambda2_g1, fiedler_g1 = fiedler_eigenpair(g1_laplacian)
g1a_blocks, g1b_blocks, g1_assignments = sign_partition(g1_blocks, fiedler_g1, "G1a", "G1b")

# Figure 1.23 keeps G2 and splits G1 into G1a and G1b.
figure_1_23_partitions = {"G1a": g1a_blocks, "G1b": g1b_blocks, "G2": g2_blocks}

# ==============================================================================
# 1. FULL GRAPH REPRESENTATION
# ==============================================================================
print("======================================================================")
print("1. FULL CENSUS GRAPH (BLOCKS 2000-2015)")
print("======================================================================")
print(f"Vertices: {len(BLOCKS)} | Edges: {len(EDGE_PAIRS)}")
print("Degree sequence:", degrees.tolist())
print_edge_list("Full Graph Edge List", EDGE_PAIRS)
print_labeled_matrix("Binary Adjacency Matrix (A)", BLOCKS, A)
print_labeled_matrix("Laplacian Matrix (L)", BLOCKS, L)

# ==============================================================================
# 2. STAGE 1 PARTITION --- FIGURE 1.22
# ==============================================================================
print("\n======================================================================")
print("2. STAGE 1 SPLIT --- FIGURE 1.22 (FULL GRAPH FIEDLER PARTITION)")
print("======================================================================")
print(f"Fiedler value (lambda_2): {lambda2_full:.3f}")
print("G1 (positive components):", g1_blocks)
print("G2 (negative components):", g2_blocks)
print_fiedler_table("Full Graph Fiedler Vector & Assignments", BLOCKS, fiedler_full, full_assignments)

# ==============================================================================
# 3. STAGE 2 INDUCED SUBGRAPH (G1)
# ==============================================================================
print("\n======================================================================")
print("3. STAGE 2 INDUCED SUBGRAPH (G1)")
print("======================================================================")
print(f"G1 subgraph vertices: {len(g1_blocks)} | Induced edges: {len(g1_edge_pairs)}")
print("G1 degree sequence:", g1_degrees.tolist())
print_edge_list("G1 Subgraph Edge List", g1_edge_pairs)
print_labeled_matrix("G1 Subgraph Adjacency Matrix", g1_blocks, g1_adjacency)
print_labeled_matrix("G1 Subgraph Laplacian Matrix", g1_blocks, g1_laplacian)

# ==============================================================================
# 4. STAGE 2 PARTITION & FINAL CLUSTERS --- FIGURE 1.23
# ==============================================================================
print("\n======================================================================")
print("4. STAGE 2 SPLIT & FINAL CLUSTERS --- FIGURE 1.23")
print("======================================================================")
print(f"G1 subgraph Fiedler value (lambda_2): {lambda2_g1:.3f}")
print("G1a (positive components):", g1a_blocks)
print("G1b (negative components):", g1b_blocks)
print("Retained G2:", g2_blocks)
print_fiedler_table("G1 Subgraph Fiedler Vector & Assignments", g1_blocks, fiedler_g1, g1_assignments)

print("\nFinal Three-Cluster Partition (Figure 1.23):")
for cluster_name, blocks in figure_1_23_partitions.items():
    print(f"  {cluster_name:<4}: {blocks}")