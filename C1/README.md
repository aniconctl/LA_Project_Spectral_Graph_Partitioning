# C1: Census-Block Fiedler Partitioning

This script builds the 16-block census graph (block IDs `2000`–`2015`, 28 undirected edges) and applies two-stage spectral partitioning using the combinatorial graph Laplacian ($L = D - A$) to reproduce **Figures 1.22** and **1.23** from Arangala (*Linear Algebra With Machine Learning and Data*).

> **Textbook Erratum Note:** The prose for Figure 1.22 references block `2016`, but the sample graph only defines blocks `2000` through `2015`. This script uses the true 16-vertex graph.

## Requirements

* Python 3.10 or newer
* `numpy`

Install `numpy` if needed:

```bash
pip install numpy
```

## Usage

Run the script from the repository root using its relative path:

```bash
python C1/C1_Reproduce_Gerrymandering_2.py
```

## Program Workflow & Terminal Output

The program prints all intermediate matrices, spectral calculations, and partition results directly to the terminal in four sequential stages:

1. **Full Census Graph (`2000`–`2015`):** Constructs and prints the graph's degree sequence, edge list, $16 \times 16$ binary adjacency matrix ($A$), and combinatorial Laplacian ($L = D - A$).
2. **Stage 1 Split (Figure 1.22):** Computes the second smallest eigenvalue ($\lambda_2$) and unit Fiedler vector of $L$ (oriented so block `2000` is positive), then partitions the blocks by sign into $G_1$ ($\ge 0$) and $G_2$ ($< 0$).
3. **Stage 2 Induced Subgraph ($G_1$):** Extracts the subgraph induced by $G_1$ and recomputes its degree sequence, edge list, adjacency matrix, and Laplacian matrix.
4. **Stage 2 Split & Final Clusters (Figure 1.23):** Computes the Fiedler eigenpair of the $G_1$ subgraph and splits it by sign into $G_{1a}$ and $G_{1b}$, outputting the final three-cluster partition $\{G_{1a}, G_{1b}, G_2\}$.