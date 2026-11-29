# Spectral Graph Partitioning Project

This repository contains the Python code, graph data, and generated numerical and visual results for the report **Spectral Graph Theory and Partitioning**. The project applies graph Laplacians and Fiedler vectors to the assigned exercises and to a small census-block districting case study.

## Repository guide

- **`C1/` - census-block graph.** Builds the 16-block adjacency and Laplacian matrices, computes the Fiedler partitions, and prints the edge list, matrices, and eigenvector results used for the three-district partition.
- **`C2/` - population balance.** Tests synthetic populations on the same graph, compares boundary moves, and checks population balance and contiguity.
- **`C3/` - normalized Laplacian.** Compares ordinary and normalized Fiedler sign cuts, recursive three-cluster partitions, sweep thresholds, and exhaustive two-way cut scores.
- **`exercise4_eigensolver.py`** reproduces the ten-vertex Laplacian eigenpair.
- **`exercise6_reachability.py`** reproduces the reachability matrices from $R_1$ to $R_3$ and their row sums.
- **`exercise6_marmot.py`** constructs the 15-vertex unweighted marmot graph, computes short-walk reachability, and recursively splits induced subgraphs.
- **`exercise8_weighted.py`** constructs the weighted marmot graph from the interaction counts, computes the corrected weighted Laplacian and Fiedler partition, checks sweep cuts, and exhaustively checks the weighted and unweighted product-ratio minima.

## Reproduce the results

Use Python 3.10 or newer. Install `numpy`, `networkx`, and `matplotlib`, then run from the repository root:
```bash
python <relative-path-to-script>
```

or, for Windows:
```bash
py <relative-path-to-script>
```

The exercise scripts use `numpy`; C2 and C3 also use `networkx`, and C3 uses `matplotlib` to draw figures.

## Data and scope

The census-block graph is based on the adjacency shown in the assigned textbook figures; the population values in C2 are synthetic and are identified as such in the report. The weighted marmot graph uses the interaction counts shown in the assigned figure. Results demonstrate these particular graphs and do not establish a general ranking of the Laplacian methods.