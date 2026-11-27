# Network Analysis Project

This repository contains my project for the [Algorithms and Data Structures for Physics of Data](https://www.unimi.it/it/corsi/insegnamenti-dei-corsi-di-laurea/2026/strutture-dati-e-algoritmi-la-fisica-dei-dati-0) course at the University of Milan (UNIMI).

## Project Summary
This project evaluates structural properties of real-world, sparse, unweighted networks. Given a network graph, the program:
- Finds the number of connected components and their sizes. For directed graphs, it identifies strongly connected components (SCCs) using Sharir's bidirectional algorithm as presented in [Tarjan & Swick (2023)](https://doi.org/10.1016/j.ejc.2023.103815).
- Isolates the largest (strongly) connected component as a subgraph and computes:
  - **Average shortest path length** between all pairs of nodes via Breadth-First Search (BFS).
  - **Average clustering coefficient**, as defined in [Fagiolo (2006)](https://arxiv.org/abs/physics/0612169).
  - **Average node degree** (for undirected networks) and **average total degree** ($\text{in} + \text{out}$, for directed networks).

## Repository Structure
- `load_datasets.ipynb`: Downloads and prepares trial datasets from [Stanford SNAP](https://snap.stanford.edu/data/index.html).
- `Code/`: Contains the C++ implementation of core project work :
  - `graph.h` & `graph.cpp`: Define the `SpGraph` class for network representation and analysis.
  - `functions.h`: Helper functions.
  - `main.cpp`: Main test program.
  - `docs/`: Doxygen-generated documentation for the `SpGraph` class.
  - `common/`: Timing utilities (from [Mattia04/SDeA](https://github.com/Mattia04/SDeA)) used to benchmark function performance.
- `Presentation/`: LaTeX source code for the project presentation.

## Dependencies

### C++
- C++20 compatible compiler (e.g., `g++`)
- [Armadillo](https://arma.sourceforge.net/)

### Python
- `pandas`
- `numpy`