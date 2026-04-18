# Parallel Brandes Algorithm

This repository contains a C++ implementation of the parallelized Brandes Centrality algorithm.

## How to Compile and Run
You can compile and execute the parallel code using the following standard C++ command:

```bash
g++ -std=c++11 pbrandes.cpp -o pbrandes -pthread
./pbrandes
```

## How to Customize Input
The code reads graph data inherently from `graph.txt` in the same directory.
To test a custom graph, format your `graph.txt` file exactly like this:
1. The first line should contain two integers: `N` (number of nodes) and `M` (number of edges).
2. The proceeding `M` lines should contain two integers `U V`, representing an undirected edge connecting Node U to Node V.

### Example `graph.txt`
```text
5 6
0 1
0 2
1 3
2 3
3 4
2 4
```
