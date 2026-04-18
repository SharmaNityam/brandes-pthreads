#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <pthread.h>
#include <vector>

using namespace std;
using namespace std::chrono;

// Graph definition
struct Graph {
  int n;
  vector<vector<int>> adj;
  Graph(int n) : n(n), adj(n) {}
  void addEdge(int u, int v) {
    adj[u].push_back(v);
    adj[v].push_back(u);
  }
};

// Shared data
Graph *G;
int NUM_THREADS = 4;
vector<double> CB; // raw betweenness centrality
pthread_mutex_t cb_mutex;

// Thread arguments
struct ThreadArgs {
  int tid;
  int start, end;
};

// Thread function
void *brandes_parallel(void *arg) {
  ThreadArgs *args = (ThreadArgs *)arg;
  int n = G->n;
  vector<double> local_CB(n, 0.0);

  for (int s = args->start; s < args->end; s++) {
    vector<int> d(n, -1), sigma(n, 0);
    vector<double> delta(n, 0.0);
    vector<vector<int>> Succ(n);
    vector<vector<int>> S;

    d[s] = 0;
    sigma[s] = 1;
    S.push_back({s});
    int phase = 0;

    // BFS to build shortest paths
    while (!S[phase].empty()) {
      vector<int> next;
      for (int v : S[phase]) {
        for (int w : G->adj[v]) {
          if (d[w] == -1) {
            d[w] = d[v] + 1;
            next.push_back(w);
          }
          if (d[w] == d[v] + 1) {
            Succ[v].push_back(w);
            sigma[w] += sigma[v];
          }
        }
      }
      S.push_back(next);
      phase++;
    }

    // dependency accumulation
    for (int i = phase - 1; i >= 0; i--) {
      for (int w : S[i]) {
        for (int v : Succ[w]) {
          delta[w] += ((double)sigma[w] / sigma[v]) * (1.0 + delta[v]);
        }
        if (w != s)
          local_CB[w] += delta[w];
      }
    }
  }

  // merge results
  pthread_mutex_lock(&cb_mutex);
  for (int v = 0; v < n; v++)
    CB[v] += local_CB[v];
  pthread_mutex_unlock(&cb_mutex);

  return nullptr;
}

int main(int argc, char *argv[]) {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);

  // Read graph from graph.txt
  ifstream fin("graph.txt");
  if (!fin.is_open()) {
    cerr << "Error: could not open graph.txt\n";
    return 1;
  }

  int n, m;
  fin >> n >> m;
  G = new Graph(n);
  for (int i = 0; i < m; i++) {
    int u, v;
    fin >> u >> v;
    if (u != v)
      G->addEdge(u, v);
  }
  fin.close();

  CB.assign(n, 0.0);
  pthread_mutex_init(&cb_mutex, nullptr);

  auto start = high_resolution_clock::now();

  // spawn threads
  vector<pthread_t> threads(NUM_THREADS);
  vector<ThreadArgs> args(NUM_THREADS);
  int chunk = (n + NUM_THREADS - 1) / NUM_THREADS;
  for (int t = 0; t < NUM_THREADS; t++) {
    args[t].tid = t;
    args[t].start = t * chunk;
    args[t].end = min(n, (t + 1) * chunk);
    pthread_create(&threads[t], nullptr, brandes_parallel, &args[t]);
  }

  // join threads
  for (int t = 0; t < NUM_THREADS; t++) {
    pthread_join(threads[t], nullptr);
  }

  auto end = high_resolution_clock::now();
  cout << "Elapsed: " << duration_cast<milliseconds>(end - start).count()
       << " ms\n";

  double norm_factor = (double)(n - 1) * (n - 2) / 2.0;

  cout << fixed << setprecision(6);
  cout << "\nBetweenness Centrality\n";
  cout << "Node\tRaw BC\t\tNormalized BC\n";
  for (int v = 0; v < n; v++) {
    cout << v << "\t" << CB[v] << "\t" << (CB[v] / norm_factor) << "\n";
  }

  pthread_mutex_destroy(&cb_mutex);
  delete G;
  return 0;
}