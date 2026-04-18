#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <pthread.h>
#include <chrono>
#include <random>
#include <sstream>
#include <cstdlib>
#include <set>
#include <cmath>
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
Graph* G;
int NUM_THREADS = 4;
vector<double> CB;  // raw betweenness centrality
pthread_mutex_t cb_mutex;

// Thread arguments
struct ThreadArgs {
    int tid;
    int start, end;
};

// Thread function
void* brandes_parallel(void* arg) {
    ThreadArgs* args = (ThreadArgs*) arg;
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
                    delta[w] += ((double) sigma[w] / sigma[v]) * (1.0 + delta[v]);
                }
                if (w != s) local_CB[w] += delta[w];
            }
        }
    }

    // merge results
    pthread_mutex_lock(&cb_mutex);
    for (int v = 0; v < n; v++) CB[v] += local_CB[v];
    pthread_mutex_unlock(&cb_mutex);

    return nullptr;
}

// Sequential Brandes algorithm for verification
vector<double> brandes_sequential(Graph* g) {
    int n = g->n;
    vector<double> CB(n, 0.0);
    
    for (int s = 0; s < n; s++) {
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
                for (int w : g->adj[v]) {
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
                    delta[w] += ((double) sigma[w] / sigma[v]) * (1.0 + delta[v]);
                }
                if (w != s) CB[w] += delta[w];
            }
        }
    }
    
    return CB;
}

// Generate a random graph with fixed seed for reproducibility
Graph* generateGraph(int n, int seed, int avgDegree = 10) {
    Graph* g = new Graph(n);
    mt19937 gen(seed);  // Fixed seed for reproducibility
    uniform_int_distribution<> dis(0, n - 1);
    
    // Generate approximately avgDegree * n / 2 edges
    int targetEdges = (avgDegree * n) / 2;
    set<pair<int, int>> edges;
    
    while (edges.size() < targetEdges) {
        int u = dis(gen);
        int v = dis(gen);
        if (u != v) {
            if (u > v) swap(u, v);
            edges.insert({u, v});
        }
    }
    
    for (auto& e : edges) {
        g->addEdge(e.first, e.second);
    }
    
    return g;
}

// Save graph to file
void saveGraph(Graph* g, const string& filename) {
    ofstream fout(filename);
    int n = g->n;
    int m = 0;
    for (int i = 0; i < n; i++) {
        m += g->adj[i].size();
    }
    m /= 2;  // undirected
    
    fout << n << " " << m << "\n";
    set<pair<int, int>> edges;
    for (int u = 0; u < n; u++) {
        for (int v : g->adj[u]) {
            if (u < v) {
                edges.insert({u, v});
            }
        }
    }
    for (auto& e : edges) {
        fout << e.first << " " << e.second << "\n";
    }
    fout.close();
}

// Load graph from file
Graph* loadGraph(const string& filename) {
    ifstream fin(filename);
    if (!fin.is_open()) {
        return nullptr;
    }
    int n, m;
    fin >> n >> m;
    Graph* g = new Graph(n);
    for (int i = 0; i < m; i++) {
        int u, v;
        fin >> u >> v;
        if (u != v) g->addEdge(u, v);
    }
    fin.close();
    return g;
}

// Verify results against sequential
bool verifyResults(const vector<double>& parallel, const vector<double>& sequential, double tolerance = 1e-6) {
    if (parallel.size() != sequential.size()) return false;
    for (size_t i = 0; i < parallel.size(); i++) {
        if (fabs(parallel[i] - sequential[i]) > tolerance) {
            cerr << "Mismatch at vertex " << i << ": parallel=" << parallel[i] 
                 << ", sequential=" << sequential[i] << ", diff=" 
                 << fabs(parallel[i] - sequential[i]) << "\n";
            return false;
        }
    }
    return true;
}

// Run Brandes algorithm with given parameters
long long runBrandes(int numThreads, Graph* graph, vector<double>* resultCB = nullptr, bool verbose = false) {
    G = graph;
    int n = G->n;
    
    CB.assign(n, 0.0);
    pthread_mutex_init(&cb_mutex, nullptr);
    NUM_THREADS = numThreads;

    auto start = high_resolution_clock::now();

    // spawn threads
    pthread_t threads[NUM_THREADS];
    ThreadArgs args[NUM_THREADS];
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
    long long elapsed_ms = duration_cast<milliseconds>(end - start).count();
    
    // Save result if requested
    if (resultCB != nullptr) {
        *resultCB = CB;
    }
    
    if (verbose) {
        cout << "Threads: " << numThreads << ", Vertices: " << n 
             << ", Time: " << elapsed_ms << " ms\n";
    }

    pthread_mutex_destroy(&cb_mutex);
    
    return elapsed_ms;
}

int main(int argc, char* argv[]) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // New: quick single-run mode to support external harnesses
    // Usage: ./pbrandes run <threads> <graphfile>
    if (argc > 1 && string(argv[1]) == "run") {
        if (argc < 4) {
            cerr << "Usage: ./pbrandes run <threads> <graphfile>\n";
            return 1;
        }
        int threads = atoi(argv[2]);
        string graphFile = string(argv[3]);
        Graph* graph = loadGraph(graphFile);
        if (graph == nullptr) {
            cerr << "Error: could not open " << graphFile << "\n";
            return 1;
        }
        vector<double> outCB;
        long long time_ms = runBrandes(threads, graph, &outCB, false);
        // Print only the time in milliseconds for easy parsing by scripts
        cout << time_ms << "\n";
        delete graph;
        return 0;
    }

    if (argc > 1 && string(argv[1]) == "experiment") {
        ofstream results("results.csv");
        results << "Threads,Vertices,Time_ms,Verified\n";
        
        // Vary threads and vertices - comprehensive experiment
        vector<int> threadCounts = {1, 2, 4, 8, 16, 32};
        vector<int> vertexCounts;
        for (int v = 5000; v <= 25000; v += 5000) {
            vertexCounts.push_back(v);
        }
        
        int totalExperiments = threadCounts.size() * vertexCounts.size();
        cout << "Running experiments with verification...\n";
        cout << "Threads: 2, 16, 32 (" << threadCounts.size() << " values)\n";
        cout << "Vertices: 10000 to 50000 (" << vertexCounts.size() << " values)\n";
        cout << "Total configurations: " << totalExperiments << "\n\n";
        
        int experimentNum = 0;
        for (int vertices : vertexCounts) {
            string graphFile = "graph_" + to_string(vertices) + ".txt";
            Graph* graph = loadGraph(graphFile);
            
            if (graph == nullptr) {
                // Generate new graph with fixed seed based on vertex count
                cout << "Generating graph for " << vertices << " vertices...\n";
                graph = generateGraph(vertices, vertices, 10);  // seed = vertex count
                saveGraph(graph, graphFile);
                cout << "Graph saved to " << graphFile << "\n";
            } else {
                cout << "Loaded existing graph from " << graphFile << "\n";
            }
            
            cout << "Verifying correctness with sequential implementation...\n";
            vector<double> seqCB = brandes_sequential(graph);
            cout << "Sequential verification complete.\n\n";
            
            for (int threads : threadCounts) {
                experimentNum++;
                cout << "[" << experimentNum << "/" << totalExperiments << "] "
                     << threads << " threads, " << vertices << " vertices... ";
                
                vector<double> parallelCB;
                long long time_ms = runBrandes(threads, graph, &parallelCB, false);
                
                bool verified = verifyResults(parallelCB, seqCB);
                if (!verified) {
                    cerr << "ERROR: Results don't match!\n";
                    results << threads << "," << vertices << "," << time_ms << ",FAILED\n";
                    results.close();
                    delete graph;
                    return 1;
                }
                
                results << threads << "," << vertices << "," << time_ms << ",PASS\n";
                results.flush();
                cout << time_ms << " ms (verified)\n";
            }
            
            delete graph;
        }
        
        results.close();
        cout << "\nAll experiments completed and verified. Results saved to results.csv\n";
        return 0;
    }
    
    ifstream fin("graph.txt");
    if (!fin.is_open()) {
        cerr << "Error: could not open graph.txt\n";
        cerr << "Usage: ./pbrandes [experiment]\n";
        cerr << "  experiment: Run full experiment suite\n";
        cerr << "  (no args): Run with graph.txt\n";
        return 1;
    }

    int n, m;
    fin >> n >> m;
    G = new Graph(n);
    for (int i = 0; i < m; i++) {
        int u, v;
        fin >> u >> v;
        if (u != v) G->addEdge(u, v);
    }
    fin.close();

    CB.assign(n, 0.0);
    pthread_mutex_init(&cb_mutex, nullptr);

    auto start = high_resolution_clock::now();

    // spawn threads
    pthread_t threads[NUM_THREADS];
    ThreadArgs args[NUM_THREADS];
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
    cout << "Elapsed: " << duration_cast<milliseconds>(end - start).count() << " ms\n";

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

    // small graph example
    /*
    int n = 5;
    G = new Graph(n);
    G->addEdge(0, 1);
    G->addEdge(0, 2);
    G->addEdge(1, 3);
    G->addEdge(2, 3);
    G->addEdge(3, 4);
    G->addEdge(2, 4);
    */