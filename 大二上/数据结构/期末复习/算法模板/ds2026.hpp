#pragma once
// 朱允刚 2026 秋数据结构第 16–27 讲复习用改写，C++17。顶点和待排序/查找数组从 1 开始。
#include <algorithm>
#include <functional>
#include <numeric>
#include <queue>
#include <stack>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ds26 {
using std::vector;
using std::pair;
using std::swap;
using ll = long long;
using Array = vector<int>;                     // R[0] 留空，R[1..n] 有效
using Graph = vector<vector<pair<int, ll>>>;   // Adj[u] 中存 {v, w}
using Matrix = vector<vector<ll>>;
constexpr ll INF = 1LL << 60;                  // 要求所有有效距离和代价的绝对值小于 INF

// G0 存图。Graph adj(n+1); 无向边的最后一个参数传 true。
inline void addEdge(Graph& adj, int u, int v, ll w = 1, bool undirected = false) {
    adj[u].push_back({v, w});
    if (undirected) adj[v].push_back({u, w});
}
inline Matrix toMatrix(const Graph& adj) {
    int n = int(adj.size()) - 1;
    Matrix g(n + 1, vector<ll>(n + 1, INF));
    for (int u = 1; u <= n; ++u) {
        g[u][u] = 0;
        for (auto [v, w] : adj[u]) g[u][v] = std::min(g[u][v], w);
    }
    return g;
}

// G1 DFS。order 保存访问顺序；无向图每次从新起点出发得到一个连通分量。
inline void dfs(const Graph& adj, int u, Array& seen, Array& order) {
    seen[u] = 1;
    order.push_back(u);
    for (auto [v, w] : adj[u])
        if (!seen[v]) dfs(adj, v, seen, order);
}
inline int components(const Graph& adj) {
    Array seen(adj.size()), order;
    int cnt = 0;
    for (int u = 1; u < int(adj.size()); ++u) {
        if (seen[u]) continue;
        dfs(adj, u, seen, order);
        ++cnt;
    }
    return cnt;
}

// G2 枚举 s 到 t 的所有简单路径。每找到一条，用 emit(path) 处理；保存时要复制。
inline void allPaths(const Graph& adj, int s, int t,
                     const std::function<void(const Array&)>& emit) {
    Array onPath(adj.size()), path;
    std::function<void(int)> go = [&](int u) {
        path.push_back(u);
        onPath[u] = 1;
        if (u == t) emit(path);
        else for (auto [v, w] : adj[u])
            if (!onPath[v]) go(v);
        onPath[u] = 0;
        path.pop_back();
    };
    go(s);
}

// G3 BFS。只计边数，忽略权值。pre 是前驱；不可达时 route 返回空序列。
struct Paths {
    vector<ll> dist;
    Array pre;
    Paths(int n, int s) : dist(n + 1, INF), pre(n + 1, -1) { dist[s] = 0; }
    Array route(int t) const {
        Array path;
        if (dist[t] == INF) return path;
        for (int u = t; u != -1; u = pre[u]) path.push_back(u);
        std::reverse(path.begin(), path.end());
        return path;
    }
};
inline Paths bfs(const Graph& adj, int s) {
    Paths p(int(adj.size()) - 1, s);
    std::queue<int> q;
    q.push(s);
    while (!q.empty()) {
        int u = q.front(); q.pop();
        for (auto [v, w] : adj[u]) {
            if (p.dist[v] != INF) continue;
            p.dist[v] = p.dist[u] + 1;
            p.pre[v] = u;
            q.push(v);
        }
    }
    return p;
}

// G4 Kahn 拓扑排序。用栈与课件一致；order 是按输出顺序 push_back 的序列。
struct Topo { Array order; bool acyclic = false, unique = true; };
inline Topo topoSort(const Graph& adj) {
    int n = int(adj.size()) - 1;
    Array in(n + 1);
    for (int u = 1; u <= n; ++u)
        for (auto [v, w] : adj[u]) ++in[v];
    std::stack<int> st;
    for (int i = 1; i <= n; ++i) if (in[i] == 0) st.push(i);
    Topo ans;
    while (!st.empty()) {
        if (st.size() > 1) ans.unique = false;
        int u = st.top(); st.pop();
        ans.order.push_back(u);
        for (auto [v, w] : adj[u]) if (--in[v] == 0) st.push(v);
    }
    ans.acyclic = int(ans.order.size()) == n;
    if (!ans.acyclic) ans.unique = false;
    return ans;
}

// G5 AOE：工期非负；多源点同时开工，多汇点都要完工。边表可以保留平行活动。
struct Edge { int u, v; ll w; };
struct Project {
    ll duration = 0;
    vector<ll> ve, vl;
    vector<Edge> critical;
};
inline Project criticalPath(const Graph& adj) {
    Topo t = topoSort(adj);
    if (!t.acyclic) throw std::invalid_argument("AOE contains a cycle");
    Project a;
    a.ve.assign(adj.size(), 0);
    for (int u : t.order) {
        for (auto [v, w] : adj[u]) a.ve[v] = std::max(a.ve[v], a.ve[u] + w);
        a.duration = std::max(a.duration, a.ve[u]);
    }
    a.vl.assign(adj.size(), a.duration);
    for (int i = int(t.order.size()) - 1; i >= 0; --i) {
        int u = t.order[i];
        for (auto [v, w] : adj[u]) a.vl[u] = std::min(a.vl[u], a.vl[v] - w);
    }
    for (int u : t.order)
        for (auto [v, w] : adj[u])
            if (a.ve[u] == a.vl[v] - w) a.critical.push_back({u, v, w});
    return a;
}

// G6 朴素 Dijkstra 与 Prim 共用选点函数：只选未确定且值有限的点。
inline int findMin(const Array& used, const vector<ll>& key) {
    int u = -1;
    for (int i = 1; i < int(key.size()); ++i)
        if (!used[i] && key[i] < INF && (u == -1 || key[i] < key[u])) u = i;
    return u;
}
inline Paths dijkstra(const Graph& adj, int s) { // 非负边
    int n = int(adj.size()) - 1;
    Paths p(n, s);
    Array used(n + 1);
    for (int i = 1; i <= n; ++i) {
        int u = findMin(used, p.dist);
        if (u == -1) break;
        used[u] = 1;
        for (auto [v, w] : adj[u]) {
            if (!used[v] && p.dist[u] + w < p.dist[v]) {
                p.dist[v] = p.dist[u] + w;
                p.pre[v] = u;
            }
        }
    }
    return p;
}
inline Paths heapDijkstra(const Graph& adj, int s) { // 非负边，适合稀疏图
    Paths p(int(adj.size()) - 1, s);
    using Item = pair<ll, int>; // {距离, 顶点}
    std::priority_queue<Item, vector<Item>, std::greater<Item>> q;
    q.push({0, s});
    while (!q.empty()) {
        auto [du, u] = q.top(); q.pop();
        if (du != p.dist[u]) continue; // 跳过过期条目
        for (auto [v, w] : adj[u]) {
            if (du + w >= p.dist[v]) continue;
            p.dist[v] = du + w;
            p.pre[v] = u;
            q.push({p.dist[v], v});
        }
    }
    return p;
}

// G7 Floyd。path[i][j] 存从 i 去 j 的第一跳，不是前驱。若有负环则停止并报错。
struct AllPairs {
    Matrix d;
    vector<Array> path;
    Array route(int s, int t) const {
        if (d[s][t] == INF) return {};
        Array ans{s};
        while (s != t) { s = path[s][t]; ans.push_back(s); }
        return ans;
    }
};
inline AllPairs floyd(const Graph& adj) {
    int n = int(adj.size()) - 1;
    AllPairs a{toMatrix(adj), vector<Array>(n + 1, Array(n + 1, -1))};
    auto& d = a.d;
    for (int i = 1; i <= n; ++i)
        for (int j = 1; j <= n; ++j)
            if (i != j && d[i][j] < INF) a.path[i][j] = j;
    for (int k = 1; k <= n; ++k) {
        if (d[k][k] < 0) throw std::invalid_argument("negative cycle");
        for (int i = 1; i <= n; ++i) {
            if (d[i][k] == INF) continue;
            for (int j = 1; j <= n; ++j) {
                if (d[k][j] == INF || d[i][k] + d[k][j] >= d[i][j]) continue;
                d[i][j] = d[i][k] + d[k][j];
                a.path[i][j] = a.path[i][k];
                if (i == j && d[i][j] < 0) throw std::invalid_argument("negative cycle");
            }
        }
    }
    return a;
}

// G8 Warshall。默认至少经过一条边才算可达；reflexive=true 时允许长度为 0 的路。
inline vector<Array> warshall(const Graph& adj, bool reflexive = false) {
    int n = int(adj.size()) - 1;
    vector<Array> r(n + 1, Array(n + 1));
    for (int u = 1; u <= n; ++u) {
        r[u][u] = reflexive;
        for (auto [v, w] : adj[u]) r[u][v] = 1;
    }
    for (int k = 1; k <= n; ++k)
        for (int i = 1; i <= n; ++i)
            for (int j = 1; j <= n; ++j)
                r[i][j] = r[i][j] || (r[i][k] && r[k][j]);
    return r;
}
inline int scc(const Graph& adj, Array& id) {
    auto r = warshall(adj);
    int n = int(adj.size()) - 1, cnt = 0;
    id.assign(n + 1, 0);
    for (int i = 1; i <= n; ++i) {
        if (id[i]) continue;
        id[i] = ++cnt;
        for (int j = i + 1; j <= n; ++j)
            if (r[i][j] && r[j][i]) id[j] = cnt;
    }
    return cnt;
}

// G9 最小支撑树（无向图，n >= 1）。不连通时 cost=INF，不能把局部边权和当作答案。
struct MST { ll cost = 0; vector<Edge> edges; };
inline MST prim(const Matrix& g, int s = 1) {
    int n = int(g.size()) - 1;
    Array used(n + 1), pre(n + 1, -1);
    vector<ll> low(n + 1, INF);
    low[s] = 0;
    MST ans;
    for (int i = 1; i <= n; ++i) {
        int u = findMin(used, low);
        if (u == -1) return {INF, {}};
        used[u] = 1;
        ans.cost += low[u];
        if (pre[u] != -1) ans.edges.push_back({pre[u], u, low[u]});
        for (int v = 1; v <= n; ++v) {
            if (!used[v] && g[u][v] < low[v]) {
                low[v] = g[u][v];
                pre[v] = u;
            }
        }
    }
    return ans;
}
struct DSU {
    Array parent, rank;
    explicit DSU(int n) : parent(n + 1), rank(n + 1) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    int find(int x) {
        if (parent[x] != x) parent[x] = find(parent[x]);
        return parent[x];
    }
    bool unite(int x, int y) {
        x = find(x); y = find(y);
        if (x == y) return false;
        if (rank[x] < rank[y]) swap(x, y);
        parent[y] = x;
        if (rank[x] == rank[y]) ++rank[x];
        return true;
    }
};
inline MST kruskal(int n, vector<Edge> edges) { // 每条无向边只给一次
    std::sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
        return a.w < b.w;
    });
    DSU dsu(n);
    MST ans;
    for (Edge e : edges) {
        if (!dsu.unite(e.u, e.v)) continue;
        ans.cost += e.w;
        ans.edges.push_back(e);
        if (int(ans.edges.size()) == n - 1) break;
    }
    if (int(ans.edges.size()) != n - 1) return {INF, {}};
    return ans;
}

// S1 直接插入、改进冒泡、直接选择、希尔排序。下标 1..n，升序。
inline void insertionSort(Array& a, int n) {
    for (int i = 2; i <= n; ++i) {
        int x = a[i], j = i - 1;
        while (j >= 1 && a[j] > x) { a[j + 1] = a[j]; --j; }
        a[j + 1] = x;
    }
}
inline void bubbleSort(Array& a, int n) {
    int bound = n;
    while (bound > 1) {
        int last = 0;
        for (int i = 1; i < bound; ++i)
            if (a[i] > a[i + 1]) { swap(a[i], a[i + 1]); last = i; }
        bound = last;
    }
}
inline void selectionSort(Array& a, int n) {
    for (int end = n; end > 1; --end) {
        int p = 1;
        for (int j = 2; j <= end; ++j) if (a[j] > a[p]) p = j;
        swap(a[p], a[end]);
    }
}
inline void shellSort(Array& a, int n) {
    for (int d = n / 2; d > 0; d /= 2)
        for (int i = d + 1; i <= n; ++i) {
            int x = a[i], j = i - d;
            while (j >= 1 && a[j] > x) { a[j + d] = a[j]; j -= d; }
            a[j + d] = x;
        }
}

// S2 堆排序：建大堆，换堆顶，断尾后，再下沉。
inline void siftDown(Array& a, int n, int i) {
    while (i <= n / 2) {
        int c = 2 * i;
        if (c < n && a[c] < a[c + 1]) ++c;
        if (a[i] >= a[c]) break;
        swap(a[i], a[c]);
        i = c;
    }
}
inline void heapSort(Array& a, int n) {
    for (int i = n / 2; i >= 1; --i) siftDown(a, n, i);
    for (int i = n; i > 1; --i) {
        swap(a[1], a[i]);
        siftDown(a, i - 1, 1);
    }
}

// S3 课件双指针分划。首元基准，左区 <= K，右区 > K。l、r 都包含在区间内。
inline int partitionFirst(Array& a, int l, int r) {
    int K = a[l], L = l + 1, G = r;
    while (L <= G) {
        while (L <= r && a[L] <= K) ++L;
        while (a[G] > K) --G; // a[l] 是哨兵
        if (L < G) { swap(a[L], a[G]); ++L; --G; }
    }
    swap(a[l], a[G]);
    return G;
}
inline void quickSort(Array& a, int l, int r) {
    if (l >= r) return;
    int p = partitionFirst(a, l, r);
    // 过程输出题：就在这里输出整个数组。
    quickSort(a, l, p - 1);
    quickSort(a, p + 1, r);
}
inline void quickSort3(Array& a, int l, int r) {
    if (l >= r) return;
    int i = l, j = l, k = r, pivot = a[l];
    while (j <= k) {
        if (a[j] < pivot) { swap(a[i], a[j]); ++i; ++j; }
        else if (a[j] > pivot) { swap(a[j], a[k]); --k; }
        else ++j;
    }
    quickSort3(a, l, i - 1);
    quickSort3(a, k + 1, r);
}
inline int quickSelect(Array& a, int l, int r, int k) { // 子区间内第 k 小，k 从 1 起
    if (k < 1 || k > r - l + 1) throw std::out_of_range("invalid rank");
    while (true) {
        int p = partitionFirst(a, l, r), left = p - l;
        if (k == left + 1) return a[p];
        if (k <= left) r = p - 1;
        else { k -= left + 1; l = p + 1; }
    }
}

// S4 归并排序。返回严格逆序对数；只想排序可以忽略返回值。tmp 至少与 a 等长。
inline ll mergeRuns(Array& a, int l, int mid, int r, Array& tmp) {
    int i = l, j = mid + 1, k = l;
    ll inv = 0;
    while (i <= mid && j <= r) {
        if (a[i] <= a[j]) tmp[k++] = a[i++];
        else { tmp[k++] = a[j++]; inv += mid - i + 1; }
    }
    while (i <= mid) tmp[k++] = a[i++];
    while (j <= r) tmp[k++] = a[j++];
    for (i = l; i <= r; ++i) a[i] = tmp[i];
    return inv;
}
inline ll mergeSort(Array& a, int l, int r, Array& tmp) {
    if (l >= r) return 0;
    int mid = l + (r - l) / 2;
    ll inv = mergeSort(a, l, mid, tmp);
    inv += mergeSort(a, mid + 1, r, tmp);
    return inv + mergeRuns(a, l, mid, r, tmp);
}
inline void mergeSortIter(Array& a, int n) {
    Array tmp(n + 1);
    for (ll len = 1; len < n; len *= 2)
        for (ll i = 1; i + len <= n; i += 2 * len)
            mergeRuns(a, int(i), int(i + len - 1), int(std::min<ll>(n, i + 2 * len - 1)), tmp);
}

// S5 分布排序。桶、计数要求 0 <= a[i] < m；基数版只接收非负 int。
inline void bucketSort(Array& a, int n, int m) {
    vector<Array> buckets(m);
    for (int i = 1; i <= n; ++i) buckets[a[i]].push_back(a[i]);
    int k = 1;
    for (const auto& b : buckets) for (int x : b) a[k++] = x;
}
inline void countPass(Array& a, int n, int m, const Array& key) {
    Array cnt(m), b(n + 1);
    for (int i = 1; i <= n; ++i) ++cnt[key[i]];
    for (int i = 1; i < m; ++i) cnt[i] += cnt[i - 1];
    for (int i = n; i >= 1; --i) b[cnt[key[i]]--] = a[i];
    for (int i = 1; i <= n; ++i) a[i] = b[i];
}
inline void countingSort(Array& a, int n, int m) { countPass(a, n, m, a); }
inline void radixSort(Array& a, int n, int radix = 10) {
    if (radix < 2) throw std::invalid_argument("radix must be at least 2");
    if (n < 2) return;
    int mx = *std::max_element(a.begin() + 1, a.begin() + n + 1);
    Array key(n + 1);
    for (ll base = 1; base <= mx; base *= radix) {
        for (int i = 1; i <= n; ++i) key[i] = int((a[i] / base) % radix);
        countPass(a, n, radix, key);
    }
}

// Q1 顺序、折半、边界二分和折半插入。除顺序查找外，查找时数组必须非降序。
inline int seqSearch(const Array& a, int n, int x) {
    for (int i = 1; i <= n; ++i) if (a[i] == x) return i;
    return -1;
}
inline int binarySearch(const Array& a, int n, int x) {
    int l = 1, r = n;
    while (l <= r) {
        int mid = l + (r - l) / 2;
        if (x < a[mid]) r = mid - 1;
        else if (x > a[mid]) l = mid + 1;
        else return mid;
    }
    return -1;
}
inline int boundary(const Array& a, int n, int x, bool strict = false) {
    // strict=false 找首个 >= x；true 找首个 > x。不存在时返回 n+1。
    int l = 1, r = n + 1;
    while (l < r) {
        int mid = l + (r - l) / 2;
        if (a[mid] < x || (strict && a[mid] == x)) l = mid + 1;
        else r = mid;
    }
    return l;
}
inline void binaryInsertionSort(Array& a, int n) {
    for (int i = 2; i <= n; ++i) {
        int x = a[i], pos = boundary(a, i - 1, x, true);
        for (int j = i; j > pos; --j) a[j] = a[j - 1];
        a[pos] = x;
    }
}
// Q2 插值查找：先判值域，再处理两端相同，先转 long long 再做减法、乘法。
inline int interpolationSearch(const Array& a, int n, int x) {
    int l = 1, r = n;
    while (l <= r && a[l] <= x && x <= a[r]) {
        if (a[l] == a[r]) return l;
        int mid = l + int((ll(x) - a[l]) * (r - l) / (ll(a[r]) - a[l]));
        if (x < a[mid]) r = mid - 1;
        else if (x > a[mid]) l = mid + 1;
        else return mid;
    }
    return -1;
}

// Q3–Q4 BST / AVL。空树高度 -1，叶子 0；重复关键字不插入。
struct Node {
    int key, height = 0;
    Node *left = nullptr, *right = nullptr;
    explicit Node(int k) : key(k) {}
};
inline Node* search(Node* t, int x) {
    while (t && t->key != x) t = x < t->key ? t->left : t->right;
    return t;
}
inline int height(Node* t) { return t ? t->height : -1; }
inline void update(Node* t) { t->height = std::max(height(t->left), height(t->right)) + 1; }
inline int bf(Node* t) { return height(t->left) - height(t->right); }
inline void rotateRight(Node*& a) { // LL
    Node* b = a->left;
    a->left = b->right; b->right = a;
    update(a); update(b); a = b;
}
inline void rotateLeft(Node*& a) { // RR
    Node* b = a->right;
    a->right = b->left; b->left = a;
    update(a); update(b); a = b;
}
inline void rebalance(Node*& t) {
    if (!t) return;
    update(t);
    if (bf(t) > 1) {
        if (bf(t->left) < 0) rotateLeft(t->left); // LR 先转左孩子
        rotateRight(t);
    } else if (bf(t) < -1) {
        if (bf(t->right) > 0) rotateRight(t->right); // RL 先转右孩子
        rotateLeft(t);
    }
}
// 同一棵树始终用相同模式：默认 BST；每次插入和删除都传 true 则为 AVL。
inline void insert(Node*& t, int x, bool avl = false) {
    if (!t) { t = new Node(x); return; }
    if (x < t->key) insert(t->left, x, avl);
    else if (x > t->key) insert(t->right, x, avl);
    else return;
    if (avl) rebalance(t); else update(t);
}
inline void erase(Node*& t, int x, bool avl = false) {
    if (!t) return;
    if (x < t->key) erase(t->left, x, avl);
    else if (x > t->key) erase(t->right, x, avl);
    else if (t->left && t->right) {
        Node* s = t->right;
        while (s->left) s = s->left;
        t->key = s->key;
        erase(t->right, s->key, avl);
    } else {
        Node* old = t;
        t = t->left ? t->left : t->right;
        delete old;
    }
    if (avl) rebalance(t); else if (t) update(t);
}
// Q5 最近邻：返回 0、1 或 2 个关键字，等距时两个都返回（从小到大）。
inline Array nearest(Node* t, int x) {
    Node *lo = nullptr, *hi = nullptr;
    while (t) {
        if (t->key == x) return {x};
        if (t->key < x) { lo = t; t = t->right; }
        else { hi = t; t = t->left; }
    }
    if (!lo && !hi) return {};
    if (!lo) return {hi->key};
    if (!hi) return {lo->key};
    ll dl = ll(x) - lo->key, dr = ll(hi->key) - x;
    if (dl == dr) return {lo->key, hi->key};
    return {dl < dr ? lo->key : hi->key};
}
inline void clearTree(Node*& t) {
    if (!t) return;
    clearTree(t->left); clearTree(t->right);
    delete t; t = nullptr;
}
} // namespace ds26
