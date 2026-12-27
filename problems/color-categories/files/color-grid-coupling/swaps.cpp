// Construct feasible synthetic charts from sorted columns only. C++17.
// Input: number of vertices, rows, edges, then edge list and sorted chip columns.
// Output: one total and the corresponding synthetic assignment (chip-major).
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Net = vector<vector<int>>;

struct Link {
    int u, v, sign, cost;
    bool off;
};

// Two synthetic rows have one binary exchange choice at each vertex.
// Each relevant edge prefers equal or opposite choices. Delete edges on
// inconsistent cycles, within a node budget. Only verified gains are accepted.
struct PairMove {
    int n, cap, calls, limit;
    vector<Link> links;
    Net adj;
    vector<int> val, parent, queue, answer;
    mt19937& rng;
    PairMove(int n, mt19937& gen) : n(n), adj(n), val(n), parent(n), queue(n),
                                    answer(n), rng(gen) {}

    bool search(int paid) {
        if (paid > limit || ++calls > cap) return false;
        fill(val.begin(), val.end(), -1);
        for (int s=0; s<n; ++s) if (val[s] < 0) {
            int start=0, stop=0;
            val[s] = int(rng() & 1);
            parent[s] = -1;
            queue[stop++] = s;
            while (start < stop) {
                int u=queue[start++];
                for (int k: adj[u]) {
                    auto &e=links[k];
                    if (e.off) continue;
                    const int v=e.u ^ e.v ^ u;
                    if (val[v] < 0) {
                        val[v] = val[u] ^ e.sign;
                        parent[v] = k;
                        queue[stop++] = v;
                    } else if (val[v] != (val[u] ^ e.sign)) {
                        if (paid >= limit) return false;
                        vector<int> cyc{k};
                        for (int x: {u,v}) {
                            while (parent[x] >= 0) {
                                int t=parent[x];
                                cyc.push_back(t);
                                x ^= links[t].u ^ links[t].v;
                            }
                        }
                        // Remove any common tail of the two root paths.
                        sort(cyc.begin(), cyc.end());
                        int count=0;
                        for (size_t l=0; l<cyc.size();) {
                            if (l+1<cyc.size() && cyc[l+1]==cyc[l]) l+=2;
                            else {cyc[count++]=cyc[l]; ++l;}
                        }
                        int offset=int(rng()%count);
                        bool found=false;
                        for (int a=0; a<count && calls<cap && paid<limit; ++a) {
                            int t=cyc[(a+offset)%count];
                            links[t].off=true;
                            if (search(paid+links[t].cost)) found=true;
                            links[t].off=false;
                        }
                        return found;
                    }
                }
            }
        }
        int loss=0;
        for (const auto &e: links) if ((val[e.u]^val[e.v]) != e.sign) loss+=e.cost;
        assert(loss<=paid);
        if (loss <= limit) {
            limit=loss;
            answer=val;
            return true;
        }
        return false;
    }

    int operator()(Net &chart, int a, int b, const vector<pair<int,int>> &edges, int budget) {
        for (auto &v: adj) v.clear();
        links.clear();
        int old=0;
        for (auto [i,j]: edges) {
            int x=chart[i][a], y=chart[i][b], z=chart[j][a], t=chart[j][b];
            int w=(x==z)+(y==t)-(x==t)-(y==z);
            if (!w) continue;
            int id=int(links.size());
            adj[i].push_back(id);
            adj[j].push_back(id);
            links.push_back({i,j,int(w<0),abs(w),false});
            if (w < 0) old-=w;
        }
        cap=budget;
        calls=0;
        limit=old;
        if (!search(0)) return 0;
        for (int i=0; i<n; ++i) if (answer[i]) swap(chart[i][a],chart[i][b]);
        return old-limit;
    }
};

int score(const Net &x, const vector<pair<int,int>> &edges) {
    int result=0;
    for (auto [i,j]:edges)
        for (size_t r=0; r<x[i].size(); ++r) result+=x[i][r]!=x[j][r];
    return result;
}

template<typename T>
void permute(vector<T> &v, mt19937 &rng) {
    for (size_t i=v.size(); i>1; --i) swap(v[i-1], v[rng()%i]);
}

int main(int argc, char**argv) {
    if (argc!=4) return 1;
    uint32_t seed=static_cast<uint32_t>(stoul(argv[1]));
    int sweeps=stoi(argv[2]), budget=stoi(argv[3]);
    int n,m,q;
    if (!(cin>>n>>m>>q) || n<2 || n>320 || m<2 || m>100 || q<1 || q>600) return 2;
    vector<pair<int,int>> edges(q);
    for (auto &[i,j]:edges) if (!(cin>>i>>j) || i<0 || j<0 || i>=n || j>=n || i==j) return 3;
    Net chart(n, vector<int>(m));
    for (auto &v:chart) for (int &x:v) if (!(cin>>x)) return 4;
    vector<pair<int,int>> pairs;
    for (int a=0; a<m; ++a) for (int b=a+1; b<m; ++b) pairs.emplace_back(a,b);
    mt19937 rng(seed);
    for (auto &v:chart) permute(v,rng);
    PairMove optimize(n,rng);
    int cost=score(chart,edges);
    cerr<<cost;
    for (int t=0; t<sweeps; ++t) {
        permute(pairs,rng);
        for (auto [a,b]:pairs) cost-=optimize(chart,a,b,edges,budget);
        assert(cost==score(chart,edges));
        cerr<<" "<<cost;
    }
    cerr<<"\n";
    cout<<cost<<"\n";
    for (auto &v:chart) {
        for (int a:v) cout<<a<<" ";
        cout<<"\n";
    }
}
