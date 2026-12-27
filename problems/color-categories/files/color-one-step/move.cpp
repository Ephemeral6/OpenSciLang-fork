// Local reassignments for the World Color Survey. C++17, no files or network.
// The exchange cost and residual circulation adapt color-personal-totals/balance.cpp
// from the same author (CC BY 4.0). Only aggregate scores are to be published.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>
using namespace std;

constexpr int N=320;
using Row=array<int,N>;
using Chart=vector<Row>;
using Moves=vector<pair<int,int>>;

template<class T> void shuffle_list(vector<T>& v, mt19937 &gen) {
    for (int j=int(v.size());j>1;j--) swap(v[j-1],v[gen()%j]);
}
struct Arc {
    int a,b,c,index;
    bool used=false;
};

// Unit-capacity minimum-cost circulation. The zero flow is always feasible.
void solve(vector<Arc> &arcs, int k) {
    vector<int> edge(k);
    vector<long long> dist(k);
    for (;;) {
        fill(dist.begin(),dist.end(),0);
        int u=-1;
        for (int iter=0;iter<k;iter++) {
            u=-1;
            for (int j=0;j<int(arcs.size());j++) {
                const auto &e=arcs[j];
                if (dist[e.b]>dist[e.a]+e.c) {
                    dist[e.b]=dist[e.a]+e.c;
                    edge[e.b]=j;
                    u=e.b;
                }
            }
            if (u<0) return;
        }
        for (int j=0;j<k;j++) u=arcs[edge[u]].a;
        int root=u;
        long long cost=0;
        do {
            Arc &e=arcs[edge[u]];
            assert(e.b==u);
            cost+=e.c;
            e.c=-e.c;
            e.used=!e.used;
            swap(e.a,e.b);
            u=e.b;
        } while (u!=root);
        assert(cost<0);
    }
}

int distance_grid(int i, int j, char axis) {
    int dr=abs(i/40-j/40), dc=abs(i%40-j%40);
    if ((axis=='H' && dr) || (axis=='V' && dc)) return 1000;
    return dr+min(dc,40-dc);
}

struct Mapping {
    Row from, to;
    Mapping() {
        iota(from.begin(), from.end(),0);
        to=from;
    }
};

// Repair a perfect matching after a few destination labels have changed.
// from[d] is the original token at destination d, to[s] its inverse.
struct Eligibility {
    array<vector<int>,N> near;
    vector<vector<vector<unsigned char>>> allowed;
    Eligibility(const Chart& x, int k, int radius, char axis) {
        for (int i=0;i<N;i++) {
            near[i].push_back(i);
            for (int j=0;j<N;j++) if (j!=i && distance_grid(i,j,axis)<=radius)
                near[i].push_back(j);
        }
        allowed.resize(x.size(),vector<vector<unsigned char>>(N,vector<unsigned char>(k)));
        for (int r=0;r<int(x.size());r++) for (int i=0;i<N;i++)
            for (int j:near[i]) allowed[r][i][x[r][j]]=1;
    }
    bool augment(int d, const Row &x, const Row &y, Mapping &m, Row &seen, int stamp) const {
        for (int s:near[d]) if (x[s]==y[d] && seen[s]!=stamp) {
            seen[s]=stamp;
            if (m.to[s]==-1 || augment(m.to[s],x,y,m,seen,stamp)) {
                m.from[d]=s;
                m.to[s]=d;
                return true;
            }
        }
        return false;
    }
    bool repair(const Row &x, const Row &y, Mapping &m, const vector<int>& changes) const {
        for (int d:changes) {
            m.to[m.from[d]]=-1;
            m.from[d]=-1;
        }
        Row seen{};
        int stamp=0;
        for (int d:changes) if (!augment(d,x,y,m,seen,++stamp)) return false;
        return true;
    }
};

int main(int argc, char** argv) {
    // seed rounds rule(S=support, M=matching) radius axes(B, H, V)
    if (argc!=6) return 1;
    mt19937 gen(stoul(argv[1]));
    int rounds=stoi(argv[2]), radius=stoi(argv[4]);
    bool strict=string(argv[3])=="M";
    char axis=argv[5][0];
    int n,k;
    if (!(cin>>n>>k) || n<2 || n>100 || k<1 || k>500 || radius<0 || radius>3 ||
        rounds<0 || rounds>2000 || (!strict && string(argv[3])!="S") ||
        (axis!='B' && axis!='H' && axis!='V')) return 2;
    Chart x(n);
    for (auto &row:x) for (auto &v:row) if (!(cin>>v) || v<0 || v>=k) return 3;
    const Eligibility gate(x,k,radius,axis);
    Chart y=x;
    vector<Mapping> maps(n);
    vector<int> part[2];
    array<vector<int>,N> adj;
    Moves pairs, close, farther;
    for (int i=0;i<N;i++) {
        part[(i/40+i%40)%2].push_back(i);
        for (int j=0;j<N;j++) {
            int d=distance_grid(i,j,'B');
            if (d==1) adj[i].push_back(j);
            if (i<j && d==1) close.emplace_back(i,j);
            if (i<j && (d==2 || d==3)) farther.emplace_back(i,j);
        }
    }
    for (int r=0;r<n;r++) for (int s=0;s<r;s++) pairs.emplace_back(s,r);
    auto score=[&]() {
        int cost=0;
        for (auto &row:y) for (auto [u,v]:close) cost+=row[u]!=row[v];
        return cost;
    };
    auto delta=[&](int r,int i,int a,int omit=-1) {
        int diff=0;
        for (int j:adj[i]) if (j!=omit) diff+=(a!=y[r][j])-(y[r][i]!=y[r][j]);
        return diff;
    };
    vector<Arc> arcs;
    vector<int> cells;
    auto offer=[&](int a,int b,int d,int index) {
        arcs.push_back({a,b,d*10000+int(gen()%31)-15,index});
    };
    vector<Mapping> trial(n);
    auto chip_exchange=[&](int i,int j) {
        arcs.clear();
        for (int r=0;r<n;r++) {
            int a=y[r][i], b=y[r][j];
            if (a==b || !gate.allowed[r][i][b] || !gate.allowed[r][j][a]) continue;
            if (strict) {
                trial[r]=maps[r];
                swap(y[r][i],y[r][j]);
                bool ok=gate.repair(x[r],y[r],trial[r],{i,j});
                swap(y[r][i],y[r][j]);
                if (!ok) continue;
            }
            offer(a,b,delta(r,i,b,j)+delta(r,j,a,i),r);
        }
        if (arcs.size()<2) return;
        solve(arcs,k);
        for (const auto &e:arcs) if (e.used) {
            int r=e.index;
            swap(y[r][i],y[r][j]);
            if (strict) maps[r]=trial[r];
        }
    };
    int start=score();
    cerr<<start;
    for (int step=0;step<rounds;step++) {
        // Try local chip pairs, then exchanges over an independent set of cells.
        shuffle_list(close,gen);
        for (auto [i,j]:close) chip_exchange(i,j);
        shuffle_list(farther,gen);
        for (int f=0;f<320;f++) chip_exchange(farther[f].first,farther[f].second);
        shuffle_list(pairs,gen);
        int first=gen()%2;
        for (int side:{first,1-first}) for (auto [r,s]:pairs) {
            arcs.clear();
            for (int i:part[side]) {
                int a=y[r][i], b=y[s][i];
                if (a!=b && gate.allowed[r][i][b] && gate.allowed[s][i][a])
                    offer(a,b,delta(r,i,b)+delta(s,i,a),i);
            }
            if (arcs.size()<2) continue;
            solve(arcs,k);
            cells.clear();
            for (const auto &e:arcs) if (e.used) cells.push_back(e.index);
            if (cells.empty()) continue;
            for (int i:cells) swap(y[r][i],y[s][i]);
            if (strict) {
                Mapping p=maps[r], q=maps[s];
                if (gate.repair(x[r],y[r],p,cells) && gate.repair(x[s],y[s],q,cells)) {
                    maps[r]=p;
                    maps[s]=q;
                } else {
                    for (int i:cells) swap(y[r][i],y[s][i]);
                }
            }
        }
        int cost=score();
        assert(cost<=start);
        start=cost;
        cerr<<" "<<cost;
    }
    cerr<<"\n";
    for (int r=0;r<n;r++) {
        for (int i=0;i<N;i++) {
            assert(gate.allowed[r][i][y[r][i]]);
            if (strict) {
                int s=maps[r].from[i];
                assert(s>=0 && maps[r].to[s]==i && y[r][i]==x[r][s]);
                assert(distance_grid(i,s,axis)<=radius);
            }
            cout<<y[r][i]<<" ";
        }
        cout<<"\n";
    }
}
