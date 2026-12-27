// C++17. Runs locally on the original table. Never send its stdout as a dataset.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;

struct Arc {
    int a, b, delta, index;
    bool selected=false;
};

// One block: arcs are optional, unit capacity. Reverse a selected arc and
// negate its cost in the residual network. Cancel negative cycles to optimality.
int circulation(vector<Arc>& arcs, int terms) {
    vector<long long> dist(terms);
    vector<int> prev(terms);
    int sum=0;
    while (!arcs.empty()) {
        fill(dist.begin(),dist.end(),0);
        int v=-1;
        for (int t=0;t<terms;t++) {
            v=-1;
            for (int j=0;j<(int)arcs.size();j++) {
                auto &e=arcs[j];
                if (dist[e.a]+e.delta < dist[e.b]) {
                    dist[e.b]=dist[e.a]+e.delta;
                    prev[e.b]=j;
                    v=e.b;
                }
            }
            if (v<0) return sum;
        }
        for (int t=0;t<terms;t++) v=arcs[prev[v]].a;
        int root=v, gain=0;
        do {
            auto &e=arcs[prev[v]];
            assert(e.b==v);
            v=e.a;
            gain+=e.delta;
            e.selected=!e.selected;
            swap(e.a,e.b);
            e.delta=-e.delta;
        } while(v!=root);
        assert(gain<0);
        sum+=gain;
    }
    return sum;
}

template<class T> void mix(vector<T> &v, mt19937 &rng) {
    for (int i=(int)v.size();i>1;--i) swap(v[i-1],v[rng()%i]);
}

int main(int argc,char **argv) {
    if (argc==2 && string(argv[1])=="test") {
        int t,n;
        while(cin>>t>>n) {
            if (t<1 || t>32 || n<0 || n>320) return 3;
            vector<Arc> arcs(n);
            for (auto &e:arcs) if (!(cin>>e.a>>e.b>>e.delta) || e.a<0 || e.b<0 ||
                e.a>=t || e.b>=t || e.delta>100 || e.delta< -100) return 4;
            cout<<circulation(arcs,t)<<"\n";
        }
        return 0;
    }
    if (argc!=4) return 1;
    mt19937 rng(static_cast<uint32_t>(stoul(argv[1])));
    int rounds=stoi(argv[2]), mode=stoi(argv[3]);
    constexpr int N=320;
    int m,k;
    if (!(cin>>m>>k) || m<2 || m>100 || k<1 || k>500 || rounds<1 || rounds>500) return 2;
    vector<vector<int>> y(m,vector<int>(N)), used(m,vector<int>(k)), adj(N);
    for (int r=0;r<m;r++) for (int &x:y[r]) {
        if (!(cin>>x)||x<0||x>=k) return 3;
        used[r][x]++;
    }
    vector<int> part[2], chips(N);
    iota(chips.begin(),chips.end(),0);
    for (int v:chips) {
        int i=v/40, j=v%40;
        part[(i+j)%2].push_back(v);
        adj[v]={40*i+(j+1)%40,40*i+(j+39)%40};
        if (i>0) adj[v].push_back(v-40);
        if (i<7) adj[v].push_back(v+40);
    }
    auto delta=[&](int r,int v,int value,int skip=-1) {
        int s=0;
        for (int j:adj[v]) if (j!=skip)
            s+=(y[r][j]!=value)-(y[r][j]!=y[r][v]);
        return s;
    };
    auto score=[&]() {
        int s=0;
        for (auto &r:y) for (int i:chips) for (int j:adj[i]) s+=r[i]!=r[j];
        return s/2;
    };
    vector<pair<int,int>> pairs;
    for (int i=0;i<m;i++) for (int j=i+1;j<m;j++) pairs.emplace_back(i,j);
    vector<Arc> arcs;
    int old=score();
    cerr<<old;
    auto add=[&](int a,int b,int d,int index) {
        // Within a block <=160 choices. Perturbation cannot reverse a unit gain.
        arcs.push_back({a,b,10000*d+int(rng()%31)-15,index});
    };
    for (int step=0;step<rounds;step++) {
        if (mode&1) {
            mix(pairs,rng);
            int first=rng()%2;
            for (int half:{first,1-first}) for (auto [r,s]:pairs) {
                arcs.clear();
                for (int v:part[half]) {
                    int a=y[r][v], b=y[s][v];
                    if (a!=b && used[r][b] && used[s][a])
                        add(a,b,delta(r,v,b)+delta(s,v,a),v);
                }
                circulation(arcs,k);
                for (auto &e:arcs) if (e.selected) swap(y[r][e.index],y[s][e.index]);
            }
        }
        if (mode&2) {
            mix(chips,rng);
            for (int j=0;j<N;j+=2) {
                int v=chips[j], u=chips[j+1];
                arcs.clear();
                for (int r=0;r<m;r++) {
                    int a=y[r][v], b=y[r][u];
                    if (a!=b) add(a,b,delta(r,v,b,u)+delta(r,u,a,v),r);
                }
                circulation(arcs,k);
                for (auto &e:arcs) if (e.selected) swap(y[e.index][v],y[e.index][u]);
            }
        }
        int current=score();
        assert(current<=old);
        old=current;
        cerr<<" "<<old;
    }
    cerr<<"\n";
    for (auto &r:y) {
        for (int x:r) cout<<x<<" ";
        cout<<"\n";
    }
}
