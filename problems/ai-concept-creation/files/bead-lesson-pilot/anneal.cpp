// Post-pilot control on the fixed 8-bead task. C++17.
// Reads world data and the (optional) four-state fallback on stdin.
// Only ordinary finite-state colour tables are manipulated.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;

constexpr int N=6561, M=256;
using Blob=array<uint8_t,8>;
using Part=array<int,N>;
using Bits=bitset<M>;
struct Table{
    int direction=0, width=8;
    array<Blob,3> f{};
};
struct Candidate{
    Table t;
    Bits bits;
};
array<Blob,N> spelled;
array<array<Blob,6>,2> law;
array<array<int,2>,M> sample_pairs;
int length_law;
Part old;
mt19937 rng;
int pick(int n){
    const uint64_t end=(uint64_t(1)<<32)/unsigned(n)*unsigned(n);
    uint64_t x;
    do{x=rng();}while(x>=end);
    return int(x%unsigned(n));
}
void init(){
    for(int i=0;i<N;++i){
        int j=i;
        for(int a=7;a>=0;--a){spelled[i][a]=j%3;j/=3;}
    }
}
int cost(const Table &t){
    int v=0;
    auto &s=law[t.direction];
    for(int j=0;j<6;j+=2){
        for(int k=0;k<t.width;++k){
            int a=k,b=k;
            for(int i=0;i<length_law;++i){
                a=t.f[s[j][i]][a];
                b=t.f[s[j+1][i]][b];
            }
            v+=a!=b;
        }
    }
    return v;
}
int rank_sum(const Table &t){
    int total=0;
    for(auto &f:t.f){
        unsigned mask=0;
        for(int j=0;j<t.width;++j) mask|=1u<<f[j];
        total+=__builtin_popcount(mask);
    }
    return total;
}
uint32_t word(const Table &t,int index){
    auto &s=spelled[index];
    uint32_t v=0;
    for(int j=0;j<t.width;++j){
        int q=j;
        for(int i=0;i<8;++i) q=t.f[s[t.direction?7-i:i]][q];
        v=(v<<3)|q;
    }
    return v;
}
void sample_old(){
    vector<vector<int>> group(N);
    for(int i=0;i<N;++i) group[old[i]].push_back(i);
    vector<int> ends;
    int cum=0;
    for(const auto &g:group){
        cum+=int(g.size()*g.size());
        ends.push_back(cum);
    }
    for(auto &p:sample_pairs){
        int i=int(upper_bound(ends.begin(),ends.end(),pick(cum))-ends.begin());
        auto &g=group[i];
        p={g[pick(int(g.size()))],g[pick(int(g.size()))]};
    }
}
Bits separated(const Table &t,int n){
    Bits b;
    for(int i=0;i<n;++i){
        int x=sample_pairs[i][0], y=sample_pairs[i][1];
        b[i]=x!=y && word(t,x)!=word(t,y);
    }
    return b;
}
double energy(const Table &t){
    int e=cost(t);
    // A small subset is used inside a restart, all 256 pairs for the shortlist.
    return e-0.02*rank_sum(t)-(e==0 ? 0.4*double(separated(t,16).count())/16.0 : 0.);
}
Table restart(int direction){
    Table t;
    t.direction=direction;
    for(auto &row:t.f) for(auto &v:row) v=pick(8);
    Table best=t;
    double now=energy(t), record=now;
    double temp=1.5;
    for(int j=0;j<4096;++j){
        Table u=t;
        auto &row=u.f[pick(3)];
        int k=pick(8);
        if(pick(4)==0){
            int a=(k+1+pick(7))%8;
            swap(row[k],row[a]);
        }else row[k]=(row[k]+1+pick(7))%8;
        double e=energy(u);
        if(e<=now || (rng()+.5)/4294967296.0 < exp((now-e)/temp)){
            t=u;
            now=e;
            if(e<=record){record=e;best=u;}
        }
        temp*=0.9987;
    }
    return best;
}
int mass(const Part &group){
    int n=0;
    array<int,N> count{};
    for(int g:group) n+=1+2*count[g]++;
    return n;
}
int refine(const Part &src,Part &dst,const Table &t){
    array<pair<uint64_t,int>,N> ordered;
    for(int i=0;i<N;++i) ordered[i]={(uint64_t(src[i])<<24)|word(t,i),i};
    sort(ordered.begin(),ordered.end());
    int k=0;
    for(int i=0;i<N;++i){
        if(i && ordered[i].first!=ordered[i-1].first) ++k;
        dst[ordered[i].second]=k;
    }
    return mass(dst);
}
struct Solution{
    vector<Table> tables;
    int left=0;
};
void improve(vector<Candidate> &pool,Solution &best){
    int n=int(pool.size());
    vector<int> idx(n);
    iota(idx.begin(),idx.end(),0);
    vector<int> ids;
    Bits u;
    // Three waves: choose high sampled gains conditional on earlier winners.
    for(int pass=0;pass<3 && n>0;++pass){
        stable_sort(idx.begin(),idx.end(),[&](int a,int b){
            return (pool[a].bits|u).count()>(pool[b].bits|u).count();
        });
        for(int j=0;j<min(n,16);++j) ids.push_back(idx[j]);
        u|=pool[idx[0]].bits;
    }
    sort(ids.begin(),ids.end());
    ids.erase(unique(ids.begin(),ids.end()),ids.end());
    Part stage=old,tmp{};
    Solution test;
    test.left=mass(old);
    for(int pass=0;pass<2;++pass){
        int who=-1;
        for(int i:ids){
            int left=refine(stage,tmp,pool[i].t);
            if(left<test.left){test.left=left;who=i;}
        }
        if(who<0) break;
        const auto &t=pool[who].t;
        test.tables.push_back(t);
        refine(stage,tmp,t);
        stage=tmp;
    }
    if(test.left<best.left) best=test;
}
void printsol(const Solution &s){
    cout<<"[";
    bool sep=false;
    for(const Table &t:s.tables){
        assert(cost(t)==0);
        if(sep) cout<<",";
        cout<<"[\""<<(t.direction?"R":"L")<<"\"";
        for(auto &f:t.f){
            cout<<",\"";
            for(int i=0;i<t.width;++i) cout<<int(f[i]);
            cout<<"\"";
        }
        cout<<"]";
        sep=true;
    }
    cout<<"]";
}
void trial(const string &id, int seed, Solution fallback){
    auto tic=clock();
    rng.seed(seed);
    sample_old();
    vector<Candidate> pool;
    for(const auto &t:fallback.tables) pool.push_back({t,separated(t,M)});
    int tried=0,hits=0;
    cout<<"{\"id\":\""<<id<<"\",\"seed\":"<<seed<<",\"before\":"<<mass(old)
        <<",\"prefixes\":[";
    for(int limit:{2,16,128,1024}){
        if(tried) cout<<",";
        for(;tried<limit;++tried){
            auto t=restart(tried%2);
            if(cost(t)!=0) continue;
            ++hits;
            auto b=separated(t,M);
            if(b.any() && none_of(pool.begin(),pool.end(),[&](const auto &c){return c.bits==b;})){
                pool.push_back({t,b});
            }
        }
        improve(pool,fallback);
        cout<<"{\"steps\":"<<4096*limit<<",\"valid\":"<<hits<<",\"kept\":"<<pool.size()
            <<",\"left\":"<<fallback.left<<",\"tables\":";
        printsol(fallback);
        cout<<"}";
    }
    cout<<"],\"clock_s\":"<<double(clock()-tic)/CLOCKS_PER_SEC<<"}"<<endl;
}
int main(){
    init();
    string id;
    int seed;
    while(cin>>id>>seed){
        for(int i=0;i<6;++i){
            string s;
            cin>>s;
            length_law=int(s.size());
            assert(length_law==3 || length_law==4);
            for(int j=0;j<length_law;++j){
                law[0][i][j]=s[j]-'A';
                law[1][i][length_law-j-1]=s[j]-'A';
            }
        }
        for(auto &k:old){cin>>k;assert(k>=0 && k<N);}
        int count;
        cin>>count;
        assert(cin && count>=0 && count<=2);
        Solution baseline;
        baseline.left=mass(old);
        Part base=old, tmp{};
        for(int i=0;i<count;++i){
            Table t;
            char c;
            cin>>c;t.direction=(c=='R');
            for(auto &f:t.f){
                string s;
                cin>>s;
                assert(s.size()==4);
                t.width=4;
                for(int j=0;j<4;++j) f[j]=s[j]-'0';
            }
            assert(cost(t)==0);
            baseline.tables.push_back(t);
            baseline.left=refine(base,tmp,t);
            base=tmp;
        }
        int repeats=8;
#ifdef ONE_RUN
        repeats=1;
#endif
        for(int j=0;j<repeats;++j) trial(id,seed+j,baseline);
    }
}
