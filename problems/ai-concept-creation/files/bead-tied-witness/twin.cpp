// Paired contexts. Shared enumeration from bead-lesson-pilot (same author, CC BY 4.0).
// Finite ABC experiment: enumerate 4-state colourings modulo renaming states.
// Input per line is id followed by six short words, in pairs.
// Output is one JSON record per world. Also rebuild the smaller parent and
// connected components independently of the Python checker. C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;

const int N=6561; // 3^8
using Code=uint8_t;
using Triple=array<Code,3>;
using Law=array<string,6>;
using Key=vector<int>;
Code comp[256][256]; // read left table, then right table
const int ident=0+4+32+192;
array<int,N> rev;
array<string,N> spell;

int go(int f,int i){return (f>>(2*i))&3;}
void init(){
    for(int i=0;i<256;++i) for(int j=0;j<256;++j)
        for(int q=0;q<4;++q) comp[i][j]|=go(j,go(i,q))<<(2*q);
    for(int i=0;i<N;++i){
        int x=i;
        for(int j=0;j<8;++j){
            spell[i]=char('A'+x%3)+spell[i];
            rev[i]=3*rev[i]+x%3;
            x/=3;
        }
    }
}
string digits(int f){
    string s;
    for(int j=0;j<4;++j) s+=char('0'+go(f,j));
    return s;
}
vector<Triple> representatives(){
    vector<array<Code,256>> conjugates;
    array<int,4> p={0,1,2,3};
    do {
        array<Code,256> m{};
        for(int f=0;f<256;++f)
            for(int j=0;j<4;++j) m[f]|=p[go(f,j)]<<(2*p[j]);
        conjugates.push_back(m);
    }while(next_permutation(p.begin(),p.end()));
    vector<bool> used(1<<24,false);
    vector<Triple> reps;
    for(int a=0;a<256;++a) for(int b=0;b<256;++b) for(int c=0;c<256;++c){
        if(used[(a<<16)|(b<<8)|c]) continue;
        reps.push_back({Code(a),Code(b),Code(c)});
        for(auto &m:conjugates) used[(m[a]<<16)|(m[b]<<8)|m[c]]=true;
    }
    // Fully specified Fisher-Yates order (MT output modulo remaining length).
    mt19937 rng(81941);
    for(size_t i=reps.size();i>1;--i) swap(reps[i-1],reps[rng()%i]);
    return reps;
}
int act(const Triple &f,const string &s){
    int v=ident;
    for(char c:s) v=comp[v][f[c-'A']];
    return v;
}
bool valid(const Triple &f,const Law &p){
    for(int i=0;i<6;i+=2) if(act(f,p[i])!=act(f,p[i+1])) return false;
    return true;
}
array<Code,N> labels(const Triple &f,bool reverse){
    array<Code,N> v;
    v[0]=ident;
    for(int n=1;n<N;n*=3) for(int i=n-1;i>=0;--i){
        int b=v[i];
        for(int j=0;j<3;++j) v[i*3+j]=comp[b][f[j]];
    }
    if(reverse) for(int i=0;i<N;++i) if(i<rev[i]) swap(v[i],v[rev[i]]);
    return v;
}
// Refine only within cells. Reuse an array keyed by (cell, action).
struct Refine{
    vector<int> stamps, ids;
    int stamp=0;
    Refine(): stamps(256*N),ids(256*N){}
    int run(const Key &base, const array<Code,N> &a, Key &next){
        ++stamp;
        int used=0, m=0;
        int counts[N]={};
        for(int i=0;i<N;++i){
            int code=256*base[i]+a[i];
            if(stamps[code]!=stamp){
                stamps[code]=stamp;
                ids[code]=used++;
            }
            int f=ids[code];
            next[i]=f;
            m+=2*counts[f]++ + 1;
        }
        return m;
    }
};
int mass(const Key &p){
    vector<int> count(N);
    int m=0;
    for(int i:p) m+=2*count[i]++ +1;
    return m;
}
int root(Key &rep,int i){
    while(i!=rep[i]){
        rep[i]=rep[rep[i]];
        i=rep[i];
    }
    return i;
}
pair<Key,int> base_and_components(const Law &law){
    Key rep(N),base(N);
    iota(rep.begin(),rep.end(),0);
    int next=0;
    for(int i=0;i<N;++i){
        bool active=false;
        for(int a=0;a<6;++a){
            int width=int(law[a].size());
            for(int off=0;off<=8-width;++off) if(spell[i].compare(off,width,law[a])==0){
                string target=spell[i];
                target.replace(off,width,law[a^1]);
                int j=0;
                for(char c:target) j=j*3+(c-'A');
                rep[root(rep,i)]=root(rep,j);
                active=true;
            }
        }
        if(!active) base[i]=++next;
    }
    for(int i=0;i<N;++i) rep[i]=root(rep,i);
    return {base, mass(rep)};
}
vector<Code> small(int k){
    // Embed smaller tables by fixing every state outside their alphabet of states.
    vector<Code> v;
    for(int f=0;f<256;++f){
        bool keep=true;
        for(int i=0;i<4;++i)
            if(i<k?go(f,i)>=k:go(f,i)!=i) keep=false;
        if(keep) v.push_back(Code(f));
    }
    return v;
}
struct Candidate{
    int rank;
    Triple f;
    bool backward;
    int m;
};
void print_table(const Candidate &a){
    cout << "[\"" << (a.backward?"R":"L") << "\"";
    for(auto c:a.f) cout << ",\"" << digits(c) << "\"";
    cout << "]";
}
void twin(string id,Law law,const vector<Triple> &reps,Refine &engine){
    auto [frozen,truth]=base_and_components(law);
    Key old=frozen;
    Key tmp(N);
    Law flipped=law;
    for(auto &s:flipped) reverse(s.begin(),s.end());
    for(int k:{2,3}){
        auto rows=small(k);
        for(Code a:rows) for(Code b:rows) for(Code c:rows) for(bool back:{false,true}){
            Triple f={a,b,c};
            if(valid(f,back?flipped:law)){
                engine.run(old,labels(f,back),tmp);
                swap(old,tmp);
            }
        }
    }
    int before=mass(old);
    int count=0;
    struct Choice{int delta=0;int left=0,right=0,fs=0,gs=0,swap_i=0,swap_j=0;
        Candidate first{},other{};};
    Choice any,opposed,equal;
    for(auto f:reps)for(bool back:{false,true}){
        const Law &q=back?flipped:law;
        if(!valid(f,q))continue;
        int a=engine.run(old,labels(f,back),tmp);
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
            if(f[i]==f[j])continue;
            auto g=f;
            swap(g[i],g[j]);
            if(!valid(g,q))continue;
            int b=engine.run(old,labels(g,back),tmp);
            if(a>=b)continue;
            ++count;
            if(b-a<=min({any.delta,opposed.delta,equal.delta}))continue;
            int fs=engine.run(frozen,labels(f,back),tmp);
            int gs=engine.run(frozen,labels(g,back),tmp);
            Choice c{b-a,a,b,fs,gs,i,j,{0,f,back,a},{0,g,back,b}};
            if(c.delta>any.delta)any=c;
            if(fs>gs && c.delta>opposed.delta)opposed=c;
            if(fs==gs && c.delta>equal.delta)equal=c;
        }
    }
    cout<<"{\"id\":\""<<id<<"\",\"before\":"<<before<<",\"truth\":"<<truth
        <<",\"mobile\":"<<mass(frozen)<<",\"strict\":"<<count;
    auto show=[](string name,const Choice &z){
        cout<<",\""<<name<<"\":";
        if(!z.delta){cout<<"null";return;}
        cout<<"{\"delta\":"<<z.delta<<",\"better_left\":"<<z.left<<",\"worse_left\":"<<z.right
            <<",\"mobile_left\":["<<z.fs<<","<<z.gs<<"],\"swap\":["<<z.swap_i<<","<<z.swap_j
            <<"],\"better\":";print_table(z.first);cout<<",\"worse\":";print_table(z.other);cout<<"}";
    };
    show("max",any);show("opposed",opposed);show("equal",equal);
    cout<<"}"<<endl;
}
int main(){
    init();
    auto order=representatives();
    Refine engine;
    string id;
    Law law;
    while(cin>>id){
        for(auto &p:law) if(!(cin>>p))return 1;
        twin(id,law,order,engine);
    }
    return 0;
}
