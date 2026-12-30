// Exact radii for unions of up to k upper orthants, k=1,2,3 or 0 (unlimited).
// g++ -std=c++17 -O3 solve.cpp -o solve
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

using Word = std::uint64_t;
using Int = std::int64_t;
using Point = std::array<Int,4>;
using State = std::vector<Word>;
using std::vector;
using std::min;
using std::max;
int bits(Word x){return __builtin_popcountll(x);}
Word bit(int i){return Word(1)<<i;}
struct Group {int label; vector<Point> rows;};
struct Pair {
    vector<Point> x;
    vector<Group> other;
    int k1,k2;
    Word left,all;
    Pair(const vector<Group>& g,int a,int b){
        for(int j:{a,b})for(const auto& p:g[j].rows)x.push_back(p);
        for(int j=0;j<(int)g.size();++j)if(j!=a && j!=b)other.push_back(g[j]);
        k1=int(g[a].rows.size())/2+1;
        k2=int(g[b].rows.size())/2+1;
        left=bit(int(g[a].rows.size()))-1;
        all=bit(int(x.size()))-1;
    }
    bool enough(Word s)const{
        return bits(s&left)>=k1 && bits(s&~left)>=k2;
    }
    Point anchor(Word s)const{
        assert(s);
        Point p=x[__builtin_ctzll(s)];
        for(Word t=s&(s-1);t;t&=t-1){
            const auto& r=x[__builtin_ctzll(t)];
            for(int j=0;j<4;++j)p[j]=min(p[j],r[j]);
        }
        return p;
    }
    // Direct exact evaluation, independent of the mask search.
    Int gap(const State &v)const{
        vector<Point> cuts;
        Word hits=0;
        for(Word s:v){cuts.push_back(anchor(s));hits|=s;}
        assert(enough(hits));
        Int ans=INT64_MAX;
        for(const auto& y:other){
            vector<Int> costs;
            for(const auto& p:y.rows){
                Int z=INT64_MAX;
                for(const auto& a:cuts){
                    Int val=a[0]-p[0];
                    for(int j=1;j<4;++j)val=max(val,a[j]-p[j]);
                    z=min(z,val);
                }
                costs.push_back(z);
            }
            auto q=costs.begin()+costs.size()/2;
            std::nth_element(costs.begin(),q,costs.end());
            ans=min(ans,*q);
        }
        return ans;
    }
};

// No bound on the number of orthants. A singleton anchor per
// selected target point is optimal. Branch by silencing a control.
struct Tab {
    int label,cap;
    State forbidden;
};
struct Unlimited {
    const Pair& p;
    vector<Tab> bad;
    std::set<Word> dead;
    std::set<int> used;
    int nodes=0;
    State witness;
    Unlimited(const Pair &data,Int d):p(data){
        for(const auto& m:p.other){
            Tab t{m.label,int(m.rows.size()/2),{}};
            for(const auto& y:m.rows){
                Word mask=0;
                for(int i=0;i<(int)p.x.size();++i){
                    const auto& x=p.x[i];
                    if(max(max(x[0]-y[0],x[1]-y[1]),max(x[2]-y[2],x[3]-y[3]))<=d)
                        mask|=bit(i);
                }
                if(mask)t.forbidden.push_back(mask);
            }
            if(int(t.forbidden.size())>t.cap)bad.push_back(std::move(t));
        }
    }
    bool visit(Word s){
        if(dead.count(s))return false;
        ++nodes;
        int month=-1;
        State next;
        for(const auto& t:bad){
            Word rows[31];int n=0;
            for(Word row:t.forbidden)if(row&s)rows[n++]=row&s;
            if(n<=t.cap)continue;
            std::sort(rows,rows+n,[](Word a,Word b){
                return bits(a)!=bits(b)?bits(a)>bits(b):a<b;});
            State sub;
            for(int j=t.cap;j>=0;--j){
                Word v=s^rows[j];
                if(!p.enough(v))continue;
                bool keep=true;
                for(Word w:sub)if(!(v&~w)){keep=false;break;}
                if(keep)sub.push_back(v);
            }
            if(month<0 || sub.size()<next.size()){
                month=t.label;next=std::move(sub);
                if(next.empty())break;
            }
        }
        if(month<0){
            for(;s;s&=s-1)witness.push_back(s&-s);
            return true;
        }
        used.insert(month);
        for(Word v:next)if(visit(v))return true;
        dead.insert(s);
        return false;
    }
};
struct Result {
    Int g=0,total=0;
    State witness;
    std::set<int> blockers;
};
Result unbounded(const Pair &p){
    Result out;
    Int lo=0,hi=2000000000000000LL;
    while(lo<hi){
        Int d=lo==0?0:lo+(hi-lo)/2;
        Unlimited t(p,d);
        bool ok=t.visit(p.all);
        out.total+=t.nodes;
        if(!ok){hi=d;continue;}
        lo=p.gap(t.witness);
        assert(lo>d && lo<=hi);
        out.witness=t.witness;
    }
    out.g=lo;
    Unlimited bound(p,lo);
    bool possible=bound.visit(p.all);
    assert(!possible && !bound.used.empty());
    out.blockers=bound.used;
    out.total+=bound.nodes;
    return out;
}

struct Atom {
    Word mask;
    Point a;
    Int g;
    int bottleneck;
    int score;
};
struct Scan {
    const Pair& p;
    vector<Atom> atoms;
    vector<int> order;
    Int total=0;
    std::set<int> blockers;
    explicit Scan(const Pair& p0):p(p0){
        std::set<Word> masks{p.all};
        for(int j=0;j<4;++j){
            std::set<Word> cuts,meet;
            for(const auto& x:p.x){
                Word m=0;
                for(int i=0;i<(int)p.x.size();++i)if(p.x[i][j]>=x[j])m|=bit(i);
                cuts.insert(m);
            }
            for(Word a:masks)for(Word b:cuts)if(a&b)meet.insert(a&b);
            masks.swap(meet);
        }
        for(int m=0;m<(int)p.other.size();++m)order.push_back(m);
        for(Word mask:masks){
            Atom a{mask,p.anchor(mask),0,-1,0};
            a.score=min(bits(mask&p.left),p.k1)+min(bits(mask&~p.left),p.k2);
            a.g=price(&a,nullptr,nullptr,0,a.bottleneck);
            if(a.g>0)atoms.push_back(a);
        }
        std::sort(atoms.begin(),atoms.end(),[](const Atom& a,const Atom& b){
            return a.g!=b.g?a.g>b.g:(a.score!=b.score?a.score>b.score:a.mask<b.mask);
        });
    }
    static Int gap(const Point &x,const Point &y){
        return max(max(x[0]-y[0],x[1]-y[1]),max(x[2]-y[2],x[3]-y[3]));
    }
    Int price(const Atom *a,const Atom *b,const Atom *c,Int d,int& who){
        ++total;
        Int r=INT64_MAX;
        for(int i=0;i<(int)order.size();++i){
            int id=order[i];
            const auto& m=p.other[id].rows;
            Int values[31];
            int n=0,hits=0;
            for(const auto& y:m){
                Int z=gap(a->a,y);
                if(b)z=min(z,gap(b->a,y));
                if(c)z=min(z,gap(c->a,y));
                values[n++]=z;
                if(z<=d && ++hits>int(m.size()/2)){
                    who=id;blockers.insert(id);
                    std::swap(order[0],order[i]);
                    return 0;
                }
            }
            std::nth_element(values,values+n/2,values+n);
            if(values[n/2]<r){r=values[n/2];who=id;}
        }
        if(who>=0)blockers.insert(who);
        return r;
    }
    vector<Atom> survivors(Int d)const{
        vector<Atom> ans;
        for(auto& a:atoms)if(a.g>d)ans.push_back(a);
        std::sort(ans.begin(),ans.end(),[](const Atom& a,const Atom& b){
            return a.score!=b.score?a.score>b.score:(a.g!=b.g?a.g>b.g:a.mask<b.mask);
        });
        return ans;
    }
    int need(Word s)const{
        return max(0,p.k1-bits(s&p.left))+max(0,p.k2-bits(s&~p.left));
    }
    void run(Int &g,State &answer,int k,Int cap){
        vector<Atom> A=survivors(g);
        if(g==cap)return;
        for(int i=0;i<(int)A.size();++i){
            const auto& a=A[i];
            if(a.score*k<p.k1+p.k2)break;
            if(g==cap)break;
            if(a.g<=g)continue;
            if(k==1){
                if(!need(a.mask)){g=a.g;answer={a.mask};}
                continue;
            }
            int n=need(a.mask);
            for(int j=i+1;j<(int)A.size();++j){
                const auto& b=A[j];
                if(b.score*(k-1)<n)break;
                if(a.g<=g)break;
                if(b.g<=g)continue;
                Word u=a.mask|b.mask;
                if(u==a.mask || u==b.mask)continue;
                int m=need(u),who=-1;
                if(k==2){
                    if(m)continue;
                    Int r=price(&a,&b,nullptr,g,who);
                    if(r>g){g=r;answer={a.mask,b.mask};}
                }else{
                    if(m>A[j].score || m==0)continue;
                    bool possible=true;
                    if((int)A.size()-j>10){
                        // Test a few possible blocking months. If this pair already
                        // violates a cap, no third box can improve the score.
                        for(int h=0;h<min(8,int(order.size()));++h){
                            int id=order[h];
                            const auto& rows=p.other[id].rows;
                            int hits=0;
                            for(const auto& y:rows)hits+=min(gap(a.a,y),gap(b.a,y))<=g;
                            if(hits>int(rows.size()/2)){
                                blockers.insert(id);possible=false;break;
                            }
                        }
                    }
                    if(!possible)continue;
                    for(int l=j+1;l<(int)A.size();++l){
                        const auto& c=A[l];
                        if(c.score<m)break;
                        if(b.g<=g || a.g<=g)break;
                        if(c.g<=g || !p.enough(u|c.mask))continue;
                        Int r=price(&a,&b,&c,g,who);
                        if(r>g){g=r;answer={a.mask,b.mask,c.mask};}
                    }
                }
            }
        }
    }
};
int main(){
#ifdef NDEBUG
    return 2;
#endif
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n,queries;
    std::cin>>n>>queries;
    assert(std::cin && n>=3 && n<=500 && queries>0 && queries<=n*(n-1)/2);
    vector<Group> m(n);
    for(int i=0;i<n;++i){
        int z;
        std::cin>>m[i].label>>z;
        assert(std::cin && z>0 && z<=31 && m[i].label>=0 && (!i || m[i-1].label<m[i].label));
        m[i].rows.resize(z);
        for(auto& x:m[i].rows)for(auto& t:x){
            std::cin>>t;
            assert(std::cin && t>-1000000000000000LL && t<1000000000000000LL);
        }
    }
    std::cout<<"one,two,boxes,gap,witness,blockers,work\n";
    for(int step=0;step<queries;++step){
        int a,b;
        std::cin>>a>>b;
        assert(std::cin && a>=0 && a<b && b<n);
        Pair p(m,a,b);
        Result all=unbounded(p);
        auto print=[&](int k,const Result& r){
            assert(!r.g ? r.witness.empty() : p.gap(r.witness)==r.g);
            std::cout<<m[a].label<<','<<m[b].label<<','<<k<<','<<r.g<<',';
            bool first=true;
            for(Word mask:r.witness){
                if(!first)std::cout<<' ';
                std::cout<<mask;first=false;
            }
            std::cout<<',';
            first=true;
            for(int id:r.blockers){
                if(!first)std::cout<<' ';
                std::cout<<id;first=false;
            }
            std::cout<<','<<r.total<<'\n'<<std::flush;
        };
        print(0,all);
        if(all.g==0){
            all.total=0;
            for(int k=1;k<=3;++k)print(k,all);
            continue;
        }
        Scan scan(p);
        Result r;
        for(int k=1;k<=3;++k){
            scan.run(r.g,r.witness,k,all.g);
            assert(r.g<=all.g && int(r.witness.size())<=k);
            r.total=scan.total;
            if(r.g==all.g)r.blockers=all.blockers;
            else for(int id:scan.blockers)r.blockers.insert(p.other[id].label);
            print(k,r);
        }
    }
}
