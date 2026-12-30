// Search upper sets that label exactly a requested pair of months.
// g++ -std=c++17 -O3 -march=native cover.cpp -o cover
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <unordered_set>
using U = std::uint64_t;
using I = std::int64_t;
using Point = std::array<I,4>;
using std::vector;

int count(U s){return __builtin_popcountll(s);}
int first(U s){return __builtin_ctzll(s);}
U lowbits(int n){return (U(1)<<n)-1;}

struct Archive{
    int months;
    I delta;
    vector<int> label, offset, size;
    vector<Point> points;
    vector<vector<U>> edges;

    void read(){
        std::cin>>months>>delta;
        assert(std::cin && months>=3 && months<=500 && delta>=0);
        for(int m=0;m<months;++m){
            int t,n;
            std::cin>>t>>n;
            assert(std::cin && n>0 && n<=31 && (!m || t>label.back()));
            offset.push_back(int(points.size()));
            label.push_back(t);size.push_back(n);
            for(int j=0;j<n;++j){
                Point x;
                for(auto& y:x){std::cin>>y;assert(std::cin && y>-1000000000000000LL && y<1000000000000000LL);}
                points.push_back(x);
            }
        }
        edges.assign(months,vector<U>(points.size()));
        for(int m=0;m<months;++m){
            for(int i=0;i<size[m];++i){
                const auto& x=points[offset[m]+i];
                for(int j=0;j<int(points.size());++j){
                    const auto& y=points[j];
                    bool forced=true;
                    for(int k=0;k<4;++k)forced &= x[k]-y[k]<=delta;
                    if(forced)edges[m][j]|=U(1)<<i;
                }
            }
        }
    }
};

struct Clause{
    int index,limit;
    vector<U> rows;
};

struct Search{
    int n1,n2,k1,k2;
    U left,all;
    vector<Clause> restricts;
    vector<int> by_price;
    std::unordered_set<U> failed;
    U nodes=0, answer=0;
    vector<int> used;
    bool viable(U s)const{
        return count(s&left)>=k1 && count(s&~left)>=k2;
    }
    U cheap(U choices)const{
        int a=k1,b=k2;
        U mask=0;
        for(int i:by_price){
            U one=U(1)<<i;
            if(!(choices&one))continue;
            int& quota=i<n1?a:b;
            if(quota){mask|=one;--quota;}
            if(!a&&!b)return mask;
        }
        return mask;
    }
    bool passes(U s)const{
        if(!viable(s))return false;
        for(const auto& c:restricts){
            int hits=0;
            for(U r:c.rows)hits+=(s&r)!=0;
            if(hits>c.limit)return false;
        }
        return true;
    }
    bool visit(U s){
        if(!viable(s) || failed.count(s))return false;
        ++nodes;
        U pick=cheap(s);
        if(passes(pick)){answer=pick;return true;}
        int best=10000, idx=-1;
        vector<U> next;
        for(const auto& c:restricts){
            U active[31];
            int n=0,hits=0;
            for(U row:c.rows){
                U mask=row&s;
                if(!mask)continue;
                ++hits;
                if(viable(s^mask))active[n++]=mask;
            }
            if(hits<=c.limit)continue;
            int forced=hits-n;
            if(forced>c.limit){
                used.push_back(c.index);
                failed.insert(s);
                return false;
            }
            // Any c.limit+1 active rows include one eventually silent row.
            // Use all forced rows and enough others to reach that number.
            int take=c.limit+1-forced;
            std::sort(active,active+n,[](U a,U b){
                return count(a)!=count(b)?count(a)>count(b):a<b;});
            vector<U> branch;
            for(int i=take-1;i>=0;--i){
                bool skip=false;
                // Silence of a larger mask implies silence of a smaller one.
                for(U v:branch)if((v&active[i])==v){skip=true;break;}
                if(!skip)branch.push_back(active[i]);
            }
            int cost=64*int(branch.size())+count(s)-count(branch.back());
            if(cost<best){
                best=cost;idx=c.index;
                next=std::move(branch);
            }
        }
        assert(idx>=0 && !next.empty());
        used.push_back(idx);
        for(U drop:next){
            if(visit(s^drop))return true;
        }
        failed.insert(s);
        return false;
    }

    void build(const Archive& a,int p,int q){
        n1=a.size[p];n2=a.size[q];
        k1=n1/2+1;k2=n2/2+1;
        left=lowbits(n1);all=lowbits(n1+n2);
        vector<int> price(n1+n2);
        for(int i=0;i<n1+n2;++i)by_price.push_back(i);
        for(int j=0;j<a.months;++j){
            if(j==p||j==q)continue;
            Clause c{j,a.size[j]/2,{}};
            for(int r=a.offset[j];r<a.offset[j]+a.size[j];++r){
                U z=a.edges[p][r]|(a.edges[q][r]<<n1);
                if(z)c.rows.push_back(z);
            }
            if(int(c.rows.size())<=c.limit)continue;
            for(U r:c.rows)for(U v=r;v;v&=v-1)price[first(v)]+=1000/(c.limit+1);
            restricts.push_back(std::move(c));
        }
        std::sort(by_price.begin(),by_price.end(),[&](int a,int b){
            return price[a]!=price[b]?price[a]<price[b]:a<b;});
        std::sort(restricts.begin(),restricts.end(),[](const Clause& a,const Clause& b){
            int i=int(a.rows.size())-a.limit, j=int(b.rows.size())-b.limit;
            return i!=j?i>j:a.index<b.index;});
    }
};
int main(){
#ifdef NDEBUG
    return 2;
#endif
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Archive a;
    a.read();
    std::cout<<"one,two,feasible,chosen,nodes,blockers\n";
    for(int p=0;p<a.months;++p){
        for(int q=p+1;q<a.months;++q){
            Search s;
            s.build(a,p,q);
            bool found=s.visit(s.all);
            if(found)assert(s.passes(s.answer));
            std::cout<<a.label[p]<<','<<a.label[q]<<','<<found<<','<<s.answer<<','<<s.nodes<<',';
            if(!found){
                std::sort(s.used.begin(),s.used.end());
                int last=-1;
                for(int i:s.used)if(i!=last){
                    if(last>=0)std::cout<<" ";
                    std::cout<<a.label[i];last=i;
                }
            }
            std::cout<<'\n';
        }
    }
}
