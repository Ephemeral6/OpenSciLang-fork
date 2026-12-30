// Enumerate every 10-person set and all ordered role allocations with sizes 2..8.
// Inputs are four matrices over unordered speaker pairs (full binary64 precision).
// g++ -std=c++17 -O3 -fopenmp -ffp-contract=off ten.cpp -o ten
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

using U64=std::uint64_t;
using std::array;
using std::vector;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53,
              "IEEE binary64 required");
constexpr int C=10, P=45, S=1<<C;
constexpr int choose[]={1,10,45,120,210,252,210,120,45,10,1};
constexpr double CUT=1e-12;
inline int low(int v){return __builtin_ctz(v);}
inline int pop(int v){return __builtin_popcount(v);}
struct V {
    double a=0,u=0,b=0,v=0;
    V& operator+=(const V& o){a+=o.a;u+=o.u;b+=o.b;v+=o.v;return *this;}
};
// Binary64 input values are integer multiples of 2^-1152. Recover the
// exact sign of an integer-weighted sum using signed base-2^24 digits.
// With n<=25 each bucket has absolute value below 2^46 before carrying.
struct Exact {
    using I=std::int64_t;
    static constexpr I BASE=I(1)<<24;
    I d[56]{};
    void add(double v,I multiplier){
        if(v==0)return;
        if(v<0){v=-v;multiplier=-multiplier;}
        int e;
        double f=std::frexp(v,&e);
        U64 m=U64(std::ldexp(f,53));
        int start=e-53+1152;
        int index=start/24,off=start%24;
        // Only the low 24 bits of the first shifted limb are required.
        d[index++]+=multiplier*I((m<<off)&(BASE-1));
        m>>=24-off;
        while(m){
            d[index++]+=multiplier*I(m&(BASE-1));
            m>>=24;
        }
    }
    bool positive(){
        bool nonzero=false;
        for(int i=0;i<55;i++){
            I rem=d[i]%BASE;
            if(rem<0)rem+=BASE;
            d[i+1]+=(d[i]-rem)/BASE;
            nonzero|=rem>0;
        }
        return d[55]>0 || (d[55]==0 && nonzero);
    }
};


struct Stats {
    U64 edge=0,ring=0,both=0,nearA=0,nearB=0,kept=0,sq=0,zero=0,all=0,majority=0;
    U64 vs5=0,eq5=0,vs8=0,eq8=0,atBest=0,sole=0;
#ifdef RECHECK
    U64 distribution[253]{};
#endif
    long double gainA=0,gainU=0;
    void add(const Stats& t) {
        edge+=t.edge;ring+=t.ring;both+=t.both;nearA+=t.nearA;nearB+=t.nearB;
        kept+=t.kept;sq+=t.sq;zero+=t.zero;all+=t.all;majority+=t.majority;
        vs5+=t.vs5;eq5+=t.eq5;vs8+=t.vs8;eq8+=t.eq8;atBest+=t.atBest;sole+=t.sole;
#ifdef RECHECK
        for(int j=0;j<=252;j++)distribution[j]+=t.distribution[j];
#endif
        gainA+=t.gainA;gainU+=t.gainU;
    }
};
using Totals=array<Stats,9>;
using Roster=array<int,C>;
struct Inputs {
    int n,M,cap;
    vector<V> raw;
    int id[25][25]{};
    int masks[P]{},idx1[P]{},idx2[P]{};
    int grid[S]{},depth[S]{};
    double left[9]{},right[9]{},den[9]{},threshold[9]{};
    double radius;
    vector<Roster> subsets;

    void make(Roster& roster,int i,int first){
        if(i==C){
            subsets.push_back(roster);
#ifdef RECHECK
            std::reverse(subsets.back().begin(),subsets.back().end());
#endif
            return;
        }
        for(int k=first;k<=n-C+i;k++){
            roster[i]=k;
            make(roster,i+1,k+1);
        }
    }
    void read(){
        std::cin>>n>>cap;
        assert(std::cin && n>=10 && n<=25 && cap>=0);
        M=n*(n-1)/2;
        raw.resize(M*M);
        int count=0,t=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            id[i][j]=id[j][i]=count++;
            if(j<C){
                idx1[t]=i;idx2[t]=j;
                masks[t++]=(1<<i)|(1<<j);
            }
        }
        assert(t==P && count==M);
        double ma=0,mb=0;
        for(auto &v:raw){
            std::cin>>v.a>>v.u>>v.b>>v.v;
            assert(std::cin && std::isfinite(v.a) && std::isfinite(v.u)
                   && std::isfinite(v.b) && std::isfinite(v.v));
            ma=std::max({ma,std::abs(v.a),std::abs(v.u)});
            mb=std::max({mb,std::abs(v.b),std::abs(v.v)});
        }
        assert(ma<=32 && mb<=32);
        // Sum of absolute weights in the expanded cross term / nominal
        // denominator is at most 85 for two to eight training speakers.
        radius=128*std::ldexp(1.,-53)*std::max(1.,ma+85*mb);
        for(int k=2;k<=8;k++){
            left[k]=k*(k-1)/2;
            right[k]=(C-k)*(C-k-1)/2;
            den[k]=left[k]*left[k]*right[k];
            threshold[k]=CUT*den[k];
        }
        int e=0;
        for(int m=0;m<S;m++){
            depth[m]=pop(m);
            if(depth[m]>=2 && depth[m]<=8)grid[e++]=m;
        }
        assert(e==1002);
        Roster z{};
        make(z,0,0);
        if(cap>0 && unsigned(cap)<subsets.size())subsets.resize(cap);
    }

    bool exact(const int* index,int mask,bool ring)const{
        int nr=0,nt=0;
        int r[P],s[P];
        for(int i=0;i<P;i++){
            if((mask&masks[i])==masks[i])r[nr++]=index[i];
            if((mask&masks[i])==0)s[nt++]=index[i];
        }
        Exact sum;
        for(int i=0;i<nr;++i){
            auto start=r[i]*M;
            for(int j=0;j<nr;j++){
                auto z=raw[start+r[j]];
                sum.add(ring?z.u:z.a,nt);
            }
            for(int j=0;j<nt;j++){
                auto z=raw[start+s[j]];
                sum.add(ring?z.v:z.b,-nr);
            }
        }
        sum.add(CUT,-nt*nr*nr);
        return sum.positive();
    }
};

void evaluate(const Inputs& p,const Roster& members,Totals& hist){
    int index[P];
    for(int i=0;i<P;i++)index[i]=p.id[members[p.idx1[i]]][members[p.idx2[i]]];
    alignas(64) V z[S]{};
    // For training indicators x: A contributes x_i x_j x_k x_l.
    // Cross loss contributes x_i x_j (1-x_k)(1-x_l), only for disjoint pairs.
    for(int i=0;i<P;i++){
        const int left=p.masks[i];
        const V* row=p.raw.data()+index[i]*p.M;
        for(int j=0;j<P;j++){
            const V& v=row[index[j]];
            const int right=p.masks[j];
            V& w=z[left|right];
            w.a+=v.a;w.u+=v.u;
            if((left&right)==0){
                w.b+=v.b;w.v+=v.v;
                z[left].b+=v.b;z[left].v+=v.v;
                V& h=z[left|(1<<p.idx1[j])];
                V& k=z[left|(1<<p.idx2[j])];
                h.b-=v.b;h.v-=v.v;k.b-=v.b;k.v-=v.v;
            }
        }
    }
#ifdef RECHECK
    for(int bit=S/2;bit>0;bit/=2)
#else
    for(int bit=1;bit<S;bit*=2)
#endif
        for(int i=0;i<S;i+=2*bit)
            for(int j=i;j<i+bit;j++)z[j+bit]+=z[j];
    int success[9]{},ne[9]{},nu[9]{},saved[9]{};
    double aSum[9]{},uSum[9]{};
    unsigned char passed[S]{};
    for(int i=0;i<1002;i++){
        const int r=p.grid[i],k=p.depth[r];
        V v=z[r];
        const double a=p.right[k]*v.a-p.left[k]*v.b;
        const double u=p.right[k]*v.u-p.left[k]*v.v;
        aSum[k]+=a;uSum[k]+=u;
        bool winA=a>p.threshold[k],winU=u>p.threshold[k];
        if(std::abs(a-p.threshold[k])<=p.radius*p.den[k]){
            ++hist[k].nearA;winA=p.exact(index,r,false);
        }
        if(std::abs(u-p.threshold[k])<=p.radius*p.den[k]){
            ++hist[k].nearB;winU=p.exact(index,r,true);
        }
        ne[k]+=winA;nu[k]+=winU;
        if(winA && winU){
            passed[r]=1;
            ++success[k];
            for(int x=r;x;x&=x-1)saved[k]+=passed[r^(x&-x)];
        }
    }
    int best=2,ntie=1;
    for(int k=3;k<=8;k++){
        const int diff=success[k]*choose[best]-success[best]*choose[k];
        if(diff>0){best=k;ntie=1;}else ntie+=(diff==0);
    }
    for(int k=2;k<=8;k++){
        auto &t=hist[k];
        int g=success[k];
#ifdef RECHECK
        ++t.distribution[g];
#endif
        t.edge+=ne[k];t.ring+=nu[k];t.both+=g;t.sq+=g*g;
        t.zero+=g==0;t.all+=g==choose[k];t.majority+=2*g>choose[k];
        t.kept+=saved[k];
        t.vs5+=g*choose[5]>success[5]*choose[k];
        t.eq5+=g*choose[5]==success[5]*choose[k];
        t.vs8+=g*choose[8]>success[8]*choose[k];
        t.eq8+=g*choose[8]==success[8]*choose[k];
        t.atBest+=g*choose[best]==success[best]*choose[k];
        t.sole+=(k==best && ntie==1);
        t.gainA+=aSum[k]/p.den[k];t.gainU+=uSum[k]/p.den[k];
    }
}

int main(){
#ifdef NDEBUG
    std::cerr<<"Enable assertions.\n";
    return 2;
#endif
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Inputs p;
    p.read();
    int num=int(p.subsets.size());
    constexpr int BLOCK=512;
    int nb=(num+BLOCK-1)/BLOCK;
    vector<Totals> tmp(nb);
    #pragma omp parallel for schedule(static)
    for(int b=0;b<nb;b++){
        Totals own{};
        for(int i=b*BLOCK;i<std::min((b+1)*BLOCK,num);++i)evaluate(p,p.subsets[i],own);
        tmp[b]=own;
    }
    Totals sums{};
    for(auto const &block:tmp)for(int k=2;k<=8;k++)sums[k].add(block[k]);
    std::cout<<std::setprecision(18);
    for(int k=2;k<=8;k++){
        auto &t=sums[k];
        long double total=static_cast<long double>(num)*choose[k];
        std::cout<<k<<' '<<num<<' '<<t.edge<<' '<<t.ring<<' '<<t.both<<' '
                 <<t.nearA<<' '<<t.nearB<<' '<<t.kept<<' '<<t.sq<<' '<<t.zero<<' '
                 <<t.all<<' '<<t.majority<<' '<<t.vs5<<' '<<t.eq5<<' '
                 <<t.vs8<<' '<<t.eq8<<' '<<t.atBest<<' '<<t.sole<<' '
                 <<t.gainA/total<<' '<<t.gainU/total<<' '<<p.radius;
#ifdef RECHECK
        for(int j=0;j<=choose[k];j++)std::cout<<' '<<t.distribution[j];
#endif
        std::cout<<'\n';
    }
    return 0;
}
