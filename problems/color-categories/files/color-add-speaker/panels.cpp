// Enumerate disjoint WCS panels and their adjacent training-size transitions.
// Compile as C++17, without fast math. OpenMP is optional.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

using U64=std::uint64_t;
using Mask=std::uint32_t;
using std::vector;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53,
              "IEEE binary64 required");
constexpr int LIMIT=25;
#ifdef BLOCK32
constexpr int LOW=5;
#else
constexpr int LOW=6;
#endif
constexpr double CUT=1e-12;
constexpr double RADIUS=1e-14;

struct Vec {
    double e=0,u=0;
    Vec& operator+=(const Vec& y){ e+=y.e; u+=y.u; return *this; }
};
inline Vec operator+(Vec x,const Vec& y){return x+=y;}
inline int pop(U64 v){return __builtin_popcountll(v);}
inline int low(Mask v){return __builtin_ctz(v);}
inline Mask bit(int i){return Mask(1)<<i;}

struct Entry {
    U64 ne=0,nu=0,joint=0,nearE=0,nearU=0,retained=0;
    void add(const Entry& b){
        ne+=b.ne; nu+=b.nu; joint+=b.joint;
        nearE+=b.nearE; nearU+=b.nearU; retained+=b.retained;
    }
};
using Counts=std::array<Entry,LIMIT+1>;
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

struct Panels {
    int n,t,m,q;
    int id[LIMIT][LIMIT]{};
    vector<Mask> pairs,tests;
    vector<Vec> a,c,raw;
    double radius=RADIUS;
    int width,hi,lo1,lo2;
    U64 bySize[7]{},has[6]{};
    int sizes[64]{};
    Mask full;

    void all_tests(int p,int remaining,Mask subset){
        if(!remaining){tests.push_back(subset);return;}
        for(int i=p;i<=n-remaining;i++)
            all_tests(i+1,remaining-1,subset|bit(i));
    }

    bool exact(Mask train,Mask test,bool ring)const{
        Exact sum;
        int rows[300],cols[10],nr=0,ns=0;
        for(int i=0;i<m;i++){
            if((pairs[i]&train)==pairs[i])rows[nr++]=i;
            if((pairs[i]&test)==pairs[i])cols[ns++]=i;
        }
        assert(nr>0 && ns>0);
        for(int i=0;i<nr;i++){
            int base=rows[i]*m;
            for(int j=0;j<nr;j++){
                Vec z=raw[base+rows[j]];
                sum.add(ring?z.u:z.e,ns);
            }
            for(int j=0;j<ns;j++){
                Vec z=c[base+cols[j]];
                sum.add(ring?z.u:z.e,-nr);
            }
        }
        sum.add(CUT,-ns*nr*nr);
        return sum.positive();
    }

    bool read(){
        int cap;
        if(!(std::cin>>n>>t>>cap) || n<10 || n>LIMIT || (t!=2 && t!=5) || cap<0) return false;
        q=n-t; full=bit(n)-1;
        width=std::min(LOW,q); hi=q-width;
        lo1=std::min(3,width); lo2=width-lo1;
        for(int v=0;v<(1<<width);v++){
            sizes[v]=pop(v);
            bySize[pop(v)]|=U64(1)<<v;
            for(int j=0;j<width;j++) if(v&(1<<j)) has[j]|=U64(1)<<v;
        }
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
            id[i][j]=id[j][i]=int(pairs.size());
            pairs.push_back(bit(i)|bit(j));
        }
        m=int(pairs.size());
        a.resize(bit(n));
        c.resize(m*m);
        raw.resize(m*m);
        double ma=0,mc=0;
        for(int i=0;i<m;i++) for(int j=0;j<m;j++){
            Vec v,w;
            if(!(std::cin>>v.e>>v.u>>w.e>>w.u) ||
               !std::isfinite(v.e) || !std::isfinite(v.u) ||
               !std::isfinite(w.e) || !std::isfinite(w.u)) return false;
            ma=std::max({ma,std::abs(v.e),std::abs(v.u)});
            mc=std::max({mc,std::abs(w.e),std::abs(w.u)});
            if(ma>32 || mc>32)return false;
            raw[i*m+j]=v;
            a[pairs[i]|pairs[j]]+=v;
            c[i*m+j]=w;
        }
        radius=RADIUS*std::max(1.,ma+mc);
        all_tests(0,t,0);
        if(cap>0 && cap<int(tests.size())){
            vector<Mask> subset;
            for(int i=0;i<cap;i++)subset.push_back(tests[(i*tests.size())/cap]);
            tests.swap(subset);
        }
        // A(R) sums all pair-pair entries whose union is a subset of R.
        for(int h=0;h<n;h++){
            int step=1<<h;
            #pragma omp parallel for schedule(static)
            for(int i=0;i<(1<<n);i+=2*step)
                for(int j=i;j<i+step;j++) a[j+step]+=a[j];
        }
        return true;
    }
};

struct Work {
    const Panels& p;
    int ids[LIMIT]{};
    Vec mat[LIMIT][LIMIT]{};
    vector<Vec> high;
    vector<Mask> farMask;
    vector<U64> labels;
    Vec nearSum[64]{};
    Mask nearMask[64]{};
    Vec cross[6][2][512]{};
    int step,split;
    explicit Work(const Panels& par):p(par),high(bit(p.hi)),
        farMask(bit(p.hi)),labels(bit(p.hi)){
        step=1<<p.width;
        split=p.hi/2;
        assert(p.hi-split<=9);
    }

    void prepare(Mask test){
        int j=0;
        for(Mask s=p.full^test;s;s&=s-1)ids[j++]=low(s);
        assert(j==p.q);
        int tt[10],d=0;
        for(int i=0;i<p.m;i++)if((test&p.pairs[i])==p.pairs[i])tt[d++]=i;
        assert(d==p.t*(p.t-1)/2);
        for(int i=0;i<p.q;i++) for(int k=0;k<i;k++){
            int z=p.id[ids[i]][ids[k]];
            Vec w;
            for(int l=0;l<d;l++) w+=p.c[z*p.m+tt[l]];
            mat[i][k]=mat[k][i]={w.e/d,w.u/d};
        }
        for(int v=1;v<step;v++){
            int i=low(v),r=v&(v-1);
            nearMask[v]=nearMask[r]|bit(ids[i]);
            nearSum[v]=nearSum[r];
            for(Mask s=r;s;s&=s-1) nearSum[v]+=mat[i][low(s)];
        }
        // High-only quadratic score using a small subset-sum transform.
        std::fill(high.begin(),high.end(),Vec{});
        for(int i=0;i<p.hi;i++)for(int k=0;k<i;k++)
            high[bit(i)|bit(k)]=mat[i+p.width][k+p.width];
        for(int i=0;i<p.hi;i++){
            Mask h=bit(i);
            for(Mask r=0;r<high.size();r+=2*h)
                for(Mask s=r;s<r+h;s++)high[s+h]+=high[s];
        }
        for(Mask v=1;v<high.size();v++)
            farMask[v]=farMask[v&(v-1)]|bit(ids[p.width+low(v)]);
        for(int i=0;i<p.width;i++) for(int part=0;part<2;part++){
            int first=part?split:0, count=part?p.hi-split:split;
            auto &w=cross[i][part];
            for(int v=1;v<(1<<count);v++)
                w[v]=w[v&(v-1)]+mat[i][p.width+first+low(v)];
        }
    }

    void process(Mask test,Counts& hist){
        prepare(test);
        for(Mask left=0;left<high.size();left++){
            int top=pop(left);
            Vec w[6],x[8]{},y[8]{};
            for(int i=0;i<p.width;i++)
                w[i]=cross[i][0][left&(bit(split)-1)]+cross[i][1][left>>split];
            for(int i=1;i<(1<<p.lo1);i++) x[i]=x[i&(i-1)]+w[low(i)];
            y[0]=high[left];
            for(int i=1;i<(1<<p.lo2);i++) y[i]=y[i&(i-1)]+w[p.lo1+low(i)];
            U64 e=0,u=0,re=0,ru=0;
            const Vec *base=p.a.data()+farMask[left];
            for(int v=0;v<step;v++){
                int g=top+p.sizes[v];
                double l=g*(g-1)/2;
                Vec b=nearSum[v]+(x[v&7]+y[v>>3]);
                Vec a=base[nearMask[v]];
                double ge=a.e-l*(b.e+CUT*l);
                double gu=a.u-l*(b.u+CUT*l);
                e|=U64(ge>0)<<v;
                u|=U64(gu>0)<<v;
                re|=U64(std::abs(ge)<=p.radius*l*l && g>=2)<<v;
                ru|=U64(std::abs(gu)<=p.radius*l*l && g>=2)<<v;
            }
            for(U64 f=re;f;f&=f-1){
                int l=__builtin_ctzll(f);
                bool value=p.exact(farMask[left]|nearMask[l],test,false);
                e=(e&~(U64(1)<<l))|(U64(value)<<l);
            }
            for(U64 f=ru;f;f&=f-1){
                int l=__builtin_ctzll(f);
                bool value=p.exact(farMask[left]|nearMask[l],test,true);
                u=(u&~(U64(1)<<l))|(U64(value)<<l);
            }
            U64 z=e&u;
            labels[left]=z;
            for(int k=0;k<=p.width;k++){
                Entry& t=hist[top+k];
                U64 active=p.bySize[k];
                t.ne+=pop(e&active); t.nu+=pop(u&active);
                t.joint+=pop(z&active);
                t.nearE+=pop(re&active);t.nearU+=pop(ru&active);
            }
            // Count ordered nested training panels that both win.
            // A retained event is indexed by its larger panel's size.
            for(int i=0;i<p.width;i++){
                U64 ok=z & (z<<bit(i)) & p.has[i];
                for(int k=1;k<=p.width;k++)
                    hist[top+k].retained+=pop(ok&p.bySize[k]);
            }
            for(Mask r=left;r;r&=r-1){
                U64 ok=z & labels[left^bit(low(r))];
                for(int k=0;k<=p.width;k++)
                    hist[top+k].retained+=pop(ok&p.bySize[k]);
            }
        }
    }
};

int main(){
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Panels p;
    if(!p.read())return 2;
    Counts all{};
    #pragma omp parallel
    {
        Work work(p);
        Counts local{};
        #pragma omp for schedule(static)
        for(int i=0;i<int(p.tests.size());i++)work.process(p.tests[i],local);
        #pragma omp critical
        {
            for(int g=2;g<=p.q;g++)all[g].add(local[g]);
        }
    }
    for(int m=2;m<=p.q;m++){
        const auto& t=all[m];
        std::cout<<m<<' '<<p.tests.size()<<' '<<t.ne<<' '<<t.nu<<' '<<t.joint
                 <<' '<<t.nearE<<' '<<t.nearU<<' '<<t.retained<<'\n';
    }
    return 0;
}
