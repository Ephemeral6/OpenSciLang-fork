// Numerical feasibility search only. A separate exact certificate is essential.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct V {
    double x, y, z;
    V operator+(V b) const { return {x+b.x,y+b.y,z+b.z}; }
    V operator-(V b) const { return {x-b.x,y-b.y,z-b.z}; }
    V operator*(double s) const { return {x*s,y*s,z*s}; }
    double dot(V b) const { return x*b.x+y*b.y+z*b.z; }
    double norm2() const { return dot(*this); }
    V unit() const { return *this*(1/std::sqrt(norm2())); }
    V tangent(V n) const { return *this-n*dot(n); }
};
struct Row { double l,h; V u; };
static_assert(sizeof(Row)==40, "use 64-bit doubles");
using Pair = std::pair<int,int>;
constexpr double skin = .028;
struct Model {
    std::vector<Row> R;
    std::vector<V> v,f,prev;
    std::vector<Pair> pairs, all;
    std::vector<int> hot;
    std::vector<char> use;
    int N;
    double max_width=0.;
    explicit Model(const std::string& input, double maxr) {
        std::ifstream file(input,std::ios::binary);
        if (!file) throw std::runtime_error("input missing");
        Row t;
        while(file.read(reinterpret_cast<char*>(&t),sizeof t)) {
            if (t.l>=maxr) break;
            if (!(t.h>=t.l && t.l>.9 && t.h<47 && t.h-t.l<.21 &&
                  std::abs(t.u.norm2()-1)<1e-8))
                throw std::runtime_error("bad seed");
            max_width=std::max(max_width,t.h-t.l);
            R.push_back(t);
        }
        N=static_cast<int>(R.size());
        assert(N>1 && N<2000000);
        v.resize(N); f.resize(N); prev.resize(N);
    }
    void save(const std::string& file) const {
        std::ofstream out(file,std::ios::binary);
        out.write(reinterpret_cast<const char*>(R.data()),R.size()*sizeof(Row));
        if(!out) throw std::runtime_error("write failed");
    }
    V xyz(int i) const { return R[i].u*((R[i].l+R[i].h)*.5); }
    void rebuild(double d) {
        all.clear();
        double b=d+2*skin+max_width, b2=b*b;
        int mid=static_cast<int>(std::ceil((R.back().h+max_width)/b))+2, s=2*mid+1;
        std::vector<int> bins(s*s*s,-1), link(N,-1);
        for(int i=0;i<N;++i) {
            V u=prev[i]=xyz(i);
            auto ix=[&](double w){return mid+static_cast<int>(std::floor(w/b));};
            int k=ix(u.x)+s*(ix(u.y)+s*ix(u.z));
            assert(k>=s*s+s+1 && k+s*s+s+1<s*s*s);
            for(int z=-1;z<=1;++z) for(int y=-1;y<=1;++y) for(int x=-1;x<=1;++x)
                for(int j=bins[k+x+s*(y+s*z)]; j>=0; j=link[j])
                    if((u-prev[j]).norm2()<=b2) all.emplace_back(i,j);
            link[i]=bins[k]; bins[k]=i;
        }
    }
    double gap2(int i,int j) const {
        const Row &a=R[i],&b=R[j];
        double t=std::clamp(a.u.dot(b.u)*a.l,b.l,b.h);
        return (a.u*a.l-b.u*t).norm2();
    }
    void focus(double d) {
        use.assign(N,0);
        std::vector<Pair> touch;
        for(auto [i,j]:all) {
            double sq=gap2(i,j);
            if(sq<d*d) use[i]=use[j]=1;
            if(sq<(d+.0005)*(d+.0005)) touch.emplace_back(i,j);
        }
        for(int k=0;k<3;++k) {
            auto next=use;
            for(auto [i,j]:touch) if(use[i]||use[j]) next[i]=next[j]=1;
            use.swap(next);
        }
        pairs.clear(); hot.clear();
        for(auto [i,j]:all) if(use[i]||use[j]) pairs.emplace_back(i,j);
        for(int i=0;i<N;++i) {
            if(use[i]) hot.push_back(i);
            else v[i]=V{};
        }
    }
    // Overdamped spring contacts with adaptive velocity mixing on tangent planes.
    bool attempt(double target,int limit) {
        std::fill(v.begin(),v.end(),V{});
        double d=target+.00004, dt=.22, alpha=.14, maxmove=1;
        int good=0;
        for(int iter=0;iter<=limit;++iter) {
            if(maxmove>=skin*skin) {rebuild(d);focus(d);}
            else if(iter%160==0) focus(d);
            for(int i:hot) f[i]=V{};
            double worst=0, penalty=0;
            int ties=0, left=-1,right=-1;
            for(auto [i,j]:pairs) {
                const Row &a=R[i],&b=R[j];
                assert(a.l>=b.l); // the lower endpoints are sorted
                double cos=a.u.dot(b.u);
                double t=std::clamp(cos*a.l,b.l,b.h);
                V gap=a.u*a.l-b.u*t;
                double sq=gap.norm2();
                if(sq>=d*d) continue;
                double z=std::sqrt(sq);
                assert(z>1e-12);
                double over=d-z;
                V force=gap*(over/z);
                if(use[i]) f[i]=f[i]+force;
                if(use[j]) f[j]=f[j]-force*(t/b.l);
                if(over>worst) { worst=over; left=i; right=j; }
                ++ties; penalty+=over*over;
            }
            bool done=worst<=.000018;
            if(iter==0 || iter==limit || iter%400==0 || done)
                std::printf("a %.5f n %d it %d min %.10f near %d sum2 %.12g worst %d %d dt %.4f hot %zu\n",
                    target,N,iter,d-worst,ties,penalty,left,right,dt,hot.size());
            if(done || iter==limit) return done;
            double power=0,nf=0,nv=0;
            for(int i:hot) {
                f[i]=f[i].tangent(R[i].u);
                v[i]=v[i].tangent(R[i].u)*.994+f[i]*dt;
                nf+=f[i].norm2(); nv+=v[i].norm2(); power+=f[i].dot(v[i]);
            }
            if(!(nf>0 && std::isfinite(nf))) return false;
            double sf=alpha*std::sqrt(nv/nf);
            if(power>0) {
                if(++good>6) { dt=std::min(.36,dt*1.065); alpha=std::max(.04,alpha*.987); }
            } else {
                good=0;
                dt=std::max(.004,dt*.55);
                alpha=.14;
            }
            maxmove=0;
            for(int i:hot) {
                v[i]=(power>0)?(v[i]*(1-alpha)+f[i]*sf):V{};
                double x=v[i].norm2()*dt*dt;
                if(x>.0025) v[i]=v[i]*(.05/std::sqrt(x));
                R[i].u=(R[i].u+v[i]*(dt/R[i].l)).unit();
                maxmove=std::max(maxmove,(xyz(i)-prev[i]).norm2());
            }
        }
        return false;
    }
};

int main(int argc,char** argv) {
    if(argc<6) {
        std::cerr<<"arguments: seed.bin output-prefix max-radius iteration-cap goal ...\n";
        return 2;
    }
    std::setvbuf(stdout,nullptr,_IONBF,0);
    Model m(argv[1],std::stod(argv[3]));
    for(int j=5;j<argc;++j) {
        bool ok=m.attempt(std::stod(argv[j]),std::stoi(argv[4]));
        m.save(std::string(argv[2])+argv[j]+(ok?".bin":".last"));
        if(!ok) break;
    }
}
