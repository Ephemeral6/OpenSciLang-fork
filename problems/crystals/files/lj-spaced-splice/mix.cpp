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
constexpr double skin = .105;
struct Model {
    std::vector<Row> R;
    std::vector<V> v,f,prev;
    std::vector<Pair> pairs;
    int N;
    double max_width=0.;
    std::vector<int> order;
    std::vector<double> L,H,score;
    double radius=0;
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
        score.resize(N);
        for(int i=0;i<N;++i) {
            order.push_back(i); L.push_back(R[i].l); H.push_back(R[i].h);
            radius=std::max(radius,H.back());
        }
        v.resize(N); f.resize(N); prev.resize(N);
    }
    void save(const std::string& file) const {
        std::ofstream out(file,std::ios::binary);
        for(int i:order)
            out.write(reinterpret_cast<const char*>(&R[i]),sizeof(Row));
        if(!out) throw std::runtime_error("write failed");
    }
    V xyz(int i) const { return R[i].u*((R[i].l+R[i].h)*.5); }
    void rebuild(double d) {
        pairs.clear();
        double b=d+2*skin+max_width, b2=b*b;
        int mid=static_cast<int>(std::ceil((radius)/b))+2, s=2*mid+1;
        std::vector<int> bins(s*s*s,-1), link(N,-1);
        for(int i=0;i<N;++i) {
            V u=prev[i]=xyz(i);
            auto ix=[&](double w){return mid+static_cast<int>(std::floor(w/b));};
            int k=ix(u.x)+s*(ix(u.y)+s*ix(u.z));
            assert(k>=s*s+s+1 && k+s*s+s+1<s*s*s);
            for(int z=-1;z<=1;++z) for(int y=-1;y<=1;++y) for(int x=-1;x<=1;++x)
                for(int j=bins[k+x+s*(y+s*z)]; j>=0; j=link[j])
                    if((u-prev[j]).norm2()<=std::min(b2,std::pow(d+2*skin+.5*(R[i].h-R[i].l+R[j].h-R[j].l)+1e-10,2))) pairs.emplace_back(i,j);
            link[i]=bins[k]; bins[k]=i;
        }
    }
    // Choose a permutation of fixed radial intervals by projected contact force.
    void exchange(double beta) {
        for(int i=0;i<N;++i) {
            double change=std::clamp(beta*R[i].u.dot(f[i]),-.06,.06);
            score[i]=.5*(R[i].l+R[i].h)+change;
        }
        std::sort(order.begin(),order.end(),[&](int i,int j){
            return score[i]!=score[j]?score[i]<score[j]:i<j;
        });
        for(int j=0;j<N;++j) { R[order[j]].l=L[j]; R[order[j]].h=H[j]; }
    }
    // Overdamped spring contacts with adaptive velocity mixing on tangent planes.
    bool attempt(double target,int limit, double beta) {
        std::fill(v.begin(),v.end(),V{});
        double d=target+.00004, dt=.22, alpha=.14, maxmove=1;
        int good=0;
        for(int iter=0;iter<=limit;++iter) {
            if(maxmove>=skin*skin) rebuild(d);
            std::fill(f.begin(),f.end(),V{});
            double worst=0, penalty=0;
            int ties=0, left=-1,right=-1;
            for(auto [i,j]:pairs) {
                if(R[i].l<R[j].l) std::swap(i,j);
                const Row &a=R[i],&b=R[j];
                assert(a.l>=b.l);
                double cos=a.u.dot(b.u);
                double t=std::clamp(cos*a.l,b.l,b.h);
                V gap=a.u*a.l-b.u*t;
                double sq=gap.norm2();
                if(sq>=d*d) continue;
                double z=std::sqrt(sq);
                assert(z>1e-12);
                double over=d-z;
                V force=gap*(over/z);
                f[i]=f[i]+force;
                f[j]=f[j]-force*(t/b.l);
                if(over>worst) { worst=over; left=i; right=j; }
                ++ties; penalty+=over*over;
            }
            bool done=worst<=.000018;
#ifdef DAMPED
            const int gap=500, cap=2100;
#else
            const int gap=100, cap=800;
#endif
            if(iter==0 || iter==limit || iter%gap==0 || done)
                std::printf("a %.5f n %d it %d min %.10f near %d sum2 %.12g worst %d %d dt %.4f\n",
                    target,N,iter,d-worst,ties,penalty,left,right,dt);
            if(done || iter==limit) return done;
            if(beta>0 && iter%3==0 && iter<std::min(cap,limit*2/3))
                exchange(beta);
            double power=0,nf=0,nv=0;
            for(int i=0;i<N;++i) {
                f[i]=f[i].tangent(R[i].u);
#ifdef DAMPED
                v[i]=v[i].tangent(R[i].u)*.994+f[i]*dt;
#else
                v[i]=v[i].tangent(R[i].u)+f[i]*dt;
#endif
                nf+=f[i].norm2(); nv+=v[i].norm2(); power+=f[i].dot(v[i]);
            }
            if(!(nf>0 && std::isfinite(nf))) return false;
            double sf=alpha*std::sqrt(nv/nf);
            if(power>0) {
                if(++good>6) {
                    dt=std::min(.36,dt*1.065);
#ifdef DAMPED
                    alpha=std::max(.04,alpha*.987);
#else
                    alpha*=.987;
#endif
                }
            } else {
                good=0;
                dt=std::max(.004,dt*.55);
                alpha=.14;
            }
            maxmove=0;
            for(int i=0;i<N;++i) {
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
    if(argc<7) {
        std::cerr<<"arguments: seed.bin output-prefix max-radius iteration-cap exchange-weight goal ...\n";
        return 2;
    }
    std::setvbuf(stdout,nullptr,_IONBF,0);
    Model m(argv[1],std::stod(argv[3]));
    for(int j=6;j<argc;++j) {
        bool ok=m.attempt(std::stod(argv[j]),std::stoi(argv[4]),std::stod(argv[5]));
        m.save(std::string(argv[2])+argv[j]+(ok?".bin":".last"));
        if(!ok) break;
    }
}
