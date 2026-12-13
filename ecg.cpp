#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <thread>
#include <vector>
using namespace std;
using Matrix=array<array<double,4>,4>;
struct Term { Matrix mat; int first,second; double weight; array<int,4> order; };
using Orbit=vector<Term>;
Orbit expand(const double *data,int spin,bool full){
    Orbit orbit;
    array<int,4> perm={0,1,2,3};
    do {
        int sign=1;
        for(int row=0;row<4;row++) for(int col=0;col<row;col++) if(perm[row]<perm[col]) sign=-sign;
        int pair[]={-1,1,0,0};
        double weight=sign*(pair[perm[1]]-pair[perm[0]])*.5;
        if(spin==0){
            weight=0;
            for(int one=0;one<2;one++) for(int two=2;two<4;two++) if(perm[one]/2!=perm[two]/2)
                weight+=.25*sign*((one+two+perm[one]+perm[two])%2?-1:1);
        }
        if(spin==2) weight=perm[0]==0 && perm[1]==1 ? sign:0;
        if(!weight) continue;
        Term term={{},perm[3],perm[int(data[10])],weight,perm};
        int pos=4;
        for(int row=0;row<4;row++){
            term.mat[perm[row]][perm[row]]+=data[row];
            for(int col=0;col<row;col++){
                double value=data[pos++];
                int one=perm[row],two=perm[col];
                term.mat[one][one]+=value; term.mat[two][two]+=value;
                term.mat[one][two]=term.mat[two][one]=-value;
            }
        }
        orbit.push_back(term);
    } while(full && next_permutation(perm.begin(),perm.end()));
    return orbit;
}
template<int mode,bool helium,bool diff=false> array<double,2> element(const Term &left,const Orbit &right,double *grad,double shift){
    double overlap=0,ham=0;
    const auto &bra=left.mat;
    constexpr int start=helium?2:0;
    for(const auto &term:right){
        const auto &ket=term.mat;
        Matrix cov={};
        double det=1;
        for(int row=start;row<4;row++){
            double temp[4]={};
            for(int col=start;col<row;col++) for(int mid=start;mid<row;mid++) temp[col]-=cov[col][mid]*(bra[mid][row]+ket[mid][row]);
            double pivot=bra[row][row]+ket[row][row];
            for(int col=start;col<row;col++) pivot+=temp[col]*(bra[col][row]+ket[col][row]);
            det*=pivot;
            cov[row][row]=1/pivot;
            for(int col=start;col<row;col++){
                cov[row][col]=cov[col][row]=temp[col]/pivot;
                for(int mid=start;mid<row;mid++) cov[col][mid]+=cov[col][row]*temp[mid];
            }
        }
        for(auto &row:cov) for(auto &val:row) val*=.5;
        double scale=term.weight/(det*sqrt(det));
        int aa=(mode==1 || mode>=4)?left.second:left.first,bb=left.second,cc=mode==1?term.second:term.first,dd=term.second;
        if constexpr(mode>=4){
            double sum=0;
            for(int col=start;col<4;col++){
                if constexpr(mode==4) sum+=cov[aa][col];
                else sum+=.5*(cov[aa][cc]*cov[col][dd]+(mode==5?1:-1)*cov[aa][dd]*cov[col][cc]);
            }
            overlap+=sum*scale;
            continue;
        }
        Matrix prod={};
        double kinetic=0;
        for(int row=start;row<4;row++) for(int col=start;col<4;col++){
            for(int mid=start;mid<4;mid++) prod[row][col]+=bra[row][mid]*cov[mid][col];
            kinetic+=6*prod[row][col]*ket[row][col];
        }
        auto cross=[&](int one,int two){
            double value=2*prod[one][two];
            for(int row=start;row<4;row++) value-=4*prod[row][one]*prod[row][two];
            return value;
        };
        constexpr int parity=mode==2?1:-1;
        double poly=1,extra=0;
        if constexpr(mode==1){poly=cov[aa][cc];extra=cross(aa,cc);}
        if constexpr(mode>=2){
            poly=.5*(cov[aa][cc]*cov[bb][dd]+parity*cov[aa][dd]*cov[bb][cc]);
            extra=.5*(cross(aa,cc)*cov[bb][dd]+cross(bb,dd)*cov[aa][cc]+parity*(cross(aa,dd)*cov[bb][cc]+cross(bb,cc)*cov[aa][dd]));
        }
        double energy=kinetic*poly+extra;
        Matrix adj={},direct={},other={};
        double scalar=kinetic-shift;
        double kac=0,kbd=0,kad=0,kbc=0;
        for(int row=start;row<4;row++) for(int col=start;col<=row;col++){
            bool atom=row==col;
            double inv=1/(atom?cov[row][row]:cov[row][row]+cov[col][col]-2*cov[row][col]);
            auto vec=[&](int idx){return cov[row][idx]-(atom?0:cov[col][idx]);};
            double factor=poly;
            if constexpr(mode==1) factor-=vec(aa)*vec(cc)*inv/3;
            if constexpr(mode>=2){
                double ac=vec(aa)*vec(cc)*inv,bd=vec(bb)*vec(dd)*inv;
                factor-=(ac*cov[bb][dd]+bd*cov[aa][cc]+parity*inv*(vec(aa)*vec(dd)*cov[bb][cc]+vec(bb)*vec(cc)*cov[aa][dd]))/6;
                factor+=(1+parity)*ac*bd/10;
            }
            double potential=(atom?(helium?-2:-4):1)*.79788456080286536*sqrt(inv);
            energy+=potential*factor;
            if constexpr(diff){
                scalar+=potential;
                double quart=mode==2?.2*vec(aa)*vec(bb)*vec(cc)*vec(dd)*inv*inv:0;
                double radial=potential*inv*(poly-1.5*factor-quart);
                adj[row][row]+=radial;
                if(!atom){adj[col][col]+=radial;adj[row][col]-=2*radial;}
                auto add=[&](int idx,double val){adj[row][idx]+=val;if(!atom) adj[col][idx]-=val;};
                double fac=-potential*inv/3;
                if constexpr(mode==1){add(aa,fac*vec(cc));add(cc,fac*vec(aa));}
                if constexpr(mode>=2){
                    kac+=fac*vec(aa)*vec(cc); kbd+=fac*vec(bb)*vec(dd);
                    kad+=fac*vec(aa)*vec(dd); kbc+=fac*vec(bb)*vec(cc);
                    double mix=mode==2?potential*inv*inv*.2:0;
                    add(aa,.5*fac*(vec(cc)*cov[bb][dd]+parity*vec(dd)*cov[bb][cc])+mix*vec(bb)*vec(cc)*vec(dd));
                    add(bb,.5*fac*(vec(dd)*cov[aa][cc]+parity*vec(cc)*cov[aa][dd])+mix*vec(aa)*vec(cc)*vec(dd));
                    add(cc,.5*fac*(vec(aa)*cov[bb][dd]+parity*vec(bb)*cov[aa][dd])+mix*vec(aa)*vec(bb)*vec(dd));
                    add(dd,.5*fac*(vec(bb)*cov[aa][cc]+parity*vec(aa)*cov[bb][cc])+mix*vec(aa)*vec(bb)*vec(cc));
                }
            }
        }
        if constexpr(diff){
            auto angular=[&](int one,int two,double weight,double corr){
                adj[one][two]+=scalar*weight+corr;
                for(int row=0;row<4;row++) for(int col=0;col<4;col++){
                    double shared=-2*(cov[one][row]*cross(col,two)+cross(one,row)*cov[col][two]);
                    direct[row][col]+=weight*(shared+4*((one==row?.5:0)-prod[row][one])*cov[col][two]);
                    other[row][col]+=weight*(shared+4*cov[one][row]*prod[col][two]);
                }
            };
            if constexpr(mode==1) angular(aa,cc,1,0);
            if constexpr(mode>=2){
                angular(aa,cc,.5*cov[bb][dd],.5*(cross(bb,dd)+kbd));
                angular(bb,dd,.5*cov[aa][cc],.5*(cross(aa,cc)+kac));
                angular(aa,dd,.5*parity*cov[bb][cc],.5*parity*(cross(bb,cc)+kbc));
                angular(bb,cc,.5*parity*cov[aa][dd],.5*parity*(cross(aa,dd)+kad));
            }
            Matrix temp={};
            for(int row=0;row<4;row++) for(int col=0;col<4;col++) for(int mid=0;mid<4;mid++) temp[row][col]+=cov[row][mid]*adj[mid][col];
            for(int row=0;row<4;row++) for(int col=0;col<4;col++){
                double common=-3*cov[row][col]*(energy-shift*poly),base=0;
                for(int mid=0;mid<4;mid++){
                    common-=2*temp[row][mid]*cov[mid][col];
                    base+=12*poly*prod[mid][row]*prod[mid][col];
                }
                direct[row][col]+=common+base+poly*(3*(row==col)-6*(prod[row][col]+prod[col][row]));
                other[row][col]+=common+base;
            }
            int pos=0;
            for(int row=0;row<4;row++) for(int col=0;col<=row;col++){
                int one=term.order[row],two=term.order[col];
                grad[pos]+=scale*(row==col?direct[row][col]:direct[row][col]+direct[col][row]);
                grad[10+pos]+=scale*(row==col?other[one][two]:other[one][two]+other[two][one]);
                pos++;
            }
        }
        overlap+=scale*poly; ham+=scale*energy;
    }
    return {overlap,ham};
}
extern "C" void compute(int mode,int spin,int rows,int cols,const double *bra,const double *ket,double *ov,double *ham,int threads,int triangular,double *grad,double shift){
    vector<Orbit> orbits;
    for(int col=0;col<cols;col++) orbits.push_back(expand(ket+11*col,spin,true));
    using Kernel=decltype(&element<0,false>);
    Kernel kernels[]={element<0,false>,element<1,false>,element<2,false>,element<3,false>,element<4,false>,element<5,false>,element<6,false>,element<0,true>,element<1,true>,nullptr,nullptr,element<4,true>};
    auto kernel=kernels[mode+(spin==2?7:0)];
    Kernel derivatives[]={element<0,false,true>,element<1,false,true>,element<2,false,true>,element<3,false,true>};
    if(grad) kernel=derivatives[mode];
    atomic<int> index{0};
    auto work=[&](){
        for(int row;(row=index++)<rows;){
            auto left=expand(bra+11*row,spin,false)[0];
            for(int col=triangular?row:0;col<cols;col++){
                auto result=kernel(left,orbits[col],grad?grad+20*(row*cols+col):nullptr,shift);
                ov[row*cols+col]=result[0]; ham[row*cols+col]=result[1];
                if(triangular){ov[col*cols+row]=result[0];ham[col*cols+row]=result[1];}
            }
        }
    };
    vector<thread> workers;
    for(int num=1;num<threads;num++) workers.emplace_back(work);
    work(); for(auto &worker:workers) worker.join();
}
