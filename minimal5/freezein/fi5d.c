/*  Freeze-in of the minimal chiral U(1)_X model through on-shell Z' (inverse decays f fbar -> Z').
    Usage: ./fi5d base.par < grid.txt > out.txt
    grid.txt lines: "MAd MBd gX MZp epsX TR"
    Y_Z' is decayAbundance() with the SM partial width of Z' (detailed balance); each Z' then
    decays into the dark sector. decayAbundance counts both decay products, so Y(A + Abar) = Y BR(Z'->A Abar), and the same for B and nu_D.
    output: MAd MBd gX MZp epsX TR GammaSM wZp BR_A BR_B BR_nX YZp OmegaA OmegaB */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

static char *SM[]={"e,E","m,M","l,L","u,U","d,D","s,S","c,C","b,B","t,T","ne,Ne","nm,Nm","nl,Nl",
                   "W+,W-","Z,h",NULL};

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MA,MB,gX,MZp,eps,TR;
  ForceUG=1; VZdecay=0; VWdecay=0;
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf %lf %lf %lf %lf",&MA,&MB,&gX,&MZp,&eps,&TR)==6)
  { double w,bsm=0,bA,bB,bN,Y; txtList L;
    assignValW("MAd",MA); assignValW("MBd",MB); assignValW("gX",gX);
    assignValW("MZp",MZp); assignValW("epsX",eps);
    cleanDecayTable();
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g %g %g %g %g nan\n",MA,MB,gX,MZp,eps,TR); continue; }
    w=pWidth("Zp",&L);
    for(int i=0;SM[i];i++) bsm+=findBr(L,SM[i]);
    bA=findBr(L,"~A,~a"); bB=findBr(L,"~~B,~~b"); bN=findBr(L,"nX,NX");
    Y=decayAbundance(TR,MZp,w*bsm,3,1,0);
    printf("%g %g %g %g %g %g %.5E %.5E %.4f %.4f %.4f %.5E %.5E %.5E\n",MA,MB,gX,MZp,eps,TR,
           w*bsm,w,bA,bB,bN,Y,2.744E8*MA*Y*bA,2.744E8*MB*Y*bB);
    fflush(stdout);
  }
  return 0;
}
