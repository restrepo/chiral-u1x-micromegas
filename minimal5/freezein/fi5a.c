/*  Freeze-in of the minimal chiral U(1)_X model (charges 2, 4, -7, -9, 10).
    Usage: ./fi5 base.par < grid.txt > out.txt
    grid.txt lines: "MAd MBd gX MZp epsX TR"
    The whole dark sector (Zp, hX, ~A, ~~B, nX) is feeble; the SM is the bath.
    output: MAd MBd gX MZp epsX TR OmegaA OmegaB wZp BR(Zp->~A) BR(Zp->~~B) BR(Zp->nX),
    then the freeze-in channels with weight > 1% for each component. */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MA,MB,gX,MZp,eps,TR;
  ForceUG=1; VZdecay=0; VWdecay=0;
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  toFeebleList("Zp"); toFeebleList("hX"); toFeebleList("nX");
  toFeebleList("~A"); toFeebleList("~~B");
  while(scanf("%lf %lf %lf %lf %lf %lf",&MA,&MB,&gX,&MZp,&eps,&TR)==6)
  { double OA,OB,w; txtList L;
    assignValW("MAd",MA); assignValW("MBd",MB); assignValW("gX",gX);
    assignValW("MZp",MZp); assignValW("epsX",eps);
    cleanDecayTable();
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g %g %g %g %g nan\n",MA,MB,gX,MZp,eps,TR); continue; }
    w=pWidth("Zp",&L); double bA=findBr(L,"~A,~a"),bB=findBr(L,"~~B,~~b"),bN=findBr(L,"nX,NX");
    printf("%g %g %g %g %g %g ",MA,MB,gX,MZp,eps,TR);
    OA=darkOmegaFi(TR,"~A",&err);
    printf("%.5E ",OA); fflush(stdout);
    OB=argc>2? darkOmegaFi(TR,"~~B",&err):0;
    printf("%.5E %.5E %.4f %.4f %.4f\n",OB,w,bA,bB,bN); fflush(stdout);
    printChannelsFi(0.01,1,stdout);
    fflush(stdout);
  }
  return 0;
}
