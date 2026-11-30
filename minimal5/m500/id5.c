/*  Indirect detection along a relic line of the chiral model.
    Usage: ./id5 base.par < line.txt     line.txt: "MAd MBd gX"
    Output: MAd MBd gX Omega sigmav[cm^3/s] Planck_ratio Dwarf_ratio, then the channels
    with weight > 1%. Ratios > 1 mean excluded, rescaled by (Omega/0.12)^2.
*/
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MA,MB,gX;
  ForceUG=1; VZdecay=0; VWdecay=0; cleanDecayTable();
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf %lf",&MA,&MB,&gX)==3)
  { double Om,Xf,Sg[NZ],Se[NZ],Sp[NZ],Sne[NZ],Snm[NZ],Snl[NZ],sv,pl,dw,r;
    assignValW("MAd",MA); assignValW("MBd",MB); assignValW("gX",gX);
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g %g nan\n",MA,MB,gX); continue; }
    Om=darkOmega2(1,1.E-5,&err);
    sv=calcSpectrum(1+2,Sg,Se,Sp,Sne,Snm,Snl,&err);
    r=(Om/0.12)*(Om/0.12);
    pl=PlanckCMB(sv,Sg,Se)*r;
    dw=DwarfSignal(sv,Sg)*r;
    printf("%g %g %g %.4E %.4E %.4E %.4E\n",MA,MB,gX,Om,sv,pl,dw);
    for(int i=0;vSigmaCh[i].weight>0;i++) if(vSigmaCh[i].weight>0.01)
      printf("   %.3f %s %s -> %s %s\n",vSigmaCh[i].weight,vSigmaCh[i].prtcl[0],vSigmaCh[i].prtcl[1],vSigmaCh[i].prtcl[2],vSigmaCh[i].prtcl[3]);
    fflush(stdout);
  }
  return 0;
}
