/*  Indirect detection along a relic line of the vector-like model.
    Usage: ./idvl base.par < line.txt     line.txt: "MDm gX"
    Output: MDm gX Omega sigmav[cm^3/s] Planck_ratio Dwarf_ratio BR(ZZ) BR(nn)
    Ratios > 1 mean excluded (micrOMEGAs PlanckCMB, DwarfSignal), rescaled by (Omega/0.12)^2.
*/
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MD,gX;
  ForceUG=1; VZdecay=0; VWdecay=0; cleanDecayTable();
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf",&MD,&gX)==2)
  { double Om,Xf,Sg[NZ],Se[NZ],Sp[NZ],Sne[NZ],Snm[NZ],Snl[NZ],sv,pl,dw,r,bzz=0,bnn=0;
    assignValW("MDm",MD); assignValW("gX",gX);
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g nan\n",MD,gX); continue; }
    Om=darkOmega(&Xf,1,1.E-5,&err);
    sv=calcSpectrum(1+2,Sg,Se,Sp,Sne,Snm,Snl,&err);
    for(int i=0;vSigmaCh[i].weight>0;i++)
    { if(strcmp(vSigmaCh[i].prtcl[2],"Zp")==0 || strcmp(vSigmaCh[i].prtcl[3],"Zp")==0) bzz+=vSigmaCh[i].weight;
      if(strcmp(vSigmaCh[i].prtcl[2],"nX")==0 || strcmp(vSigmaCh[i].prtcl[2],"NX")==0) bnn+=vSigmaCh[i].weight; }
    r=(Om/0.12)*(Om/0.12);
    pl=PlanckCMB(sv,Sg,Se)*r;
    dw=DwarfSignal(sv,Sg)*r;
    printf("%g %g %.4E %.4E %.4E %.4E %.3f %.3f\n",MD,gX,Om,sv,pl,dw,bzz,bnn);
    fflush(stdout);
  }
  return 0;
}
