/*  Grid scan for Fig. 2 of arXiv:2506.04718 (Dirac dark matter).
    Works for one (darkOmega) or two (darkOmega2) dark matter components.
    Usage: ./scan base.par < grid.txt > out.txt
    grid.txt: lines "MDm gX"; output: MDm gX Omega OmegaDirac OmegaMajorana sigmaSI_p[pb]
*/
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MD,gX;
  ForceUG=1; VZdecay=0; VWdecay=0; cleanDecayTable();
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf",&MD,&gX)==2)
  { double pA0[2],pA5[2],nA0[2],nA5[2],Om,si,mN=0.939,mu;
    assignValW("MDm",MD); assignValW("gX",gX);
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g nan nan nan nan\n",MD,gX); continue; }
    Tend=1E-3;
    double fr[3]={0,1,0};
    if(Ncdm==1) { double Xf; Om=darkOmega(&Xf,1,1.E-5,&err); if(err) Om=NAN; }
    else { Om=darkOmega2(1,1.E-5,&err); if(err>=16) Om=NAN; fr[1]=fracCDM[1]; fr[2]=fracCDM[2]; }
    /* CDM[1] is the lighter odd particle of the Z2 sector: the Dirac ~X */
    int k = strcmp(CDM[1],"~X")==0 || strcmp(CDM[1],"~x")==0 ? 1 : 2;
    nucleonAmplitudes(CDM[k],pA0,pA5,nA0,nA5);
    mu=mN*McdmN[k]/(mN+McdmN[k]);
    si=4/M_PI*3.8937966E8*mu*mu*(pA0[0]*pA0[0]+pA0[1]*pA0[1])/2;
    printf("%g %g %.5E %.5E %.5E %.5E\n",MD,gX,Om,Om*fr[k],Om*fr[3-k],si);
    fflush(stdout);
  }
  return 0;
}
