/*  Scan driver for the minimal chiral U(1)_X model (charges 2, 4, -7, -9, 10).
    Usage: ./scan5 base.par < grid.txt > out.txt
    grid.txt lines: "MAd MBd gX MZp epsX"
    output: MAd MBd gX MZp epsX Omega OmegaA OmegaB sigSI_A sigSI_B[pb] wZp BRinv
    sigSI is the proton cross section averaged over particle and antiparticle. */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

static double sigp(char *name)
{ double pA0[2],pA5[2],nA0[2],nA5[2],mN=0.939,M,mu;
  nucleonAmplitudes(name,pA0,pA5,nA0,nA5);
  M=pMass(name); mu=mN*M/(mN+M);
  return 4/M_PI*3.8937966E8*mu*mu*(pA0[0]*pA0[0]+pA0[1]*pA0[1])/2;
}

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MA,MB,gX,MZp,eps;
  ForceUG=1; VZdecay=0; VWdecay=0;
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf %lf %lf %lf",&MA,&MB,&gX,&MZp,&eps)==5)
  { double Om=NAN,OA=NAN,OB=NAN,w,br=NAN; txtList L;
    assignValW("MAd",MA); assignValW("MBd",MB); assignValW("gX",gX);
    assignValW("MZp",MZp); assignValW("epsX",eps);
    cleanDecayTable();
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g %g %g %g nan nan nan nan nan nan nan\n",MA,MB,gX,MZp,eps); continue; }
    w=pWidth("Zp",&L); br=findBr(L,"nX,NX");
    Tend=1E-3;
    Om=darkOmega2(1,1.E-5,&err);
    if(err>=16) Om=NAN;
    /* CDM[1] is the lightest of the ~ sector (~A), CDM[2] of the ~~ sector (~~B) */
    OA=Om*fracCDM[1]; OB=Om*fracCDM[2];
    printf("%g %g %g %g %g %.5E %.5E %.5E %.5E %.5E %.5E %.6f\n",MA,MB,gX,MZp,eps,
           Om,OA,OB,sigp("~A"),sigp("~~B"),w,br);
    fflush(stdout);
  }
  return 0;
}
