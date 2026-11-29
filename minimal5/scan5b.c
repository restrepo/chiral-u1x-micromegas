/*  Scan driver for the minimal chiral U(1)_X model with free dark-scalar parameters.
    Usage: ./scan5b base.par < grid.txt > out.txt
    grid.txt lines: "MAd MBd gX MZp epsX MhX sa"
    output: MAd MBd gX MZp epsX MhX sa Omega OmegaA OmegaB wZp BRinv
            fA fAbar fB fBbar (proton SI amplitudes at epsX)
            hA hAbar hB hBbar (the same at epsX = 1e-12, the Higgs-portal part)
    The SI amplitude is linear in eps, f(eps) = h + (eps/epsX)(f - h), and
    sigma_p = 4/pi * 3.8937966e8 * mu^2 * (f^2 + fbar^2)/2 pb. */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

static void amp(char *name, double *a, double *abar)
{ double pA0[2],pA5[2],nA0[2],nA5[2];
  nucleonAmplitudes(name,pA0,pA5,nA0,nA5);
  *a=pA0[0]; *abar=pA0[1];
}

int main(int argc,char** argv)
{ int err; char cdmName[10]; double MA,MB,gX,MZp,eps,ms,sa;
  ForceUG=1; VZdecay=0; VWdecay=0;
  if(argc<2 || readVar(argv[1])) { fprintf(stderr,"bad parameter file\n"); return 1; }
  while(scanf("%lf %lf %lf %lf %lf %lf %lf",&MA,&MB,&gX,&MZp,&eps,&ms,&sa)==7)
  { double Om,OA,OB,w,br,f[4],h[4]; txtList L;
    assignValW("MAd",MA); assignValW("MBd",MB); assignValW("gX",gX);
    assignValW("MZp",MZp); assignValW("epsX",eps);
    assignValW("MhX",ms); assignValW("sa",sa);
    cleanDecayTable();
    err=sortOddParticles(cdmName);
    if(err) { printf("%g %g %g %g %g %g %g nan\n",MA,MB,gX,MZp,eps,ms,sa); fflush(stdout); continue; }
    w=pWidth("Zp",&L); br=findBr(L,"nX,NX");
    Tend=1E-3;
    Om=darkOmega2(1,1.E-5,&err);
    if(err>=16) Om=NAN;
    OA=Om*fracCDM[1]; OB=Om*fracCDM[2];
    amp("~A",f,f+1); amp("~~B",f+2,f+3);
    assignValW("epsX",1E-12); sortOddParticles(cdmName);
    amp("~A",h,h+1); amp("~~B",h+2,h+3);
    printf("%g %g %g %g %g %g %g %.5E %.5E %.5E %.5E %.6f %.5E %.5E %.5E %.5E %.5E %.5E %.5E %.5E\n",
           MA,MB,gX,MZp,eps,ms,sa,Om,OA,OB,w,br,f[0],f[1],f[2],f[3],h[0],h[1],h[2],h[3]);
    fflush(stdout);
  }
  return 0;
}
