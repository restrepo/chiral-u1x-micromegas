/* Isospin check of the LZ comparison: proton-only vs isospin-symmetric couplings.
   Usage: ./test_iso base.par MA MB gX MZp eps */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{ int err; char cdmName[10],*ex; double pA0[2],pA5[2],nA0[2],nA5[2];
  ForceUG=1; VZdecay=0; VWdecay=0;
  if(argc<7 || readVar(argv[1])) return 1;
  assignValW("MAd",atof(argv[2])); assignValW("MBd",atof(argv[3])); assignValW("gX",atof(argv[4]));
  assignValW("MZp",atof(argv[5])); assignValW("epsX",atof(argv[6])); assignValW("sa",0);
  err=sortOddParticles(cdmName);
  double Om=darkOmega2(1,1.E-5,&err);
  printf("Omega=%.4g fA=%.3f fB=%.3f\n",Om,fracCDM[1],fracCDM[2]);
  double MA=atof(argv[2]), mp=0.9383, mu=MA*mp/(MA+mp), c=4/M_PI*3.8937966e8*mu*mu;
  nucleonAmplitudes("~A",pA0,pA5,nA0,nA5);
  double sp=c*(pA0[0]*pA0[0]+pA0[1]*pA0[1])/2, sn=c*(nA0[0]*nA0[0]+nA0[1]*nA0[1])/2;
  printf("Psi_A: f_p=%.4e f_pbar=%.4e f_n=%.4e f_nbar=%.4e  sigma_p=%.4e sigma_n=%.4e pb\n",pA0[0],pA0[1],nA0[0],nA0[1],sp,sn);
  /* single component Psi_A with all the DM density */
  Mcdm=MA;
  double fa=DD_factorCS(LZ5T_2024,0.1,Maxwell,sp,sn,0,0,&ex);
  double fs=DD_factorCS(LZ5T_2024,0.1,Maxwell,sp,sp,0,0,&ex);
  double f0=DD_factorCS(LZ5T_2024,0.1,Maxwell,sp,0,0,0,&ex);
  printf("DD_factorCS (90%%CL): (sp,sn)=%.4g  (sp,sp)=%.4g  (sp,0)=%.4g  ratio=%.4g  sqrt=%.4g  [%s]\n",fa,fs,f0,f0/fs,sqrt(f0/fs),ex);
  printf("DD_factor full model (both components, fractions): %.4g\n",DD_factor(LZ5T_2024,0.1,Maxwell,&ex));
  return 0;
}
