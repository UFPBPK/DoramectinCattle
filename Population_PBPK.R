## Load libraries
library(mrgsolve)    # Needed for Loading mrgsolve code into r via mcode from the 'mrgsolve' pckage
library(magrittr)    # The pipe, %>% , comes from the magrittr package by Stefan Milton Bache
library(dplyr)       # The pipe, %>% , comes from the magrittr package by Stefan Milton Bache
library(ggplot2)     # Needed for plot
library(FME)         # Package for MCMC simulation and model fitting
library(minpack.lm)  # Package for model fitting
library(reshape)     # Package for melt function to reshape the table
library(truncnorm)   # Package for the truncated normal distribution function   
library(EnvStats)    # Package for Environmental Statistics, Including US EPA Guidance
library(invgamma)    # Package for inverse gamma distribution function
library(foreach)     # Package for parallel computing
library(doParallel)  # Package for parallel computing
library(bayesplot)   # Package for MCMC traceplot
library(tidyr)       # R-package for tidy messy data
library(tidyverse)   # R-package for tidy messy data
library(truncnorm)   # R package for Truncated normal distribution
library(EnvStats)    # Package for Environmental Statistics, Including US EPA Guidance
library(ggpubr)      # R package for plotting the data
library(patchwork)   # combining multiple ggplot2 plots

## # This mrgsolve PBPK model code is developed for doramectin for cattle
Cattle_DOR_TD_PBPK.code <- '
$PROB @annotated
# PBPK model for DOR
- Author    : Kun Mi
- Advisor   : Zhoumeng Lin
- Date      : June, 2026
- Structure : Muscle, rest of body, kidneys, liver, fat, venous and arterial plasma
- Administration route: IV,IM,SC,TD

$PARAM @annotated
// Molecular properties
MW                  : 889.128  : g/mol, Molecular mass
Free                : 0.06     :Unitless, Free fraction of drug in plasma, PB of 0.94（https://comptox.epa.gov/dashboard/chemical/adme-ivive-subtab/DTXSID9048982）

// Cardiac output and blood flow
BW                  : 300       : kg,                  Body weight
Htc                 : 0.378     : Unitless             Hematocrit for cattle (Lin et al., 2020, Table 34)
QCC                 : 5.45      : L/h/kg,              Cardiac output (L/h/kg) (Lin et al., 2020, Table 13)
QLCa                : 0.44      : Unitless,            Fraction of blood flow to the liver (Lin et al., 2020, Table 21), hepatic artery + portal vein
QKCa                : 0.11      : Unitless,            Fraction of blood flow to the kidneys (Lin et al., 2020., Table 21)
QMCa                : 0.28      : Unitless,            Fraction of blood flow to the muscle (Lin et al., 2020, Table 21)
QFCa                : 0.08      : Unitless,            Fraction of blood flow to the fat (Li et al., 2017, Table 2)
QRestCa             : 0.173     : Unitless,            Fraction of blood flow to the rest of body, Value from (1-QLC-QKC-QFC-QMC)
//Tissue volume
VLCa                : 0.0122    : L/kg BW,             Fractional liver tissue (Lin et al., 2020, Table 2)
VKCa                : 0.0021    : L/kg BW,             Fractional kidney tissue (Lin et al., 2020, Table 2)
VMCa                : 0.361     : L/kg BW,             Fractional muscle tissue (Lin et al., 2020, Table 2)
VFCa                : 0.1218    : L/kg BW,             Fractional fat  (Lin et al., 2020, Table 2)
VartCa              : 0.01      : L/kg BW,             Fractional arterial blood  (Li et al., 2017, Table 2)
VvenCa              : 0.03      : L/kg BW,             Fractional venous blood  (Li et al., 2017, Table 2)
VRestCa             : 0.4629    : L/kg BW,             Fractional rest of body, Value calculated from 1-VLC-VKC-VFC-VMC-VartC-VvenC

// IM injection rate
Kim                 : 0.0295     : 1/h, Absorption rate constant of IM administration, (Nowakowski et al., 1995, Table 6 ) 
Kdissim             : 5e-3     : 1/h, Dissolution rate constant into DOR moieties IM,  (Chou et al., 2022, Table 3)

// SC injection rate
Ksc                 : 0.0225     : 1/h, Absorption rate constant of SC administration, (Nowakowski et al., 1995, Table 6 ) 
Kdisssc             : 5e-3     : 1/h, Dissolution rate constant into DOR moieties SC, (Chou et al., 2022, Table 3)

// Partition coefficient
PL                  : 15.69    : Unitless, Liver plasma partition coefficient, (Choi et al., 2026)
PK                  : 1        : Unitless, Kidney plasma partition coefficient, (Choi et al., 2026)
PM                  : 0.65     : Unitless, Muscle plasma partition coefficient, (Choi et al., 2026)
PF                  : 8.75     : Unitless, Fat plasma partition coefficient, (Choi et al., 2026)
PRest               : 1        : Unitless, Rest plasma partition coefficient, (Choi et al., 2026)

// Elimination rate
KurineC             : 0.001    : L/h/kg, Urinary elimination rate constant,(Goudie et al., 1993, Table 5)
KbileC              : 0.012    : L/h/kg, Bile elimination rate constant,(Goudie et al., 1993, Table 5)

// Skin parameters based on Van der Merwe et al. 2006
doseevap            : 0.000006     : mg/h, Rate of permeant evaporation from skin surface, (Wu et al., 2025, Table 3)
solventevap         : 0.024        : L/h, Rate of solvent evaporation from skin surface, (Wu et al., 2025, Table 3)
logP                : 0.75         : Unitless, Log stratum corneum solvent partition coefficient, (Wu et al., 2025, Table 3)
D                   : 12           : mm2/h, Diffusivity in stratum corneum lipid matrix, (Wu et al., 2025, Table 3)
area                : 4800         : mm2, Skin surface area
b                   : 0.0001       : L, Minimum solvent volume on skin surface , (Wu et al., 2025, Table 3)

noimped             : 1            : Unitless, Resistance to transport through membrane with no impediments , (Wu et al., 2025, Table 3)
kt                  : 0.000303     : mm, Corneocyte thickness, (Wu et al., 2025, Table 2)
kd                  : 0.032        : mm, Corneocyte diameter, (Wu et al., 2025, Table 2)
g                   : 0.000033222922 : mm, Vertical gap between corneocytes, (Wu et al., 2025, Table 2)
s                   : 0.000033222922 : mm, Lateral gap between corneocyte, (Wu et al., 2025, Table 2)s
N                   : 20           : Unitless, Number of stratum corneum layers, (Wu et al., 2025, Table 2)
d1                  : 0.0276       : mm, Long leg of corneocyte overlap, (Wu et al., 2025, Table 2)
d2                  : 0.0044       : mm, Short leg of corneocyte overlap, (Wu et al., 2025, Table 2)
logPsw              : 2.952        : Unitless, Log stratum corneum water partition coefficient, (Wu et al., 2025, Table 3)
MTf                 : 6            : Unitless, Mass transfer factor, (Wu et al., 2025, Table 3)
dermisdepth         : 0.5          : mm, Dermatome depth setting(Wu et al., 2025, Table 2)
Rdepth              : 4.8          : mm, Receptor chamber depth(Wu et al., 2025, Table 2)
tinterval           : 24           : h, Time interval

$MAIN
double sumQ        = QLCa + QKCa + QMCa + QFCa + QRestCa;
double sumV        = VLCa + VKCa + VMCa + VvenCa + VartCa + VFCa + VRestCa;

double QLC         = QLCa / sumQ;
double QKC         = QKCa / sumQ;
double QMC         = QMCa / sumQ;
double QFC         = QFCa / sumQ;
double QRestC      = 1 - QLC - QKC - QMC - QFC;

double VLC         = VLCa / sumV;
double VKC         = VKCa / sumV;
double VMC         = VMCa / sumV;
double VFC         = VFCa / sumV;
double VvenC       = VvenCa / sumV;
double VartC       = VartCa / sumV;
double VRestC      = 1 - VLC - VvenC - VartC - VKC - VMC - VFC;

double QC          = QCC * BW * (1 - Htc);
double QL          = QLC * QC;
double QK          = QKC * QC;
double QM          = QMC * QC;
double QF          = QFC * QC;
double QRest       = QRestC * QC;

double VL          = VLC * BW;
double VK          = VKC * BW;
double VM          = VMC * BW;
double VF          = VFC * BW;
double VRest       = VRestC * BW;
double Vven        = VvenC * BW;
double Vart        = VartC * BW;

double Vven_Plas   = Vven * (1 - Htc);
double Vart_Plas   = Vart * (1 - Htc);

double Kurine      = KurineC * BW;
double Kbile       = KbileC * BW;


$INIT @annotated
ADOSE           : 0   : mg, Amount of input dose virtual compartment
ADOSEtd         : 0   : mg, Amount of input dose of transdermal administration
ADOSEim         : 0   : mg, Amount of input dose of intramuscular injection
ADOSEsc         : 0   : mg, Amount of input dose of subcutaneous injection
Absorbim        : 0   : mg, Amount of drug absorbed by intramuscular injection
Amtsiteim       : 0   : mg, Amount of drug at intramuscular injection site
Absorbsc        : 0   : mg, Amount of drug absorbed by subcutaneous injection
Amtsitesc       : 0   : mg, Amount of drug at subcutaneous injection site
AA              : 0   : mg, Total amount of drug in arterial plasma
Abile           : 0   : mg, Amount of drug through biliary secretion
AL              : 0   : mg, Amount of drug in liver
AM              : 0   : mg, Amount of drug in muscle
AK              : 0   : mg, Amount of drug in kidney
Aurine          : 0   : mg, Amount of drug excreted by urine
AF              : 0   : mg, Amount of drug in fat
ARest           : 0   : mg, Amount of drug in rest of body
AUCCP           : 0   : mg/L*h, Area under curve of drug in plasma
AUCCL           : 0   : mg/L*h, Area under curve of drug in liver
AUCCK           : 0   : mg/L*h, Area under curve of drug in kidney
AUCCM           : 0   : mg/L*h, Area under curve of drug in muscle
AUCCF           : 0   : mg/L*h, Area under curve of drug in fat
AS              : 0   : mg, Amount of drug on skin surface
ASC             : 0   : mg, Amount of drug in stratum corneum
AVS             : 0   : mg, Amount of drug in viable skin

$ODE

//-------------------------------------------------------------------------
double insolventvol = 0.001 * ADOSEtd / 50;  // initial solvent volume
dxdt_ADOSEtd = 0;

// Use SOLVERTIME inside $ODE
double tt = solventevap * SOLVERTIME;       // Evaporated volume
double solventvol1 = insolventvol - tt;     // Unbounded remaining solvent volume
double solventvol = solventvol1 <= b ? b : solventvol1; // 


// Tortuosity calculator

double ah = ((kt + g) * (N - 1)) + kt;     // actual stratum corneum thickness (mm)
double w = d1 / d2;    //Corneocyte aspect ratio
double term = kd / (2 * s);   //Corneocyte diameter/2*junction gap
double necking = log(term) * ((2 * g) / ah);   //Resistance associated with necking down into gaps between corneocytes
double junctionresist = (N * kd * kt) / (s * ah);   //Resistance of transport through corneocyte junction gaps
double parallelresist =(kd / (1 + w)) * (kd / (1 + w)) * (w / (ah * g)) * (N - 1);   //Resistance of transport in the parallel gaps between corneocytes
double tortuosity = noimped + necking + junctionresist + parallelresist;   //Effective tortuosity 
double th = ah * tortuosity + dermisdepth - ah;   //Effective skin thickness (mm)
double minpath = ((kt + g + d2) * (N - 1)) + kt;  //Minimum pathway (mm)

//-----------------------------------------
//SC and surface concentration calculation
//-----------------------------------------

double P = pow(10, logP);  // SC/Solvent partition coefficient
double Jf1 = (P * D * area) / (th / 2) * 0.000001;   //Fractional volume of solute in the skin surface moving into the stratum corneum per hour (l/h) 
double Jf2 = (1 / P) * (D * area) / (th / 2) * 0.000001;  //Fractional volume of solute in the stratum corneum returning to the skin surface per hour(l/h)

//-----------------------------------------
//Stratum corneum block
//-----------------------------------------

double Psw = pow(10, logPsw);  // Stratum corneum/water partition coefficient
double SClipidvol = (g / kt) * area * ah * 0.000001;  //Stratum corneum lipid volume (L)
double SCepipart = 1 / Psw;  // SC/viable skin partition coefficient
double Jf3 = SCepipart * MTf * 0.000001;  //  Fractional volume of solute moving into viable skin per hour (L/h)
double Jf4 = (1 / SCepipart) * MTf * 0.000001;  //Fractional volume of solute returning to stratum corneum per hour (L/h)

//-----------------------------------------
// Viable skin block
//-----------------------------------------

double RVol = area * Rdepth * 0.000001;  //Volume of receptor fluid chamber (L)
double VSvol = area * (dermisdepth - ah) * 0.000001 + RVol;  //Volume of VS and receptor fluid chamber (L)
// Lag time 
double lagtime = pow(minpath, 2) / D;
double FVSlog = SOLVERTIME < lagtime ? 0 : 1;
// Transdermal transport switch, ON or OFF
double TD_on = AS > 0 ? 1.0 : 0.0;

//-----------------------------------------
// Concentrations in skin compartments
//-----------------------------------------
double CS  = AS / solventvol; // Drug concentration in skin surface, mg/L
double Csc = ASC / SClipidvol; // Drug concentration in stratum corneum, mg/L
double Cvs = AVS / VSvol;  // Drug concentration in viable skin/receptor fluid, mg/L

// Transdermal fluxes
//The rate of change of permeant on the skin surface (mg/h)
double RS  = (-CS * Jf1 + Csc * Jf2 - doseevap)*TD_on;

// The rate of change of permeant in the stratum corneum(mg/h)
double RSC = (CS * Jf1 - Csc * Jf2 - Csc * Jf3 + Cvs * Jf4) * FVSlog;

// The rate of change of permeant in the viable skin and receptor fluid(mg/h)
double RVS = (Csc * Jf3 - Cvs * Jf4);

dxdt_AS  = RS;
dxdt_ASC = RSC;
dxdt_AVS = RVS;

// -----------------------------------------------------------------------------
// IM absorption
// -----------------------------------------------------------------------------

double Rim          = Kim * Amtsiteim;
double Rsiteim      = -Rim + Kdissim * ADOSEim;

dxdt_Absorbim       = Rim;
dxdt_Amtsiteim      = Rsiteim;
dxdt_ADOSEim        = -Kdissim * ADOSEim;

// -----------------------------------------------------------------------------
// SC absorption
// -----------------------------------------------------------------------------

double Rsc          = Ksc * Amtsitesc;
double Rsitesc      = -Rsc + Kdisssc * ADOSEsc;

dxdt_Absorbsc       = Rsc;
dxdt_Amtsitesc      = Rsitesc;
dxdt_ADOSEsc        = -Kdisssc * ADOSEsc;

// -----------------------------------------------------------------------------
// Tissue and plasma concentrations
// -----------------------------------------------------------------------------

double CL           = AL / VL;
double CVL          = CL / PL;

double CF           = AF / VF;
double CVF          = CF / PF;

double CK           = AK / VK;
double CVK          = CK / PK;

double CM           = AM / VM;
double CVM          = CM / PM;

double CRest        = ARest / VRest;
double CVRest       = CRest / PRest;

double CVfree       = ((QRest * CVRest + QK * CVK+ QL * CVL + QF * CVF + QM * CVM)*Free + Rim + Rsc + RVS) /QC;
double CV           = CVfree/Free;
double CA           = AA / Vart_Plas;

// -----------------------------------------------------------------------------
// PBPK equations
// -----------------------------------------------------------------------------

double RA           = QC * (CV- CA)*Free;
dxdt_AA             = RA;

// Muscle
double RM           = QM * (CA - CVM)*Free;
dxdt_AM             = RM;

// Liver
double Rbile        = Kbile * CVL;
dxdt_Abile          = Rbile;

double RL           = QL * (CA - CVL)*Free - Rbile;
dxdt_AL             = RL;

// Kidney
double Rurine       = Kurine * CVK;
dxdt_Aurine         = Rurine;

double RK           = QK * (CA - CVK)*Free - Rurine;
dxdt_AK             = RK;

// Fat
double RF           = QF * (CA - CVF)*Free;
dxdt_AF             = RF;

// Rest of body
double Rrest        = QRest * (CA - CVRest)*Free;
dxdt_ARest          = Rrest;

// AUC equations
dxdt_AUCCP          = CV;
dxdt_AUCCL          = CL;
dxdt_AUCCK          = CK;
dxdt_AUCCM          = CM;
dxdt_AUCCF          = CF;

// Virtual compartment
dxdt_ADOSE          = 0;

// -----------------------------------------------------------------------------
// Mass balance
// -----------------------------------------------------------------------------

double Input        = Absorbim + Absorbsc + AVS;
double Tmass        = AF + AL + AM + ARest + AK + AA;
double Loss         = Aurine + Abile;
double ATotal       = Tmass + Loss;
double Bal          = Input - ATotal;

$TABLE
capture Plasma        = CV;
capture Liver         = CL;
capture Kidney        = CK;
capture Muscle        = CM;
capture Fat           = CF;

capture AUC_CP        = AUCCP;
capture AUC_CL        = AUCCL;
capture AUC_CK        = AUCCK;
capture AUC_CM        = AUCCM;
capture AUC_CF        = AUCCF;

capture Bal_plot      = Bal;
'

# Load Model
mod <- mcode_cache("Cattle_DOR_TD_PBPK.code", Cattle_DOR_TD_PBPK.code) #refer to mcode function in mrgsolve user guide 3.1.2 Inline

##########----Typical value for parameters-----######
Pars_DOR_MC <- c(
  BW           = 300,
  Htc          = 0.378,
  QCC          = 5.45,
  QLCa         = 0.44,
  QKCa         = 0.11,
  QMCa         = 0.28,
  QFCa         = 0.08,
  VLCa         = 0.0122,
  VKCa         = 0.0021,
  VMCa         = 0.361,
  VFCa         = 0.1218,
  VartCa       = 0.01,
  VvenCa       = 0.03,
  Free         = 0.06,
  Fracim       = 0.05, 
  Kim          = 0.0295,
  Kdissim      = 0.006,
  Fracsc       = 0.05, 
  Ksc          = 0.0225,
  Kdisssc      = 0.007,
  KurineC      = 0.0005,
  KbileC       = 0.015,
  PL           = 10.2,
  PK           = 1.54,
  PM           = 0.82,
  PF           = 8.79,
  PRest        = 0.5,
  logP         = 0.70,
  logPsw       = 2.05,
  MTf          = 0.62,
  D            = 12.97
)

# logP         = 0.59,
# logPsw       = 2.02,
# MTf          = 0.48,
# D            = 11.97

###---Parameter setting for Population model---####### 
#Mean value for each parameter
#Physiologcial parameter
#Bodyweight
BW.mean        = Pars_DOR_MC['BW']

#Hematocrit
Htc.mean       = Pars_DOR_MC['Htc']

#Cardiac output (L/h/kg)
QCC.mean       = Pars_DOR_MC['QCC']

#Blood Flow (fraction of Cardiac output)
QLCa.mean      = Pars_DOR_MC['QLCa']                        
QKCa.mean      = Pars_DOR_MC['QKCa']	                    
QMCa.mean      = Pars_DOR_MC['QMCa']                       
QFCa.mean      = Pars_DOR_MC['QFCa']

#Volume of tissues (fraction of Bodyweight)
VLCa.mean      = Pars_DOR_MC['VLCa']                                    
VKCa.mean      = Pars_DOR_MC['VKCa']                                  
VMCa.mean      = Pars_DOR_MC['VMCa'] 
VFCa.mean      = Pars_DOR_MC['VFCa'] 
VartCa.mean    = Pars_DOR_MC['VartCa'] 
VvenCa.mean    = Pars_DOR_MC['VvenCa'] 

#Chemical-specific parameters(mean)
#Fraction of protein binding drug in plasma
Free.mean      = Pars_DOR_MC['Free']

#Intramusclar administration parameters
Kim.mean       = Pars_DOR_MC['Kim']
Kdissim.mean   = Pars_DOR_MC['Kdissim']
Fracim.mean    = Pars_DOR_MC['Fracim']

#SC administration parameters
Ksc.mean       = Pars_DOR_MC['Ksc']
Kdisssc.mean   = Pars_DOR_MC['Kdisssc']
Fracsc.mean    = Pars_DOR_MC['Fracsc']

#Urinary elimination rate constant [L/(h*kg)]
KurineC.mean   = Pars_DOR_MC['KurineC'] 

#Bile elimination rate constant [L/(h*kg)]
KbileC.mean    = Pars_DOR_MC['KbileC'] 

#Partition coefficient
PL.mean        = Pars_DOR_MC['PL'] 
PK.mean        = Pars_DOR_MC['PK'] 
PM.mean        = Pars_DOR_MC['PM'] 
PF.mean        = Pars_DOR_MC['PF'] 
PRest.mean     = Pars_DOR_MC['PRest'] 

#Trasdermal parameters
logP.mean      = Pars_DOR_MC['logP']
logPsw.mean    = Pars_DOR_MC['logPsw']

MTf.mean       = Pars_DOR_MC['MTf']
D.mean         = Pars_DOR_MC['D']

#######-CV value for each parameter-############
## Coefficient of variation for partition coefficients sd/mean 
PC.CV          = 0.2   
## Coefficient of variation for kinetic parameters sd/mean 
K.CV           = 0.3  
## Coefficient of variation for physiological parameters sd/mean 
P.CV           = 0.3     
## Coefficient of variation for skin parameters and Free fraction 
P_S.CV         = 0.2  

## Coefficient of variation for BW
BW.CV          = 0.154
########-SD values-###################
BW.sd = BW.CV*BW.mean

#Cardiac output (L/h/kg)
QCC.sd  = 1.47

#Free fraction
Free.sd =Free.mean*0.1

##Hematocrit
Htc.sd  = 0.046  

## Standard deviation for blood flow fraction
QLCa.sd = 0.25                     ## Standard deviation for fractions of blood flow to liver 
QKCa.sd = 0.08                     ## Standard deviation for fractions of blood flow to Kidney 
QMCa.sd = 0.09                     ## Standard deviation for fractions of blood flow to Muscle 
QFCa.sd = P.CV*QFCa.mean           ## Standard deviation for fractions of blood flow to fat

## Standard deviation for bodyweight 
VLCa.sd = 0.0018                     ## Standard deviation for fractions of volume of liver
VKCa.sd = 0.0005                     ## Standard deviation for fractions of volume of kidney 
VMCa.sd = 0.1173                     ## Standard deviation for fractions of volume of muscle 
VFCa.sd = 0.0506                     ## Standard deviation for fractions of volume of fat 
VvenCa.sd= P.CV*VvenCa.mean          ## Standard deviation for fractions of volume of blood
VartCa.sd= P.CV*VartCa.mean

## Standard deviation for kinetic parameter

##Standard deviation for kinetic parameters about IM administration
Kim.sd = K.CV*Kim.mean               
Kdissim.sd = K.CV*Kdissim.mean  
Fracim.sd= K.CV*Fracim.mean 

##Standard deviation for kinetic parameters about SC administration
Ksc.sd = K.CV*Ksc.mean              
Kdisssc.sd = K.CV*Kdisssc.mean  
Fracsc.sd= K.CV*Fracsc.mean 

##Standard deviation for elimination rate constant
KurineC.sd = K.CV*KurineC.mean       ## Standard deviation for urinary excretion rate constant
KbileC.sd = K.CV*KbileC.mean         ## Standard deviation for bile excretion rate constant

## Standard deviation for PC
PL.sd = PC.CV*PL.mean                ## Standard deviation for liver:Plasma Partition coefficient
PK.sd = PC.CV*PK.mean                ## Standard deviation for kidney:Plasma Partition coefficient
PM.sd = PC.CV*PM.mean                ## Standard deviation for muscle:Plasma Partition coefficient
PF.sd = PC.CV*PF.mean                ## Standard deviation for fat:Plasma Partition coefficient
PRest.sd = PC.CV*PRest.mean          ## Standard deviation for rest of the body:Plasma Partition coefficient

## Standard deviation for Dermal parameters
logP.sd=P_S.CV *logP.mean
logPsw.sd=P_S.CV *logPsw.mean

MTf.sd=K.CV*MTf.mean
D.sd=K.CV*D.mean

#######Calculate log-normal mean and SD#######

# Free fraction in plasma
m.log.Free= log(Free.mean^2/(Free.sd^2+Free.mean^2)^0.5) 
sd.log.Free = (log(1+Free.sd^2/Free.mean^2))^0.5 

# blood flow fraction of liver to blood
m.log.QLCa= log(QLCa.mean^2/(QLCa.sd^2+QLCa.mean^2)^0.5) 
sd.log.QLCa = (log(1+QLCa.sd^2/QLCa.mean^2))^0.5 

#blood flow fraction of Kidney to blood
m.log.QKCa= log(QKCa.mean^2/(QKCa.sd^2+QKCa.mean^2)^0.5) 
sd.log.QKCa = (log(1+QKCa.sd^2/QKCa.mean^2))^0.5 

#blood flow fraction of Muscle to blood
m.log.QMCa= log(QMCa.mean^2/(QMCa.sd^2+QMCa.mean^2)^0.5) 
sd.log.QMCa = (log(1+QMCa.sd^2/QMCa.mean^2))^0.5 

#blood flow fraction of Fat to blood
m.log.QFCa= log(QFCa.mean^2/(QFCa.sd^2+QFCa.mean^2)^0.5) 
sd.log.QFCa = (log(1+QFCa.sd^2/QFCa.mean^2))^0.5 

#PC of liver to plasma
m.log.PL= log(PL.mean^2/(PL.sd^2+PL.mean^2)^0.5) 
sd.log.PL = (log(1+PL.sd^2/PL.mean^2))^0.5 

#PC of Kidney to plasma
m.log.PK = log(PK.mean^2/(PK.sd^2+PK.mean^2)^0.5) 
sd.log.PK = (log(1+PK.sd^2/PK.mean^2))^0.5 

#PC of Muscle to plasma
m.log.PM = log(PM.mean^2/(PM.sd^2+PM.mean^2)^0.5)
sd.log.PM = (log(1+PM.sd^2/PM.mean^2))^0.5

#PC of fat to plasma
m.log.PF= log(PF.mean^2/(PF.sd^2+PF.mean^2)^0.5)
sd.log.PF = (log(1+PF.sd^2/PF.mean^2))^0.5

#PC of rest to plasma
m.log.PRest= log(PRest.mean^2/(PRest.sd^2+PRest.mean^2)^0.5)
sd.log.PRest = (log(1+PRest.sd^2/PRest.mean^2))^0.5

#
m.log.Kim= log(Kim.mean^2/(Kim.sd^2+Kim.mean^2)^0.5)
sd.log.Kim = (log(1+Kim.sd^2/Kim.mean^2))^0.5

#
m.log.Kdissim= log(Kdissim.mean^2/(Kdissim.sd^2+Kdissim.mean^2)^0.5)
sd.log.Kdissim = (log(1+Kdissim.sd^2/Kdissim.mean^2))^0.5

#
m.log.Fracim= log(Fracim.mean^2/(Fracim.sd^2+Fracim.mean^2)^0.5)
sd.log.Fracim = (log(1+Fracim.sd^2/Fracim.mean^2))^0.5

#
m.log.Ksc= log(Ksc.mean^2/(Ksc.sd^2+Ksc.mean^2)^0.5)
sd.log.Ksc = (log(1+Ksc.sd^2/Ksc.mean^2))^0.5

#
m.log.Kdisssc= log(Kdisssc.mean^2/(Kdisssc.sd^2+Kdisssc.mean^2)^0.5)
sd.log.Kdisssc = (log(1+Kdisssc.sd^2/Kdisssc.mean^2))^0.5

#
m.log.Fracsc= log(Fracsc.mean^2/(Fracsc.sd^2+Fracsc.mean^2)^0.5)
sd.log.Fracsc = (log(1+Fracsc.sd^2/Fracsc.mean^2))^0.5

#Urinary elimination rate constant [L/(h*kg)]
m.log.KurineC= log(KurineC.mean^2/(KurineC.sd^2+KurineC.mean^2)^0.5) 
sd.log.KurineC = (log(1+KurineC.sd^2/KurineC.mean^2))^0.5

#Bile elimination rate constant [L/(h*kg)]
m.log.KbileC= log(KbileC.mean^2/(KbileC.sd^2+KbileC.mean^2)^0.5)
sd.log.KbileC = (log(1+KbileC.sd^2/KbileC.mean^2))^0.5

#Log [stratum corneum]/[solvent]  
m.log.logP= log(logP.mean^2/(logP.sd^2+logP.mean^2)^0.5)
sd.log.logP = (log(1+logP.sd^2/logP.mean^2))^0.5

#LogP [stratum corneum]/[water]  
m.log.logPsw= log(logPsw.mean^2/(logPsw.sd^2+logPsw.mean^2)^0.5)
sd.log.logPsw = (log(1+logPsw.sd^2/logPsw.mean^2))^0.5
#
m.log.MTf= log(MTf.mean^2/(MTf.sd^2+MTf.mean^2)^0.5)
sd.log.MTf = (log(1+MTf.sd^2/MTf.mean^2))^0.5
#
m.log.D= log(D.mean^2/(D.sd^2+D.mean^2)^0.5)
sd.log.D = (log(1+D.sd^2/D.mean^2))^0.5

##############-Set the distribution-###############
N         <- 1000                 ## Number of iteration
set.seed(42) 

idata_DOR<- data_frame(ID=1:N) %>% 
  mutate(
    #Bodyweight  
    BW = rtruncnorm(n = N, 
                    a = qnorm(0.025, mean = BW.mean, sd = BW.sd), 
                    b = qnorm(0.975, mean = BW.mean, sd = BW.sd), 
                    mean = BW.mean, sd = BW.sd), 
    #Cardiac output
    QCC = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = QCC.mean, sd = QCC.sd),
      b = qnorm(0.975, mean = QCC.mean, sd = QCC.sd),
      mean = QCC.mean,sd = QCC.sd),  # Cardiac output index (L/h/kg)
    # Fraction of protein binding drug in plasma
    Free =rlnormTrunc(
      N,
      meanlog=m.log.Free,
      sdlog=sd.log.Free,
      min = qlnorm(0.025, meanlog=m.log.Free, sdlog=sd.log.Free),
      max = qlnorm(0.975, meanlog=m.log.Free, sdlog=sd.log.Free)),
  
    #Hematocrit
    Htc= rtruncnorm(
      n = N, 
      a = qnorm(0.025, mean = Htc.mean, sd = Htc.sd), 
      b = qnorm(0.975, mean = Htc.mean, sd = Htc.sd), 
      mean = Htc.mean, sd = Htc.sd), 
    
    # Fracion of blood flow to liver (unitless) 
    QLCa = rlnormTrunc(
      N,
      meanlog=m.log.QLCa,
      sdlog=sd.log.QLCa,
      min = qlnorm(0.025, meanlog=m.log.QLCa, sdlog=sd.log.QLCa),
      max = qlnorm(0.975, meanlog=m.log.QLCa, sdlog=sd.log.QLCa)),
    # Fraction of blood flow to the kidney
    QKCa = rlnormTrunc(
      N,
      meanlog=m.log.QKCa,
      sdlog=sd.log.QKCa,
      min = qlnorm(0.025, meanlog=m.log.QKCa, sdlog=sd.log.QKCa),
      max = qlnorm(0.975, meanlog=m.log.QKCa, sdlog=sd.log.QKCa)),
		# Fraction of blood flow to the muscle 
    QMCa = rlnormTrunc(
      N,
      meanlog=m.log.QMCa,
      sdlog=sd.log.QMCa,
      min = qlnorm(0.025, meanlog=m.log.QMCa, sdlog=sd.log.QMCa),
      max = qlnorm(0.975, meanlog=m.log.QMCa, sdlog=sd.log.QMCa)),
    # Fraction of blood flow to the fat 
    QFCa = rlnormTrunc(
      N,
      meanlog=m.log.QFCa,
      sdlog=sd.log.QFCa,
      min = qlnorm(0.025, meanlog=m.log.QFCa, sdlog=sd.log.QFCa),
      max = qlnorm(0.975, meanlog=m.log.QFCa, sdlog=sd.log.QFCa)),
    # Fractional organ tissue volumes (unitless)
    # Fractional liver tissue 
    VLCa = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = VLCa.mean, sd =  VLCa.sd),
      b = qnorm(0.975, mean = VLCa.mean, sd =  VLCa.sd) ,
      mean = VLCa.mean,sd =  VLCa.sd),
    # Fractional kidney tissue 
    VKCa = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = VKCa.mean, sd =  VKCa.sd),
      b = qnorm(0.975, mean = VKCa.mean, sd =  VKCa.sd),
      mean = VKCa.mean, sd =  VKCa.sd),
    # Fractional fat tissue 
    VFCa = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = VFCa.mean, sd =  VFCa.sd),
      b = qnorm(0.975, mean = VFCa.mean, sd =  VFCa.sd),
      mean = VFCa.mean,sd =  VFCa.sd),
    # Fractional muscle tissue 
    VMCa = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = VMCa.mean, sd =  VMCa.sd),
      b = qnorm(0.975, mean = VMCa.mean, sd =  VMCa.sd),
      mean = VMCa.mean,sd =  VMCa.sd),
    ##Fraction of blood
    VvenCa = rtruncnorm(
      n = N,
      a = qnorm(0.025, mean = VvenCa.mean, sd =  VvenCa.sd),
      b = qnorm(0.975, mean = VvenCa.mean, sd =  VvenCa.sd),
      mean = VvenCa.mean,sd =  VvenCa.sd),

		VartCa = rtruncnorm(
		  n = N,
		  a = qnorm(0.025, mean = VartCa.mean, sd =  VartCa.sd),
		  b = qnorm(0.975, mean = VartCa.mean, sd =  VartCa.sd),
		  mean = VartCa.mean,sd =  VartCa.sd),

    ###{PC values}
    #Liver: Plasma coefficient
    PL = rlnormTrunc(
      N,
      meanlog = m.log.PL,
      sdlog = sd.log.PL,
      min = qlnorm(0.025, meanlog = m.log.PL, sdlog = sd.log.PL),
      max = qlnorm(0.975, meanlog = m.log.PL, sdlog = sd.log.PL)
    ),
    #Kidney:plasma coefficient
    PK = rlnormTrunc(
      N,
      meanlog = m.log.PK,
      sdlog = sd.log.PK,
      min = qlnorm(0.025, meanlog = m.log.PK, sdlog = sd.log.PK),
      max = qlnorm(0.975, meanlog = m.log.PK, sdlog = sd.log.PK)
    ),
    #Muscle:plasma coefficient
    PM = rlnormTrunc(
      N,
      meanlog = m.log.PM,
      sdlog = sd.log.PM,
      min = qlnorm(0.025, meanlog = m.log.PM, sdlog = sd.log.PM),
      max = qlnorm(0.975, meanlog = m.log.PM, sdlog = sd.log.PM)
    ),
    #Fat:plamsa coefficient
    PF = rlnormTrunc(
      N,
      meanlog = m.log.PF,
      sdlog = sd.log.PF,
      min = qlnorm(0.025, meanlog = m.log.PF, sdlog = sd.log.PF),
      max = qlnorm(0.975, meanlog = m.log.PF, sdlog = sd.log.PF)
    ),
    #Rest:plasma coefficient
    PRest = rlnormTrunc(
      N,
      meanlog = m.log.PRest,
      sdlog = sd.log.PRest,
      min = qlnorm(0.025, meanlog = m.log.PRest, sdlog = sd.log.PRest),
      max = qlnorm(0.975, meanlog = m.log.PRest, sdlog = sd.log.PRest)
    ),
    #{Kinetic Constants}
    Kim = rlnormTrunc(
      N,
      meanlog = m.log.Kim ,
      sdlog = sd.log.Kim ,
      min = qlnorm(0.025, meanlog = m.log.Kim , sdlog = sd.log.Kim),
      max = qlnorm(0.975, meanlog = m.log.Kim , sdlog = sd.log.Kim)
    ),
    ## 
    Kdissim = rlnormTrunc(
      N,
      meanlog = m.log.Kdissim,
      sdlog = sd.log.Kdissim,
      min = qlnorm(0.025, meanlog = m.log.Kdissim, sdlog = sd.log.Kdissim),
      max = qlnorm(0.975, meanlog = m.log.Kdissim, sdlog = sd.log.Kdissim)
    ),
    ##
    Fracim = rlnormTrunc(
      N,
      meanlog = m.log.Fracim,
      sdlog = sd.log.Fracim,
      min = qlnorm(0.025, meanlog = m.log.Fracim, sdlog = sd.log.Fracim),
      max = qlnorm(0.975, meanlog = m.log.Fracim, sdlog = sd.log.Fracim)
    ),
		##
		Ksc = rlnormTrunc(
		  N,
		  meanlog = m.log.Ksc ,
		  sdlog = sd.log.Ksc ,
		  min = qlnorm(0.025, meanlog = m.log.Ksc , sdlog = sd.log.Ksc),
		  max = qlnorm(0.975, meanlog = m.log.Ksc , sdlog = sd.log.Ksc)
		),
		## 
		Kdisssc = rlnormTrunc(
		  N,
		  meanlog = m.log.Kdisssc,
		  sdlog = sd.log.Kdisssc,
		  min = qlnorm(0.025, meanlog = m.log.Kdisssc, sdlog = sd.log.Kdisssc),
		  max = qlnorm(0.975, meanlog = m.log.Kdisssc, sdlog = sd.log.Kdisssc)
		),
		##
		Fracsc = rlnormTrunc(
		  N,
		  meanlog = m.log.Fracsc,
		  sdlog = sd.log.Fracsc,
		  min = qlnorm(0.025, meanlog = m.log.Fracsc, sdlog = sd.log.Fracsc),
		  max = qlnorm(0.975, meanlog = m.log.Fracsc, sdlog = sd.log.Fracsc)
		),
    #{Metabolic Rate Constant}
		#Bile elimination rate constant
    KbileC = rlnormTrunc(
      N,
      meanlog = m.log.KbileC,
      sdlog = sd.log.KbileC,
      min = qlnorm(0.025, meanlog = m.log.KbileC, sdlog = sd.log.KbileC),
      max = qlnorm(0.975, meanlog = m.log.KbileC, sdlog = sd.log.KbileC)
    ),
    # Urinary Elimination Rate Constant
    KurineC = rlnormTrunc(
      N,
      meanlog = m.log.KurineC,
      sdlog = sd.log.KurineC,
      min = qlnorm(0.025, meanlog = m.log.KurineC, sdlog = sd.log.KurineC),
      max = qlnorm(0.975, meanlog = m.log.KurineC, sdlog = sd.log.KurineC)
    ),
		#Log [stratum corneum]/[solvent]  
		logP = rlnormTrunc(
		  N,
		  meanlog = m.log.logP,
		  sdlog = sd.log.logP,
		  min = qlnorm(0.025, meanlog = m.log.logP, sdlog = sd.log.logP),
		  max = qlnorm(0.975, meanlog = m.log.logP, sdlog = sd.log.logP)
		),
		logPsw = rlnormTrunc(
		  N,
		  meanlog = m.log.logPsw,
		  sdlog = sd.log.logPsw,
		  min = qlnorm(0.025, meanlog = m.log.logPsw, sdlog = sd.log.logPsw),
		  max = qlnorm(0.975, meanlog = m.log.logPsw, sdlog = sd.log.logPsw)
		),
		MTf = rlnormTrunc(
		  N,
		  meanlog = m.log.MTf,
		  sdlog = sd.log.MTf,
		  min = qlnorm(0.025, meanlog = m.log.MTf, sdlog = sd.log.MTf),
		  max = qlnorm(0.975, meanlog = m.log.MTf, sdlog = sd.log.MTf)
		),
		D = rlnormTrunc(
		  N,
		  meanlog = m.log.D,
		  sdlog = sd.log.D,
		  min = qlnorm(0.025, meanlog = m.log.D, sdlog = sd.log.D),
		  max = qlnorm(0.975, meanlog = m.log.D, sdlog = sd.log.D)
		)
  )

## Define the function for predicting drug concentration in tissues
pred_mc <- function (pars,idata, tinterval = 24, Dose, Dtimes, route) {
  
  ## Exposure scenarios
  if (is.null(idata$BW) == TRUE) {BW = rep(pars["BW"], N)} else {BW =idata$BW}
  
  if (route == "IM") {
    if (is.null(idata$Fracim) == TRUE) {Frac = rep(as.numeric(pars["Fracim"]), N)} 
    else {Frac =idata$Fracim}
  } else if (route == "SC") {
    if (is.null(idata$Fracsc) == TRUE) {Frac = rep(as.numeric(pars["Fracsc"]), N)} 
    else {Frac = idata$Fracsc}
  } else {Frac = 1}
  
  tinterval   = tinterval
  TDOSE       = Dtimes
  MW          = 889.128
  DOSEfast    = Dose*BW*Frac/MW              
  DOSEslow    = Dose*BW*(1-Frac)/MW  
  DOSE        = Dose*BW/MW  
  
  if (route == "IV") {
    ev_1 <- ev (ID   = 1, amt  = DOSE, ii = 24, tinf = 0.01,
                addl = TDOSE - 1, cmt  = "AA", replicate = FALSE)
    ev_2 <- ev (ID   = 1, amt  = DOSE, ii = 24, tinf = 0.01,
                addl = TDOSE - 1, cmt  = "ADOSE",  replicate = FALSE)
    ex <- ev_1+ev_2 }
  
  ## 
  if (route == "IM") {
    ev_1 <- ev (ID   = 1:N, amt  = DOSEfast, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "Amtsiteim", replicate = FALSE)
    ev_2 <- ev (ID   = 1:N, amt  = DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSEim", replicate = FALSE)
    ev_3 <- ev (ID   = 1:N, amt  = DOSEfast+DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSE", replicate = FALSE)
    ex <- ev_1 + ev_2 + ev_3
    
  }
  
  if (route == "SC") {
    ev_1 <- ev (ID   = 1:N, amt  = DOSEfast, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "Amtsitesc", replicate = FALSE)
    ev_2 <- ev (ID   = 1:N, amt  = DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSEsc", replicate = FALSE)
    ev_3 <- ev (ID   = 1:N, amt  = DOSEfast+DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSE", replicate = FALSE)
    
    ex <- ev_1 + ev_2 + ev_3
  } 
  
  if (route == "TD") {
    
    ev_1 <- ev(ID = 1:N,amt = DOSE, ii = tinterval,addl = TDOSE - 1,
               cmt = "AS",replicate = FALSE )
    
    ex <- ev_1
  }
  
  tsamp  = tgrid(0, tinterval*(TDOSE - 1) + 24*60, 0.5) 
  
  ## Simulation
  out <- mod %>% param(pars)%>%
    update(atol = 1E-10, rtol = 1E-5, maxsteps = 50000) %>%
    mrgsim (idata = idata, ev = ex, tgrid = tsamp)
  
  
  outdf = cbind.data.frame( ID    = out$ID,
                            Time  = out$time,
                            CP    = out$Plasma*MW*1000,
                            CL    = out$Liver*MW*1000,
                            CK    = out$Kidney*MW*1000,
                            CM    = out$Muscle*MW*1000,
                            CF    = out$Fat*MW*1000)
  return (outdf)
  
}

#Define the plot function
#-----Define the plot function----------------------------------------------
library(ggplot2)
library(dplyr)
library(scales)
library(grid)

##Plot Theme information    
ptheme<-theme (
  plot.background         = element_rect (fill="White"),
  text                    = element_text (family = "Times"),   # text front (Time new roman)
  panel.border = element_rect(colour = "black", fill=NA, size=1),
  axis.line.x = element_line(size = 1, linetype = "solid", colour = "black"),
  axis.line.y = element_line(size = 1, linetype = "solid", colour = "black"),
  panel.background        = element_rect (fill="White"),
  panel.grid.major        = element_blank(),
  panel.grid.minor        = element_blank(),
  ggh4x.axis.ticks.length.minor = rel(0.5),
  axis.text               = element_text (size   = 15, colour = "black", face = "bold"),    # tick labels along axes
  axis.title              = element_text (size   = 18, colour = "black", face = "bold"),
  axis.ticks.length.x = unit(.25, "cm"),
  axis.ticks = element_line(size = 1),# label of axes
  legend.position='none')

MCplot <- function(data, target, TOL, tdoses, tinterval = 12,
                   color = "#D6E6F2", Y.limit = 1e-3) {

  # Grouping and summarizing the data
  PDat <- data %>%
    group_by(Time) %>%
    reframe(
      Time = Time / 24,
      Median = switch(target,
                      "Plasma" = median(CP),
                      "Liver" = median(CL),
                      "Kidney" = median(CK),
                      "Muscle" = median(CM),
                      "Fat" = median(CF)),

      Ub = switch(target,
                  "Plasma" = quantile(CP, probs = 0.99),
                  "Liver" = quantile(CL, probs = 0.99),
                  "Kidney" = quantile(CK, probs = 0.99),
                  "Muscle" = quantile(CM, probs = 0.99),
                  "Fat" = quantile(CF, probs = 0.99)),

      Lb = switch(target,
                  "Plasma" = quantile(CP, probs = 0.01),
                  "Liver" = quantile(CL, probs = 0.01),
                  "Kidney" = quantile(CK, probs = 0.01),
                  "Muscle" = quantile(CM, probs = 0.01),
                  "Fat" = quantile(CF, probs = 0.01)),
      .groups = 'drop'
    )

  # Calculate the x-intercept based on the tolerance and dosing interval
  peak.time <- PDat %>%
    filter(Time >= ((tdoses - 1) * tinterval / 24)) %>%
    filter(Ub == max(Ub)) %>%
    slice(1) %>%
    pull(Time)
  
  x.intercept <- PDat %>%
    filter(Time >= peak.time) %>%
    filter(Ub <= TOL) %>%
    select(Time) %>%
    min()
  
  endtime <-x.intercept +(7*24/ 24 )

  # Create the plot
  p <- ggplot(PDat, aes(Time, Median)) +
    geom_ribbon(aes(ymin = Lb, ymax = Ub), fill = color) +
    geom_line(aes(x = Time, y = Ub), colour = "black", lwd = 1) +
    geom_line(aes(x = Time, y = Lb), colour = "black", lwd = 1) +
    geom_line(lwd = 1, colour = "black", linetype = 2) +
    scale_x_continuous(
      breaks = seq((tdoses - 1) * tinterval / 24, endtime, by = 7),
      labels = function(x) x - ((tdoses - 1) * tinterval / 24),
      limits = c(0, endtime)
    ) +
    scale_y_log10(
      breaks = function(x) {
        10^seq(
          floor(log10(min(x[x > 0], na.rm = TRUE))),
          ceiling(log10(max(x, na.rm = TRUE))),
          by = 1
        )
      },
      labels = trans_format("log10", math_format(10^.x))
    ) +
    annotation_logticks(short = unit(2, "mm"),
                        mid = unit(3, "mm"),
                        long = unit(3, "mm"), size = 0.6,
                        sides = "l") +


    labs(x = "Time (day)", y = "Concentration (ug/g)", face = "bold")

  # Adding the vertical line for intercept and the tolerance line
  p1 <- p+ptheme +
    geom_vline(aes(xintercept = x.intercept),
               size = 1, color = "red", linetype = 2, show.legend = FALSE) +
    geom_line(aes(y = TOL), color = 'black', size = 1, linetype = 'twodash',
              show.legend = FALSE)

  return(p1)
}

## Estimated the Withdraw intervals
# # #--------------------Scenario A : 0.2 mg/kg, SC, USA--------------------####
Sim_A_DOR <-pred_mc (pars = Pars_DOR_MC, idata = idata_DOR,
                       tinterval = 24, Dose = 0.2,
                       Dtimes = 1, route = 'SC')


# Determination of 99th percentile
DOR_pop_99_SC<-Sim_A_DOR %>% group_by (Time) %>% summarise (
  M99 = quantile(CM, probs  = 0.99),
  L99 = quantile(CL, probs  = 0.99),
  K99 = quantile(CK, probs  = 0.99),
  F99 = quantile(CF, probs  = 0.99))

## Withdrawal interval determination
#L,K,M,F,USA
TOL_USA<-c(100,0,0,0)

WDIs_DOR_L_USA_SC <- DOR_pop_99_SC %>%
  filter(round(L99,3) <= TOL_USA[1] & Time >=120)%>%
  mutate(WDIs = ((Time-1)/24))%>%select(WDIs)%>%min()

#
# ###Figure for residue depletion for US
p_DOR_L_USA_SC<- MCplot(Sim_A_DOR  , target = "Liver",
                        TOL =TOL_USA[1] ,
                        tdoses = 1, tinterval=24, Y.limit = 1e-5)
# # 
ggsave("WDT_SC.tif", p_DOR_L_USA_SC, width = 8,
       height = 6, units = "in", dpi = 300)
## Estimated the Withdraw intervals
# #--------------------Scenario B : 0.2 mg/kg, IM, USA--------------------####
Sim_B_DOR <-pred_mc (pars = Pars_DOR_MC, idata = idata_DOR,
                      tinterval = 24, Dose = 0.2,
                      Dtimes = 1, route = 'IM')


# Determination of 99th percentile
DOR_pop_99_IM<-Sim_B_DOR %>% group_by (Time) %>% summarise (
   M99 = quantile(CM, probs  = 0.99),
   L99 = quantile(CL, probs  = 0.99),
   K99 = quantile(CK, probs  = 0.99),
   F99= quantile(CF, probs   = 0.99))

## Withdrawal interval determination
#L,K,M,F,USA
TOL_USA<-c(100,0,0,0)

WDIs_DOR_L_USA_IM <- DOR_pop_99_IM %>%
   filter(round(L99,3) <= TOL_USA[1] & Time >=120)%>%
   mutate(WDIs = ((Time-1)/24))%>%select(WDIs)%>%min()

p_DOR_L_USA_IM<- MCplot(Sim_B_DOR  , target = "Liver",
                      TOL =TOL_USA[1] ,
                      tdoses = 1, tinterval=24, Y.limit = 1e-5)

ggsave("WDT_IM.tif", p_DOR_L_USA_IM, width =8,
        height = 6, units = "in", dpi = 300)


# #--------------------Scenario c : 0.625 mg/kg, TD, USA--------------------####
# Sim_C_DOR <-pred_mc (pars = Pars_DOR_MC, idata = idata_DOR,
#                        tinterval = 24, Dose = 0.5,
#                        Dtimes = 1, route = 'TD')
# 
# 
# # Determination of 99th percentile
# DOR_pop_99_TD<-Sim_C_DOR %>% group_by (Time) %>% summarise (
#   M99 = quantile(CM, probs  = 0.99),
#   L99 = quantile(CL, probs  = 0.99),
#   K99 = quantile(CK, probs  = 0.99),
#   F99= quantile(CF, probs   = 0.99))

## Withdrawal interval determination
#L,K,M,F,USA
# TOL_USA<-c(100,0,0,0)
# 
# WDIs_DOR_L_USA_TD <- DOR_pop_99_TD %>%
#   filter(round(L99,3) <= TOL_USA[1] & Time >=150)%>%
#   mutate(WDIs = (Time/24))%>%select(WDIs)%>%min()
# WDIs_DOR_L_USA_TD
# 
# p_DOR_L_USA_TD<- MCplot(Sim_C_DOR  , target = "Liver",
#                      TOL =TOL_USA[1] ,
#                      tdoses = 1, tinterval=24, Y.limit = 1e-5)
# 
# ggsave("WDT_TD.tif", p_DOR_L_USA_TD, width = 8,
#        height = 6, units = "in", dpi = 300)

## Estimated the Withdraw intervals
# # #--------------------Scenario D : 0.2 mg/kg, SC, USA--------------------####
# Sim_D_DOR <-pred_mc (pars = Pars_DOR_MC, idata = idata_DOR,
#                      tinterval = 504, Dose = 0.2,
#                      Dtimes = 9, route = 'SC')
# 
# 
# # Determination of 99th percentile
# DOR_pop_99_SC<-Sim_D_DOR %>% group_by (Time) %>% summarise (
#   M99 = quantile(CM, probs  = 0.99),
#   L99 = quantile(CL, probs  = 0.99),
#   K99 = quantile(CK, probs  = 0.99),
#   F99 = quantile(CF, probs   = 0.99))
# 
# ## Withdrawal interval determination
# #L,K,M,F,USA
# TOL_USA<-c(100,0,0,0)
# 
# WDIs_DOR_L_USA_SC <- DOR_pop_99_SC %>%
#   filter(round(L99,3) <= TOL_USA[1] & Time >=504*8)%>%
#   mutate(WDIs = ((Time-504*8)/24))%>%select(WDIs)%>%min()
# 
# #
# # ###Figure for residue depletion for US
# p_DOR_L_USA_SC<- MCplot(Sim_D_DOR  , target = "Liver",
#                         TOL =TOL_USA[1] ,
#                         tdoses = 9, tinterval=504, Y.limit = 1e-5)
# # # 
# ggsave("WDT_SC_q21.tif", p_DOR_L_USA_SC, width = 12,
#        height = 6, units = "in", dpi = 300)
## Estimated the Withdraw intervals
# #--------------------Scenario E : 0.2 mg/kg, IM, USA--------------------####
# Sim_E_DOR <-pred_mc (pars = Pars_DOR_MC, idata = idata_DOR,
#                      tinterval = 720, Dose = 0.2,
#                      Dtimes = 9, route = 'IM')
# 
# 
# # Determination of 99th percentile
# DOR_pop_99_IM<-Sim_E_DOR %>% group_by (Time) %>% summarise (
#   M99 = quantile(CM, probs  = 0.99),
#   L99 = quantile(CL, probs  = 0.99),
#   K99 = quantile(CK, probs  = 0.99),
#   F99= quantile(CF, probs   = 0.99))
# 
# ## Withdrawal interval determination
# #L,K,M,F,USA
# TOL_USA<-c(100,0,0,0)
# 
# WDIs_DOR_L_USA_IM <- DOR_pop_99_IM %>%
#   filter(round(L99,3) <= TOL_USA[1] & Time >=720*8)%>%
#   mutate(WDIs = ((Time-720*8)/24))%>%select(WDIs)%>%min()
# 
# p_DOR_L_USA_IM<- MCplot(Sim_E_DOR  , target = "Liver",
#                         TOL =TOL_USA[1] ,
#                         tdoses = 9, tinterval=720, Y.limit = 1e-5)
# 
# ggsave("WDT_IM_9.tif", p_DOR_L_USA_IM, width =12,
#        height = 6, units = "in", dpi = 300)