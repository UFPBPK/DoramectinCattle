# Loading required R package
library(FME)
library(mrgsolve)
library(dplyr)
library(minpack.lm)  ## R-package for model fitting
library(ggplot2)
library(tidyr)
library(EnvStats)
library(readxl)
library(ggprism)
library(patchwork)
library(ggprism)
library(DescTools)
library(ggExtra)
library(gridExtra)
library(scales)

##---------------------------------------------------------------------------------------------------
# This mrgsolve PBPK model code is developed for doramectin for cattle
#----------------------------------------------------------------------------------------------------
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
mod <- mcode_cache("Cattle_DOR_TD_PBPK", Cattle_DOR_TD_PBPK.code) #refer to mcode function in mrgsolve user guide 3.1.2 Inline


# -------------------------------------------
# # # Mass balance check
# dose_mg <- 300 * 0.2
# ev_td <- ev(amt = dose_mg,cmt = "AS" )

# ev_sc <- ev(amt = dose_mg, cmt = "ADOSE") +
#          ev(amt = dose_mg, cmt = "ADOSEsc")

# out <- mrgsim(mod,events = ev_td ,end = 2000, delta = 1)
# 
# out_df <- as.data.frame(out)
# #
# plot(out_df$time,out_df$Bal_plot,type = "l",
#   lwd = 2,xlab = "Time (h)",ylab = "Mass balance error (mg)",
#   main = "Mass Balance Check")
#  abline(h = 0, lty = 2)
# -------------------------------------------


## Input the Cattle parameters
## Physiological parameters (Please refer to Table 2 for the full name of parameters)
Phy_pars_Cattle <- c(
  BW          = 300,   
  Htc         = 0.378,     
  QCC         = 5.45,    
  QLCa        = 0.44,	                        
  QKCa        = 0.11,	                    
  QMCa        = 0.28,	                       
  QFCa        = 0.08,
  QRestCa     = (1-0.44-0.11-0.28-0.08),
  VLCa        = 0.0122,                                   
  VKCa        = 0.0021, 
  VMCa        = 0.361, 
  VFCa        = 0.1218, 
  VartCa      = 0.01,
  VvenCa      = 0.03,
  VRestCa     = (1-0.0122-0.0021-0.361-0.1218-0.01-0.03)
)


## Chemical-specific parameters, initial values
Chme_pars_DOR <- c(
  Free         =0.06,
  Kim          =0.0295,
  Ksc          =0.0225,
  Kdissim      =0.006,
  Kdisssc      =0.0068,
  KurineC      =0.001,
  KbileC       =0.012)   

PC_Cattle_DOR <- c(PL = 15.69,
                   PK = 1,
                   PM = 0.65,
                   PF = 8.75,
                   PRest =1)

## Defined the parameters
VarPars_Cattle <- c(Chme_pars_DOR, PC_Cattle_DOR)   ## Variable parameters 
FixPars_Cattle <- c(Phy_pars_Cattle, VarPars_Cattle) ## Fixed parameters

##---------------------------------------------------------------------
## Data import
Data_DOR <- read.csv(file = "Data_DOR_Cattle_with_TD.csv")

## Study 1: Goudie et al 1993; IV; Matrix = P; Dose: 0.2; Repeat: 1
Obs_A1    <- Data_DOR %>% filter(Study == 1)
Obs_A1_IV_P <- Obs_A1 %>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 2: Nowakowski et al 1995; SC,IM; Matrix = P; Dose: 0.2; Repeat: 1
Obs_A2    <- Data_DOR %>% filter(Study == 2)
Obs_A2_SC_P <- Obs_A2 %>% filter(Route =="SC")%>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)
Obs_A2_IM_P <- Obs_A2 %>% filter(Route =="IM")%>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 3: Toutain et al 1997; SC; Matrix = P; Dose: 0.2; Repeat: 1
Obs_A3    <- Data_DOR %>% filter(Study == 3)
Obs_A3_SC_P <- Obs_A3 %>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 4: JECFA, Table 5; SC; Matrix = K,L,M,F; Dose: 0.2; Repeat: 1
Obs_A4    <- Data_DOR %>% filter(Study == 4)
Obs_A4_SC_K <- Obs_A4 %>% filter(Matrix == 'K')%>% select(Time = Time, CK = Conc)
Obs_A4_SC_L <- Obs_A4 %>% filter(Matrix == 'L')%>% select(Time = Time, CL = Conc)
Obs_A4_SC_M <- Obs_A4 %>% filter(Matrix == 'M')%>% select(Time = Time, CM = Conc)
Obs_A4_SC_F <- Obs_A4 %>% filter(Matrix == 'F')%>% select(Time = Time, CF = Conc)

## Study 5: JECFA, Table 4; IM; Matrix = K,L,M,F; Dose: 0.2; Repeat: 1; 
Obs_A5    <- Data_DOR %>% filter(Study == 5)
Obs_A5_IM_K <- Obs_A5%>% filter(Matrix == 'K')%>% select(Time = Time, CK = Conc)
Obs_A5_IM_L <- Obs_A5%>% filter(Matrix == 'L')%>% select(Time = Time, CL = Conc)
Obs_A5_IM_M <- Obs_A5%>% filter(Matrix == 'M')%>% select(Time = Time, CM = Conc)
Obs_A5_IM_F <- Obs_A5%>% filter(Matrix == 'F')%>% select(Time = Time, CF = Conc)

## Study 6: Lanusse et al 1997; SC; Matrix = P; Dose: 0.2; Repeat: 1
Obs_A6    <- Data_DOR %>% filter(Study == 6)
Obs_A6_SC_P <- Obs_A6 %>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 7: Lifschitz et al 2004; SC; Matrix =P ; Dose: 0.2; Repeat: 1
Obs_A7    <- Data_DOR %>% filter(Study == 7)
Obs_A7_SC_P <- Obs_A7 %>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 8: JECFA, Table 7; SC; Matrix = L,F; Dose: 0.2; Repeat: 1
Obs_A8    <- Data_DOR %>% filter(Study == 8)
Obs_A8_SC_L <- Obs_A8 %>% filter(Matrix == 'L')%>% select(Time = Time, CL = Conc)
Obs_A8_SC_F <- Obs_A8 %>% filter(Matrix == 'F')%>% select(Time = Time, CF = Conc)

## Study 9: JECFA, Table 6; IM; Matrix = K,L,M,F; Dose: 0.2; Repeat: 1
Obs_A9   <- Data_DOR %>% filter(Study == 9)
Obs_A9_IM_K <- Obs_A9 %>% filter(Matrix == 'K')%>% select(Time = Time, CK = Conc)
Obs_A9_IM_L <- Obs_A9 %>% filter(Matrix == 'L')%>% select(Time = Time, CL = Conc)
Obs_A9_IM_M <- Obs_A9 %>% filter(Matrix == 'M')%>% select(Time = Time, CM = Conc)
Obs_A9_IM_F <- Obs_A9 %>% filter(Matrix == 'F')%>% select(Time = Time, CF = Conc)

## Study 10: Sallovitz, 2005; TD; Matrix = P; Dose: 0.5; Repeat: 1
Obs_A10    <- Data_DOR %>% filter(Study == 10)
Obs_A10_TD_P <- Obs_A10 %>% filter(Matrix == 'P')%>% select(Time = Time, CP = Conc)

## Study 11: NADA-141-095; TD; Matrix = K,L,M,F; Dose: 0.625; Repeat: 1
Obs_A11   <- Data_DOR %>% filter(Study == 11)
Obs_A11_TD_K <- Obs_A11 %>% filter(Matrix == 'K')%>% select(Time = Time, CK = Conc)
Obs_A11_TD_L <- Obs_A11 %>% filter(Matrix == 'L')%>% select(Time = Time, CL = Conc)
Obs_A11_TD_M <- Obs_A11 %>% filter(Matrix == 'M')%>% select(Time = Time, CM = Conc)
Obs_A11_TD_F <- Obs_A11 %>% filter(Matrix == 'F')%>% select(Time = Time, CF = Conc)

## Study 12: Moreno et al 2008; TD; Matrix = M; Dose: 0.5; Repeat: 1
Obs_A12    <- Data_DOR %>% filter(Study == 12)
Obs_A12_TD_M <- Obs_A12 %>% filter(Matrix == 'M')%>% select(Time = Time, CM = Conc)

########Function for drug concentration prediction
pred <- function (fixpars, Vpars, BW, tinterval = 24, Dose, Dtimes, route,
                  area = NULL) {
  ## Get out of log domain
  parsinput <- exp(Vpars) 
  fixpars["BW"] <- BW
  Fracsc = ifelse(is.na(parsinput["Fracsc"]), 0.05, parsinput["Fracsc"]) 
  Fracim = ifelse(is.na(parsinput["Fracim"]), 0.05, parsinput["Fracim"]) 
  
  ## Exposure scenarios
  BW          = BW
  tinterval   = tinterval
  TDOSE       = Dtimes
  Frac        = switch(route, "IM"= Fracim, "SC" = Fracsc)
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
    ev_1 <- ev (ID   = 1, amt  = DOSEfast, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "Amtsiteim", replicate = FALSE)
    ev_2 <- ev (ID   = 1, amt  = DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSEim", replicate = FALSE)
    ev_3 <- ev (ID   = 1, amt  = DOSEfast+DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSE", replicate = FALSE)
    ex <- ev_1 + ev_2 + ev_3
    
  }
  
  if (route == "SC") {
    ev_1 <- ev (ID   = 1, amt  = DOSEfast, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "Amtsitesc", replicate = FALSE)
    ev_2 <- ev (ID   = 1, amt  = DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSEsc", replicate = FALSE)
    ev_3 <- ev (ID   = 1, amt  = DOSEfast+DOSEslow, ii = tinterval, 
                addl = TDOSE - 1, cmt  = "ADOSE", replicate = FALSE)
    
    ex <- ev_1 + ev_2 + ev_3
  } 
  
  
  if (route == "TD") {
    
    fixpars["area"] <- area
    
    ev_1 <- ev(ID = 1,amt = DOSE, ii = tinterval,addl = TDOSE - 1,
               cmt = "AS",replicate = FALSE )
    
    ex <- ev_1
  }

  tsamp  = tgrid(0, tinterval*(TDOSE - 1) + 24*50, 0.1) 
  
  ## Simulation
  out <- mod %>% param (fixpars) %>% param (parsinput) %>% 
    update(atol = 1E-10, rtol = 1E-5, maxsteps = 50000) %>%
    mrgsim_d (data = ex, tgrid = tsamp)
  
  outdf = cbind.data.frame( Time  = out$time,
                            CP    = out$Plasma*MW*1000,
                            CL    = out$Liver*MW*1000,
                            CK    = out$Kidney*MW*1000,
                            CM    = out$Muscle*MW*1000,
                            CF    = out$Fat*MW*1000)
  return (outdf)
}

## Create the Cost function
Cost_Cattle <- function (pars, w) {
  # Prediction
  out_A1_IV  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =175, Dose = 0.2, Dtimes = 1, route = "IV")
  out_A2_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =231, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A2_IM  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =231, Dose = 0.2, Dtimes = 1, route = "IM")
  out_A3_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =245, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A4_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =300, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A9_IM  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =300, Dose = 0.2, Dtimes = 1, route = "IM")
  out_A10_TD  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =150, Dose = 0.5, Dtimes = 1, route = "TD",area=2400)
  out_A11_TD  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =300, Dose = 0.625, Dtimes = 1, route = "TD",area=4800 )

  cost<- modCost  (model = out_A1_IV, obs = Obs_A1_IV_P, x ="Time", weight = w)
  cost<- modCost  (model = out_A2_SC, obs = Obs_A2_SC_P, x ="Time", cost=cost, weight = w)
  cost<- modCost  (model = out_A2_IM, obs = Obs_A2_IM_P, x ="Time", cost=cost,weight = w)
  cost<- modCost  (model = out_A3_SC, obs = Obs_A3_SC_P, x ="Time", cost=cost, weight = w)
  cost<- modCost  (model = out_A4_SC, obs = Obs_A4_SC_K, x ="Time",  cost=cost,weight = w)
  cost<- modCost  (model = out_A4_SC, obs = Obs_A4_SC_L, x ="Time",cost=cost,weight = w)
  cost<- modCost  (model = out_A4_SC, obs = Obs_A4_SC_M, x ="Time", cost=cost,weight = w)
  cost<- modCost  (model = out_A4_SC, obs = Obs_A4_SC_F, x ="Time",cost=cost, weight = w)

  cost<- modCost  (model = out_A9_IM, obs = Obs_A9_IM_K, x ="Time", cost=cost,  weight = w)
  cost<- modCost  (model = out_A9_IM, obs = Obs_A9_IM_L, x ="Time", cost=cost,  weight = w)
  cost<- modCost  (model = out_A9_IM, obs = Obs_A9_IM_M, x ="Time", cost=cost,  weight = w)
  cost<- modCost  (model = out_A9_IM, obs = Obs_A9_IM_F, x ="Time", cost=cost,  weight = w)

  cost<- modCost  (model = out_A10_TD, obs = Obs_A10_TD_P, x ="Time", cost=cost, weight = w)
  cost<- modCost  (model = out_A11_TD, obs = Obs_A11_TD_K, x ="Time",  cost=cost,weight = w)
  cost<- modCost  (model = out_A11_TD, obs = Obs_A11_TD_L, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A11_TD, obs = Obs_A11_TD_M, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A11_TD, obs = Obs_A11_TD_F, x ="Time",  cost=cost, weight = w)
  return(cost)}

# ## Use initial parameter to predict concentration
Cost_Cattle(log(VarPars_Cattle), w="mean")

# 
## Optimize chemical specific parameters
theta_init <- c(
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

#------------------------------------------------------------------------------
# Sensitivity function (FME)
# Check the sensitive parameters in the model
# Sns_Cattle <- sensFun(func = Cost_Cattle, w = "mean",
#                      parms = log(theta_init), varscale = 1)
# 
# Sen_1 <- summary(Sns_Cattle)
# 
# 
# # plot(summary(Sns_Cattle))
# # ## Selected sensitive parameters;
# theta_Cattle <- theta_init[abs(Sen_1$Mean) >1.2*mean(abs(Sen_1$Mean))]
# theta_Cattle
#--Parameter fitting---------------------------------------------------------------------
# # Optimize chemical specific parameters
# theta<- c(
#   logP         = 0.59,
#   logPsw       = 2.02,
#   MTf          = 0.47
#   # D            = 11.94
# )
# # Selected sensitive parameters for parameter fitting;
# Fit_Cattle_DOR <- modFit(f = Cost_Cattle,
#                         p = log(theta),
#                         w = "mean",
#                         method ="Marq",
#                         lower = log(theta / 10000), upper = log(theta*10000),
#                         control = nls.lm.control(nprint = 1))
# summary(Fit_Cattle_DOR)
# exp(Fit_Cattle_DOR$par)
#------------------------------------------------------------------------------
#Determine the predictions 
CCattle_DOR<-Cost_Cattle(log(theta_init), w="mean")
## Make a plot for evaluation data
PDat_Cattle <- cbind.data.frame (
  Time=CCattle_DOR$residuals$x,
  OBS = CCattle_DOR$residuals$obs,
  PRE = CCattle_DOR$residuals$mod,
  RES = CCattle_DOR$residuals$res,
  Tissue=CCattle_DOR$residuals$name)

PDat_Cattle <- PDat_Cattle %>% filter(OBS>0)%>%
  mutate (Log.OBS = log(OBS,10), 
          Log.PRE = log(PRE,10))

# Linear regression analysis
fit_Cattle <- lm(Log.PRE ~ Log.OBS, data = PDat_Cattle)
summary(fit_Cattle)
# CCattle_DOR

PlotDat_Cattle <- PDat_Cattle %>% mutate(prediction = predict(fit_Cattle), 
                                         OPR = PRE/OBS, Class='Calibration')
#Linear regression analysis

p1 <-
  ggplot(PlotDat_Cattle, aes(Log.PRE, Log.OBS)) +
  geom_point  (colour = "red", size = 4)  +
  geom_abline (intercept = 0,
               slope     = 1,
               color     ="black", size = 1, alpha = 0.8) +
  annotation_logticks() +
  scale_y_continuous(limits = c(-1,3), labels = scales::math_format(10^.x))+
  scale_x_continuous(limits = c(-1,3),labels = scales::math_format(10^.x))
p1

# CCattle_DOR


################ Model evaluation ######################################
### Make cost function
Cost_Cattle_eva <- function (pars, w) {
  out_A5_IM  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =234, Dose = 0.2, Dtimes = 1, route = "IM")
  
  out_A6_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =195, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A7_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =160, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A8_SC  <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =300, Dose = 0.2, Dtimes = 1, route = "SC")
  out_A12_TD <-pred (fixpars = FixPars_Cattle, Vpars = pars, BW =180, Dose = 0.5, Dtimes = 1, route = "TD", area=2400)
  
  
  cost<- modCost  (model = out_A5_IM, obs = Obs_A5_IM_K, x ="Time",  weight = w)
  cost<- modCost  (model = out_A5_IM, obs = Obs_A5_IM_L, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A5_IM, obs = Obs_A5_IM_M, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A5_IM, obs = Obs_A5_IM_F, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A6_SC, obs = Obs_A6_SC_P, x ="Time",  cost=cost, weight = w)
  cost<- modCost  (model = out_A7_SC, obs = Obs_A7_SC_P, x ="Time",   cost=cost, weight = w)
  cost<- modCost  (model = out_A8_SC, obs = Obs_A8_SC_L, x ="Time",   cost=cost, weight = w)
  cost<- modCost  (model = out_A8_SC, obs = Obs_A8_SC_F, x ="Time",   cost=cost,  weight = w)
  
  cost<- modCost  (model = out_A12_TD, obs = Obs_A12_TD_M, x ="Time",  cost=cost,weight = w)
  return(cost)
}


## The final parameters for model 
Pars_DOR <- c(
  BW          = 300,   
  Htc         = 0.378,     
  QCC         = 5.45,    
  QLCa        = 0.44,	                        
  QKCa        = 0.11,	                    
  QMCa        = 0.28,	                       
  QFCa        = 0.08,
  QRestCa     = (1-0.44-0.11-0.28-0.08),
  VLCa        = 0.0122,                                   
  VKCa        = 0.0021, 
  VMCa        = 0.361, 
  VFCa        = 0.1218, 
  VartCa      = 0.01,
  VvenCa      = 0.03,
  VRestCa     = (1-0.0122-0.0021-0.361-0.1218-0.01-0.03),
  Free        = theta_init[['Free']],
  Kim         = theta_init[['Kim']],
  Kdissim     = theta_init[['Kdissim']],
  Ksc         = theta_init[['Ksc']],
  Kdisssc     = theta_init[['Kdisssc']],
  KurineC     = theta_init[['KurineC']],
  KbileC      = theta_init[['KbileC']],
  PL          = theta_init[['PL']],
  PK          = theta_init[['PK']],
  PM          = theta_init[['PM']],
  PF          = theta_init[['PF']],
  PRest       = theta_init[['PRest']],
  logP        = theta_init[['logP']],
  logPsw      = theta_init[['logPsw']],
  MTf         = theta_init[['MTf']],
  D           = theta_init[['D']]
  
)

## Predict concentration for evaluation datasets
# Cost_Cattle_eva (log(Pars_DOR), w="mean")

## Make the data for the plot
CCattle_DOR_eva  <-Cost_Cattle_eva(log(Pars_DOR), w="mean")

## Make a plot
PDat_eva   <- cbind.data.frame (OBS = CCattle_DOR_eva$residuals$obs,
                                PRE = CCattle_DOR_eva$residuals$mod,
                                RES = CCattle_DOR_eva$residuals$res,
                                Tissue=CCattle_DOR_eva$residuals$name)

PDat_eva <- PDat_eva %>% mutate (Log.OBS = log(OBS, 10), 
                                 Log.PRE = log(PRE, 10),)

## linear regression analysis 
fit_eva <- lm(Log.OBS ~ Log.PRE, data = PDat_eva)
summary(fit_eva)
# CCattle_DOR_eva 

##Plot Linear regression
PlotDat_eva <- PDat_eva %>% mutate(prediction = predict(fit_eva), 
                                   OPR = PRE/OBS,Class='Evaluation')

p2 <-
  ggplot(PlotDat_eva , aes(Log.PRE, Log.OBS)) +
  geom_point  (colour = "blue", size = 4)  +
  geom_abline (intercept = 0,
               slope     = 1,
               color     ="black", size = 1, alpha = 0.8) +
  annotation_logticks() +
  scale_y_continuous(limits = c(-3,3), labels = scales::math_format(10^.x))+
  scale_x_continuous(limits = c(-3,3),labels = scales::math_format(10^.x))
p2

