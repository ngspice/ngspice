/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: 2000 AlansFixes
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"
#include "bjtdefs.h"
#include "ngspice/const.h"
#include "ngspice/sperror.h"
#include "ngspice/ifsim.h"
#include "ngspice/suffix.h"


/* derivative of x^p(dt) with respect to T, p(dt) = 1 + c1*dt + c2*dt^2
   (tlev = 3 saturation and leakage currents), y = x^p(dt) */
static double
pow_dT(double x, double y, double c1, double c2, double dt)
{
    if (x <= 0.0)
        return 0.0;
    return y * log(x) * (c1 + 2*c2*dt);
}


/*
 * Temperature update of one instance at the device temperature Temp:
 * all temperature adjusted parameters and, for self-heating, the
 * derivatives of the parameters of the dc currents with respect to the
 * temperature (*_dT). Called by BJTtemp with the instance temperature
 * and by BJTload with instance temperature + thermal node voltage.
 * The temperature dependence of the charges (capacitances, potentials,
 * transit times) is evaluated, but not differentiated (as for the diode).
 */
void
BJTtempUpdate(BJTmodel *model, BJTinstance *here, double Temp, CKTcircuit *ckt)
{
    double xfc;
    double vt;
    double vtnom;
    double ratlog;
    double ratio1;
    double factlog, factlog_dT = 0.0;
    double factor;
    double fact1,fact2;
    double pbo,pbfact;
    double gmaold,gmanew;
    double egfet;
    double arg;
    double dt;
    double leakBE, leakBC;   /* resolved ISE / ISC (absolute) */
    double arg1, pbfact1, egfet1;
    double p, p_dT;          /* polynomial temperature factors */

    NG_IGNORE(ckt);

    /* SPICE2 compatibility: ise/isc > 1e-4 is a multiplier of IS.
     * Resolved here on every temperature update from the unscaled IS
     * and the values as given on the card, so a changed IS (altermod,
     * parameter sweep, reuse of setup) is followed; the model
     * parameters stay as the user entered them. */
    leakBE = model->BJTleakBEcurrent;
    if (leakBE > 1e-4) leakBE *= model->BJTsatCur;
    leakBC = model->BJTleakBCcurrent;
    if (leakBC > 1e-4) leakBC *= model->BJTsatCur;

    vtnom = CONSTKoverQ * model->BJTtnom;
    fact1 = model->BJTtnom/REFTEMP;
    xfc = log(1-model->BJTdepletionCapCoeff);

    dt = Temp - model->BJTtnom;

    /* 1/(VAF*p), d/dT = -1/(VAF*p) * p_dT/p */
    if(model->BJTearlyVoltFGiven && model->BJTearlyVoltF != 0) {
        p = 1+model->BJTtvaf1*dt+model->BJTtvaf2*dt*dt;
        p_dT = model->BJTtvaf1+2*model->BJTtvaf2*dt;
        here->BJTtinvEarlyVoltF = 1/(model->BJTearlyVoltF * p);
        here->BJTtinvEarlyVoltF_dT = -here->BJTtinvEarlyVoltF * p_dT/p;
    } else {
        here->BJTtinvEarlyVoltF = 0;
        here->BJTtinvEarlyVoltF_dT = 0;
    }
    if(model->BJTrollOffFGiven && model->BJTrollOffF != 0) {
        p = 1+model->BJTtikf1*dt+model->BJTtikf2*dt*dt;
        p_dT = model->BJTtikf1+2*model->BJTtikf2*dt;
        here->BJTtinvRollOffF = 1/(model->BJTrollOffF * p);
        here->BJTtinvRollOffF /= here->BJTarea;
        here->BJTtinvRollOffF_dT = -here->BJTtinvRollOffF * p_dT/p;
    } else {
        here->BJTtinvRollOffF = 0;
        here->BJTtinvRollOffF_dT = 0;
    }
    if(model->BJTearlyVoltRGiven && model->BJTearlyVoltR != 0) {
        p = 1+model->BJTtvar1*dt+model->BJTtvar2*dt*dt;
        p_dT = model->BJTtvar1+2*model->BJTtvar2*dt;
        here->BJTtinvEarlyVoltR = 1/(model->BJTearlyVoltR * p);
        here->BJTtinvEarlyVoltR_dT = -here->BJTtinvEarlyVoltR * p_dT/p;
    } else {
        here->BJTtinvEarlyVoltR = 0;
        here->BJTtinvEarlyVoltR_dT = 0;
    }
    if(model->BJTrollOffRGiven && model->BJTrollOffR != 0) {
        p = 1+model->BJTtikr1*dt+model->BJTtikr2*dt*dt;
        p_dT = model->BJTtikr1+2*model->BJTtikr2*dt;
        here->BJTtinvRollOffR = 1/(model->BJTrollOffR * p);
        here->BJTtinvRollOffR /= here->BJTarea;
        here->BJTtinvRollOffR_dT = -here->BJTtinvRollOffR * p_dT/p;
    } else {
        here->BJTtinvRollOffR = 0;
        here->BJTtinvRollOffR_dT = 0;
    }
    if(model->BJTcollectorResistGiven && model->BJTcollectorResist != 0) {
        p = 1+model->BJTtrc1*dt+model->BJTtrc2*dt*dt;
        p_dT = model->BJTtrc1+2*model->BJTtrc2*dt;
        here->BJTtcollectorConduct = 1/(model->BJTcollectorResist * p);
        here->BJTtcollectorConduct *= here->BJTarea;
        here->BJTtcollectorConduct_dT = -here->BJTtcollectorConduct * p_dT/p;
    } else {
        here->BJTtcollectorConduct = 0;
        here->BJTtcollectorConduct_dT = 0;
    }
    if(model->BJTemitterResistGiven && model->BJTemitterResist != 0) {
        p = 1+model->BJTtre1*dt+model->BJTtre2*dt*dt;
        p_dT = model->BJTtre1+2*model->BJTtre2*dt;
        here->BJTtemitterConduct = 1/(model->BJTemitterResist * p);
        here->BJTtemitterConduct *= here->BJTarea;
        here->BJTtemitterConduct_dT = -here->BJTtemitterConduct * p_dT/p;
    } else {
        here->BJTtemitterConduct = 0;
        here->BJTtemitterConduct_dT = 0;
    }

    here->BJTtbaseResist = model->BJTbaseResist * (1+model->BJTtrb1*dt+model->BJTtrb2*dt*dt);
    here->BJTtbaseResist /= here->BJTarea;
    here->BJTtbaseResist_dT = model->BJTbaseResist * (model->BJTtrb1+2*model->BJTtrb2*dt)
                              / here->BJTarea;
    here->BJTtminBaseResist = model->BJTminBaseResist*(1+model->BJTtrm1*dt+model->BJTtrm2*dt*dt);
    here->BJTtminBaseResist /= here->BJTarea;
    here->BJTtminBaseResist_dT = model->BJTminBaseResist * (model->BJTtrm1+2*model->BJTtrm2*dt)
                                 / here->BJTarea;
    here->BJTtbaseCurrentHalfResist = model->BJTbaseCurrentHalfResist * (1+model->BJTtirb1*dt+model->BJTtirb2*dt*dt);
    here->BJTtbaseCurrentHalfResist *= here->BJTarea;
    here->BJTtbaseCurrentHalfResist_dT = model->BJTbaseCurrentHalfResist
                                         * (model->BJTtirb1+2*model->BJTtirb2*dt) * here->BJTarea;
    here->BJTtemissionCoeffF = model->BJTemissionCoeffF * (1+model->BJTtnf1*dt+model->BJTtnf2*dt*dt);
    here->BJTtemissionCoeffF_dT = model->BJTemissionCoeffF * (model->BJTtnf1+2*model->BJTtnf2*dt);
    here->BJTtemissionCoeffR = model->BJTemissionCoeffR * (1+model->BJTtnr1*dt+model->BJTtnr2*dt*dt);
    here->BJTtemissionCoeffR_dT = model->BJTemissionCoeffR * (model->BJTtnr1+2*model->BJTtnr2*dt);
    here->BJTtleakBEemissionCoeff = model->BJTleakBEemissionCoeff * (1+model->BJTtne1*dt+model->BJTtne2*dt*dt);
    here->BJTtleakBEemissionCoeff_dT = model->BJTleakBEemissionCoeff * (model->BJTtne1+2*model->BJTtne2*dt);
    here->BJTtleakBCemissionCoeff = model->BJTleakBCemissionCoeff * (1+model->BJTtnc1*dt+model->BJTtnc2*dt*dt);
    here->BJTtleakBCemissionCoeff_dT = model->BJTleakBCemissionCoeff * (model->BJTtnc1+2*model->BJTtnc2*dt);
    here->BJTttransitTimeHighCurrentF = model->BJTtransitTimeHighCurrentF * (1+model->BJTtitf1*dt+model->BJTtitf2*dt*dt);
    here->BJTttransitTimeHighCurrentF *= here->BJTarea;
    here->BJTttransitTimeF = model->BJTtransitTimeF * (1+model->BJTttf1*dt+model->BJTttf2*dt*dt);
    here->BJTttransitTimeR = model->BJTtransitTimeR * (1+model->BJTttr1*dt+model->BJTttr2*dt*dt);
    /* limits required due to the depletion charge equations in bjtload.c,
       the warnings are issued by BJTtemp */
    here->BJTtjunctionExpBE = model->BJTjunctionExpBE * (1+model->BJTtmje1*dt+model->BJTtmje2*dt*dt);
    if (here->BJTtjunctionExpBE > 0.999)
        here->BJTtjunctionExpBE = 0.999;
    here->BJTtjunctionExpBC = model->BJTjunctionExpBC * (1+model->BJTtmjc1*dt+model->BJTtmjc2*dt*dt);
    if (here->BJTtjunctionExpBC > 0.999)
        here->BJTtjunctionExpBC = 0.999;
    here->BJTtjunctionExpSub = model->BJTexponentialSubstrate * (1+model->BJTtmjs1*dt+model->BJTtmjs2*dt*dt);
    if (here->BJTtjunctionExpSub > 0.999)
        here->BJTtjunctionExpSub = 0.999;
    here->BJTtemissionCoeffS = model->BJTemissionCoeffS * (1+model->BJTtns1*dt+model->BJTtns2*dt*dt);
    here->BJTtemissionCoeffS_dT = model->BJTemissionCoeffS * (model->BJTtns1+2*model->BJTtns2*dt);

    vt = Temp * CONSTKoverQ;
    fact2 = Temp/REFTEMP;
    egfet = 1.16-(7.02e-4*Temp*Temp)/
            (Temp+1108);
    arg = -egfet/(2*CONSTboltz*Temp)+
            1.1150877/(CONSTboltz*(REFTEMP+REFTEMP));
    pbfact = -2*vt*(1.5*log(fact2)+CHARGE*arg);
    egfet1 = 1.16-(7.02e-4*model->BJTtnom*model->BJTtnom)/
            (model->BJTtnom+1108);
    arg1 = -egfet1/(2*CONSTboltz*model->BJTtnom)+
            1.1150877/(CONSTboltz*(REFTEMP+REFTEMP));
    pbfact1 = -2*vtnom*(1.5*log(fact1)+CHARGE*arg1);

    ratlog = log(Temp/model->BJTtnom);
    ratio1 = Temp/model->BJTtnom -1;
    factlog = ratio1 * model->BJTenergyGap/vt +
            model->BJTtempExpIS*ratlog;
    if ((model->BJTtlev == 0) || (model->BJTtlev == 1)) {
        /* ratio1*EG/vt = EG*q/k*(1/TNOM - 1/T) */
        factlog_dT = model->BJTenergyGap/(vt*Temp) + model->BJTtempExpIS/Temp;
        factor = exp(factlog);
        here->BJTtSatCur = here->BJTarea * model->BJTsatCur * factor;
        here->BJTtSatCur_dT = here->BJTtSatCur * factlog_dT;
        if ((model->BJTBEsatCurGiven) && (model->BJTBCsatCurGiven)) {
            factor = exp(factlog / model->BJTemissionCoeffF);
            here->BJTBEtSatCur = here->BJTarea * model->BJTBEsatCur * factor;
            here->BJTBEtSatCur_dT = here->BJTBEtSatCur * factlog_dT / model->BJTemissionCoeffF;
        } else {
            here->BJTBEtSatCur = here->BJTtSatCur;
            here->BJTBEtSatCur_dT = here->BJTtSatCur_dT;
        }
        if ((model->BJTBEsatCurGiven) && (model->BJTBCsatCurGiven)) {
            factor = exp(factlog / model->BJTemissionCoeffR);
            here->BJTBCtSatCur = model->BJTBCsatCur * factor;
            here->BJTBCtSatCur_dT = here->BJTBCtSatCur * factlog_dT / model->BJTemissionCoeffR;
        } else {
            here->BJTBCtSatCur = here->BJTtSatCur / here->BJTarea;
            here->BJTBCtSatCur_dT = here->BJTtSatCur_dT / here->BJTarea;
        }
        factor = exp(factlog / model->BJTemissionCoeffS);
        if (model->BJTsubSatCurGiven) {
            here->BJTtSubSatCur = model->BJTsubSatCur * factor;
            here->BJTtSubSatCur_dT = here->BJTtSubSatCur * factlog_dT / model->BJTemissionCoeffS;
        }
    } else if (model->BJTtlev == 3) {
        p = 1+model->BJTtis1*dt+model->BJTtis2*dt*dt;
        here->BJTtSatCur = here->BJTarea * pow(model->BJTsatCur,p);
        here->BJTtSatCur_dT = pow_dT(model->BJTsatCur, here->BJTtSatCur,
                                     model->BJTtis1, model->BJTtis2, dt);
        if ((model->BJTBEsatCurGiven) && (model->BJTBCsatCurGiven)) {
            here->BJTBEtSatCur = here->BJTarea * pow(model->BJTBEsatCur,p);
            here->BJTBEtSatCur_dT = pow_dT(model->BJTBEsatCur, here->BJTBEtSatCur,
                                           model->BJTtis1, model->BJTtis2, dt);
        } else {
            here->BJTBEtSatCur = here->BJTtSatCur;
            here->BJTBEtSatCur_dT = here->BJTtSatCur_dT;
        }
        if ((model->BJTBEsatCurGiven) && (model->BJTBCsatCurGiven)) {
            here->BJTBCtSatCur = pow(model->BJTBCsatCur,p);
            here->BJTBCtSatCur_dT = pow_dT(model->BJTBCsatCur, here->BJTBCtSatCur,
                                           model->BJTtis1, model->BJTtis2, dt);
        } else {
            here->BJTBCtSatCur = here->BJTtSatCur / here->BJTarea;
            here->BJTBCtSatCur_dT = here->BJTtSatCur_dT / here->BJTarea;
        }
        if (model->BJTsubSatCurGiven) {
            here->BJTtSubSatCur = pow(model->BJTsubSatCur,(1+model->BJTtiss1*dt+model->BJTtiss2*dt*dt));
            here->BJTtSubSatCur_dT = pow_dT(model->BJTsubSatCur, here->BJTtSubSatCur,
                                            model->BJTtiss1, model->BJTtiss2, dt);
        }
    }
    if (model->BJTsubs == VERTICAL) {
        here->BJTBCtSatCur *= here->BJTareab;
        here->BJTBCtSatCur_dT *= here->BJTareab;
    } else {
        here->BJTBCtSatCur *= here->BJTareac;
        here->BJTBCtSatCur_dT *= here->BJTareac;
    }
    if (model->BJTsubSatCurGiven) {
        double subArea;
        if ((model->BJTBEsatCurGiven) && (model->BJTBCsatCurGiven)) {
            if (model->BJTsubs == VERTICAL) {
                subArea = here->BJTareac;
            } else {
                subArea = here->BJTareab;
            }
        } else {
            subArea = here->BJTarea;
        }
        here->BJTtSubSatCur *= subArea;
        here->BJTtSubSatCur_dT *= subArea;
    } else {
        here->BJTtSubSatCur_dT = 0.0;
    }

    if (model->BJTintCollResistGiven) {
        if (model->BJTquasimod == 1) {
            double rT=Temp/model->BJTtnom;
            here->BJTtintCollResist=model->BJTintCollResist*pow(rT,model->BJTtempExpRCI);
            here->BJTtintCollResist_dT=here->BJTtintCollResist*model->BJTtempExpRCI/Temp;
            here->BJTtepiSatVoltage=model->BJTepiSatVoltage*pow(rT,model->BJTtempExpVO);
            here->BJTtepiSatVoltage_dT=here->BJTtepiSatVoltage*model->BJTtempExpVO/Temp;
            double xvar1=pow(rT,model->BJTtempExpIS);
            /* xvar2 = -EGQS*q/k*(1/T - 1/TNOM) */
            double xvar2=-model->BJTenergyGapQS*(1.0-rT)/vt;
            double xvar3=exp(xvar2);
            here->BJTtepiDoping=model->BJTepiDoping*xvar1*xvar3;
            here->BJTtepiDoping_dT=here->BJTtepiDoping
                    *(model->BJTtempExpIS + model->BJTenergyGapQS/vt)/Temp;
        } else {
            here->BJTtintCollResist=model->BJTintCollResist;
            here->BJTtepiSatVoltage=model->BJTepiSatVoltage;
            here->BJTtepiDoping=model->BJTepiDoping;
            here->BJTtintCollResist_dT=0.0;
            here->BJTtepiSatVoltage_dT=0.0;
            here->BJTtepiDoping_dT=0.0;
        }
        here->BJTtintCollResist /= here->BJTarea;
        here->BJTtintCollResist_dT /= here->BJTarea;
    } else {
        here->BJTtintCollResist_dT=0.0;
        here->BJTtepiSatVoltage_dT=0.0;
        here->BJTtepiDoping_dT=0.0;
    }

    double bfactor=1.0, bfactor_dT=0.0;
    if (model->BJTtlev == 0) {
        bfactor = exp(ratlog*model->BJTbetaExp);
        bfactor_dT = bfactor*model->BJTbetaExp/Temp;
    } else if (model->BJTtlev == 1) {
        bfactor = 1+model->BJTbetaExp*dt;
        bfactor_dT = model->BJTbetaExp;
    }
    if ((model->BJTtbf1Given)||(model->BJTtbf2Given)) {
        here->BJTtBetaF = model->BJTbetaF * (1+model->BJTtbf1*dt+model->BJTtbf2*dt*dt);
        here->BJTtBetaF_dT = model->BJTbetaF * (model->BJTtbf1+2*model->BJTtbf2*dt);
    } else {
        here->BJTtBetaF = model->BJTbetaF * bfactor;
        here->BJTtBetaF_dT = model->BJTbetaF * bfactor_dT;
    }
    if ((model->BJTtbr1Given)||(model->BJTtbr2Given)) {
        here->BJTtBetaR = model->BJTbetaR * (1+model->BJTtbr1*dt+model->BJTtbr2*dt*dt);
        here->BJTtBetaR_dT = model->BJTbetaR * (model->BJTtbr1+2*model->BJTtbr2*dt);
    } else {
        here->BJTtBetaR = model->BJTbetaR * bfactor;
        here->BJTtBetaR_dT = model->BJTbetaR * bfactor_dT;
    }

    if ((model->BJTtlev == 0) || (model->BJTtlev == 1)) {
      here->BJTtBEleakCur = here->BJTarea * leakBE *
          exp(factlog/model->BJTleakBEemissionCoeff)/bfactor;
      here->BJTtBEleakCur_dT = here->BJTtBEleakCur *
          (factlog_dT/model->BJTleakBEemissionCoeff - bfactor_dT/bfactor);
      here->BJTtBCleakCur = leakBC *
          exp(factlog/model->BJTleakBCemissionCoeff)/bfactor;
      here->BJTtBCleakCur_dT = here->BJTtBCleakCur *
          (factlog_dT/model->BJTleakBCemissionCoeff - bfactor_dT/bfactor);
    } else if (model->BJTtlev == 3) {
      here->BJTtBEleakCur = here->BJTarea * pow(leakBE,(1+model->BJTtise1*dt+model->BJTtise2*dt*dt));
      here->BJTtBEleakCur_dT = pow_dT(leakBE, here->BJTtBEleakCur,
                                      model->BJTtise1, model->BJTtise2, dt);
      here->BJTtBCleakCur = pow(leakBC,(1+model->BJTtisc1*dt+model->BJTtisc2*dt*dt));
      here->BJTtBCleakCur_dT = pow_dT(leakBC, here->BJTtBCleakCur,
                                      model->BJTtisc1, model->BJTtisc2, dt);
    }
    if (model->BJTsubs == VERTICAL) {
        here->BJTtBCleakCur *= here->BJTareab;
        here->BJTtBCleakCur_dT *= here->BJTareab;
    } else {
        here->BJTtBCleakCur *= here->BJTareac;
        here->BJTtBCleakCur_dT *= here->BJTareac;
    }

    if (model->BJTtlevc == 0) {
        pbo = (model->BJTpotentialBE-pbfact1)/fact1;
        gmaold = (model->BJTpotentialBE-pbo)/pbo;
        here->BJTtBEcap = model->BJTdepletionCapBE/
            (1+here->BJTtjunctionExpBE*
            (4e-4*(model->BJTtnom-REFTEMP)-gmaold));
        here->BJTtBEpot = fact2 * pbo+pbfact;
        gmanew = (here->BJTtBEpot-pbo)/pbo;
        here->BJTtBEcap *= 1+here->BJTtjunctionExpBE*
            (4e-4*(Temp-REFTEMP)-gmanew);
    } else if (model->BJTtlevc == 1) {
        here->BJTtBEcap = model->BJTdepletionCapBE*
            (1+model->BJTcte*dt);
        here->BJTtBEpot = model->BJTpotentialBE - model->BJTtvje*dt;
    }
    here->BJTtBEcap *= here->BJTarea;
    if (model->BJTtlevc == 0) {
        pbo = (model->BJTpotentialBC-pbfact1)/fact1;
        gmaold = (model->BJTpotentialBC-pbo)/pbo;
        here->BJTtBCcap = model->BJTdepletionCapBC/
            (1+here->BJTtjunctionExpBC*
            (4e-4*(model->BJTtnom-REFTEMP)-gmaold));
        here->BJTtBCpot = fact2 * pbo+pbfact;
        gmanew = (here->BJTtBCpot-pbo)/pbo;
        here->BJTtBCcap *= 1+here->BJTtjunctionExpBC*
            (4e-4*(Temp-REFTEMP)-gmanew);
    } else if (model->BJTtlevc == 1) {
        here->BJTtBCcap = model->BJTdepletionCapBC*
            (1+model->BJTctc*dt);
        here->BJTtBCpot = model->BJTpotentialBC - model->BJTtvjc*dt;
    }
    if (model->BJTsubs == VERTICAL)
        here->BJTtBCcap *= here->BJTareab;
    else
        here->BJTtBCcap *= here->BJTareac;
    if (model->BJTtlevc == 0) {
        pbo = (model->BJTpotentialSubstrate-pbfact1)/fact1;
        gmaold = (model->BJTpotentialSubstrate-pbo)/pbo;
        here->BJTtSubcap = model->BJTcapSub/
                (1+here->BJTtjunctionExpSub*
                (4e-4*(model->BJTtnom-REFTEMP)-gmaold));
        here->BJTtSubpot = fact2 * pbo+pbfact;
        gmanew = (here->BJTtSubpot-pbo)/pbo;
        here->BJTtSubcap *= 1+here->BJTtjunctionExpSub*
            (4e-4*(Temp-REFTEMP)-gmanew);
    } else if (model->BJTtlevc == 1) {
        here->BJTtSubcap = model->BJTcapSub*
            (1+model->BJTcts*dt);
        here->BJTtSubpot = model->BJTpotentialSubstrate - model->BJTtvjs*dt;
    }
    if (model->BJTsubs == VERTICAL)
        here->BJTtSubcap *= here->BJTareac;
    else
        here->BJTtSubcap *= here->BJTareab;

    here->BJTtDepCap = model->BJTdepletionCapCoeff * here->BJTtBEpot;
    here->BJTtf1 = here->BJTtBEpot * (1 - exp((1 -
            here->BJTtjunctionExpBE) * xfc)) /
            (1 - here->BJTtjunctionExpBE);
    here->BJTtf4 = model->BJTdepletionCapCoeff * here->BJTtBCpot;
    here->BJTtf5 = here->BJTtBCpot * (1 - exp((1 -
            here->BJTtjunctionExpBC) * xfc)) /
            (1 - here->BJTtjunctionExpBC);
    here->BJTtVcrit = vt *
             log(vt / (CONSTroot2*here->BJTtSatCur));
    if (model->BJTsubSatCurGiven)
        here->BJTtSubVcrit = vt *
                 log(vt / (CONSTroot2*here->BJTtSubSatCur));
    here->BJTtf2 = exp((1 + here->BJTtjunctionExpBE) * xfc);
    here->BJTtf3 = 1 - model->BJTdepletionCapCoeff *
            (1 + here->BJTtjunctionExpBE);
    here->BJTtf6 = exp((1 + here->BJTtjunctionExpBC)*xfc);
    here->BJTtf7 = 1 - model->BJTdepletionCapCoeff *
            (1 + here->BJTtjunctionExpBC);

}


/* ARGSUSED */
int
BJTtemp(GENmodel *inModel, CKTcircuit *ckt)
        /* Pre-compute many useful parameters
      */
{
    BJTmodel *model = (BJTmodel *)inModel;
    BJTinstance *here;
    double dt;

    /*  loop through all the bipolar models */
    for( ; model != NULL; model = BJTnextModel(model)) {

        if(!model->BJTtnomGiven) model->BJTtnom = ckt->CKTnomTemp;

        if(!model->BJTminBaseResistGiven) {
            model->BJTminBaseResist = model->BJTbaseResist;
        }

        if(model->BJTtransitTimeFVBCGiven && model->BJTtransitTimeFVBC != 0) {
            model->BJTtransitTimeVBCFactor =1/(model->BJTtransitTimeFVBC*1.44);
        } else {
            model->BJTtransitTimeVBCFactor = 0;
        }
        /* uses model->BJTtransitTimeF deliberately: SPICE2 heritage, and no
           reference simulator documents a temperature dependence for PTF */
        model->BJTexcessPhaseFactor = (model->BJTexcessPhase/(180.0/M_PI))
                                    * model->BJTtransitTimeF;
        if(model->BJTdepletionCapCoeffGiven) {
            if(model->BJTdepletionCapCoeff>.9999)  {
                model->BJTdepletionCapCoeff=.9999;
                SPfrontEnd->IFerrorf (ERR_WARNING,
                        "BJT model %s, parameter fc limited to 0.9999",
                        model->BJTmodName);
            }
        } else {
            model->BJTdepletionCapCoeff=.5;
        }

        /* loop through all the instances of the model */
        for (here = BJTinstances(model); here != NULL ;
                here=BJTnextInstance(here)) {

            if(!here->BJTdtempGiven)
                here->BJTdtemp = 0.0;

            if(!here->BJTtempGiven)
                here->BJTtemp = ckt->CKTtemp + here->BJTdtemp;

            BJTtempUpdate(model, here, here->BJTtemp, ckt);

            /* the grading coefficients are limited in BJTtempUpdate */
            dt = here->BJTtemp - model->BJTtnom;
            if (model->BJTjunctionExpBE * (1+model->BJTtmje1*dt+model->BJTtmje2*dt*dt) > 0.999)
                fprintf(stderr, "Warning: parameter mje (including tempco) of model %s is limited to 0.999\n", model->gen.GENmodName);
            if (model->BJTjunctionExpBC * (1+model->BJTtmjc1*dt+model->BJTtmjc2*dt*dt) > 0.999)
                fprintf(stderr, "Warning: parameter mjc (including tempco) of model %s is limited to 0.999\n", model->gen.GENmodName);
            if (model->BJTexponentialSubstrate * (1+model->BJTtmjs1*dt+model->BJTtmjs2*dt*dt) > 0.999)
                fprintf(stderr, "Warning: parameter mjs (including tempco) of model %s is limited to 0.999\n", model->gen.GENmodName);
        }
    }
    return(OK);
}
