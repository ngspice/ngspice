/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: 2000 AlansFixes
**********/

/*
 * This is the function called each iteration to evaluate the
 * BJTs in the circuit and load them into the matrix as appropriate
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bjtdefs.h"
#include "ngspice/const.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/devdefs.h"
#include "ngspice/suffix.h"

int
BJTload(GENmodel *inModel, CKTcircuit *ckt)
     /* actually load the current resistance value into the
      * sparse matrix previously provided
      */
{
    BJTmodel *model = (BJTmodel*)inModel;
    BJTinstance *here;
    double arg1;
    double arg2;
    double arg3;
    double arg;
    double argtf;
    double capbc;
    double capbe;
    double cb;
    double cbc;
    double cbcn;
    double cbe;
    double cben;
    double cbhat;
    double cc;
    double cchat;
    double cdis;
    double ceq;
    double ceqbc;
    double ceqbe;
    double ceqbx;
    double geqsub;
    double ceqsub;
    double cex;
    double ctot;
    double czbc;
    double czbcf2;
    double czbe;
    double czbef2;
    double czbx;
    double czbxf2;
    double czsub;
    double delvbc;
    double delvbcx;
    double delvbe;
    double denom;
    double dqbdvc;
    double dqbdve;
    double evbc;
    double evbcn;
    double evbe;
    double evben;
    double f1;
    double f2;
    double f3;
    double fcpc;
    double fcpe;
    double gbc;
    double gbcn;
    double gbe;
    double gben;
    double gcsub;
    double geq;
    double geqbx;
    double geqcb;
    double gex;
    double gm;
    double gmu;
    double go;
    double gpi;
    double gx;
    double ovtf;
    double pc;
    double pe;
    double ps;
    double q1;
    double q2;
    double qb;
    double rbpi;
    double sarg;
    double sqarg;
    double temp;
    double tf;
    double tr;
    double vbc;
    double vbcx;
    double vbe;
    double vbx=0.0;
    double vce;
    double vsub=0.0;
    double vt;
    double gcth = 0.0, ceqqth = 0.0;   /* thermal capacitance companion */
    double vtc;
    double vte;
    double vtn;
    double vts;
#ifndef PREDICTOR
    double xfact;
#endif
    double xjtf;
    double xmc;
    double xme;
    double xms;
    double xtf;
    double evsub;
    double gdsub;
    double cdsub;
    int icheck=1;
    int ichk1;
    int error;
    int SenCond=0;
    double m;
    int ttype;
    /* self-heating */
    int selfheat;
    int Check_th;
    double Temp, delTemp;
    double vtn_dT, vte_dT, vtc_dT, vts_dT;
    double cbe_dT, cben_dT, cbc_dT, cbcn_dT, cdsub_dT, cex_dT;
    double q1_dT, qb_dT, cc_dT, cb_dT, gx_dT, Irci_dT;

    /*  loop through all the models */
    for( ; model != NULL; model = BJTnextModel(model)) {

        ttype = model->BJTtype*model->BJTsubs;

        /* loop through all the instances of the model */
        for (here = BJTinstances(model); here != NULL ;
                here=BJTnextInstance(here)) {

            selfheat = BJTselfheat(here);
            Check_th = 0;
            gcth = 0.0;
            ceqqth = 0.0;
            Temp = here->BJTtemp;
            delTemp = 0.0;
            vt = Temp * CONSTKoverQ;

            m = here->BJTm;

            if(ckt->CKTsenInfo){
#ifdef SENSDEBUG
                printf("BJTload \n");
#endif /* SENSDEBUG */

                if((ckt->CKTsenInfo->SENstatus == PERTURBATION)&&
                    (here->BJTsenPertFlag == OFF)) continue;
                SenCond = here->BJTsenPertFlag;
            }

            gcsub=0;
            geqbx=0;
            geqcb=0;
            double capbx=0;
            double capsub=0;
            double vrci=0.0, delvrci=0.0;
            double Irci=0.0, Irci_Vrci=0.0, Irci_Vbci=0.0, Irci_Vbcx=0.0;
            double Qbci=0.0, Qbci_Vbci=0.0, Qbcx=0.0, Qbcx_Vbcx=0.0, gbcx=0.0, cbcx=0.0;
            cdsub_dT=0.0; Irci_dT=0.0; gx_dT=0.0;
            /*
             *   dc model paramters
             */
            rbpi=here->BJTtbaseResist-here->BJTtminBaseResist;
            vte=here->BJTtleakBEemissionCoeff*vt;
            vtc=here->BJTtleakBCemissionCoeff*vt;

            if(SenCond){
#ifdef SENSDEBUG
                printf("BJTsenPertFlag = ON \n");
#endif /* SENSDEBUG */

                if((ckt->CKTsenInfo->SENmode == TRANSEN)&&
                    (ckt->CKTmode & MODEINITTRAN)) {
                    vbe = *(ckt->CKTstate1 + here->BJTvbe);
                    vbc = *(ckt->CKTstate1 + here->BJTvbc);
                    vbcx = *(ckt->CKTstate1 + here->BJTvbcx);
                    vrci = *(ckt->CKTstate1 + here->BJTvrci);
                    if (selfheat)
                        delTemp = *(ckt->CKTstate1 + here->BJTdeltemp);
                    vbx=model->BJTtype*(
                        *(ckt->CKTrhsOp+here->BJTbaseNode)-
                        *(ckt->CKTrhsOp+here->BJTcolPrimeNode));
                    vsub=ttype*(
                      *(ckt->CKTrhsOp+here->BJTsubstNode)-
                      *(ckt->CKTrhsOp+here->BJTsubstConNode));
                }
                else{
                    vbe = *(ckt->CKTstate0 + here->BJTvbe);
                    vbc = *(ckt->CKTstate0 + here->BJTvbc);
                    vbcx = *(ckt->CKTstate0 + here->BJTvbcx);
                    vrci = *(ckt->CKTstate0 + here->BJTvrci);
                    if (selfheat)
                        delTemp = *(ckt->CKTstate0 + here->BJTdeltemp);
                    if((ckt->CKTsenInfo->SENmode == DCSEN)||
                        (ckt->CKTsenInfo->SENmode == TRANSEN)){
                        vbx=model->BJTtype*(
                            *(ckt->CKTrhsOld+here->BJTbaseNode)-
                            *(ckt->CKTrhsOld+here->BJTcolPrimeNode));
                        vsub=ttype*(
                            *(ckt->CKTrhsOld+here->BJTsubstNode)-
                            *(ckt->CKTrhsOld+here->BJTsubstConNode));
                    }
                    if(ckt->CKTsenInfo->SENmode == ACSEN){
                        vbx=model->BJTtype*(
                            *(ckt->CKTrhsOp+here->BJTbaseNode)-
                            *(ckt->CKTrhsOp+here->BJTcolPrimeNode));
                        vsub=ttype*(
                            *(ckt->CKTrhsOp+here->BJTsubstNode)-
                            *(ckt->CKTrhsOp+here->BJTsubstConNode));
                    }
                }
                goto next1;
            }

            /*
             *   initialization
             */
            icheck=1;
            if(ckt->CKTmode & MODEINITSMSIG) {
                vbe= *(ckt->CKTstate0 + here->BJTvbe);
                vbc= *(ckt->CKTstate0 + here->BJTvbc);
                vbcx= *(ckt->CKTstate0 + here->BJTvbcx);
                vrci = *(ckt->CKTstate0 + here->BJTvrci);
                if (selfheat)
                    delTemp = *(ckt->CKTstate0 + here->BJTdeltemp);
                vbx=model->BJTtype*(
                    *(ckt->CKTrhsOld+here->BJTbaseNode)-
                    *(ckt->CKTrhsOld+here->BJTcolPrimeNode));
                vsub=ttype*(
                    *(ckt->CKTrhsOld+here->BJTsubstNode)-
                    *(ckt->CKTrhsOld+here->BJTsubstConNode));
            } else if(ckt->CKTmode & MODEINITTRAN) {
                vbe = *(ckt->CKTstate1 + here->BJTvbe);
                vbc = *(ckt->CKTstate1 + here->BJTvbc);
                vbcx = *(ckt->CKTstate1 + here->BJTvbcx);
                vrci = *(ckt->CKTstate1 + here->BJTvrci);
                vbx = *(ckt->CKTstate1 + here->BJTvbx);
                if (selfheat)
                    delTemp = *(ckt->CKTstate1 + here->BJTdeltemp);
                vsub=ttype*(
                    *(ckt->CKTrhsOld+here->BJTsubstNode)-
                    *(ckt->CKTrhsOld+here->BJTsubstConNode));
                if( (ckt->CKTmode & MODETRAN) && (ckt->CKTmode & MODEUIC) ) {
                    vbx=model->BJTtype*(here->BJTicVBE-here->BJTicVCE);
                    vsub=0;
                }
            } else if((ckt->CKTmode & MODEINITJCT) &&
                    (ckt->CKTmode & MODETRANOP) && (ckt->CKTmode & MODEUIC)){
                vbe=model->BJTtype*here->BJTicVBE;
                vce=model->BJTtype*here->BJTicVCE;
                vbc=vbcx=vbe-vce;
                vbx=vbc;
                vsub=0;
                vrci=0.0;
            } else if((ckt->CKTmode & MODEINITJCT) && (here->BJToff==0)) {
                vbe=here->BJTtVcrit;
                vbc=vbcx=0;
                vsub=vbx=0;
                vrci=0.0;
            } else if((ckt->CKTmode & MODEINITJCT) ||
                    ( (ckt->CKTmode & MODEINITFIX) && (here->BJToff!=0))) {
                vbe=0;
                vbc=vbcx=0;
                vsub=vbx=0;
                vrci=0.0;
            } else {
#ifndef PREDICTOR
                if(ckt->CKTmode & MODEINITPRED) {
                    xfact = ckt->CKTdelta/ckt->CKTdeltaOld[1];
                    *(ckt->CKTstate0 + here->BJTvbe) =
                            *(ckt->CKTstate1 + here->BJTvbe);
                    vbe = (1+xfact)**(ckt->CKTstate1 + here->BJTvbe)-
                            xfact* *(ckt->CKTstate2 + here->BJTvbe);
                    *(ckt->CKTstate0 + here->BJTvbc) =
                            *(ckt->CKTstate1 + here->BJTvbc);
                    vbc = (1+xfact)**(ckt->CKTstate1 + here->BJTvbc)-
                            xfact* *(ckt->CKTstate2 + here->BJTvbc);
                    *(ckt->CKTstate0 + here->BJTvbcx) =
                            *(ckt->CKTstate1 + here->BJTvbcx);
                    vbcx = (1+xfact)**(ckt->CKTstate1 + here->BJTvbcx)-
                            xfact* *(ckt->CKTstate2 + here->BJTvbcx);
                    *(ckt->CKTstate0 + here->BJTvrci) =
                            *(ckt->CKTstate1 + here->BJTvrci);
                    vrci = (1+xfact) * *(ckt->CKTstate1 + here->BJTvrci)-
                            xfact * *(ckt->CKTstate2 + here->BJTvrci);
                    *(ckt->CKTstate0 + here->BJTvbx) =
                            *(ckt->CKTstate1 + here->BJTvbx);
                    vbx = (1+xfact) * *(ckt->CKTstate1 + here->BJTvbx)-
                            xfact * *(ckt->CKTstate2 + here->BJTvbx);
                    *(ckt->CKTstate0 + here->BJTcc) =
                            *(ckt->CKTstate1 + here->BJTcc);
                    *(ckt->CKTstate0 + here->BJTcb) =
                            *(ckt->CKTstate1 + here->BJTcb);
                    *(ckt->CKTstate0 + here->BJTgpi) =
                            *(ckt->CKTstate1 + here->BJTgpi);
                    *(ckt->CKTstate0 + here->BJTgmu) =
                            *(ckt->CKTstate1 + here->BJTgmu);
                    *(ckt->CKTstate0 + here->BJTgm) =
                            *(ckt->CKTstate1 + here->BJTgm);
                    *(ckt->CKTstate0 + here->BJTgo) =
                            *(ckt->CKTstate1 + here->BJTgo);
                    *(ckt->CKTstate0 + here->BJTgx) =
                            *(ckt->CKTstate1 + here->BJTgx);
                    *(ckt->CKTstate0 + here->BJTvsub) =
                            *(ckt->CKTstate1 + here->BJTvsub);
                    vsub = (1+xfact) * *(ckt->CKTstate1 + here->BJTvsub)-
                            xfact * *(ckt->CKTstate2 + here->BJTvsub);
                    *(ckt->CKTstate0 + here->BJTirci) =
                            *(ckt->CKTstate1 + here->BJTirci);
                    *(ckt->CKTstate0 + here->BJTirci_Vrci) =
                            *(ckt->CKTstate1 + here->BJTirci_Vrci);
                    *(ckt->CKTstate0 + here->BJTirci_Vbci) =
                            *(ckt->CKTstate1 + here->BJTirci_Vbci);
                    *(ckt->CKTstate0 + here->BJTirci_Vbcx) =
                            *(ckt->CKTstate1 + here->BJTirci_Vbcx);
                    if (selfheat) {
                        *(ckt->CKTstate0 + here->BJTdeltemp) =
                                *(ckt->CKTstate1 + here->BJTdeltemp);
                        delTemp = (1+xfact) * *(ckt->CKTstate1 + here->BJTdeltemp)-
                                xfact * *(ckt->CKTstate2 + here->BJTdeltemp);
                    }
                } else {
#endif /* PREDICTOR */
                    /*
                     *   compute new nonlinear branch voltages
                     */
                    vbe=model->BJTtype*(
                        *(ckt->CKTrhsOld+here->BJTbasePrimeNode)-
                        *(ckt->CKTrhsOld+here->BJTemitPrimeNode));
                    vbc=model->BJTtype*(
                        *(ckt->CKTrhsOld+here->BJTbasePrimeNode)-
                        *(ckt->CKTrhsOld+here->BJTcolPrimeNode));
                    vbcx=model->BJTtype*(
                        *(ckt->CKTrhsOld+here->BJTbasePrimeNode)-
                        *(ckt->CKTrhsOld+here->BJTcollCXNode));
                    vrci=model->BJTtype*(
                        *(ckt->CKTrhsOld+here->BJTcollCXNode)-
                        *(ckt->CKTrhsOld+here->BJTcolPrimeNode));
                    vbx=model->BJTtype*(
                        *(ckt->CKTrhsOld+here->BJTbaseNode)-
                        *(ckt->CKTrhsOld+here->BJTcolPrimeNode));
                    vsub=ttype*(
                        *(ckt->CKTrhsOld+here->BJTsubstNode)-
                        *(ckt->CKTrhsOld+here->BJTsubstConNode));
                    if (selfheat)
                        delTemp = *(ckt->CKTrhsOld + here->BJTtempNode);
#ifndef PREDICTOR
                }
#endif /* PREDICTOR */
                delvbe=vbe- *(ckt->CKTstate0 + here->BJTvbe);
                delvbc=vbc- *(ckt->CKTstate0 + here->BJTvbc);
                delvbcx=vbcx- *(ckt->CKTstate0 + here->BJTvbcx);
                delvrci = vrci - *(ckt->CKTstate0 + here->BJTvrci);
                cchat= *(ckt->CKTstate0 + here->BJTcc)+(*(ckt->CKTstate0 +
                        here->BJTgm)+ *(ckt->CKTstate0 + here->BJTgo))*delvbe-
                        (*(ckt->CKTstate0 + here->BJTgo)+*(ckt->CKTstate0 +
                        here->BJTgmu))*delvbc;
                cbhat= *(ckt->CKTstate0 + here->BJTcb)+ *(ckt->CKTstate0 +
                        here->BJTgpi)*delvbe+ *(ckt->CKTstate0 + here->BJTgmu)*
                        delvbc;
#ifndef NOBYPASS
                /*
                 *    bypass if solution has not changed
                 */
                /* the following collections of if's would be just one
                 * if the average compiler could handle it, but many
                 * find the expression too complicated, thus the split.
                 */
                if( (ckt->CKTbypass) && !selfheat &&
                        (!(ckt->CKTmode & MODEINITPRED)) &&
                        (fabs(delvbe) < (ckt->CKTreltol*MAX(fabs(vbe),
                            fabs(*(ckt->CKTstate0 + here->BJTvbe)))+
                            ckt->CKTvoltTol)) )
                    if( (fabs(delvbc) < ckt->CKTreltol*MAX(fabs(vbc),
                            fabs(*(ckt->CKTstate0 + here->BJTvbc)))+
                            ckt->CKTvoltTol) )
                    if( (fabs(delvbcx) < ckt->CKTreltol*MAX(fabs(vbcx),
                            fabs(*(ckt->CKTstate0 + here->BJTvbcx)))+
                            ckt->CKTvoltTol) )
                    if( (fabs(delvrci) < ckt->CKTreltol*MAX(fabs(vrci),
                            fabs(*(ckt->CKTstate0 + here->BJTvrci)))+
                            ckt->CKTvoltTol) )
                    if( (fabs(vbx - *(ckt->CKTstate0 + here->BJTvbx)) <
                            ckt->CKTreltol*MAX(fabs(vbx),
                            fabs(*(ckt->CKTstate0 + here->BJTvbx)))+
                            ckt->CKTvoltTol) )
                    if( (fabs(cchat-*(ckt->CKTstate0 + here->BJTcc)) <
                            ckt->CKTreltol* MAX(fabs(cchat),
                            fabs(*(ckt->CKTstate0 + here->BJTcc)))+
                            ckt->CKTabstol) )
                    if( (fabs(cbhat-*(ckt->CKTstate0 + here->BJTcb)) <
                            ckt->CKTreltol* MAX(fabs(cbhat),
                            fabs(*(ckt->CKTstate0 + here->BJTcb)))+
                            ckt->CKTabstol) ) {
                    /*
                     * bypassing....
                     */
                    vbe = *(ckt->CKTstate0 + here->BJTvbe);
                    vbc = *(ckt->CKTstate0 + here->BJTvbc);
                    vbcx = *(ckt->CKTstate0 + here->BJTvbcx);
                    vrci = *(ckt->CKTstate0 + here->BJTvrci);
                    vbx = *(ckt->CKTstate0 + here->BJTvbx);
                    cc = *(ckt->CKTstate0 + here->BJTcc);
                    cb = *(ckt->CKTstate0 + here->BJTcb);
                    gpi = *(ckt->CKTstate0 + here->BJTgpi);
                    gmu = *(ckt->CKTstate0 + here->BJTgmu);
                    gm = *(ckt->CKTstate0 + here->BJTgm);
                    go = *(ckt->CKTstate0 + here->BJTgo);
                    gx = *(ckt->CKTstate0 + here->BJTgx);
                    geqcb = *(ckt->CKTstate0 + here->BJTgeqcb);
                    gcsub = *(ckt->CKTstate0 + here->BJTgcsub);
                    geqbx = *(ckt->CKTstate0 + here->BJTgeqbx);
                    vsub = *(ckt->CKTstate0 + here->BJTvsub);
                    gdsub = *(ckt->CKTstate0 + here->BJTgdsub);
                    cdsub = *(ckt->CKTstate0 + here->BJTcdsub);
                    Irci      = *(ckt->CKTstate0 + here->BJTirci);
                    Irci_Vrci = *(ckt->CKTstate0 + here->BJTirci_Vrci);
                    Irci_Vbci = *(ckt->CKTstate0 + here->BJTirci_Vbci);
                    Irci_Vbcx = *(ckt->CKTstate0 + here->BJTirci_Vbcx);
                    gbcx = *(ckt->CKTstate0 + here->BJTgbcx);
                    cbcx = *(ckt->CKTstate0 + here->BJTcqbcx);
                    goto load;
                }
#endif /*NOBYPASS*/
                /*
                 *   limit nonlinear branch voltages
                 */
                ichk1=1;
                vbe = DEVpnjlim(vbe,*(ckt->CKTstate0 + here->BJTvbe),vt,
                        here->BJTtVcrit,&icheck);
                vbc = DEVpnjlim(vbc,*(ckt->CKTstate0 + here->BJTvbc),vt,
                        here->BJTtVcrit,&ichk1);
                if (ichk1 == 1) icheck=1;
                if (model->BJTsubSatCurGiven) {
                    vsub = DEVpnjlim(vsub,*(ckt->CKTstate0 + here->BJTvsub),vt,
                            here->BJTtSubVcrit,&ichk1);
                } else {
                    vsub = DEVpnjlim(vsub,*(ckt->CKTstate0 + here->BJTvsub),vt,
                            VCRIT_DISABLED,&ichk1);
                }
                if (ichk1 == 1) icheck=1;
                vrci = vbc - vbcx; /* in case vbc was limited */
                if (selfheat) {
                    delTemp = DEVlimitlog(delTemp,
                            *(ckt->CKTstate0 + here->BJTdeltemp), 100, &Check_th);
                    if (Check_th == 1) icheck=1;
                }
            }
            /*
             *   determine dc current and derivitives
             */
next1:
            if (selfheat) {
                /* device temperature of this iteration: all temperature
                   adjusted parameters and their derivatives */
                Temp = here->BJTtemp + delTemp;
                BJTtempUpdate(model, here, Temp, ckt);
                vt = Temp * CONSTKoverQ;
                rbpi = here->BJTtbaseResist-here->BJTtminBaseResist;
                vte = here->BJTtleakBEemissionCoeff*vt;
                vtc = here->BJTtleakBCemissionCoeff*vt;
            }
            /* d(n*vt)/dT */
            vtn_dT = CONSTKoverQ*here->BJTtemissionCoeffF + vt*here->BJTtemissionCoeffF_dT;
            vte_dT = CONSTKoverQ*here->BJTtleakBEemissionCoeff + vt*here->BJTtleakBEemissionCoeff_dT;
            vtc_dT = CONSTKoverQ*here->BJTtleakBCemissionCoeff + vt*here->BJTtleakBCemissionCoeff_dT;

            vtn=vt*here->BJTtemissionCoeffF;

            if(vbe >= -3*vtn){
                evbe=exp(vbe/vtn);
                cbe=here->BJTBEtSatCur*(evbe-1);
                gbe=here->BJTBEtSatCur*evbe/vtn;
                cbe_dT=here->BJTBEtSatCur_dT*(evbe-1)
                       - here->BJTBEtSatCur*evbe*vbe*vtn_dT/(vtn*vtn);
            } else {
                arg=3*vtn/(vbe*CONSTe);
                arg = arg * arg * arg;
                cbe = -here->BJTBEtSatCur*(1+arg);
                gbe = here->BJTBEtSatCur*3*arg/vbe;
                cbe_dT = -here->BJTBEtSatCur_dT*(1+arg)
                         - here->BJTBEtSatCur*3*arg*vtn_dT/vtn;
            }
            if (here->BJTtBEleakCur == 0) {
                cben=0;
                gben=0;
                cben_dT=0;
            } else {
                if(vbe >= -3*vte){
                    evben=exp(vbe/vte);
                    cben=here->BJTtBEleakCur*(evben-1);
                    gben=here->BJTtBEleakCur*evben/vte;
                    cben_dT=here->BJTtBEleakCur_dT*(evben-1)
                            - here->BJTtBEleakCur*evben*vbe*vte_dT/(vte*vte);
                } else {
                    arg=3*vte/(vbe*CONSTe);
                    arg = arg * arg * arg;
                    cben = -here->BJTtBEleakCur*(1+arg);
                    gben = here->BJTtBEleakCur*3*arg/vbe;
                    cben_dT = -here->BJTtBEleakCur_dT*(1+arg)
                              - here->BJTtBEleakCur*3*arg*vte_dT/vte;
                }
            }
            gben+=ckt->CKTgmin;
            cben+=ckt->CKTgmin*vbe;

            vtn=vt*here->BJTtemissionCoeffR;
            vtn_dT = CONSTKoverQ*here->BJTtemissionCoeffR + vt*here->BJTtemissionCoeffR_dT;

            if(vbc >= -3*vtn) {
                evbc=exp(vbc/vtn);
                cbc=here->BJTBCtSatCur*(evbc-1);
                gbc=here->BJTBCtSatCur*evbc/vtn;
                cbc_dT=here->BJTBCtSatCur_dT*(evbc-1)
                       - here->BJTBCtSatCur*evbc*vbc*vtn_dT/(vtn*vtn);
            } else {
                arg=3*vtn/(vbc*CONSTe);
                arg = arg * arg * arg;
                cbc = -here->BJTBCtSatCur*(1+arg);
                gbc = here->BJTBCtSatCur*3*arg/vbc;
                cbc_dT = -here->BJTBCtSatCur_dT*(1+arg)
                         - here->BJTBCtSatCur*3*arg*vtn_dT/vtn;
            }
            if (here->BJTtBCleakCur == 0) {
                cbcn=0;
                gbcn=0;
                cbcn_dT=0;
            } else {
                if(vbc >= -3*vtc) {
                    evbcn=exp(vbc/vtc);
                    cbcn=here->BJTtBCleakCur*(evbcn-1);
                    gbcn=here->BJTtBCleakCur*evbcn/vtc;
                    cbcn_dT=here->BJTtBCleakCur_dT*(evbcn-1)
                            - here->BJTtBCleakCur*evbcn*vbc*vtc_dT/(vtc*vtc);
                } else {
                    arg=3*vtc/(vbc*CONSTe);
                    arg = arg * arg * arg;
                    cbcn = -here->BJTtBCleakCur*(1+arg);
                    gbcn = here->BJTtBCleakCur*3*arg/vbc;
                    cbcn_dT = -here->BJTtBCleakCur_dT*(1+arg)
                              - here->BJTtBCleakCur*3*arg*vtc_dT/vtc;
                }
            }
            gbcn+=ckt->CKTgmin;
            cbcn+=ckt->CKTgmin*vbc;

            if (model->BJTsubSatCurGiven) {
                vts=vt*here->BJTtemissionCoeffS;
                vts_dT = CONSTKoverQ*here->BJTtemissionCoeffS + vt*here->BJTtemissionCoeffS_dT;
                if(vsub <= -3*vts) {
                    arg=3*vts/(vsub*CONSTe);
                    arg = arg * arg * arg;
                    gdsub = here->BJTtSubSatCur*3*arg/vsub+ckt->CKTgmin;
                    cdsub = -here->BJTtSubSatCur*(1+arg)+ckt->CKTgmin*vsub;
                    cdsub_dT = -here->BJTtSubSatCur_dT*(1+arg)
                               - here->BJTtSubSatCur*3*arg*vts_dT/vts;
                } else {
                    evsub = exp(MIN(MAX_EXP_ARG,vsub/vts));
                    gdsub = here->BJTtSubSatCur*evsub/vts + ckt->CKTgmin;
                    cdsub = here->BJTtSubSatCur*(evsub-1) + ckt->CKTgmin*vsub;
                    cdsub_dT = here->BJTtSubSatCur_dT*(evsub-1);
                    if (vsub/vts < MAX_EXP_ARG)
                        cdsub_dT -= here->BJTtSubSatCur*evsub*vsub*vts_dT/(vts*vts);
                }
            } else {
                gdsub = ckt->CKTgmin;
                cdsub = ckt->CKTgmin*vsub;
            }
            /*
             *   Kull's Quasi-Saturation model
             */
            if (model->BJTintCollResistGiven) {
                /* The epi charges depend on vbc and vbcx only, so they are
                   evaluated for both signs of vrci (as in PSpice and VBIC).
                   Setting them to zero for vrci <= 0 made the charge jump by
                   about QCO when vrci crossed zero, and the transient failed
                   with "timestep too small".
                   PSpice form: Q = QCO*(K(v) - 1 - GAMMA/2), which is about
                   zero at zero bias. */
                double Kbci,Kbci_Vbci,Kbcx,Kbcx_Vbcx,Q0;
                double Kbci_dT, Kbcx_dT;
                Kbci = sqrt(1+here->BJTtepiDoping*exp(vbc/vt));
                Kbci_Vbci = here->BJTtepiDoping*exp(vbc/vt)/(2*vt*Kbci);
                Kbcx = sqrt(1+here->BJTtepiDoping*exp(vbcx/vt));
                Kbcx_Vbcx = here->BJTtepiDoping*exp(vbcx/vt)/(2*vt*Kbcx);
                /* d/dT of gamma(T)*exp(v/vt(T)) */
                Kbci_dT = exp(vbc/vt)*(here->BJTtepiDoping_dT
                          - here->BJTtepiDoping*vbc*CONSTKoverQ/(vt*vt))/(2*Kbci);
                Kbcx_dT = exp(vbcx/vt)*(here->BJTtepiDoping_dT
                          - here->BJTtepiDoping*vbcx*CONSTKoverQ/(vt*vt))/(2*Kbcx);

                double qco = model->BJTepiCharge
                             * ((model->BJTsubs == VERTICAL)
                                ? here->BJTareab : here->BJTareac);

                Q0 = 1+here->BJTtepiDoping/2;
                Qbci = qco*(Kbci-Q0);
                Qbci_Vbci = qco*Kbci_Vbci;
                Qbcx = qco*(Kbcx-Q0);
                Qbcx_Vbcx = qco*Kbcx_Vbcx;
                *(ckt->CKTstate0 + here->BJTqbcx) = Qbcx;
                here->BJTcapbcx = Qbcx_Vbcx;

                if (vrci > 0.) {
                    double rKp1,rKp1_Vbci,rKp1_Vbcx,xvar1,xvar1_Vbci,xvar1_Vbcx;
                    double Vcorr,Vcorr_Vbci,Vcorr_Vbcx,Iohm,Iohm_Vrci,Iohm_Vbci,Iohm_Vbcx;
                    double quot,quot_Vrci;

                    rKp1 = (1+Kbci)/(1+Kbcx);
                    rKp1_Vbci = Kbci_Vbci/(1+Kbcx);
                    rKp1_Vbcx = -(1+Kbci)*Kbcx_Vbcx/((Kbcx+1)*(Kbcx+1));
                    xvar1 = log(rKp1);
                    xvar1_Vbci = rKp1_Vbci/rKp1;
                    xvar1_Vbcx = rKp1_Vbcx/rKp1;

                    Vcorr = vt*(Kbci - Kbcx - xvar1);
                    Vcorr_Vbci = vt*(Kbci_Vbci - xvar1_Vbci);
                    Vcorr_Vbcx = vt*(-Kbcx_Vbcx - xvar1_Vbcx);

                    Iohm = (vrci+Vcorr)/here->BJTtintCollResist;
                    Iohm_Vrci = 1/here->BJTtintCollResist;
                    Iohm_Vbci = Vcorr_Vbci/here->BJTtintCollResist;
                    Iohm_Vbcx = Vcorr_Vbcx/here->BJTtintCollResist;

                    /* equivalent form, but without a division by VO */
                    quot = fabs(vrci)+here->BJTtepiSatVoltage;
                    if (vrci > 0.)
                        quot_Vrci = 1.0;
                    else if (vrci < 0.)
                        quot_Vrci = -1.0;
                    else
                        quot_Vrci = 0.0;

                    Irci = here->BJTtepiSatVoltage*Iohm/quot + ckt->CKTgmin*vrci;
                    Irci_Vrci = here->BJTtepiSatVoltage*(Iohm_Vrci/quot
                                - Iohm*quot_Vrci/(quot*quot)) + ckt->CKTgmin;
                    Irci_Vbci = here->BJTtepiSatVoltage*Iohm_Vbci/quot;
                    Irci_Vbcx = here->BJTtepiSatVoltage*Iohm_Vbcx/quot;

                    {   /* temperature derivative */
                        double xvar1_dT, Vcorr_dT, Iohm_dT;
                        xvar1_dT = Kbci_dT/(1+Kbci) - Kbcx_dT/(1+Kbcx);
                        Vcorr_dT = CONSTKoverQ*(Kbci - Kbcx - xvar1)
                                   + vt*(Kbci_dT - Kbcx_dT - xvar1_dT);
                        Iohm_dT = (Vcorr_dT - Iohm*here->BJTtintCollResist_dT)
                                  /here->BJTtintCollResist;
                        Irci_dT = (here->BJTtepiSatVoltage_dT*Iohm
                                   + here->BJTtepiSatVoltage*Iohm_dT)/quot
                                  - here->BJTtepiSatVoltage*Iohm
                                    *here->BJTtepiSatVoltage_dT/(quot*quot);
                    }
                } else {
                    Irci = vrci/here->BJTtintCollResist + ckt->CKTgmin*vrci;
                    Irci_Vrci = 1/here->BJTtintCollResist + ckt->CKTgmin;
                    Irci_Vbci = 0.0;
                    Irci_Vbcx = 0.0;
                    Irci_dT = -vrci*here->BJTtintCollResist_dT
                              /(here->BJTtintCollResist*here->BJTtintCollResist);
                }
            }
            /*
             *   determine base charge terms
             */
            q1=1/(1-here->BJTtinvEarlyVoltF*vbc-here->BJTtinvEarlyVoltR*vbe);
            q1_dT=q1*q1*(here->BJTtinvEarlyVoltF_dT*vbc+here->BJTtinvEarlyVoltR_dT*vbe);
            if(here->BJTtinvRollOffF == 0 && here->BJTtinvRollOffR == 0) {
                qb=q1;
                qb_dT=q1_dT;
                dqbdve=q1*qb*here->BJTtinvEarlyVoltR;
                dqbdvc=q1*qb*here->BJTtinvEarlyVoltF;
            } else {
                q2=here->BJTtinvRollOffF*cbe+here->BJTtinvRollOffR*cbc;
                arg=MAX(0,1+4*q2);
                sqarg=1;
                if(!model->BJTnkfGiven) {
                    if(arg != 0) sqarg=sqrt(arg);
                } else {
                    if(arg != 0) sqarg=pow(arg,model->BJTnkf);
                }
                qb=q1*(1+sqarg)/2;
                {   /* temperature derivative */
                    double q2_dT, sqarg_dT = 0.0;
                    q2_dT = here->BJTtinvRollOffF_dT*cbe + here->BJTtinvRollOffF*cbe_dT
                          + here->BJTtinvRollOffR_dT*cbc + here->BJTtinvRollOffR*cbc_dT;
                    if (arg != 0) {
                        if(!model->BJTnkfGiven)
                            sqarg_dT = 4*q2_dT/(2*sqarg);
                        else
                            sqarg_dT = 4*q2_dT*model->BJTnkf*sqarg/arg;
                    }
                    qb_dT = q1_dT*(1+sqarg)/2 + q1*sqarg_dT/2;
                }
                if(!model->BJTnkfGiven) {
                    dqbdve=q1*(qb*here->BJTtinvEarlyVoltR+here->BJTtinvRollOffF*gbe/sqarg);
                    dqbdvc=q1*(qb*here->BJTtinvEarlyVoltF+here->BJTtinvRollOffR*gbc/sqarg);
                } else {
                    dqbdve=q1*(qb*here->BJTtinvEarlyVoltR+here->BJTtinvRollOffF*gbe*2*sqarg*model->BJTnkf/arg);
                    dqbdvc=q1*(qb*here->BJTtinvEarlyVoltF+here->BJTtinvRollOffR*gbc*2*sqarg*model->BJTnkf/arg);
                }
            }
            /*
             *   weil's approx. for excess phase applied with backward-
             *   euler integration
             */
            cc=0;
            cex=cbe;
            gex=gbe;
            cex_dT=cbe_dT;
            if(ckt->CKTmode & (MODETRAN | MODEAC) && model->BJTexcessPhaseFactor != 0) {
                arg1=ckt->CKTdelta/model->BJTexcessPhaseFactor;
                arg2=3*arg1;
                arg1=arg2*arg1;
                denom=1+arg1+arg2;
                arg3=arg1/denom;
                if(ckt->CKTmode & MODEINITTRAN) {
                    *(ckt->CKTstate1 + here->BJTcexbc)=cbe/qb;
                    *(ckt->CKTstate2 + here->BJTcexbc)=
                            *(ckt->CKTstate1 + here->BJTcexbc);
                }
                cc=(*(ckt->CKTstate1 + here->BJTcexbc)*(1+ckt->CKTdelta/
                        ckt->CKTdeltaOld[1]+arg2)-
                        *(ckt->CKTstate2 + here->BJTcexbc)*ckt->CKTdelta/
                        ckt->CKTdeltaOld[1])/denom;
                cex=cbe*arg3;
                gex=gbe*arg3;
                cex_dT=cbe_dT*arg3;
                *(ckt->CKTstate0 + here->BJTcexbc)=cc+cex/qb;
            }
            /*
             *   determine dc incremental conductances
             */
            cc=cc+(cex-cbc)/qb-cbc/here->BJTtBetaR-cbcn;
            cb=cbe/here->BJTtBetaF+cben+cbc/here->BJTtBetaR+cbcn;
            cc_dT=(cex_dT-cbc_dT)/qb - (cex-cbc)*qb_dT/(qb*qb)
                  - cbc_dT/here->BJTtBetaR
                  + cbc*here->BJTtBetaR_dT/(here->BJTtBetaR*here->BJTtBetaR)
                  - cbcn_dT;
            cb_dT=cbe_dT/here->BJTtBetaF
                  - cbe*here->BJTtBetaF_dT/(here->BJTtBetaF*here->BJTtBetaF)
                  + cben_dT + cbc_dT/here->BJTtBetaR
                  - cbc*here->BJTtBetaR_dT/(here->BJTtBetaR*here->BJTtBetaR)
                  + cbcn_dT;
            gx=here->BJTtminBaseResist+rbpi/qb;
            /* gx holds the base resistance here, gx_dT its derivative */
            gx_dT=here->BJTtminBaseResist_dT
                  + (here->BJTtbaseResist_dT-here->BJTtminBaseResist_dT)/qb
                  - rbpi*qb_dT/(qb*qb);
            if(here->BJTtbaseCurrentHalfResist != 0) {
                double a_dT = 0.0;
                if (cb/here->BJTtbaseCurrentHalfResist > 1e-9)
                    a_dT = (cb_dT - cb*here->BJTtbaseCurrentHalfResist_dT
                            /here->BJTtbaseCurrentHalfResist)
                           /here->BJTtbaseCurrentHalfResist;
                arg1=MAX(cb/here->BJTtbaseCurrentHalfResist,1e-9);
                {   /* z(a), f(z) = (tan z - z)/(z tan^2 z) and derivatives */
                    double sq = sqrt(1+14.59025*arg1), sa = sqrt(arg1);
                    double z = (-1+sq)/2.4317/sa;
                    double z_a = (14.59025/(2*sq)*sa - (sq-1)/(2*sa))/(2.4317*arg1);
                    double t = tan(z), t2 = t*t;
                    double f = (t-z)/(z*t2);
                    double f_z = (t2*z*t2 - (t-z)*(t2 + 2*z*t*(1+t2)))
                                 /(z*t2*z*t2);
                    gx_dT = here->BJTtminBaseResist_dT
                            + 3*(here->BJTtbaseResist_dT-here->BJTtminBaseResist_dT)*f
                            + 3*rbpi*f_z*z_a*a_dT;
                }
                arg2=(-1+sqrt(1+14.59025*arg1))/2.4317/sqrt(arg1);
                arg1=tan(arg2);
                gx=here->BJTtminBaseResist+3*rbpi*(arg1-arg2)/arg2/arg1/arg1;
            }
            if(gx != 0) {
                gx=1/gx;
                gx_dT=-gx*gx*gx_dT;
            } else {
                gx_dT=0.0;
            }
            gpi=gbe/here->BJTtBetaF+gben;
            gmu=gbc/here->BJTtBetaR+gbcn;
            go=(gbc+(cex-cbc)*dqbdvc/qb)/qb;
            gm=(gex-(cex-cbc)*dqbdve/qb)/qb-go;

            if (selfheat) {
                /*
                 * dissipated power: sum of current*voltage of all resistive
                 * branches (dc values, before the capacitor currents are
                 * added), its derivatives with respect to the branch
                 * voltages and to the temperature
                 */
                double vce = vbe - vbc;
                double vbb = *(ckt->CKTrhsOld+here->BJTbaseNode)
                           - *(ckt->CKTrhsOld+here->BJTbasePrimeNode);
                double vccx = *(ckt->CKTrhsOld+here->BJTcolNode)
                            - *(ckt->CKTrhsOld+here->BJTcollCXNode);
                double vee = *(ckt->CKTrhsOld+here->BJTemitPrimeNode)
                           - *(ckt->CKTrhsOld+here->BJTemitNode);
                double gc = here->BJTtcollectorConduct;
                double ge = here->BJTtemitterConduct;
                double P, P_T;

                P = cc*vce + cb*vbe + cdsub*vsub
                    + gx*vbb*vbb + gc*vccx*vccx + ge*vee*vee;
                P_T = cc_dT*vce + cb_dT*vbe + cdsub_dT*vsub
                    + gx_dT*vbb*vbb + here->BJTtcollectorConduct_dT*vccx*vccx
                    + here->BJTtemitterConduct_dT*vee*vee;
                here->BJTdPdVbe  = (gm+go)*vce + cc + gpi*vbe + cb;
                here->BJTdPdVbc  = -(go+gmu)*vce - cc + gmu*vbe;
                here->BJTdPdVbcx = 0.0;
                here->BJTdPdVrci = 0.0;
                here->BJTdPdVsub = gdsub*vsub + cdsub;
                here->BJTdPdVbb  = 2*gx*vbb;
                here->BJTdPdVccx = 2*gc*vccx;
                here->BJTdPdVee  = 2*ge*vee;
                if (model->BJTintCollResistGiven) {
                    P   += Irci*vrci;
                    P_T += Irci_dT*vrci;
                    here->BJTdPdVrci = Irci_Vrci*vrci + Irci;
                    here->BJTdPdVbc += Irci_Vbci*vrci;
                    here->BJTdPdVbcx = Irci_Vbcx*vrci;
                }
                here->BJTpdiss  = P;
                here->BJTdPdT   = P_T;
                here->BJTdIc_dT = cc_dT;
                here->BJTdIb_dT = cb_dT;
                here->BJTdIsub_dT = cdsub_dT;
                here->BJTdIrci_dT = Irci_dT;
                here->BJTdgx_dT = gx_dT;
                here->BJTdIrb_dT = gx_dT*vbb;
                here->BJTdIrc_dT = here->BJTtcollectorConduct_dT*vccx;
                here->BJTdIre_dT = here->BJTtemitterConduct_dT*vee;
            }
            if( (ckt->CKTmode & (MODEDCTRANCURVE | MODETRAN | MODEAC)) ||
                    ((ckt->CKTmode & MODETRANOP) && (ckt->CKTmode & MODEUIC)) ||
                    (ckt->CKTmode & MODEINITSMSIG)) {
                /*
                 *   charge storage elements
                 */
                tf=here->BJTttransitTimeF;
                tr=here->BJTttransitTimeR;
                czbe=here->BJTtBEcap;
                pe=here->BJTtBEpot;
                xme=here->BJTtjunctionExpBE;
                cdis=model->BJTbaseFractionBCcap;
                ctot=here->BJTtBCcap;
                czbc=ctot*cdis;
                czbx=ctot-czbc;
                pc=here->BJTtBCpot;
                xmc=here->BJTtjunctionExpBC;
                fcpe=here->BJTtDepCap;
                czsub=here->BJTtSubcap;
                ps=here->BJTtSubpot;
                xms=here->BJTtjunctionExpSub;
                xtf=model->BJTtransitTimeBiasCoeffF;
                ovtf=model->BJTtransitTimeVBCFactor;
                xjtf=here->BJTttransitTimeHighCurrentF;
                if(tf != 0 && vbe >0) {
                    argtf=0;
                    arg2=0;
                    arg3=0;
                    if(xtf != 0){
                        argtf=xtf;
                        if(ovtf != 0) {
                            argtf=argtf*exp(vbc*ovtf);
                        }
                        arg2=argtf;
                        if(xjtf != 0) {
                            temp=cbe/(cbe+xjtf);
                            argtf=argtf*temp*temp;
                            arg2=argtf*(3-temp-temp);
                        }
                        arg3=cbe*argtf*ovtf;
                    }
                    cbe=cbe*(1+argtf)/qb;
                    gbe=(gbe*(1+arg2)-cbe*dqbdve)/qb;
                    geqcb=tf*(arg3-cbe*dqbdvc)/qb;
                }
                if (vbe < fcpe) {
                    arg=1-vbe/pe;
                    sarg=exp(-xme*log(arg));
                    *(ckt->CKTstate0 + here->BJTqbe)=tf*cbe+pe*czbe*
                            (1-arg*sarg)/(1-xme);
                    capbe=tf*gbe+czbe*sarg;
                } else {
                    f1=here->BJTtf1;
                    f2=here->BJTtf2;
                    f3=here->BJTtf3;
                    czbef2=czbe/f2;
                    *(ckt->CKTstate0 + here->BJTqbe) = tf*cbe+czbe*f1+czbef2*
                            (f3*(vbe-fcpe) +(xme/(pe+pe))*(vbe*vbe-fcpe*fcpe));
                    capbe=tf*gbe+czbef2*(f3+xme*vbe/pe);
                }
                fcpc=here->BJTtf4;
                f1=here->BJTtf5;
                f2=here->BJTtf6;
                f3=here->BJTtf7;
                if (vbc < fcpc) {
                    arg=1-vbc/pc;
                    sarg=exp(-xmc*log(arg));
                    *(ckt->CKTstate0 + here->BJTqbc) = tr*cbc+pc*czbc*(
                            1-arg*sarg)/(1-xmc);
                    capbc=tr*gbc+czbc*sarg;
                } else {
                    czbcf2=czbc/f2;
                    *(ckt->CKTstate0 + here->BJTqbc) = tr*cbc+czbc*f1+czbcf2*
                            (f3*(vbc-fcpc) +(xmc/(pc+pc))*(vbc*vbc-fcpc*fcpc));
                    capbc=tr*gbc+czbcf2*(f3+xmc*vbc/pc);
                }
                if(vbx < fcpc) {
                    arg=1-vbx/pc;
                    sarg=exp(-xmc*log(arg));
                    *(ckt->CKTstate0 + here->BJTqbx)=
                        pc*czbx* (1-arg*sarg)/(1-xmc);
                    capbx=czbx*sarg;
                } else {
                    czbxf2=czbx/f2;
                    *(ckt->CKTstate0 + here->BJTqbx)=czbx*f1+czbxf2*
                            (f3*(vbx-fcpc)+(xmc/(pc+pc))*(vbx*vbx-fcpc*fcpc));
                    capbx=czbxf2*(f3+xmc*vbx/pc);
                }
                if(vsub < 0){
                    arg=1-vsub/ps;
                    sarg=exp(-xms*log(arg));
                    *(ckt->CKTstate0 + here->BJTqsub) = ps*czsub*(1-arg*sarg)/
                            (1-xms);
                    capsub=czsub*sarg;
                } else {
                    *(ckt->CKTstate0 + here->BJTqsub) = vsub*czsub*(1+xms*vsub/
                            (2*ps));
                    capsub=czsub*(1+xms*vsub/ps);
                }
                here->BJTcapbe = capbe;
                here->BJTcapbc = capbc;
                if (model->BJTintCollResistGiven) {
                    *(ckt->CKTstate0 + here->BJTqbc) += Qbci;
                    here->BJTcapbc += Qbci_Vbci;
                    capbc += Qbci_Vbci;
                }
                here->BJTcapsub = capsub;
                here->BJTcapbx = capbx;

                /*
                 *   store small-signal parameters
                 */
                if ( (!(ckt->CKTmode & MODETRANOP))||
                        (!(ckt->CKTmode & MODEUIC)) ) {
                    if(ckt->CKTmode & MODEINITSMSIG) {
                    /* the cq* slots carry capacitances (not currents) to
                       bjtacld.c / bjtpzld.c; in transient they hold the
                       capacitor currents written by NIintegrate below */
                        *(ckt->CKTstate0 + here->BJTcqbe) = capbe;
                        *(ckt->CKTstate0 + here->BJTcqbc) = capbc;
                        *(ckt->CKTstate0 + here->BJTcqsub) = capsub;
                        *(ckt->CKTstate0 + here->BJTcqbx) = capbx;
                        *(ckt->CKTstate0 + here->BJTcexbc) = geqcb;
                        *(ckt->CKTstate0 + here->BJTcqbcx) = Qbcx_Vbcx;
                        if(SenCond){
                            *(ckt->CKTstate0 + here->BJTcc) = cc;
                            *(ckt->CKTstate0 + here->BJTcb) = cb;
                            *(ckt->CKTstate0 + here->BJTgpi) = gpi;
                            *(ckt->CKTstate0 + here->BJTgmu) = gmu;
                            *(ckt->CKTstate0 + here->BJTgm) = gm;
                            *(ckt->CKTstate0 + here->BJTgo) = go;
                            *(ckt->CKTstate0 + here->BJTgx) = gx;
                            *(ckt->CKTstate0 + here->BJTirci_Vrci) = Irci_Vrci;
                            *(ckt->CKTstate0 + here->BJTirci_Vbci) = Irci_Vbci;
                            *(ckt->CKTstate0 + here->BJTirci_Vbcx) = Irci_Vbcx;
                            *(ckt->CKTstate0 + here->BJTgcsub) = gcsub;
                            *(ckt->CKTstate0 + here->BJTgeqbx) = geqbx;
                        }
#ifdef SENSDEBUG
                        printf("storing small signal parameters for op\n");
                        printf("capbe = %.7e ,capbc = %.7e\n",capbe,capbc);
                        printf("capsub = %.7e ,capbx = %.7e\n",capsub,capbx);
                        printf("geqcb = %.7e ,gpi = %.7e\n",geqcb,gpi);
                        printf("gmu = %.7e ,gm = %.7e\n",gmu,gm);
                        printf("go = %.7e ,gx = %.7e\n",go,gx);
                        printf("gcsub = %.7e ,geqbx = %.7e\n",gcsub,geqbx);
                        printf("cc = %.7e ,cb = %.7e\n",cc,cb);
#endif /* SENSDEBUG */
                        continue; /* go to 1000 */
                    }
                    /*
                     *   transient analysis
                     */
                    if(SenCond && ckt->CKTsenInfo->SENmode == TRANSEN){
                        *(ckt->CKTstate0 + here->BJTcc) = cc;
                        *(ckt->CKTstate0 + here->BJTcb) = cb;
                        *(ckt->CKTstate0 + here->BJTgx) = gx;
                        continue;
                    }

                    if(ckt->CKTmode & MODEINITTRAN) {
                        *(ckt->CKTstate1 + here->BJTqbe) =
                                *(ckt->CKTstate0 + here->BJTqbe) ;
                        *(ckt->CKTstate1 + here->BJTqbc) =
                                *(ckt->CKTstate0 + here->BJTqbc) ;
                        *(ckt->CKTstate1 + here->BJTqbx) =
                                *(ckt->CKTstate0 + here->BJTqbx) ;
                        *(ckt->CKTstate1 + here->BJTqsub) =
                                *(ckt->CKTstate0 + here->BJTqsub) ;
                        *(ckt->CKTstate1 + here->BJTqbcx) =
                                *(ckt->CKTstate0 + here->BJTqbcx) ;
                    }
                    /* no integration, if dc sweep, but keep evaluating capacitances */
                    if (!(ckt->CKTmode & MODEDCTRANCURVE)) {
                        error = NIintegrate(ckt, &geq, &ceq, capbe, here->BJTqbe);
                        if (error) return(error);
                        geqcb = geqcb * ckt->CKTag[0];
                        gpi = gpi + geq;
                        cb = cb + *(ckt->CKTstate0 + here->BJTcqbe);
                        error = NIintegrate(ckt, &geq, &ceq, capbc, here->BJTqbc);
                        if (error) return(error);
                        gmu = gmu + geq;
                        cb = cb + *(ckt->CKTstate0 + here->BJTcqbc);
                        cc = cc - *(ckt->CKTstate0 + here->BJTcqbc);
                        if (model->BJTintCollResistGiven) {
                            error = NIintegrate(ckt, &geq, &ceq, Qbcx_Vbcx, here->BJTqbcx);
                            if (error) return(error);
                            gbcx = geq;
                            cbcx = *(ckt->CKTstate0 + here->BJTcqbcx);
                        }
                    } else {
                        /* dc sweep: no time derivative, hence no transcapacitance */
                        geqcb = 0.0;
                    }
                    if(ckt->CKTmode & MODEINITTRAN) {
                        *(ckt->CKTstate1 + here->BJTcqbe) =
                                *(ckt->CKTstate0 + here->BJTcqbe);
                        *(ckt->CKTstate1 + here->BJTcqbc) =
                                *(ckt->CKTstate0 + here->BJTcqbc);
                        *(ckt->CKTstate1 + here->BJTcqbcx) =
                                *(ckt->CKTstate0 + here->BJTcqbcx);
                    }
                }
            }

            if(SenCond) goto next2;

            /*
             *   check convergence
             */
            if ( (!(ckt->CKTmode & MODEINITFIX))||(!(here->BJToff))) {
                if (icheck == 1) {
                    ckt->CKTnoncon++;
                    ckt->CKTtroubleElt = (GENinstance *) here;
                }
            }

            /*
             *      charge storage for c-s and b-x junctions
             */
            if(ckt->CKTmode & (MODETRAN | MODEAC)) {
                error = NIintegrate(ckt,&gcsub,&ceq,capsub,here->BJTqsub);
                if(error) return(error);
                error = NIintegrate(ckt,&geqbx,&ceq,capbx,here->BJTqbx);
                if(error) return(error);
                if(ckt->CKTmode & MODEINITTRAN) {
                    *(ckt->CKTstate1 + here->BJTcqbx) =
                            *(ckt->CKTstate0 + here->BJTcqbx);
                    *(ckt->CKTstate1 + here->BJTcqsub) =
                            *(ckt->CKTstate0 + here->BJTcqsub);
                }
            }
            /*
             *      thermal capacitance
             */
            if (selfheat && (ckt->CKTmode & MODETRAN)) {
                *(ckt->CKTstate0 + here->BJTqth) = model->BJTcth0 * delTemp;
                if(ckt->CKTmode & MODEINITTRAN) {
                    *(ckt->CKTstate1 + here->BJTqth) =
                            *(ckt->CKTstate0 + here->BJTqth);
                }
                error = NIintegrate(ckt,&gcth,&ceqqth,model->BJTcth0,here->BJTqth);
                if(error) return(error);
                if(ckt->CKTmode & MODEINITTRAN) {
                    *(ckt->CKTstate1 + here->BJTcqth) =
                            *(ckt->CKTstate0 + here->BJTcqth);
                }
            }
next2:
            *(ckt->CKTstate0 + here->BJTvbe) = vbe;
            *(ckt->CKTstate0 + here->BJTvbc) = vbc;
            *(ckt->CKTstate0 + here->BJTvbcx) = vbcx;
            *(ckt->CKTstate0 + here->BJTvbx) = vbx;
            *(ckt->CKTstate0 + here->BJTvrci) = vrci;
            *(ckt->CKTstate0 + here->BJTcc) = cc;
            *(ckt->CKTstate0 + here->BJTcb) = cb;
            *(ckt->CKTstate0 + here->BJTgpi) = gpi;
            *(ckt->CKTstate0 + here->BJTgmu) = gmu;
            *(ckt->CKTstate0 + here->BJTgm) = gm;
            *(ckt->CKTstate0 + here->BJTgo) = go;
            *(ckt->CKTstate0 + here->BJTgx) = gx;
            *(ckt->CKTstate0 + here->BJTgeqcb) = geqcb;
            *(ckt->CKTstate0 + here->BJTgcsub) = gcsub;
            *(ckt->CKTstate0 + here->BJTgbcx) = gbcx;
            *(ckt->CKTstate0 + here->BJTgeqbx) = geqbx;
            *(ckt->CKTstate0 + here->BJTvsub) = vsub;
            *(ckt->CKTstate0 + here->BJTgdsub) = gdsub;
            *(ckt->CKTstate0 + here->BJTcdsub) = cdsub;
            *(ckt->CKTstate0 + here->BJTirci)      = Irci;
            *(ckt->CKTstate0 + here->BJTirci_Vrci) = Irci_Vrci;
            *(ckt->CKTstate0 + here->BJTirci_Vbci) = Irci_Vbci;
            *(ckt->CKTstate0 + here->BJTirci_Vbcx) = Irci_Vbcx;
            *(ckt->CKTstate0 + here->BJTdeltemp) = delTemp;

            /* Do not load the Jacobian and the rhs if
               perturbation is being carried out */

            if(SenCond)continue;
#ifndef NOBYPASS
load:
#endif
            /*
             *  load current excitation vector
             */
            geqsub = gcsub + gdsub;
            ceqsub=ttype *
                    (*(ckt->CKTstate0 + here->BJTcqsub) + cdsub - vsub*geqsub);
            ceqbx=model->BJTtype * (*(ckt->CKTstate0 + here->BJTcqbx) -
                    vbx * geqbx);
            ceqbe=model->BJTtype * (cc + cb - vbe * (gm + go + gpi) + vbc *
                    (go - geqcb));
            ceqbc=model->BJTtype * (-cc + vbe * (gm + go) - vbc * (gmu + go));

            *(ckt->CKTrhs + here->BJTbaseNode) +=  m * (-ceqbx);
            *(ckt->CKTrhs + here->BJTcolPrimeNode) +=
                    m * (ceqbx+ceqbc);
            *(ckt->CKTrhs + here->BJTsubstConNode) += m * ceqsub;
            *(ckt->CKTrhs + here->BJTbasePrimeNode) +=
                    m * (-ceqbe-ceqbc);
            *(ckt->CKTrhs + here->BJTemitPrimeNode) += m * (ceqbe);
            *(ckt->CKTrhs + here->BJTsubstNode) += m * (-ceqsub);

            /*
             *  load y matrix
             */
            *(here->BJTcolColPtr) +=  m * (here->BJTtcollectorConduct);
            *(here->BJTbaseBasePtr) +=  m * (gx+geqbx);
            *(here->BJTemitEmitPtr) += m * (here->BJTtemitterConduct);
            *(here->BJTcolPrimeColPrimePtr) += m * (gmu+go+geqbx);
            *(here->BJTcollCXcollCXPtr) += m * (here->BJTtcollectorConduct);
            *(here->BJTsubstConSubstConPtr) += m * (geqsub);
            *(here->BJTbasePrimeBasePrimePtr) += m * (gx +gpi+gmu+geqcb);
            *(here->BJTemitPrimeEmitPrimePtr) += m * (gpi+here->BJTtemitterConduct+gm+go);
            *(here->BJTcollCollCXPtr) += m * (-here->BJTtcollectorConduct);
            *(here->BJTbaseBasePrimePtr) += m * (-gx);
            *(here->BJTemitEmitPrimePtr) += m * (-here->BJTtemitterConduct);
            *(here->BJTcollCXCollPtr) += m * (-here->BJTtcollectorConduct);
            *(here->BJTcolPrimeBasePrimePtr) += m * (-gmu+gm);
            *(here->BJTcolPrimeEmitPrimePtr) += m * (-gm-go);
            *(here->BJTbasePrimeBasePtr) += m * (-gx);
            *(here->BJTbasePrimeColPrimePtr) += m * (-gmu-geqcb);
            *(here->BJTbasePrimeEmitPrimePtr) += m * (-gpi);
            *(here->BJTemitPrimeEmitPtr) += m * (-here->BJTtemitterConduct);
            *(here->BJTemitPrimeColPrimePtr) += m * (-go+geqcb);
            *(here->BJTemitPrimeBasePrimePtr) += m * (-gpi-gm-geqcb);
            *(here->BJTsubstSubstPtr) += m * (geqsub);
            *(here->BJTsubstConSubstPtr) += m * (-geqsub);
            *(here->BJTsubstSubstConPtr) += m * (-geqsub);
            *(here->BJTbaseColPrimePtr) += m * (-geqbx);
            *(here->BJTcolPrimeBasePtr) += m * (-geqbx);
/*
c           Stamp element: Irci
*/
            if (model->BJTintCollResistGiven) {
                double rhs_current = model->BJTtype * m * (Irci 
                                 - Irci_Vrci*vrci - Irci_Vbci*vbc - Irci_Vbcx*vbcx);
                *(ckt->CKTrhs + here->BJTcollCXNode) += -rhs_current;
                *(here->BJTcollCXcollCXPtr)    += m *  Irci_Vrci;
                *(here->BJTcollCXColPrimePtr)  += m * -Irci_Vrci;
                *(here->BJTcollCXBasePrimePtr) += m *  Irci_Vbci;
                *(here->BJTcollCXColPrimePtr)  += m * -Irci_Vbci;
                *(here->BJTcollCXBasePrimePtr) += m *  Irci_Vbcx;
                *(here->BJTcollCXcollCXPtr)    += m * -Irci_Vbcx;
                *(ckt->CKTrhs + here->BJTcolPrimeNode) +=  rhs_current;
                *(here->BJTcolPrimeCollCXPtr)    += m * -Irci_Vrci;
                *(here->BJTcolPrimeColPrimePtr)  += m *  Irci_Vrci;
                *(here->BJTcolPrimeBasePrimePtr) += m * -Irci_Vbci;
                *(here->BJTcolPrimeColPrimePtr)  += m *  Irci_Vbci;
                *(here->BJTcolPrimeBasePrimePtr) += m * -Irci_Vbcx;
                *(here->BJTcolPrimeCollCXPtr)    += m *  Irci_Vbcx;

                double ceqbcx = model->BJTtype * (cbcx - vbcx * gbcx);
                *(ckt->CKTrhs + here->BJTbasePrimeNode) += m * (-ceqbcx);
                *(ckt->CKTrhs + here->BJTcollCXNode)    += m * ( ceqbcx);
                *(here->BJTbasePrimeBasePrimePtr)       += m *  gbcx;
                *(here->BJTcollCXcollCXPtr)             += m *  gbcx;
                *(here->BJTbasePrimeCollCXPtr)          += m * -gbcx;
                *(here->BJTcollCXBasePrimePtr)          += m * -gbcx;
            }

            /*
             *  self-heating
             */
            if (selfheat) {
                double dIc  = model->BJTtype * here->BJTdIc_dT;
                double dIb  = model->BJTtype * here->BJTdIb_dT;
                double dIs  = ttype * here->BJTdIsub_dT;
                double dIrb = here->BJTdIrb_dT;
                double dIrc = here->BJTdIrc_dT;
                double dIre = here->BJTdIre_dT;
                double vbb  = *(ckt->CKTrhsOld+here->BJTbaseNode)
                            - *(ckt->CKTrhsOld+here->BJTbasePrimeNode);
                double vccx = *(ckt->CKTrhsOld+here->BJTcolNode)
                            - *(ckt->CKTrhsOld+here->BJTcollCXNode);
                double vee  = *(ckt->CKTrhsOld+here->BJTemitPrimeNode)
                            - *(ckt->CKTrhsOld+here->BJTemitNode);

                /* Jacobian: thermal column, thermal row, gth - dP/dT */
                BJTthermalStamp(model, here);
                /* thermal capacitance */
                *(here->BJTtempTempPtr) += m * gcth;

                /* rhs, temperature dependence of the branch currents:
                   current leaving node a into the device, + dI/dT * dT */
                *(ckt->CKTrhs + here->BJTcolPrimeNode)  += m * dIc * delTemp;
                *(ckt->CKTrhs + here->BJTbasePrimeNode) += m * dIb * delTemp;
                *(ckt->CKTrhs + here->BJTemitPrimeNode) += m * (-dIc - dIb) * delTemp;
                *(ckt->CKTrhs + here->BJTsubstNode)     += m * dIs * delTemp;
                *(ckt->CKTrhs + here->BJTsubstConNode)  += m * -dIs * delTemp;
                *(ckt->CKTrhs + here->BJTbaseNode)      += m * dIrb * delTemp;
                *(ckt->CKTrhs + here->BJTbasePrimeNode) += m * -dIrb * delTemp;
                *(ckt->CKTrhs + here->BJTcolNode)       += m * dIrc * delTemp;
                *(ckt->CKTrhs + here->BJTcollCXNode)    += m * -dIrc * delTemp;
                *(ckt->CKTrhs + here->BJTemitPrimeNode) += m * dIre * delTemp;
                *(ckt->CKTrhs + here->BJTemitNode)      += m * -dIre * delTemp;
                if (model->BJTintCollResistGiven) {
                    double dIrci = model->BJTtype * here->BJTdIrci_dT;
                    *(ckt->CKTrhs + here->BJTcollCXNode)   += m * dIrci * delTemp;
                    *(ckt->CKTrhs + here->BJTcolPrimeNode) += m * -dIrci * delTemp;
                }
                /* thermal node: gth*dT + cth*d(dT)/dt - P(v,dT) = 0 */
                *(ckt->CKTrhs + here->BJTtempNode) += m * (here->BJTpdiss
                        - here->BJTdPdVbe*vbe - here->BJTdPdVbc*vbc
                        - here->BJTdPdVbcx*vbcx - here->BJTdPdVrci*vrci
                        - here->BJTdPdVsub*vsub - here->BJTdPdVbb*vbb
                        - here->BJTdPdVccx*vccx - here->BJTdPdVee*vee
                        - here->BJTdPdT*delTemp - ceqqth);
            }

        }
    }
    return(OK);
}


/*
 * Self-heating: the real part of the thermal entries of the Jacobian,
 * common to BJTload, BJTacLoad and BJTpzLoad. Uses the operating point
 * quantities stored by BJTload. The thermal capacitance and the rhs are
 * added by the callers.
 *  - thermal column: dI/dT of all branch currents
 *    (current leaving node a into the device)
 *  - thermal row: -dP/dV of the dissipated power, 1/RTH0 - dP/dT
 * rth0 and cth0 are per device, m devices in parallel.
 */
void
BJTthermalStamp(BJTmodel *model, BJTinstance *here)
{
    double m = here->BJTm;
    int type = model->BJTtype;
    int ttype = model->BJTtype * model->BJTsubs;
    double dIc  = type * here->BJTdIc_dT;
    double dIb  = type * here->BJTdIb_dT;
    double dIs  = ttype * here->BJTdIsub_dT;
    double dIrb = here->BJTdIrb_dT;
    double dIrc = here->BJTdIrc_dT;
    double dIre = here->BJTdIre_dT;
    double Abe  = here->BJTdPdVbe, Abc = here->BJTdPdVbc;
    double Abcx = here->BJTdPdVbcx, Arci = here->BJTdPdVrci;
    double Asub = here->BJTdPdVsub, Abb = here->BJTdPdVbb;
    double Accx = here->BJTdPdVccx, Aee = here->BJTdPdVee;

    /* thermal column */
    *(here->BJTcolPrimeTempPtr)  += m * dIc;
    *(here->BJTbasePrimeTempPtr) += m * dIb;
    *(here->BJTemitPrimeTempPtr) += m * (-dIc - dIb);
    *(here->BJTsubstTempPtr)     += m * dIs;
    *(here->BJTsubstConTempPtr)  += m * -dIs;
    *(here->BJTbaseTempPtr)      += m * dIrb;
    *(here->BJTbasePrimeTempPtr) += m * -dIrb;
    *(here->BJTcolTempPtr)       += m * dIrc;
    *(here->BJTcollCXTempPtr)    += m * -dIrc;
    *(here->BJTemitPrimeTempPtr) += m * dIre;
    *(here->BJTemitTempPtr)      += m * -dIre;
    if (model->BJTintCollResistGiven) {
        double dIrci = type * here->BJTdIrci_dT;
        *(here->BJTcollCXTempPtr)   += m * dIrci;
        *(here->BJTcolPrimeTempPtr) += m * -dIrci;
    }

    /* thermal row */
    *(here->BJTtempBasePrimePtr) += -m * (type*(Abe + Abc + Abcx) - Abb);
    *(here->BJTtempEmitPrimePtr) += -m * (-type*Abe + Aee);
    *(here->BJTtempColPrimePtr)  += -m * (-type*Abc - type*Arci);
    *(here->BJTtempCollCXPtr)    += -m * (-type*Abcx + type*Arci - Accx);
    *(here->BJTtempBasePtr)      += -m * Abb;
    *(here->BJTtempColPtr)       += -m * Accx;
    *(here->BJTtempEmitPtr)      += -m * (-Aee);
    *(here->BJTtempSubstPtr)     += -m * ttype * Asub;
    *(here->BJTtempSubstConPtr)  += -m * (-ttype * Asub);
    *(here->BJTtempTempPtr)      += m * (1/model->BJTrth0 - here->BJTdPdT);
}
