/**********
Copyright 2013 Dietmar Warning. All rights reserved.
Author:   2013 Dietmar Warning
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bjtdefs.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"
#include "ngspice/cpdefs.h"


int
BJTsoaCheck(CKTcircuit *ckt, GENmodel *inModel)
{
    BJTmodel *model = (BJTmodel *) inModel;
    BJTinstance *here;
    double vbe, vbc, vce;    /* actual bjt voltages */
    double pd;
    double ic, ib;           /* actual bjt currents */
    int maxwarns;
    static int warns_vbe = 0, warns_vbc = 0, warns_vce = 0;
    static int warns_pd = 0, warns_ic = 0, warns_ib = 0;
    static int warns_te = 0;


    if (!ckt) {
        warns_vbe = 0;
        warns_vbc = 0;
        warns_vce = 0;
        warns_pd = 0;
        warns_ic = 0;
        warns_ib = 0;
        warns_te = 0;
        return OK;
    }

    maxwarns = ckt->CKTsoaMaxWarns;

    for (; model; model = BJTnextModel(model)) {

        for (here = BJTinstances(model); here; here = BJTnextInstance(here)) {

            vbe = fabs(ckt->CKTrhsOld[here->BJTbaseNode] -
                ckt->CKTrhsOld[here->BJTemitNode]);
            vbc = fabs(ckt->CKTrhsOld[here->BJTbaseNode] -
                ckt->CKTrhsOld[here->BJTcolNode]);
            vce = fabs(ckt->CKTrhsOld[here->BJTcolNode] -
                ckt->CKTrhsOld[here->BJTemitNode]);

            if (vbe > model->BJTvbeMax)
                if (warns_vbe < maxwarns) {
                    soa_printf(ckt, (GENinstance*)here,
                        "|Vbe|=%g has exceeded Vbe_max=%g\n",
                        vbe, model->BJTvbeMax);
                    warns_vbe++;
                }

            if (vbc > model->BJTvbcMax)
                if (warns_vbc < maxwarns) {
                    soa_printf(ckt, (GENinstance*)here,
                        "|Vbc|=%g has exceeded Vbc_max=%g\n",
                        vbc, model->BJTvbcMax);
                    warns_vbc++;
                }

            if (vce > model->BJTvceMax)
                if (warns_vce < maxwarns) {
                    soa_printf(ckt, (GENinstance*)here,
                        "|Vce|=%g has exceeded Vce_max=%g\n",
                        vce, model->BJTvceMax);
                    warns_vce++;
                }

            ic = here->BJTm*fabs(*(ckt->CKTstate0 + here->BJTcc));
            if (ic > fabs(model->BJTicMax))
                if (warns_ic < maxwarns) {
                    soa_printf(ckt, (GENinstance*)here,
                        "Ic=%.4g A at Vce=%.4g V has exceeded Ic_max=%.4g A\n",
                        ic, vce, model->BJTicMax);
                    warns_ic++;
                }

            ib = here->BJTm*fabs(*(ckt->CKTstate0 + here->BJTcb));
            if (ib > fabs(model->BJTibMax))
                if (warns_ib < maxwarns) {
                    soa_printf(ckt, (GENinstance*)here,
                        "Ib=%.4g A at Vbe=%.4g V has exceeded Ib_max=%.4g A\n",
                        ib, vbe, model->BJTibMax);
                    warns_ib++;
                }

            /* self-heating: junction temperature from the thermal node */
            if (BJTselfheat(here)) {
                double tj = here->BJTtemp + ckt->CKTrhsOld[here->BJTtempNode]
                            - CONSTCtoK;
                if (tj > model->BJTtjMax)
                    if (warns_te < maxwarns) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Tj=%.4g C at Vce=%.4g V and Ic=%.4g A has exceeded tj_max=%.4g C\n",
                            tj, vce, ic, model->BJTtjMax);
                        warns_te++;
                    }
            }

            if (warns_pd < maxwarns) {
              if (BJTselfheat(here)) {
                /* the power that heats the thermal node (all resistive
                   branches, stored by BJTload) */
                pd = here->BJTpdiss;
              } else {
                pd = fabs(*(ckt->CKTstate0 + here->BJTcc) *
                    (*(ckt->CKTrhsOld + here->BJTcolNode) -
                        *(ckt->CKTrhsOld + here->BJTemitNode))
                );
                pd += fabs(*(ckt->CKTstate0 + here->BJTcb) *
                    (*(ckt->CKTrhsOld + here->BJTbaseNode) -
                        *(ckt->CKTrhsOld + here->BJTemitNode))
                );
                pd += fabs(*(ckt->CKTstate0 + here->BJTcdsub) *
                    (*(ckt->CKTrhsOld + here->BJTsubstConNode) -
                        *(ckt->CKTrhsOld + here->BJTsubstNode))
                );
                if ((ckt->CKTcurrentAnalysis & DOING_TRAN) && !(ckt->CKTmode &
                    MODETRANOP)) {
                    pd += fabs(*(ckt->CKTstate0 + here->BJTcqsub)) *
                        fabs(*(ckt->CKTrhsOld + here->BJTsubstConNode) -
                            *(ckt->CKTrhsOld + here->BJTsubstNode));
                }
              }
                pd *= here->BJTm;
                /* derating with the ambient (device) temperature, rth0 junction
                   to ambient; with self-heating the junction temperature is
                   checked above against tj_max */
                if (model->BJTrth0Given && model->BJTpdMaxGiven && model->BJTtnomGiven) {
                    double pd_max;
                    if (here->BJTtemp < model->BJTtnom)
                        pd_max = model->BJTpdMax;
                    else {
                        pd_max = model->BJTpdMax - (here->BJTtemp - model->BJTtnom) / model->BJTrth0;
                        pd_max = (pd_max > 0) ? pd_max : 0.;
                    }
                    if (pd > pd_max) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Pd=%.4g W has exceeded Pd_max=%.4g W\n        at Vce=%.4g V, Ib=%.4g A, Ic=%.4g A, and Tamb=%.4g C\n",
                            pd, pd_max, vce, ib, ic, here->BJTtemp - CONSTCtoK);
                        warns_pd++;
                    }
                }
                /* no derating */
                else {
                    if (pd > model->BJTpdMax) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Pd=%.4g W has exceeded Pd_max=%.4g W\n        at Vce=%.4g V, Ib=%.4g A, and Ic=%.4g A\n",
                            pd, model->BJTpdMax, vce, ib, ic);
                        warns_pd++;
                    }
                }
            }
        }

    }

    return OK;
}
