/**********
Copyright 2013 Dietmar Warning. All rights reserved.
Author:   2013 Dietmar Warning
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "diodefs.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"
#include "ngspice/cpdefs.h"


int
DIOsoaCheck(CKTcircuit *ckt, GENmodel *inModel)
{
    DIOmodel *model = (DIOmodel *) inModel;
    DIOinstance *here;
    double vd;  /* current diode voltage */
    double id;  /* current diode current */
    double pd;  /* current diode power */
    double pd_max;  /* maximum diode power */
    double tj;  /* current junction temperature (C), with self-heating */
    int maxwarns;
    static int warns_fv = 0, warns_bv = 0, warns_id = 0, warns_pd = 0, warns_te = 0;

    if (!ckt) {
        warns_fv = 0;
        warns_bv = 0;
        warns_id = 0;
        warns_pd = 0;
        warns_te = 0;
        return OK;
    }

    maxwarns = ckt->CKTsoaMaxWarns;

    for (; model; model = DIOnextModel(model)) {

        for (here = DIOinstances(model); here; here = DIOnextInstance(here)) {

            vd = ckt->CKTrhsOld [here->DIOposNode] -
                 ckt->CKTrhsOld [here->DIOnegNode];

            if (vd > model->DIOfv_max)
                if (warns_fv < maxwarns) {
                    soa_printf(ckt, (GENinstance*) here,
                               "Vd=%.4g V has exceeded Fv_max=%.4g V\n",
                               vd, model->DIOfv_max);
                    warns_fv++;
                }

            if (-vd > model->DIObv_max)
                if (warns_bv < maxwarns) {
                    soa_printf(ckt, (GENinstance*) here,
                               "Vd=%.4g V has exceeded Bv_max=%.4g V\n",
                               vd, model->DIObv_max);
                    warns_bv++;
                }

            id = fabs(*(ckt->CKTstate0 + here->DIOcurrent));
            if (id > fabs(model->DIOid_max))
                if (warns_id < maxwarns) {
                    soa_printf(ckt, (GENinstance*) here,
                               "Id=%.4g A at Vd=%.4g V has exceeded Id_max=%.4g A\n",
                               id, vd, model->DIOid_max);
                    warns_id++;
                }


            pd = fabs(*(ckt->CKTstate0 + here->DIOcurrent) *
                      *(ckt->CKTstate0 + here->DIOvoltage) +
                      *(ckt->CKTstate0 + here->DIOcurrent) *
                      *(ckt->CKTstate0 + here->DIOcurrent) / here->DIOtConductance);

            /* self-heating: junction temperature = device temperature +
               temperature rise dT at the thermal node */
            if (DIOselfheat(here)) {
                tj = here->DIOtemp + ckt->CKTrhsOld[here->DIOtempNode]
                     - CONSTCtoK;
                if (tj > model->DIOtj_max)
                    if (warns_te < maxwarns) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Tj=%.4g C at Vd=%.4g V has exceeded tj_max=%.4g C\n",
                            tj, vd, model->DIOtj_max);
                        warns_te++;
                    }
            }

            /* Derating of max allowed power dissipation with the ambient
               (device) temperature, given by .temp (global) or instance
               parameter 'temp', rth0 junction to ambient: up to tnom the
               derating is zero. With self-heating the junction temperature
               is checked above against tj_max. */
            if (model->DIOrth0Given && model->DIOpd_maxGiven && model->DIOnomTempGiven) {
                if (here->DIOtemp < model->DIOnomTemp)
                    pd_max = model->DIOpd_max;
                else {
                    pd_max = model->DIOpd_max - (here->DIOtemp - model->DIOnomTemp) / model->DIOrth0;
                    pd_max = (pd_max > 0) ? pd_max : 0.;
                }
                if (pd > pd_max)
                    if (warns_pd < maxwarns) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Pd=%.4g W at Vd=%.4g V and Tamb=%.4g C has exceeded Pd_max=%.4g W\n",
                            pd, vd, here->DIOtemp - CONSTCtoK, pd_max);
                        warns_pd++;
                    }
            }
            /* No derating, max power is fixed by model parameter pd_max */
            else {
                pd_max = model->DIOpd_max;
                if (pd > pd_max)
                    if (warns_pd < maxwarns) {
                        soa_printf(ckt, (GENinstance*)here,
                            "Pd=%.4g W at Vd=%.4g V has exceeded Pd_max=%.4g W\n",
                            pd, vd, pd_max);
                        warns_pd++;
                    }
            }
        }
    }

    return OK;
}
