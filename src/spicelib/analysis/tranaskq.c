/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

#include "ngspice/ngspice.h"
#include "ngspice/ifsim.h"
#include "ngspice/iferrmsg.h"
#include "ngspice/trandefs.h"
#include "ngspice/cktdefs.h"

/* ARGSUSED */
int 
TRANaskQuest(CKTcircuit *ckt, JOB *anal, int which,IFvalue *value)
{
    TRANan *job = (TRANan *) anal;

    NG_IGNORE(ckt);

    switch(which) {

    case TRAN_TSTOP:
        value->rValue = job->TRANfinalTime;
        break;
    case TRAN_TSTEP:
        value->rValue = job->TRANstep;
        break;
    case TRAN_TSTART:
        value->rValue = job->TRANinitTime;
        break;
    case TRAN_TMAX:
        value->rValue = job->TRANmaxStep;
        break;
    case TRAN_UIC:
        if (job->TRANmode & MODEUIC) {
            value->iValue = 1;
        } else {
            value->iValue = 0;
        }
        break;
    case TRAN_NOISEFMAX:
        value->rValue = job->TRANnoiseFmax;
        break;
    case TRAN_NOISEFMIN:
        value->rValue = job->TRANnoiseFmin;
        break;
    case TRAN_NOISESEED:
        value->iValue = job->TRANnoiseSeed;
        break;
    case TRAN_NOISESCALE:
        value->rValue = job->TRANnoiseScaleGiven ? job->TRANnoiseScale : 1.0;
        break;
    case TRAN_NOISEOSR:
        value->iValue = job->TRANnoiseOsr;
        break;
    case TRAN_NOISEFLICKER:
        value->iValue = job->TRANnoiseFlickerGiven ? job->TRANnoiseFlicker : 1;
        break;


    default:
        return(E_BADPARM);
    }
    return(OK);
}

