/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/


#ifndef ngspice_TRANDEFS_H
#define ngspice_TRANDEFS_H


#include "ngspice/cktdefs.h"
#include "ngspice/jobdefs.h"
#include "ngspice/tskdefs.h"
    /*
     * TRANdefs.h - defs for transient analyses 
     */

typedef struct {
    int JOBtype;
    JOB *JOBnextJob;
    char *JOBname;
    double TRANfinalTime;
    double TRANstep;
    double TRANmaxStep;
    double TRANinitTime;
    long TRANmode;
    runDesc *TRANplot;
    double TRANnoiseFmax;
    double TRANnoiseFmin;
    double TRANnoiseScale;
    int TRANnoiseSeed;
    int TRANnoiseOsr;
    int TRANnoiseFlicker;
    unsigned int TRANnoiseScaleGiven:1;
    unsigned int TRANnoiseSeedGiven:1;
    unsigned int TRANnoiseFlickerGiven:1;
} TRANan;

enum {
    TRAN_TSTART = 1,
    TRAN_TSTOP,
    TRAN_TSTEP,
    TRAN_TMAX,
    TRAN_UIC,
    TRAN_NOISEFMAX,
    TRAN_NOISEFMIN,
    TRAN_NOISESEED,
    TRAN_NOISESCALE,
    TRAN_NOISEOSR,
    TRAN_NOISEFLICKER,
};

#endif
