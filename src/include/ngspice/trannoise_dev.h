/*
 * Device-level transient noise (thermal, shot, 1/f^alpha flicker, correlated
 * pairs, and high-pass quadrature induced gate noise) for ngspice DCtran.
 *
 * Intercepts standard device noise evaluation (DEVnoise / NevalSrc / NevalSrc2
 * / OSDI) at the accepted operating point of each noise time-grid point.
 */

#ifndef ngspice_TRANNOISE_DEV_H
#define ngspice_TRANNOISE_DEV_H

#include "ngspice/cktdefs.h"
#include "ngspice/trandefs.h"
#include <stdint.h>

struct trannoise_ctx;

/* True if job is a transient analysis with device noise (noisefmax > 0). For use
 * in device setup, where nodes may be needed for noise sources only. */
int  trannoise_requested(JOB *job);

/* Lifecycle hooks called from DCtran / CKTdestroy */
int  trannoise_init(CKTcircuit *ckt, TRANan *job);
void trannoise_free(CKTcircuit *ckt);
void trannoise_accept(CKTcircuit *ckt);
void trannoise_limit_delta(CKTcircuit *ckt);
void trannoise_stamp_rhs(CKTcircuit *ckt);

/* Deterministic FNV-1a 64-bit stream ID helpers (ASLR-independent) */
uint64_t trannoise_hash_key(const char *name, uint32_t tag);
uint64_t trannoise_hash_key2(const char *s1, const char *s2, uint32_t tag);
double   trannoise_fmax(CKTcircuit *ckt);

/* N_GAIN 2-frequency fallback slot classification */
#define TN_SLOT_UNKNOWN    0
#define TN_SLOT_WHITE      1
#define TN_SLOT_FLICKER    2
#define TN_SLOT_SKIP       3

int trannoise_classify_ngain_pair(double s1, double s2);

/* Explicit typed recording hooks called under DOING_TRANNOISE */
void trannoise_record_white(CKTcircuit *ckt, int node1, int node2, double psd_a2_hz);
void trannoise_record_flicker(CKTcircuit *ckt, uint64_t src_key,
                              int node1, int node2,
                              double psd_1hz, double alpha);
/* Static real correlation rho = cos(phi21) via 2x2 Cholesky */
void trannoise_record_correlated(CKTcircuit *ckt, uint64_t src_key,
                                 int n1, int n2, double psd1,
                                 int n3, int n4, double psd2,
                                 double rho);
/* Quadrature high-pass correlated pair validated within configured fmax/noiseosr:
 * stamps (i1 - qdrat * i2) across (n1, n2) and (+i2) across (n3, n4).
 * Set use_lpf=1 for j*w*tau/(1+j*w*tau) (BSIM4 tnoiMod=2), 0 for j*w*tau (HiSIM2). */
void trannoise_record_hpf_correlated(CKTcircuit *ckt, uint64_t src_key,
                                     int n1, int n2, double psd1,
                                     int n3, int n4, double psd2_inf,
                                     double tau, double sign,
                                     double qdrat, int use_lpf);
void trannoise_record_f2(CKTcircuit *ckt, uint64_t src_key,
                         int n1, int n2, double k_f2);
void trannoise_record_ngain(CKTcircuit *ckt, int node1, int node2);

/* Sequential key & quadrature-scope warning helpers for generic NevalSrc2 callers */
uint64_t trannoise_next_neval2_key(CKTcircuit *ckt);
void     trannoise_warn_neval2_quad(CKTcircuit *ckt, double phi21);

#ifdef OSDI
/* Direct OSDI noise hook called from osdinoise.c under DOING_TRANNOISE */
void trannoise_osdi_record(CKTcircuit *ckt, uint64_t inst_key,
                           int src_idx, int node1, int node2,
                           double f_lo, double psd_lo,
                           double f_probe2, double psd_probe2,
                           double f_hi, double psd_hi);
#endif

#endif /* ngspice_TRANNOISE_DEV_H */
