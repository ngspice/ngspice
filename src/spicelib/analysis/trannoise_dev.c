/*
 * Device-level transient noise engine for ngspice.
 *
 * Mathematical model on uniform noise grid t_m = m * dt, dt = 1 / (2 * osr * fmax):
 *
 * 1. White noise (thermal + shot):
 *    For a one-sided current PSD S_w(t) [A^2/Hz] between nodes (n1, n2),
 *    piecewise-linear interpolation between grid samples I_m = A_w * z_m with
 *    z_m ~ N(0,1) i.i.d. yields exact one-sided PSD:
 *        S_i(f) = 2 * A_w^2 * dt * sinc^4(f * dt)
 *    Setting A_w = sqrt(S_w / (2 * dt)) gives S_i(f) = S_w * sinc^4(f * dt),
 *    accurate within 0.2 dB up to fmax at osr = 6 (dt = 1 / (12 * fmax)).
 *    Independent white sources sharing the same unordered node pair (n1, n2)
 *    sum in variance exactly, even under time-varying bias.
 *
 * 2. Correlated white noise pairs (2x2 Cholesky):
 *    For static correlation rho = cos(phi21) between (n1, n2) and (n3, n4):
 *        I_1[m] = sqrt(S_1 / (2*dt)) * w_1[m],
 *        I_2[m] = sqrt(S_2 / (2*dt)) * (rho * w_1[m] + sqrt(1 - rho^2) * w_2[m]).
 *
 * 3. Quadrature high-pass correlated noise (BSIM4 tnoiMod=2, HiSIM2 induced
 *    gate noise with Qdrat drain coupling) and pure f^2 rising noise:
 *    Given white Gaussian stream w[m], the centered difference
 *        d[m] = tau * (w[m+1] - w[m-1]) / (2 * dt)
 *    has discrete response D(e^{j*omega*dt}) = +j * tau * sin(omega*dt) / dt,
 *    giving +pi/2 phase relative to w[m] and approximating j*omega*tau within
 *    the configured fmax / noiseosr band (with optional 1-pole LPF when
 *    use_lpf != 0). Stamping (i1 - qdrat * i2) across (n1, n2) and +i2 across
 *    (n3, n4) reproduces HiSIM2's (Xgs - Qdrat * Xds) induced-gate term.
 *
 * 4. Time-varying 1/f^alpha flicker noise:
 *    Each flicker source maintains an independent bank of P logarithmically
 *    spaced first-order Ornstein-Uhlenbeck (AR(1)) filters with Keshner/Saletti
 *    weights, modulated by instantaneous sqrt(S_1f(t_m, 1 Hz)), with analytical
 *    high-frequency truncation tail folded into white PSD on (n1, n2).
 *
 * 5. Convergence & causality:
 *    Grid endpoints (prev at t_m, next at t_{m+1}) are strictly frozen during
 *    Newton iterations and step rejections, updating only on accepted grid
 *    crossings. At t = 0 (DCOP), injected noise is strictly zero and ramps
 *    linearly over [0, dt] for smooth C^0 startup.
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/devdefs.h"
#include "ngspice/noisedef.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/const.h"
#include "ngspice/fteext.h"
#include "ngspice/trannoise_dev.h"
#ifdef XSPICE
#include "ngspice/mif.h"
#include "ngspice/mifproto.h"
#endif

#include <math.h>
#include <stdint.h>
#include <string.h>

#define TN_MAX_POLES       32
#define TN_FREF_HZ         1.0
#define TN_FPROBE2_HZ      100.0
#define TN_PSD_FLOOR       1.0e-36
/* Smallest 1 Hz PSD at which an N_GAIN slot is classified. The result is kept
 * for the whole run, and the 100 Hz probe of a 1/f^alpha source (alpha < 2) is
 * up to 1e4 times smaller: a device that is still off has to stay UNKNOWN,
 * otherwise it would be skipped forever, even after it has been turned on. */
#define TN_PSD_CLASSIFY    (1.0e4 * TN_PSD_FLOOR)
#define TN_PAIR_EMPTY      UINT64_MAX

int
trannoise_classify_ngain_pair(double s1, double s2)
{
    if (!isfinite(s1) || !(s1 > TN_PSD_FLOOR))
        return TN_SLOT_SKIP;
    if (!isfinite(s2) || !(s2 > TN_PSD_FLOOR))
        return TN_SLOT_SKIP;
    if (fabs(s1 - s2) <= 0.01 * MAX(s1, s2))
        return TN_SLOT_WHITE;
    if (s2 < 0.99 * s1)
        return TN_SLOT_FLICKER;
    /* Rising (even mild > +1%) or non-falling -> skip, never classify as 1/f */
    return TN_SLOT_SKIP;
}

/* ---------- Deterministic counter-based SplitMix64 + Box-Muller ---------- */

static inline uint64_t
tn_splitmix64(uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline double
tn_u01(uint64_t h)
{
    /* Uniform double in (0, 1], never 0.0 so log() is safe */
    return ((double)(h >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

static double
tn_gauss(uint64_t seed, uint64_t stream_id, uint64_t sample_idx)
{
    uint64_t k = seed ^ (stream_id * 0x9e3779b97f4a7c15ULL);
    uint64_t h1 = tn_splitmix64(k ^ (sample_idx * 0xbf58476d1ce4e5b9ULL));
    uint64_t h2 = tn_splitmix64(h1 ^ 0x94d049bb133111ebULL);
    double u1 = tn_u01(h1);
    double u2 = tn_u01(h2);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

uint64_t
trannoise_hash_key(const char *name, uint32_t tag)
{
    uint64_t h = 14695981039346656037ULL;
    if (name) {
        const unsigned char *p = (const unsigned char *)name;
        while (*p) {
            h ^= (uint64_t)(*p++);
            h *= 1099511628211ULL;
        }
    }
    h ^= (uint64_t)tag;
    h *= 1099511628211ULL;
    return h ? h : 1ULL;
}

uint64_t
trannoise_hash_key2(const char *s1, const char *s2, uint32_t tag)
{
    uint64_t h = 14695981039346656037ULL;
    const unsigned char *p;
    if (s1) {
        for (p = (const unsigned char *)s1; *p; p++) {
            h ^= (uint64_t)(*p);
            h *= 1099511628211ULL;
        }
    }
    h ^= 0x3aULL; /* ':' separator */
    h *= 1099511628211ULL;
    if (s2) {
        for (p = (const unsigned char *)s2; *p; p++) {
            h ^= (uint64_t)(*p);
            h *= 1099511628211ULL;
        }
    }
    h ^= (uint64_t)tag;
    h *= 1099511628211ULL;
    return h ? h : 1ULL;
}

static inline uint64_t
tn_pair_key(int n1, int n2)
{
    if (n1 > n2) {
        int t = n1;
        n1 = n2;
        n2 = t;
    }
    return ((uint64_t)(uint32_t)n1 << 32) | (uint64_t)(uint32_t)n2;
}

/* ---------- Data structures ---------- */

typedef struct {
    int      n1;
    int      n2;
    uint64_t key;
    double   psd_white;   /* instantaneous white PSD [A^2/Hz] accumulated on current probe */
    double   i_prev;      /* total white current at t_m */
    double   i_next;      /* total white current at t_{m+1} */
} tn_white_pair;

typedef struct {
    uint64_t key;
    int      n1, n2;      /* source 1 directed terminal pair (polarity preserved) */
    int      n3, n4;      /* source 2 directed terminal pair (polarity preserved) */
    double   psd1;        /* instantaneous white PSD of source 1 [A^2/Hz] */
    double   psd2;        /* instantaneous white PSD of source 2 [A^2/Hz] */
    double   rho;         /* correlation coefficient in [-1, 1] */
    double   i1_prev, i1_next;
    double   i2_prev, i2_next;
} tn_corr_pair;

typedef struct {
    uint64_t key;
    int      n1, n2;      /* white (drain) directed terminal pair */
    int      n3, n4;      /* HPF/differentiator (gate) directed terminal pair */
    int      pure_f2;     /* 1: S_2(f) = k_f2 * f^2 on (n3, n4); 0: HPF correlated pair */
    int      use_lpf;     /* 1: apply 1-pole LPF 1/(1+j*w*tau); 0: pure j*w*tau */
    double   psd1;        /* instantaneous drain white PSD [A^2/Hz] */
    double   psd2_inf;    /* asymptotic HPF white PSD [A^2/Hz] */
    double   tau;         /* HPF time constant [s] */
    double   sign;        /* +1.0 for +pi/2 phase, -1.0 for -pi/2 */
    double   qdrat;       /* drain coupling ratio: stamps -qdrat*i2 on (n1, n2) */
    double   k_f2;        /* coefficient for pure_f2 mode: S(f) = k_f2 * f^2 */
    double   lpf_state;   /* optional 1-pole LPF state when use_lpf && tau > 0.05 * dt */
    double   i1_prev, i1_next;
    double   i2_prev, i2_next;
} tn_hpf_pair;

typedef struct {
    int      n1;
    int      n2;
    uint64_t key;         /* unique deterministic identifier */
    int      slot_idx;    /* >= 0 for built-in outpVector slot, -1 for direct/OSDI */
    int      initialized; /* 1 once pole bank and alpha are constructed */
    double   alpha;       /* 1/f^alpha exponent */
    double   tail_white;  /* unit-1Hz high-freq tail white PSD above highest pole */
    int      n_poles;
    double   a[TN_MAX_POLES];
    double   b[TN_MAX_POLES];
    double   c[TN_MAX_POLES];
    double   x[TN_MAX_POLES];
    double   psd_1hz;     /* instantaneous 1 Hz flicker PSD [A^2/Hz] */
    double   y_prev;      /* flicker current at t_m */
    double   y_next;      /* flicker current at t_{m+1} */
} tn_flicker_src;

typedef struct {
    int out_start;        /* Ndata.outNumber when N_GAIN was recorded */
    int n1;
    int n2;
} tn_ngain_rec;

struct trannoise_ctx {
    double   fmax;
    double   fmin;
    double   dt;
    double   inv_dt;
    double   scale;
    uint64_t seed;
    int      osr;
    int      enable_flicker;
    uint64_t cur_idx;     /* current noise grid index m (interval [m*dt, (m+1)*dt]) */

    /* White noise sources merged by unique unordered node pair */
    tn_white_pair *pairs;
    int            n_pairs;
    int            cap_pairs;
    uint64_t      *ht_keys;
    int           *ht_vals;
    int            ht_mask;

    /* Static 2x2 Cholesky correlated white pairs */
    tn_corr_pair  *corrs;
    int            n_corrs;
    int            cap_corrs;

    /* Quadrature HPF correlated pairs (BSIM4 tnoiMod=2, HiSIM2) and pure f^2 */
    tn_hpf_pair   *hpfs;
    int            n_hpfs;
    int            cap_hpfs;

    /* Independent 1/f flicker filter banks (built-in + direct + OSDI) */
    tn_flicker_src *flickers;
    int             n_flickers;
    int             cap_flickers;

    /* Sources are recorded in the same order on every probe: start the key
     * search behind the last hit instead of at zero. */
    int             hint_corr;
    int             hint_hpf;
    int             hint_flicker;
    int            *slot_to_flicker; /* [n_slots], -1 if not a flicker source yet */

    /* Built-in DEVnoise summary metadata */
    int            n_slots;
    int           *is_total;         /* [n_slots], 1 if family total slot */
    unsigned char *slot_kind;        /* [n_slots], TN_SLOT_* classification */
    int           *slot_n1;          /* [n_slots], mapped node1 for N_GAIN slots */
    int           *slot_n2;          /* [n_slots], mapped node2 for N_GAIN slots */
    double        *out_vec;          /* [n_slots] scratch for Ndata.outpVector */
    double        *out_vec_p2;       /* [n_slots] scratch for second freq probe */
    int            warned_skip;      /* 1 once skipped unknown N_GAIN warning printed */
    int            warned_neval2_q;  /* 1 once generic NevalSrc2 quadrature warning printed */

    /* Active probe state (valid only during DEVnoise probe) */
    Ndata         *active_data;
    int            probe_suppress_white;
    uint32_t       neval2_seq;       /* deterministic counter for generic NevalSrc2 */
    tn_ngain_rec  *ngains;
    int            n_ngains;
    int            cap_ngains;
};

double
trannoise_fmax(CKTcircuit *ckt)
{
    if (ckt && ckt->CKTtranNoise)
        return ckt->CKTtranNoise->fmax;
    return 1.0e6;
}

uint64_t
trannoise_next_neval2_key(CKTcircuit *ckt)
{
    struct trannoise_ctx *ctx = ckt ? ckt->CKTtranNoise : NULL;
    uint32_t seq = ctx ? ++ctx->neval2_seq : 1U;
    return 0x4e65763200000000ULL | (uint64_t)seq;
}

void
trannoise_warn_neval2_quad(CKTcircuit *ckt, double phi21)
{
    struct trannoise_ctx *ctx = ckt ? ckt->CKTtranNoise : NULL;
    if (!ctx || ctx->probe_suppress_white || ctx->warned_neval2_q)
        return;
    if (fabs(sin(phi21)) > 1.0e-6) {
        fprintf(stderr,
                "Warning: trannoise generic NevalSrc2 models only static real "
                "correlation cos(phi21)=%.4g; quadrature sin(phi21)=%.4g requires "
                "an explicit causal HPF device hook.\n",
                cos(phi21), sin(phi21));
        ctx->warned_neval2_q = 1;
    }
}

/* ---------- Hash table for white node pairs ---------- */

static int
tn_ht_grow(struct trannoise_ctx *ctx, int new_cap)
{
    int sz = 16;
    int i;
    while (sz < new_cap * 2)
        sz <<= 1;

    tfree(ctx->ht_keys);
    tfree(ctx->ht_vals);
    ctx->ht_keys = TMALLOC(uint64_t, sz);
    ctx->ht_vals = TMALLOC(int, sz);
    if (!ctx->ht_keys || !ctx->ht_vals)
        return E_NOMEM;

    for (i = 0; i < sz; i++) {
        ctx->ht_keys[i] = TN_PAIR_EMPTY;
        ctx->ht_vals[i] = -1;
    }
    ctx->ht_mask = sz - 1;

    for (i = 0; i < ctx->n_pairs; i++) {
        uint64_t k = ctx->pairs[i].key;
        int pos = (int)(tn_splitmix64(k) & (uint64_t)ctx->ht_mask);
        while (ctx->ht_keys[pos] != TN_PAIR_EMPTY)
            pos = (pos + 1) & ctx->ht_mask;
        ctx->ht_keys[pos] = k;
        ctx->ht_vals[pos] = i;
    }
    return OK;
}

static int
tn_find_or_add_pair(struct trannoise_ctx *ctx, int n1, int n2)
{
    uint64_t key;
    int pos, idx;

    if (n1 == n2 || (n1 <= 0 && n2 <= 0))
        return -1;
    if (n1 > n2) {
        int t = n1;
        n1 = n2;
        n2 = t;
    }
    key = tn_pair_key(n1, n2);

    if (ctx->ht_mask > 0) {
        pos = (int)(tn_splitmix64(key) & (uint64_t)ctx->ht_mask);
        while (ctx->ht_keys[pos] != TN_PAIR_EMPTY) {
            if (ctx->ht_keys[pos] == key)
                return ctx->ht_vals[pos];
            pos = (pos + 1) & ctx->ht_mask;
        }
    }

    if (ctx->n_pairs >= ctx->cap_pairs) {
        int new_cap = (ctx->cap_pairs == 0) ? 64 : ctx->cap_pairs * 2;
        ctx->pairs = TREALLOC(tn_white_pair, ctx->pairs, new_cap);
        if (!ctx->pairs)
            return -1;
        ctx->cap_pairs = new_cap;
        if (tn_ht_grow(ctx, new_cap) != OK)
            return -1;
    } else if (ctx->ht_mask == 0 || (ctx->n_pairs + 1) * 2 >= (ctx->ht_mask + 1)) {
        if (tn_ht_grow(ctx, ctx->cap_pairs) != OK)
            return -1;
    }

    idx = ctx->n_pairs++;
    ctx->pairs[idx].n1 = n1;
    ctx->pairs[idx].n2 = n2;
    ctx->pairs[idx].key = key;
    ctx->pairs[idx].psd_white = 0.0;
    ctx->pairs[idx].i_prev = 0.0;
    ctx->pairs[idx].i_next = 0.0;

    pos = (int)(tn_splitmix64(key) & (uint64_t)ctx->ht_mask);
    while (ctx->ht_keys[pos] != TN_PAIR_EMPTY)
        pos = (pos + 1) & ctx->ht_mask;
    ctx->ht_keys[pos] = key;
    ctx->ht_vals[pos] = idx;
    return idx;
}

static int
tn_find_or_add_corr(struct trannoise_ctx *ctx, uint64_t key)
{
    int i, k;
    for (k = 0; k < ctx->n_corrs; k++) {
        i = ctx->hint_corr + k;
        if (i >= ctx->n_corrs)
            i -= ctx->n_corrs;
        if (ctx->corrs[i].key == key) {
            ctx->hint_corr = (i + 1 < ctx->n_corrs) ? i + 1 : 0;
            return i;
        }
    }
    if (ctx->n_corrs >= ctx->cap_corrs) {
        int new_cap = (ctx->cap_corrs == 0) ? 16 : ctx->cap_corrs * 2;
        ctx->corrs = TREALLOC(tn_corr_pair, ctx->corrs, new_cap);
        if (!ctx->corrs)
            return -1;
        ctx->cap_corrs = new_cap;
    }
    i = ctx->n_corrs++;
    memset(&ctx->corrs[i], 0, sizeof(tn_corr_pair));
    ctx->corrs[i].key = key;
    return i;
}

static int
tn_find_or_add_hpf(struct trannoise_ctx *ctx, uint64_t key)
{
    int i, k;
    for (k = 0; k < ctx->n_hpfs; k++) {
        i = ctx->hint_hpf + k;
        if (i >= ctx->n_hpfs)
            i -= ctx->n_hpfs;
        if (ctx->hpfs[i].key == key) {
            ctx->hint_hpf = (i + 1 < ctx->n_hpfs) ? i + 1 : 0;
            return i;
        }
    }
    if (ctx->n_hpfs >= ctx->cap_hpfs) {
        int new_cap = (ctx->cap_hpfs == 0) ? 16 : ctx->cap_hpfs * 2;
        ctx->hpfs = TREALLOC(tn_hpf_pair, ctx->hpfs, new_cap);
        if (!ctx->hpfs)
            return -1;
        ctx->cap_hpfs = new_cap;
    }
    i = ctx->n_hpfs++;
    memset(&ctx->hpfs[i], 0, sizeof(tn_hpf_pair));
    ctx->hpfs[i].key = key;
    return i;
}

/* ---------- 1/f^alpha IIR pole-bank construction ---------- */

static void
tn_init_flicker_bank(struct trannoise_ctx *ctx, tn_flicker_src *fs,
                     double alpha, int f_idx)
{
    double D = 2.5;
    double r = pow(10.0, 1.0 / D);
    double lnr = log(r);
    double flo, fhi, f, sin_term, fcut;
    int p = 0;
    uint64_t stream_id = fs->key ? fs->key : (uint64_t)(f_idx + 1);

    if (!isfinite(alpha) || alpha < 0.05 || alpha > 1.95)
        alpha = 1.0;

    fs->alpha = alpha;
    flo = ctx->fmin / (alpha > 1.1 ? 30.0 : 10.0);
    if (flo <= 0.0)
        flo = 1.0e-3;
    fhi = ctx->fmax * 10.0;
    if (fhi > 0.42 * ctx->inv_dt)
        fhi = 0.42 * ctx->inv_dt;
    if (fhi < flo * r)
        fhi = flo * r;

    /* Adjust pole spacing if span exceeds TN_MAX_POLES */
    {
        double decades = log10(fhi / flo);
        if (decades > 0.0 && (int)(decades * D) + 2 > TN_MAX_POLES) {
            D = (double)(TN_MAX_POLES - 2) / decades;
            r = pow(10.0, 1.0 / D);
            lnr = log(r);
        }
    }

    sin_term = sin(0.5 * M_PI * alpha);
    f = flo;
    while (f <= fhi * 1.0001 && p < TN_MAX_POLES) {
        double a = exp(-2.0 * M_PI * f * ctx->dt);
        double b = sqrt(MAX(0.0, 1.0 - a * a));
        double c2 = sin_term * lnr * pow(f, 1.0 - alpha);
        fs->a[p] = a;
        fs->b[p] = b;
        fs->c[p] = sqrt(MAX(0.0, c2));
        /* Initialize in exact stationary N(0,1) distribution so slow poles
         * have full variance immediately at t > 0 without warm-up delay. */
        fs->x[p] = tn_gauss(ctx->seed ^ 0x51a7f1c3ULL, stream_id, (uint64_t)p);
        p++;
        f *= r;
    }
    fs->n_poles = p;

    /* Analytical high-frequency tail above highest pole -> folded into white PSD */
    if (p > 0) {
        fcut = (f / r) * sqrt(r);
        fs->tail_white = (2.0 / (M_PI * alpha)) * sin_term * pow(fcut, -alpha);
    } else {
        fs->tail_white = 0.0;
    }

    fs->y_prev = 0.0;
    fs->y_next = 0.0;
    fs->initialized = 1;
}

static int
tn_find_or_add_flicker(struct trannoise_ctx *ctx, uint64_t key,
                       int slot_idx, int n1, int n2)
{
    int i, k;
    if (n1 == n2 || (n1 <= 0 && n2 <= 0))
        return -1;
    if (slot_idx >= 0 && slot_idx < ctx->n_slots &&
        ctx->slot_to_flicker[slot_idx] >= 0)
        return ctx->slot_to_flicker[slot_idx];

    for (k = 0; k < ctx->n_flickers; k++) {
        i = ctx->hint_flicker + k;
        if (i >= ctx->n_flickers)
            i -= ctx->n_flickers;
        if (ctx->flickers[i].key == key) {
            ctx->hint_flicker = (i + 1 < ctx->n_flickers) ? i + 1 : 0;
            return i;
        }
    }

    if (ctx->n_flickers >= ctx->cap_flickers) {
        int new_cap = (ctx->cap_flickers == 0) ? 32 : ctx->cap_flickers * 2;
        ctx->flickers = TREALLOC(tn_flicker_src, ctx->flickers, new_cap);
        if (!ctx->flickers)
            return -1;
        ctx->cap_flickers = new_cap;
    }

    i = ctx->n_flickers++;
    memset(&ctx->flickers[i], 0, sizeof(tn_flicker_src));
    ctx->flickers[i].n1 = n1;
    ctx->flickers[i].n2 = n2;
    ctx->flickers[i].key = key;
    ctx->flickers[i].slot_idx = slot_idx;
    ctx->flickers[i].alpha = 1.0;
    if (slot_idx >= 0 && slot_idx < ctx->n_slots)
        ctx->slot_to_flicker[slot_idx] = i;
    return i;
}

/* ---------- Explicit recording hooks ---------- */

void
trannoise_record_white(CKTcircuit *ckt, int node1, int node2, double psd_a2_hz)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int idx;
    if (!ctx || ctx->probe_suppress_white)
        return;
    if (!(psd_a2_hz > 0.0) || !isfinite(psd_a2_hz))
        return;
    idx = tn_find_or_add_pair(ctx, node1, node2);
    if (idx >= 0)
        ctx->pairs[idx].psd_white += psd_a2_hz;
}

void
trannoise_record_flicker(CKTcircuit *ckt, uint64_t src_key,
                         int node1, int node2,
                         double psd_1hz, double alpha)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int fi;
    tn_flicker_src *fs;

    if (!ctx || ctx->probe_suppress_white || !ctx->enable_flicker)
        return;
    if (node1 == node2 || (node1 <= 0 && node2 <= 0))
        return;
    if (!(psd_1hz > TN_PSD_FLOOR) || !isfinite(psd_1hz))
        return;

    fi = tn_find_or_add_flicker(ctx, src_key, -1, node1, node2);
    if (fi < 0)
        return;
    fs = &ctx->flickers[fi];
    fs->n1 = node1;
    fs->n2 = node2;
    if (!fs->initialized)
        tn_init_flicker_bank(ctx, fs, alpha, fi);
    fs->psd_1hz = psd_1hz;
    if (fs->tail_white > 0.0)
        trannoise_record_white(ckt, node1, node2, psd_1hz * fs->tail_white);
}

void
trannoise_record_correlated(CKTcircuit *ckt, uint64_t src_key,
                            int n1, int n2, double psd1,
                            int n3, int n4, double psd2,
                            double rho)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int idx;
    tn_corr_pair *cp;

    if (!ctx || ctx->probe_suppress_white)
        return;
    if (!isfinite(psd1) || psd1 < 0.0)
        psd1 = 0.0;
    if (!isfinite(psd2) || psd2 < 0.0)
        psd2 = 0.0;
    if (psd1 <= TN_PSD_FLOOR && psd2 <= TN_PSD_FLOOR)
        return;
    if (!isfinite(rho))
        rho = 0.0;
    if (rho > 1.0)
        rho = 1.0;
    else if (rho < -1.0)
        rho = -1.0;

    idx = tn_find_or_add_corr(ctx, src_key);
    if (idx < 0)
        return;
    cp = &ctx->corrs[idx];
    cp->n1 = n1;
    cp->n2 = n2;
    cp->n3 = n3;
    cp->n4 = n4;
    cp->psd1 = psd1;
    cp->psd2 = psd2;
    cp->rho = rho;
}

void
trannoise_record_hpf_correlated(CKTcircuit *ckt, uint64_t src_key,
                                int n1, int n2, double psd1,
                                int n3, int n4, double psd2_inf,
                                double tau, double sign,
                                double qdrat, int use_lpf)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int idx;
    tn_hpf_pair *hp;

    if (!ctx || ctx->probe_suppress_white)
        return;
    if (!isfinite(psd1) || psd1 < 0.0)
        psd1 = 0.0;
    if (!isfinite(psd2_inf) || psd2_inf < 0.0)
        psd2_inf = 0.0;
    if (!isfinite(tau) || tau < 0.0)
        tau = 0.0;
    if (!isfinite(qdrat))
        qdrat = 0.0;
    if (psd1 <= TN_PSD_FLOOR && (psd2_inf <= TN_PSD_FLOOR || tau <= 0.0))
        return;

    idx = tn_find_or_add_hpf(ctx, src_key);
    if (idx < 0)
        return;
    hp = &ctx->hpfs[idx];
    hp->pure_f2 = 0;
    hp->use_lpf = (use_lpf != 0);
    hp->n1 = n1;
    hp->n2 = n2;
    hp->n3 = n3;
    hp->n4 = n4;
    hp->psd1 = psd1;
    hp->psd2_inf = psd2_inf;
    hp->tau = tau;
    hp->sign = (sign < 0.0) ? -1.0 : 1.0;
    hp->qdrat = qdrat;
    hp->k_f2 = 0.0;
}

void
trannoise_record_f2(CKTcircuit *ckt, uint64_t src_key,
                    int n1, int n2, double k_f2)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int idx;
    tn_hpf_pair *hp;

    if (!ctx || ctx->probe_suppress_white)
        return;
    if (n1 == n2 || (n1 <= 0 && n2 <= 0))
        return;
    if (!(k_f2 > 0.0) || !isfinite(k_f2))
        return;

    idx = tn_find_or_add_hpf(ctx, src_key);
    if (idx < 0)
        return;
    hp = &ctx->hpfs[idx];
    hp->pure_f2 = 1;
    hp->use_lpf = 0;
    hp->n1 = 0;
    hp->n2 = 0;
    hp->n3 = n1;
    hp->n4 = n2;
    hp->psd1 = 0.0;
    hp->psd2_inf = 0.0;
    hp->tau = 0.0;
    hp->sign = 1.0;
    hp->qdrat = 0.0;
    hp->k_f2 = k_f2;
}

void
trannoise_record_ngain(CKTcircuit *ckt, int node1, int node2)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    int out_pos;
    if (!ctx || !ctx->active_data)
        return;
    if (ctx->n_ngains >= ctx->cap_ngains) {
        int new_cap = (ctx->cap_ngains == 0) ? 64 : ctx->cap_ngains * 2;
        ctx->ngains = TREALLOC(tn_ngain_rec, ctx->ngains, new_cap);
        if (!ctx->ngains)
            return;
        ctx->cap_ngains = new_cap;
    }
    out_pos = ctx->active_data->outNumber;
    ctx->ngains[ctx->n_ngains].out_start = out_pos;
    ctx->ngains[ctx->n_ngains].n1 = node1;
    ctx->ngains[ctx->n_ngains].n2 = node2;
    ctx->n_ngains++;
}

#ifdef OSDI
void
trannoise_osdi_record(CKTcircuit *ckt, uint64_t inst_key,
                      int src_idx, int node1, int node2,
                      double f_lo, double psd_lo,
                      double f_probe2, double psd_probe2,
                      double f_hi, double psd_hi)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    uint64_t fkey;
    double s_white, s_fl_lo;

    if (!ctx || ctx->probe_suppress_white)
        return;
    if (node1 == node2 || (node1 <= 0 && node2 <= 0))
        return;
    if (!isfinite(psd_lo) || psd_lo < 0.0)
        psd_lo = 0.0;
    if (!isfinite(psd_probe2) || psd_probe2 < 0.0)
        psd_probe2 = 0.0;
    if (!isfinite(psd_hi) || psd_hi < 0.0)
        psd_hi = 0.0;

    fkey = (inst_key ^ 0x05d105d1ULL) * 1315423911ULL + (uint64_t)(src_idx + 1);

    /* Case 1: frequency-rising OSDI source (e.g. induced gate f^2 noise) */
    if (psd_hi > 1.05 * psd_lo && psd_hi > TN_PSD_FLOOR && f_hi > f_lo) {
        s_white = psd_lo;
        if (s_white > TN_PSD_FLOOR)
            trannoise_record_white(ckt, node1, node2, s_white);
        if (psd_hi - s_white > TN_PSD_FLOOR) {
            double k_f2 = (psd_hi - s_white) / (f_hi * f_hi);
            trannoise_record_f2(ckt, fkey ^ 0xf2f2ULL, node1, node2, k_f2);
        }
        return;
    }

    /* Case 2: pure white or white + 1/f^alpha */
    if (psd_lo <= 1.01 * psd_hi) {
        if (psd_hi > TN_PSD_FLOOR)
            trannoise_record_white(ckt, node1, node2, psd_hi);
        return;
    }

    /* Separate S(f) = s_white + K * f^(-alpha) from (f_lo, f_probe2, f_hi) */
    {
        double alpha = 1.0;
        double d_lo = psd_lo - psd_hi;
        double d_p2 = psd_probe2 - psd_hi;
        double K = 0.0;

        if (d_lo > TN_PSD_FLOOR && d_p2 > TN_PSD_FLOOR &&
            d_lo > d_p2 && f_probe2 > f_lo) {
            alpha = log(d_lo / d_p2) / log(f_probe2 / f_lo);
            if (!isfinite(alpha) || alpha < 0.05 || alpha > 1.95)
                alpha = 1.0;
        }
        {
            double denom = pow(f_lo, -alpha) - pow(f_hi, -alpha);
            if (denom > 0.0 && d_lo > TN_PSD_FLOOR)
                K = d_lo / denom;
        }
        s_white = psd_hi - K * pow(f_hi, -alpha);
        if (s_white < 0.0 || !isfinite(s_white))
            s_white = 0.0;

        if (s_white > TN_PSD_FLOOR)
            trannoise_record_white(ckt, node1, node2, s_white);

        s_fl_lo = K;
        if (ctx->enable_flicker && s_fl_lo > TN_PSD_FLOOR && isfinite(s_fl_lo)) {
            int fi = tn_find_or_add_flicker(ctx, fkey, -1, node1, node2);
            if (fi >= 0) {
                tn_flicker_src *fs = &ctx->flickers[fi];
                if (!fs->initialized)
                    tn_init_flicker_bank(ctx, fs, alpha, fi);
                fs->psd_1hz = s_fl_lo;
                if (fs->tail_white > 0.0)
                    trannoise_record_white(ckt, node1, node2, fs->psd_1hz * fs->tail_white);
            }
        }
    }
}
#endif

/* ---------- Device noise probing pass ---------- */

static void
tn_run_devnoise_pass(CKTcircuit *ckt, struct trannoise_ctx *ctx,
                     double freq, double *out_buf, int suppress_white)
{
    NOISEAN nj;
    Ndata   data;
    JOB    *old_job;
    int     old_anal;
    int     i;
#ifdef XSPICE
    /* MIFnoise() overwrites the analysis state used by all code models */
    Mif_Boolean_t mif_init = g_mif_info.circuit.anal_init;
    Mif_Analysis_t mif_type = g_mif_info.circuit.anal_type;
#endif

    memset(&nj, 0, sizeof(nj));
    nj.NstartFreq = -1.0;       /* skip clearing OUTNOIZ/INNOIZ on every step */
    nj.NstopFreq = freq;
    nj.NnumSteps = 1;
    nj.NstpType = LINEAR;
    nj.NStpsSm = 1;
    nj.JOBname = "trannoise";

    memset(&data, 0, sizeof(data));
    data.freq = freq;
    data.lstFreq = freq;
    data.delFreq = 0.0;         /* never call Nintegrate */
    data.prtSummary = (ctx->n_slots > 0 && out_buf != NULL) ? TRUE : FALSE;
    data.outpVector = out_buf;
    data.outNumber = 0;

    old_job = ckt->CKTcurJob;
    old_anal = ckt->CKTcurrentAnalysis;
    ckt->CKTcurJob = (JOB *)&nj;
    ckt->CKTcurrentAnalysis = DOING_TRAN | DOING_TRANNOISE;

    ctx->active_data = &data;
    ctx->probe_suppress_white = suppress_white;
    ctx->neval2_seq = 0;
    ctx->n_ngains = 0;

    for (i = 0; i < DEVmaxnum; i++) {
        if (DEVices[i] && DEVices[i]->DEVnoise && ckt->CKThead[i]) {
            double dummy = 0.0;
            DEVices[i]->DEVnoise(N_DENS, N_CALC, ckt->CKThead[i], ckt, &data, &dummy);
        }
    }

    ctx->active_data = NULL;
    ctx->probe_suppress_white = 0;
    ckt->CKTcurJob = old_job;
    ckt->CKTcurrentAnalysis = old_anal;
#ifdef XSPICE
    g_mif_info.circuit.anal_init = mif_init;
    g_mif_info.circuit.anal_type = mif_type;
#endif
}

static void
tn_probe_all_devices(CKTcircuit *ckt, struct trannoise_ctx *ctx)
{
    int i, g;
    int need_classify = 0;

    /* Reset instantaneous PSD accumulators */
    for (i = 0; i < ctx->n_pairs; i++)
        ctx->pairs[i].psd_white = 0.0;
    for (i = 0; i < ctx->n_corrs; i++) {
        ctx->corrs[i].psd1 = 0.0;
        ctx->corrs[i].psd2 = 0.0;
    }
    for (i = 0; i < ctx->n_hpfs; i++) {
        ctx->hpfs[i].psd1 = 0.0;
        ctx->hpfs[i].psd2_inf = 0.0;
        ctx->hpfs[i].k_f2 = 0.0;
    }
    for (i = 0; i < ctx->n_flickers; i++)
        ctx->flickers[i].psd_1hz = 0.0;

    if (ctx->n_slots > 0)
        memset(ctx->out_vec, 0, (size_t)ctx->n_slots * sizeof(double));

    /* Primary single pass at f_ref = 1 Hz */
    tn_run_devnoise_pass(ckt, ctx, TN_FREF_HZ, ctx->out_vec, 0);

    if (ctx->n_slots <= 0)
        return;

    /* Map N_GAIN node pairs on EVERY probe (supports late-activating devices) */
    if (ctx->n_ngains > 0) {
        int r;
        for (r = 0; r < ctx->n_ngains; r++) {
            int start = ctx->ngains[r].out_start;
            int end = ctx->n_slots;
            int q;
            /* several N_GAIN calls may share one start (XSPICE white + flicker) */
            for (q = r + 1; q < ctx->n_ngains; q++)
                if (ctx->ngains[q].out_start > start) {
                    end = ctx->ngains[q].out_start;
                    break;
                }
            for (g = start; g < end && g < ctx->n_slots; g++) {
                if (ctx->slot_n1[g] == 0 && ctx->slot_n2[g] == 0) {
                    ctx->slot_n1[g] = ctx->ngains[r].n1;
                    ctx->slot_n2[g] = ctx->ngains[r].n2;
                }
                if (ctx->is_total[g])
                    break;
            }
        }
    }

    /* Detect any previously unseen active N_GAIN summary slots */
    for (g = 0; g < ctx->n_slots; g++) {
        double s1;
        if (ctx->is_total[g])
            continue;
        s1 = ctx->out_vec[g];
        if (!(s1 > TN_PSD_CLASSIFY) || !isfinite(s1))
            continue;
        if (ctx->slot_kind[g] == TN_SLOT_UNKNOWN)
            need_classify = 1;
    }

    /* Lazily run second-frequency probe (100 Hz) to classify unknown N_GAIN
     * slots strictly into white (flat), 1/f^alpha flicker (finite floor < s2 < 0.99*s1),
     * or skip (rising, zero/underflow, NaN/Inf, or ambiguous -> never faked as 1/f). */
    if (need_classify) {
        memset(ctx->out_vec_p2, 0, (size_t)ctx->n_slots * sizeof(double));
        tn_run_devnoise_pass(ckt, ctx, TN_FPROBE2_HZ, ctx->out_vec_p2, 1);

        for (g = 0; g < ctx->n_slots; g++) {
            double s1, s2;
            int kind;
            if (ctx->is_total[g] || ctx->slot_kind[g] != TN_SLOT_UNKNOWN)
                continue;
            s1 = ctx->out_vec[g];
            if (!(s1 > TN_PSD_CLASSIFY) || !isfinite(s1))
                continue;
            s2 = ctx->out_vec_p2[g];
            kind = trannoise_classify_ngain_pair(s1, s2);
            ctx->slot_kind[g] = (unsigned char)kind;

            if (kind == TN_SLOT_FLICKER && ctx->enable_flicker) {
                int n1 = ctx->slot_n1[g];
                int n2 = ctx->slot_n2[g];
                int fi;
                if (n1 != n2 && (n1 > 0 || n2 > 0)) {
                    fi = tn_find_or_add_flicker(ctx, (uint64_t)(g + 1), g, n1, n2);
                    if (fi >= 0 && !ctx->flickers[fi].initialized) {
                        double alpha = log(s1 / s2) / log(TN_FPROBE2_HZ / TN_FREF_HZ);
                        tn_init_flicker_bank(ctx, &ctx->flickers[fi], alpha, fi);
                    }
                }
            } else if (kind == TN_SLOT_SKIP && !ctx->warned_skip) {
                fprintf(stderr,
                        "Warning: trannoise skipped unclassified N_GAIN noise slot %d "
                        "(s1=%g, s2=%g; not flat white or falling 1/f).\n",
                        g, s1, s2);
                ctx->warned_skip = 1;
            }
        }
    }

    /* Dispatch classified N_GAIN summary slots */
    for (g = 0; g < ctx->n_slots; g++) {
        double s1;
        int n1, n2;
        if (ctx->is_total[g])
            continue;
        s1 = ctx->out_vec[g];
        if (!(s1 > TN_PSD_FLOOR) || !isfinite(s1))
            continue;
        n1 = ctx->slot_n1[g];
        n2 = ctx->slot_n2[g];
        if (n1 == n2 || (n1 <= 0 && n2 <= 0))
            continue;

        if (ctx->slot_kind[g] == TN_SLOT_WHITE) {
            trannoise_record_white(ckt, n1, n2, s1);
        } else if (ctx->slot_kind[g] == TN_SLOT_FLICKER && ctx->enable_flicker) {
            int fi = ctx->slot_to_flicker[g];
            if (fi >= 0 && ctx->flickers[fi].initialized) {
                tn_flicker_src *fs = &ctx->flickers[fi];
                fs->psd_1hz = s1 * pow(TN_FREF_HZ, fs->alpha);
                if (fs->tail_white > 0.0)
                    trannoise_record_white(ckt, fs->n1, fs->n2,
                                           fs->psd_1hz * fs->tail_white);
            }
        }
    }
}

/* Advance grid sample targets from interval [m-1, m] -> [m, m+1] */
static void
tn_advance_one_grid(struct trannoise_ctx *ctx, uint64_t next_idx)
{
    int i, p;
    double inv_2dt = 0.5 * ctx->inv_dt;

    /* 1. White noise node pairs */
    for (i = 0; i < ctx->n_pairs; i++) {
        tn_white_pair *wp = &ctx->pairs[i];
        wp->i_prev = wp->i_next;
        if (wp->psd_white > TN_PSD_FLOOR) {
            double aw = sqrt(wp->psd_white * inv_2dt) * ctx->scale;
            wp->i_next = aw * tn_gauss(ctx->seed, wp->key, next_idx);
        } else {
            wp->i_next = 0.0;
        }
    }

    /* 2. Static 2x2 Cholesky correlated white pairs */
    for (i = 0; i < ctx->n_corrs; i++) {
        tn_corr_pair *cp = &ctx->corrs[i];
        double w1, w2, orth;
        cp->i1_prev = cp->i1_next;
        cp->i2_prev = cp->i2_next;
        if (cp->psd1 <= TN_PSD_FLOOR && cp->psd2 <= TN_PSD_FLOOR) {
            cp->i1_next = 0.0;
            cp->i2_next = 0.0;
            continue;
        }
        w1 = tn_gauss(ctx->seed ^ 0xc077e1a7ULL, cp->key, next_idx * 2ULL);
        w2 = tn_gauss(ctx->seed ^ 0xc077e1a7ULL, cp->key, next_idx * 2ULL + 1ULL);
        orth = sqrt(MAX(0.0, 1.0 - cp->rho * cp->rho));
        cp->i1_next = (cp->psd1 > TN_PSD_FLOOR)
                      ? sqrt(cp->psd1 * inv_2dt) * ctx->scale * w1
                      : 0.0;
        cp->i2_next = (cp->psd2 > TN_PSD_FLOOR)
                      ? sqrt(cp->psd2 * inv_2dt) * ctx->scale * (cp->rho * w1 + orth * w2)
                      : 0.0;
    }

    /* 3. Quadrature HPF correlated pairs (e.g. BSIM4 tnoiMod=2) and pure f^2 */
    for (i = 0; i < ctx->n_hpfs; i++) {
        tn_hpf_pair *hp = &ctx->hpfs[i];
        double wm1, w0, wp1;
        hp->i1_prev = hp->i1_next;
        hp->i2_prev = hp->i2_next;
        wm1 = tn_gauss(ctx->seed ^ 0x6a7ed915ULL, hp->key, next_idx - 1ULL);
        w0  = tn_gauss(ctx->seed ^ 0x6a7ed915ULL, hp->key, next_idx);
        wp1 = tn_gauss(ctx->seed ^ 0x6a7ed915ULL, hp->key, next_idx + 1ULL);

        hp->i1_next = (hp->psd1 > TN_PSD_FLOOR)
                      ? sqrt(hp->psd1 * inv_2dt) * ctx->scale * w0
                      : 0.0;

        if (hp->pure_f2) {
            if (hp->k_f2 > 0.0) {
                double d = (0.5 / (2.0 * M_PI)) * ctx->inv_dt * (wp1 - wm1);
                hp->i2_next = sqrt(hp->k_f2 * inv_2dt) * ctx->scale * d;
            } else {
                hp->i2_next = 0.0;
            }
        } else if (hp->psd2_inf > TN_PSD_FLOOR && hp->tau > 0.0) {
            double d = hp->tau * 0.5 * ctx->inv_dt * (wp1 - wm1);
            double y;
            if (hp->use_lpf && hp->tau > 0.05 * ctx->dt) {
                double a = exp(-ctx->dt / hp->tau);
                hp->lpf_state = a * hp->lpf_state + (1.0 - a) * d;
                y = hp->lpf_state;
            } else {
                hp->lpf_state = d;
                y = d;
            }
            hp->i2_next = hp->sign * sqrt(hp->psd2_inf * inv_2dt) * ctx->scale * y;
        } else {
            hp->i2_next = 0.0;
        }
    }

    /* 4. Time-varying 1/f flicker banks */
    for (i = 0; i < ctx->n_flickers; i++) {
        tn_flicker_src *fs = &ctx->flickers[i];
        double eta = 0.0;
        uint64_t stream_id = fs->key ? fs->key : (uint64_t)(i + 1);
        fs->y_prev = fs->y_next;
        if (!fs->initialized) {
            fs->y_next = 0.0;
            continue;
        }
        for (p = 0; p < fs->n_poles; p++) {
            double w = tn_gauss(ctx->seed ^ 0xa53c9e17ULL,
                                stream_id,
                                next_idx * (uint64_t)TN_MAX_POLES + (uint64_t)p);
            fs->x[p] = fs->a[p] * fs->x[p] + fs->b[p] * w;
            eta += fs->c[p] * fs->x[p];
        }
        if (fs->psd_1hz > TN_PSD_FLOOR) {
            fs->y_next = sqrt(fs->psd_1hz) * ctx->scale * eta;
        } else {
            fs->y_next = 0.0;
        }
    }
}

/* ---------- Public API ---------- */

int
trannoise_requested(JOB *job)
{
    return job && job->JOBname &&
        strcmp(job->JOBname, "Transient Analysis") == 0 &&
        ((TRANan *) job)->TRANnoiseFmax > 0.0;
}

int
trannoise_init(CKTcircuit *ckt, TRANan *job)
{
    struct trannoise_ctx *ctx;
    NOISEAN nj;
    Ndata   data;
    JOB    *old_job;
    int     old_anal;
    int     i, g, osr;
    double  fmin, fmax, dt;
#ifdef XSPICE
    Mif_Boolean_t mif_init = g_mif_info.circuit.anal_init;
    Mif_Analysis_t mif_type = g_mif_info.circuit.anal_type;
#endif

    if (!ckt || !job || job->TRANnoiseFmax <= 0.0)
        return OK;

    trannoise_free(ckt);

    fmax = job->TRANnoiseFmax;
    fmin = job->TRANnoiseFmin;
    if (fmin <= 0.0) {
        fmin = (ckt->CKTfinalTime > 0.0) ? (1.0 / ckt->CKTfinalTime) : 1.0;
    }
    if (fmin >= fmax)
        fmin = fmax * 1.0e-3;

    osr = job->TRANnoiseOsr;
    if (osr <= 0)
        osr = 6;
    if (osr < 2)
        osr = 2;
    if (osr > 32)
        osr = 32;

    dt = 1.0 / (2.0 * (double)osr * fmax);

    ctx = TMALLOC(struct trannoise_ctx, 1);
    if (!ctx)
        return E_NOMEM;
    memset(ctx, 0, sizeof(*ctx));

    ctx->fmax = fmax;
    ctx->fmin = fmin;
    ctx->dt = dt;
    ctx->inv_dt = 1.0 / dt;
    ctx->scale = (job->TRANnoiseScaleGiven) ? job->TRANnoiseScale : 1.0;
    ctx->seed = (job->TRANnoiseSeedGiven) ? (uint64_t)(int64_t)job->TRANnoiseSeed : 1ULL;
    ctx->osr = osr;
    ctx->enable_flicker = (job->TRANnoiseFlickerGiven) ? (job->TRANnoiseFlicker != 0) : 1;
    ctx->cur_idx = 0;

    ckt->CKTtranNoise = ctx;

    /* Run N_OPEN naming pass once to discover built-in summary slots and detect
     * family total slots (a slot whose name is a proper prefix of slot g-1). */
    memset(&nj, 0, sizeof(nj));
    nj.NStpsSm = 1;
    nj.JOBname = "trannoise";
    memset(&data, 0, sizeof(data));

    old_job = ckt->CKTcurJob;
    old_anal = ckt->CKTcurrentAnalysis;
    ckt->CKTcurJob = (JOB *)&nj;
    ckt->CKTcurrentAnalysis = DOING_TRAN | DOING_TRANNOISE;

    for (i = 0; i < DEVmaxnum; i++) {
        if (DEVices[i] && DEVices[i]->DEVnoise && ckt->CKThead[i]) {
            double dummy = 0.0;
            DEVices[i]->DEVnoise(N_DENS, N_OPEN, ckt->CKThead[i], ckt, &data, &dummy);
        }
    }

    ckt->CKTcurJob = old_job;
    ckt->CKTcurrentAnalysis = old_anal;
#ifdef XSPICE
    g_mif_info.circuit.anal_init = mif_init;
    g_mif_info.circuit.anal_type = mif_type;
#endif

    ctx->n_slots = data.numPlots;
    if (ctx->n_slots > 0) {
        ctx->is_total = TMALLOC(int, ctx->n_slots);
        ctx->slot_kind = TMALLOC(unsigned char, ctx->n_slots);
        ctx->slot_n1 = TMALLOC(int, ctx->n_slots);
        ctx->slot_n2 = TMALLOC(int, ctx->n_slots);
        ctx->slot_to_flicker = TMALLOC(int, ctx->n_slots);
        ctx->out_vec = TMALLOC(double, ctx->n_slots);
        ctx->out_vec_p2 = TMALLOC(double, ctx->n_slots);
        if (!ctx->is_total || !ctx->slot_kind || !ctx->slot_n1 || !ctx->slot_n2 ||
            !ctx->slot_to_flicker || !ctx->out_vec || !ctx->out_vec_p2) {
            tfree(data.namelist);
            trannoise_free(ckt);
            return E_NOMEM;
        }
        for (g = 0; g < ctx->n_slots; g++) {
            ctx->is_total[g] = 0;
            ctx->slot_kind[g] = TN_SLOT_UNKNOWN;
            ctx->slot_n1[g] = 0;
            ctx->slot_n2[g] = 0;
            ctx->slot_to_flicker[g] = -1;
            if (g > 0 && data.namelist[g] && data.namelist[g - 1]) {
                const char *cur = (const char *)data.namelist[g];
                const char *prev = (const char *)data.namelist[g - 1];
                size_t lc = strlen(cur);
                size_t lp = strlen(prev);
                if (lc > 0 && lc < lp && strncmp(cur, prev, lc) == 0 &&
                    (prev[lc] == '.' || prev[lc] == '_')) {
                    ctx->is_total[g] = 1;
                } else if (lc > 6 && strcmp(cur + lc - 6, "_total") == 0) {
                    /* XSPICE declarative groups: _nv_total, _nc_total */
                    ctx->is_total[g] = 1;
                }
            }
        }
    }
    tfree(data.namelist);

    /* Ensure transient timestep does not exceed noise grid spacing */
    if (ckt->CKTmaxStep > dt)
        ckt->CKTmaxStep = dt;
    if (ckt->CKTdelta > dt)
        ckt->CKTdelta = 0.5 * dt;

    /* Initial probe at t = 0 operating point; set prev = 0, compute next for t = dt */
    tn_probe_all_devices(ckt, ctx);
    tn_advance_one_grid(ctx, 1);

    if (!ft_noacctprint && !ft_noinitprint) {
        fprintf(stdout,
                "Device transient noise active: fmax=%g Hz, fmin=%g Hz, "
                "dt=%g s (osr=%d), seed=%llu, scale=%g, "
                "white_pairs=%d, flicker_sources=%d, corr_pairs=%d, hpf_pairs=%d\n",
                ctx->fmax, ctx->fmin, ctx->dt, ctx->osr,
                (unsigned long long)ctx->seed, ctx->scale,
                ctx->n_pairs, ctx->n_flickers, ctx->n_corrs, ctx->n_hpfs);
    }

    return OK;
}

void
trannoise_free(CKTcircuit *ckt)
{
    struct trannoise_ctx *ctx;
    if (!ckt || !ckt->CKTtranNoise)
        return;
    ctx = ckt->CKTtranNoise;
    tfree(ctx->pairs);
    tfree(ctx->ht_keys);
    tfree(ctx->ht_vals);
    tfree(ctx->corrs);
    tfree(ctx->hpfs);
    tfree(ctx->flickers);
    tfree(ctx->slot_to_flicker);
    tfree(ctx->is_total);
    tfree(ctx->slot_kind);
    tfree(ctx->slot_n1);
    tfree(ctx->slot_n2);
    tfree(ctx->out_vec);
    tfree(ctx->out_vec_p2);
    tfree(ctx->ngains);
    tfree(ctx);
    ckt->CKTtranNoise = NULL;
}

void
trannoise_limit_delta(CKTcircuit *ckt)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    double t_next, rem;

    if (!ctx)
        return;

    if (ckt->CKTdelta > ctx->dt)
        ckt->CKTdelta = ctx->dt;

    t_next = (double)(ctx->cur_idx + 1) * ctx->dt;
    rem = t_next - ckt->CKTtime;
    if (rem <= ckt->CKTdelmin)
        return;

    if (ckt->CKTdelta > rem * (1.0 - 1.0e-6)) {
        /* reaches the next grid point (almost): land on it in one step */
        ckt->CKTdelta = rem;
    } else if (ckt->CKTdelta > 0.65 * rem && rem > 2.0 * ckt->CKTdelmin) {
        /* Avoid leaving a tiny sliver step just before t_next */
        ckt->CKTdelta = 0.5 * rem;
    }
}

void
trannoise_accept(CKTcircuit *ckt)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    double t_next;
    uint64_t target_idx;

    if (!ctx)
        return;

    t_next = (double)(ctx->cur_idx + 1) * ctx->dt;
    if (ckt->CKTtime + 1.0e-9 * ctx->dt < t_next)
        return;

    target_idx = (uint64_t)floor(ckt->CKTtime * ctx->inv_dt + 1.0e-9);
    if (target_idx <= ctx->cur_idx)
        return;

    /* Re-probe instantaneous bias-dependent device noise at accepted state */
    tn_probe_all_devices(ckt, ctx);

    while (ctx->cur_idx < target_idx) {
        ctx->cur_idx++;
        tn_advance_one_grid(ctx, ctx->cur_idx + 1);
    }
}

static inline void
tn_stamp_branch(CKTcircuit *ckt, int n1, int n2, double ic)
{
    if (ic != 0.0) {
        if (n1 > 0)
            ckt->CKTrhs[n1] -= ic;
        if (n2 > 0)
            ckt->CKTrhs[n2] += ic;
    }
}

void
trannoise_stamp_rhs(CKTcircuit *ckt)
{
    struct trannoise_ctx *ctx = ckt->CKTtranNoise;
    double t0, u, om_u;
    int i;

    if (!ctx || ckt->CKTtime <= 0.0)
        return;

    t0 = (double)ctx->cur_idx * ctx->dt;
    u = (ckt->CKTtime - t0) * ctx->inv_dt;
    if (u < 0.0)
        u = 0.0;
    else if (u > 1.0)
        u = 1.0;
    om_u = 1.0 - u;

    for (i = 0; i < ctx->n_pairs; i++) {
        const tn_white_pair *wp = &ctx->pairs[i];
        tn_stamp_branch(ckt, wp->n1, wp->n2, om_u * wp->i_prev + u * wp->i_next);
    }

    for (i = 0; i < ctx->n_corrs; i++) {
        const tn_corr_pair *cp = &ctx->corrs[i];
        tn_stamp_branch(ckt, cp->n1, cp->n2, om_u * cp->i1_prev + u * cp->i1_next);
        tn_stamp_branch(ckt, cp->n3, cp->n4, om_u * cp->i2_prev + u * cp->i2_next);
    }

    for (i = 0; i < ctx->n_hpfs; i++) {
        const tn_hpf_pair *hp = &ctx->hpfs[i];
        double i1 = om_u * hp->i1_prev + u * hp->i1_next;
        double i2 = om_u * hp->i2_prev + u * hp->i2_next;
        tn_stamp_branch(ckt, hp->n1, hp->n2, i1 - hp->qdrat * i2);
        tn_stamp_branch(ckt, hp->n3, hp->n4, i2);
    }

    for (i = 0; i < ctx->n_flickers; i++) {
        const tn_flicker_src *fs = &ctx->flickers[i];
        tn_stamp_branch(ckt, fs->n1, fs->n2, om_u * fs->y_prev + u * fs->y_next);
    }
}
