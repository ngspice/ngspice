/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1986 Wayne A. Christopher, U. C. Berkeley CAD Group
**********/

/*
 * Stuff to deal with nutmeg "types" for vectors and plots.
 */

#include "ngspice/ngspice.h"
#include "ngspice/cpdefs.h"
#include "ngspice/ftedefs.h"
#include "ngspice/dvec.h"
#include "ngspice/sim.h"
#include "typesdef.h"


#define NUMTYPES (128 + 4)  /* If this is too little we can use a list. */
#define NUMPLOTTYPES 512    /* Since there may be more than 1 pat/type. */

struct type {
    char *t_name;
    char *t_abbrev;
    bool f_name_is_alloc; /* Flag that name was allocated */
    bool f_abbrev_is_alloc; /* Flag that abbrev was allocated */
};

/* The stuff for plot names. */

struct plotab {
    char *p_name;
    char *p_pattern;
    bool f_name_is_alloc; /* Flag that name was allocated */
    bool f_pattern_is_alloc; /* Flag that pattern was allocated */
};

/* note:  This should correspond to SV_ defined in sim.h */
static struct type types[NUMTYPES] = {
    { "notype", NULL, FALSE, FALSE },
    { "time", "s", FALSE, FALSE },
    { "frequency", "Hz", FALSE, FALSE },
    { "voltage", "V", FALSE, FALSE },
    { "current", "A", FALSE, FALSE },
    { "voltage-density", "V/sqrt(Hz)", FALSE, FALSE },
    { "current-density", "A/sqrt(Hz)", FALSE, FALSE },
    { "voltage^2-density", "(V^2)/Hz", FALSE, FALSE },
    { "current^2-density", "(A^2)/Hz", FALSE, FALSE },
    { "voltage^2", "(V^2)", FALSE, FALSE },
    { "current^2", "(A^2)", FALSE, FALSE },
    { "pole", NULL, FALSE, FALSE },
    { "zero", NULL, FALSE, FALSE },
    { "s-param", NULL, FALSE, FALSE },
    { "temp-sweep", "Celsius", FALSE, FALSE },
    { "res-sweep", "Ohms", FALSE, FALSE },
    { "impedance", "Ohms", FALSE, FALSE },
    { "admittance", "Mhos", FALSE, FALSE },
    { "power", "W", FALSE, FALSE },
    { "phase", "rad", FALSE, FALSE },
    { "decibel", "dB", FALSE, FALSE },
    { "capacitance", "F", FALSE, FALSE },
    { "charge", "C", FALSE, FALSE },
    { "temperature", "Celsius", FALSE, FALSE }
};

/* The stuff for plot names. */

static struct plotab plotabs[NUMPLOTTYPES] = {
    { "tran", "transient", FALSE, FALSE },
    /* Enhancement-383: "envelope" CONTAINS "op" -- envel-OP-e. E-367 added an
     * envelope entry, but placed it below this one, where it could never be
     * reached: `envelope` plots came out named op1 and collided with the
     * operating-point plots. It has to precede { "op", "op" }. */
    { "envelope", "envelope", FALSE, FALSE },
    { "op", "op", FALSE, FALSE },
    { "tf", "function", FALSE, FALSE },
    { "dc", "d.c.", FALSE, FALSE },
    { "dc", "dc", FALSE, FALSE },
    { "dc", "transfer", FALSE, FALSE },
    /* Enhancement-368: the PERIODIC small-signal analyses name their plots through
     * beginPlot(analName) with a descriptive string, not a literal, so E-367's
     * literal audit could not see them. Each must precede the GENERAL pattern its
     * name happens to contain, or the general one wins: "PAC Analysis" contains
     * "ac", so it was abbreviated `ac` and collided with ordinary AC plots. */
    /* Enhancement-383: "qpac" contains "pac", so qpac's sweep plot was named
     * pac1 -- the same name .pac uses, and both can exist in one session. */
    { "qpac", "qpac", FALSE, FALSE },
    { "pac", "pac", FALSE, FALSE },
    { "ac", "a.c.", FALSE, FALSE },
    { "ac", "ac", FALSE, FALSE },
    { "pz", "pz", FALSE, FALSE },
    { "pz", "p.z.", FALSE, FALSE },
    { "pz", "pole-zero", FALSE, FALSE},
    { "disto", "disto", FALSE, FALSE },
    { "dist", "dist", FALSE, FALSE },
    /* Enhancement-368: all three of these contain "noise" and were abbreviated
     * `noise`, colliding with ordinary noise plots AND with each other. "qpnoise"
     * also contains "pnoise", so it must come first of the three. */
    { "qpnoise", "qpnoise", FALSE, FALSE },
    { "phasenoise", "phasenoise", FALSE, FALSE },
    { "pnoise", "pnoise", FALSE, FALSE },
    /* Enhancement-487: "phasenoise" contains "noise", so it must precede that
     * entry or the oscillator phase-noise curve would be abbreviated `noise1` and
     * collide with an ordinary .noise run in the same session. Same rule as the
     * qpxf/pxf and spectrum/sp pairs below. */
    { "phasenoise", "phasenoise", FALSE, FALSE },
    { "noise", "noise", FALSE, FALSE },
    { "sens", "sens", FALSE, FALSE },
    { "sens", "sensitivity", FALSE, FALSE },
    { "sens2", "sens2", FALSE, FALSE },
    /* Enhancement-368: "PSP Analysis" contains "sp" -> collided with S-parameters. */
    { "psp", "psp", FALSE, FALSE },
    /* Enhancement-383: "qpxf" contains "pxf" -- same collision as qpac/pac. */
    { "qpxf", "qpxf", FALSE, FALSE },
    { "pxf", "pxf", FALSE, FALSE },
    /* Enhancement-383: "spectrum" contains "sp", so this entry was dead too and
     * the `spec` command's plot was named sp1 -- exactly what .sp (S-parameters)
     * uses. Running both in one session gave sp1/sp2 with nothing to tell them
     * apart. It must stay BELOW { "noise", "noise" }: the noise analysis names a
     * plot "Noise SPECTral Density Curves ...", which is a noise plot and has to
     * keep matching `noise` first. */
    { "spec", "spec", FALSE, FALSE },
    { "sp", "s_par", FALSE, FALSE },
    { "sp", "sp", FALSE, FALSE },
    { "fft", "fft", FALSE, FALSE },
    { "harm", "harm", FALSE, FALSE },
    /* Enhancement-368: QPSS is "Frequency Domain Periodic Steady State Analysis"
     * and PSS is "Time Domain Periodic ..." -- both contain "periodic", so QPSS
     * was abbreviated `pss`. The pattern has to carry the distinguishing words. */
    { "qpss", "frequency domain periodic", FALSE, FALSE },
    { "pss", "periodic", FALSE, FALSE },
    /* Enhancement-367: plots created by the commands this project added had no
     * entry here, so ft_plotabbrev() returned NULL and plot_alloc() fell back to
     * "unknown" -- `sweep` produced unknown4/unknown7/unknown10 rather than
     * sweep1/sweep2/sweep3, and the message it printed ("into the 'sweep'
     * plot") named something `setplot` could not find. The N is a global plot
     * counter, so the numbers were not even consecutive.
     *
     * FIELD ORDER, which reads backwards: {p_name, p_pattern}. The SECOND field
     * is matched -- substring(p_pattern, plotname) -- and the FIRST is what gets
     * returned as the abbreviation, so { "tran", "transient" } means a plot named
     * "transient" is abbreviated "tran". The entries below use the same string
     * twice because for these commands the plot name IS the wanted abbreviation.
     *
     * ORDER MATTERS: the first pattern that matches wins, so a more specific
     * pattern must precede one that is a substring of it -- "sweepwave" before
     * "sweep", or a sweep-waveform plot would be abbreviated "sweep" and collide
     * with the point plot.
     *
     * Enhancement-383: adding an entry is NOT enough, it has to go in the right
     * place, and E-367 got that wrong for `envelope` by adding it here, below
     * { "op", "op" }, where "envel-OP-e" could never reach it. That entry has
     * moved to the head of the table. `qpac`, `qpxf` and `spectrum` were shadowed
     * the same way and are now handled where their general patterns are declared.
     * The rule an entry here must satisfy: no EARLIER p_pattern may be a
     * substring of this plot's name. examples/plotorder_examples asserts it for
     * every name in the tree that reaches plot_alloc(). */
    { "sweepwave", "sweepwave", FALSE, FALSE },
    { "sweep", "sweep", FALSE, FALSE },
    /* Enhancement-487: "hbosc" contains "hb" -- without this entry the autonomous
     * oscillator spectrum was abbreviated `hb1`, indistinguishable from a driven
     * `hb` run in the same session. It must precede { "hb", "hb" }. */
    { "hbosc", "hbosc", FALSE, FALSE },
    { "hb", "hb", FALSE, FALSE },
    { "eye", "eye", FALSE, FALSE },
    { "loadpull", "loadpull", FALSE, FALSE },
    { "rfstab", "rfstab", FALSE, FALSE },
    { "stb", "stb", FALSE, FALSE }
    /* Enhancement-383: plot_alloc("digi") in vectors.c (findvec_alle) deliberately
     * gets NO entry here. That call site overwrites pl_typename with the literal
     * "dig1" on the next line, so whatever this table returned is discarded --
     * adding a "digi" entry would create exactly the unreachable entry this
     * enhancement exists to remove. See Enhancement-383 for what that call site
     * does instead. */
};


/* A command to define types for vectors and plots.  This will generally
 * be used in the Command: field of the rawfile.
 * The syntax is "deftype v typename abbrev", where abbrev will be used to
 * parse things like abbrev(name) and to label axes with M<abbrev>, instead
 * of numbers. It may be ommitted.
 * Also, the command "deftype p plottype pattern ..." will assign plottype as
 * the name to any plot with one of the patterns as its p_name field.
 *
 * Parameter
 * wl: A linked list of strings of words providing arguments to the
 *      deftype command.
 *
 * Remarks
 * The caller must ensure that there are 3 words in the linked
 * list with the v subcommand or the function will cause access violations
 * as it tries to access the required arguments. With the p subcommand,
 * only 2 arguments are strictly required, but the function will not
 * do anything useful unless at least 3 are provided.
 */
void
com_dftype(wordlist *wl)
{
    /* Identify the subcommand and partially validate it */
    const char * const subcmd_word = wl->wl_word;
    const char subcmd_char = *subcmd_word;
    if (subcmd_char == '\0' || subcmd_word[1] != '\0') {
        (void) fprintf(cp_err, "Error: invalid subcommand \"%s\".\n",
                subcmd_word);
        return;
    }

    switch (subcmd_char) {
    case 'v':
    case 'V': {
        wl = wl->wl_next;
        const char * const name = wl->wl_word; /* type name */
        wl = wl->wl_next;
        const char * const abb = wl->wl_word; /* abbreviation */

        /* Test for invalid arguments */
        if ((wl = wl->wl_next) != (wordlist *) NULL) {
            (void) fprintf(cp_err, "Error: extraneous argument%s supplied "
                    "with the v subcommand: \"%s\"",
                    wl->wl_next == (wordlist *) NULL ?  "" : "s",
                    wl->wl_word);
            wl = wl->wl_next;
            for ( ; wl != (wordlist *) NULL; wl = wl->wl_next) {
                (void) fprintf(cp_err, ", \"%s\"", wl->wl_word);
            }
            (void) fprintf(cp_err, "\n");
            return;
        }

        int i;

        /* Sequentially scan :( the defined types until the desired type
         * name is found or all names have been checked. */
        for (i = 0; i < NUMTYPES && types[i].t_name; i++)
            if (cieq(types[i].t_name, name)) 
                break; /* match found at index i */
        if (i == NUMTYPES) { /* array is full */
            fprintf(cp_err, "Error: too many types (%d) defined\n",
                    NUMTYPES);
            return;
        }

        {
            struct type * const type_cur = types + i;
            /* If reached the end of the list of defined types,
             * define a new type */
            if (type_cur->t_name == (char *) NULL) {
                type_cur->t_name = copy(name);
                type_cur->f_name_is_alloc = TRUE;
            }
            else { /* already exists, so may be abbrev to free */
                /* If the abbreviation has already been defined via an
                 * allocated buffer, free the allocation */
                if (type_cur->t_abbrev != (char *) NULL &&
                        type_cur->f_abbrev_is_alloc) {
                    txfree((void *) type_cur->t_abbrev);
                }
            }

            /* Set the new abbreviation */
            type_cur->t_abbrev = copy(abb);
            type_cur->f_abbrev_is_alloc = TRUE;
        }
        break;
    }
    case 'p':
    case 'P': {
        wl = wl->wl_next;
        char * const name = copy(wl->wl_word); /* plot type name */
        bool f_name_used = FALSE; /* flag that name copy alloc is used */

        /* For each pattern supplied in the command, locate it in the
         * list of known patterns or add it if it does not exist and
         * the list is not full. */
        for (wl = wl->wl_next; wl; wl = wl->wl_next) {
            char *pattern = wl->wl_word;
            int i;
            for (i = 0; i < NUMPLOTTYPES && plotabs[i].p_pattern; i++)
                if (cieq(plotabs[i].p_pattern, pattern))
                    break; /* match found at index i */
            if (i == NUMPLOTTYPES) { /* array is full */
                if (!f_name_used) {
                    /* Free the name copy that was never used */
                    txfree((void *) name);
                }
                fprintf(cp_err, "Error: too many plot abs (%d) defined.\n",
                        NUMPLOTTYPES);
                return;
            }

            {
                struct plotab * const plotab_cur = plotabs + i;
                /* If reached the end of the list of defined patterns,
                 * define a new one */
                if (plotab_cur->p_pattern == (char *) NULL) {
                    plotab_cur->p_pattern = copy(pattern);
                    plotab_cur->f_pattern_is_alloc = TRUE;
                }

                /* Assign the name for the pattern. Freeing the old
                 * name, if present, is complicated by the fact that
                 * the same name allocation is used for all matching
                 * patterns. */
                else {
                    char * const p_name_old = plotab_cur->p_name;
                    if (p_name_old != (char *) NULL &&
                            plotab_cur->f_name_is_alloc) {
                        /* Alloc exists. Must free if this is the only use.
                         * Find usage count to make this decision. */
                        int j;
                        int n_use = 0;
                        for (j = 0; j < NUMPLOTTYPES; j++) {
                            const char * const p_name_cur = plotabs[j].p_name;

                            /* Test for end of list */
                            if (p_name_cur == (char *) NULL) { /* end */
                                break;
                            }

                            /* More entries, so check for the allocation of
                             * the old name */
                            if (p_name_cur == p_name_old) { /* match */
                                n_use++;
                            }
                        } /* end of loop over plot types */

                        /* Now can free if the usage count is exactly one,
                         * that use being the current one */
                        if (n_use == 1) {
                            txfree((void *) p_name_old);
                        }
                    } /* end of case that there was an existing name here */
                } /* end of case that there was an old pattern */

                /* Assign the (new) name */
                plotab_cur->p_name = name;
                plotab_cur->f_name_is_alloc = TRUE;
            } /* end of block for assigning pattern and abbrev */
            f_name_used = TRUE; /* flag that the allocated name was used */
        } /* end of loop over patterns */
        break;
    }
    default:
        fprintf(cp_err, "Error: invalid subcommand '%c'. "
                "Expecting 'p' or 'v'.\n", subcmd_char);
        break;
    } /* end of switch over subcommands */
} /* end of function com_dftype */



/* Return the abbreviation associated with a number. */

char *
ft_typabbrev(int typenum)
{
    if ((typenum < NUMTYPES) && (typenum >= 0)) {
        char* tp = types[typenum].t_abbrev;
        if (tp && cieq("rad", tp) && cx_degrees)
            return ("Degree");
        else
            return tp;
    }
    else
        return (NULL);
}


/* Return the typename associated with a number. */

char *
ft_typenames(int typenum)
{
    if ((typenum < NUMTYPES) && (typenum >= 0))
        return (types[typenum].t_name);
    else
        return (NULL);
}


static int
ft_typenum_x(char *type)
{
    int i;

    for (i = 0; i < NUMTYPES && types[i].t_name; i++)
        if (eq(type, types[i].t_name))
            return i;

    return -1;
}


/* Return the type number associated with the name. */

int
ft_typnum(char *name)
{
    int i;

    if (eq(name, "none"))
        name = "notype";

    for (i = 0; (i < NUMTYPES) && types[i].t_name; i++)
        if (cieq(name, types[i].t_name))
            return (i);

    return (SV_NOTYPE);
}


/* For plots... */

char *
ft_plotabbrev(char *string)
{
    char buf[128];
    int i;

    if (!string)
        return (NULL);

    strncpy(buf, string, sizeof(buf));
    buf[sizeof(buf) - 1] = '\0';
    strtolower(buf);

    for (i = 0; i < NUMPLOTTYPES && plotabs[i].p_name; i++)
        if (substring(plotabs[i].p_pattern, buf))
            return (plotabs[i].p_name);

    return (NULL);
}


/* Change the type of a vector. */

void
com_stype(wordlist *wl)
{
    char *type = wl->wl_word;
    int typenum = ft_typenum_x(type);

    if (typenum < 0) {
        fprintf(cp_err, "Error: no such vector type as '%s'\n", type);
            fprintf(cp_err, "    Command 'settype %s %s ...' is ignored\n\n", type, wl->wl_next->wl_word);
        return;
    }

    for (wl = wl->wl_next; wl; wl = wl->wl_next) {
        const char* vecname = wl->wl_word;
        if (*vecname == '@' && ft_curckt && !ft_curckt->ci_runonce) {
            fprintf(cp_err, "Warning: Vector %s is available only after the simulation has been run!\n", vecname);
            fprintf(cp_err, "    Command 'settype %s %s' is ignored\n\n", type, vecname);
            continue;
        }
        struct dvec *v = vec_get(vecname);
        if (!v) {
            fprintf(cp_err, "Warning: no such vector %s.\n", vecname);
            fprintf(cp_err, "    Command 'settype %s %s' is ignored\n\n", type, vecname);
        }
        else
            for (; v; v = v->v_link2)
                if (v->v_flags & VF_PERMANENT)
                    v->v_type = typenum;
    }
}
