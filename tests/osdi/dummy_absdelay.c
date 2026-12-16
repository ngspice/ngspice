/* Minimal OSDI 0.5 module with one absdelay() slot, written without OpenVAF.
 *
 * Implements the behavioral equation:
 *     V(out) <+ absdelay(gain * V(in) + offset, td);
 *
 * Node layout matches OpenVAF's synthesized absdelay lowering:
 *   0: in       (terminal)
 *   1: out      (terminal)
 *   2: y_synth  (internal node: V(y_synth) - gain * V(in) - offset = 0)
 *   3: z        (internal node: stamped by ngspice absdelay_stamp_dc / tran / ac)
 *   4: flow_out (branch flow node for V(out) <+ V(z))
 */

#include <stddef.h>
#include "osdi.h"

#if defined(_WIN32)
#define EXPORT __declspec(dllexport)
#elif defined(__GNUC__)
#define EXPORT __attribute__((visibility("default")))
#else
#define EXPORT
#endif

enum {
    NODE_IN = 0,
    NODE_OUT,
    NODE_Y,
    NODE_Z,
    NODE_FLOW_OUT,
    NUM_NODES
};

enum {
    PARAM_TD = 0,
    PARAM_GAIN,
    PARAM_OFFSET,
    INSTANCE_PARAM_COUNT
};

typedef struct {
    double values[INSTANCE_PARAM_COUNT];
    bool given[INSTANCE_PARAM_COUNT];
} InstanceParameters;

typedef struct {
    InstanceParameters defaults;
} Model;

typedef struct {
    double *jacobian[5];
    uint32_t node_mapping[NUM_NODES];
    bool collapsed[1];
    InstanceParameters parameters;
    double td;
    double gain;
    double offset;
} Instance;

static void *access_parameter(void *instance_data, void *model_data, uint32_t id, uint32_t flags)
{
    Instance *instance = instance_data;
    Model *model = model_data;
    const bool set = flags & ACCESS_FLAG_SET;
    InstanceParameters *params = (flags & ACCESS_FLAG_INSTANCE)
        ? &instance->parameters
        : &model->defaults;
    if (id < INSTANCE_PARAM_COUNT) {
        params->given[id] |= set;
        return &params->values[id];
    }
    return NULL;
}

static uint32_t given_flag_model(void *model_data, uint32_t id)
{
    const Model *model = model_data;
    return (id < INSTANCE_PARAM_COUNT) ? (uint32_t)model->defaults.given[id] : 0;
}

static uint32_t given_flag_instance(void *instance_data, uint32_t id)
{
    const Instance *instance = instance_data;
    return (id < INSTANCE_PARAM_COUNT) ? (uint32_t)instance->parameters.given[id] : 0;
}

static double resolve_param(const Instance *instance, const Model *model, uint32_t id)
{
    return instance->parameters.given[id]
        ? instance->parameters.values[id]
        : model->defaults.values[id];
}

static void setup_model(void *handle, void *model_data, OsdiSimParas *simulator_parameters,
                        OsdiInitInfo *result)
{
    (void)handle;
    (void)simulator_parameters;
    Model *model = model_data;
    if (!model->defaults.given[PARAM_TD])
        model->defaults.values[PARAM_TD] = 1e-9;
    if (!model->defaults.given[PARAM_GAIN])
        model->defaults.values[PARAM_GAIN] = 1.0;
    if (!model->defaults.given[PARAM_OFFSET])
        model->defaults.values[PARAM_OFFSET] = 0.0;
    *result = (OsdiInitInfo){ 0, 0, NULL };
}

static void setup_instance(void *handle, void *instance_data, void *model_data, double temperature,
                           uint32_t connected_terminals, OsdiSimParas *simulator_parameters,
                           OsdiInitInfo *result)
{
    (void)handle;
    (void)temperature;
    (void)connected_terminals;
    (void)simulator_parameters;
    Instance *instance = instance_data;
    const Model *model = model_data;
    instance->td = resolve_param(instance, model, PARAM_TD);
    instance->gain = resolve_param(instance, model, PARAM_GAIN);
    instance->offset = resolve_param(instance, model, PARAM_OFFSET);
    *result = (OsdiInitInfo){ 0, 0, NULL };
}

static uint32_t eval(void *handle, void *instance_data, void *model_data, OsdiSimInfo *info)
{
    (void)handle;
    (void)instance_data;
    (void)model_data;
    (void)info;
    return 0;
}

static void load_jacobian_resist(void *instance_data, void *model_data)
{
    (void)model_data;
    Instance *instance = instance_data;
    /* (out, flow_out): +1 */
    *instance->jacobian[0] += 1.0;
    /* (y_synth, y_synth): +1, (y_synth, in): -gain */
    *instance->jacobian[1] += 1.0;
    *instance->jacobian[2] -= instance->gain;
    /* (flow_out, out): +1, (flow_out, z): -1 */
    *instance->jacobian[3] += 1.0;
    *instance->jacobian[4] -= 1.0;
}

static void load_jacobian_react(void *instance_data, void *model_data, double alpha)
{
    (void)instance_data;
    (void)model_data;
    (void)alpha;
}

static void load_jacobian_tran(void *instance_data, void *model_data, double alpha)
{
    (void)alpha;
    load_jacobian_resist(instance_data, model_data);
}

static void load_spice_rhs_dc(void *instance_data, void *model_data, double *dst, double *prev_solve)
{
    (void)model_data;
    (void)prev_solve;
    const Instance *instance = instance_data;
    if (instance->offset != 0.0)
        dst[instance->node_mapping[NODE_Y]] += instance->offset;
}

static void load_spice_rhs_tran(void *instance_data, void *model_data, double *dst,
                                double *prev_solve, double alpha)
{
    (void)alpha;
    load_spice_rhs_dc(instance_data, model_data, dst, prev_solve);
}

#define POT_NODE(name) { name, "V", "A", UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX, false }
#define FLOW_NODE(name) { name, "A", "V", UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX, true }

static OsdiNode delay_nodes[NUM_NODES] = {
    POT_NODE("in"),
    POT_NODE("out"),
    POT_NODE("y_synth"),
    POT_NODE("z"),
    FLOW_NODE("flow_out"),
};

static OsdiJacobianEntry delay_entries[] = {
    { { NODE_OUT, NODE_FLOW_OUT }, UINT32_MAX, JACOBIAN_ENTRY_RESIST },
    { { NODE_Y, NODE_Y }, UINT32_MAX, JACOBIAN_ENTRY_RESIST },
    { { NODE_Y, NODE_IN }, UINT32_MAX, JACOBIAN_ENTRY_RESIST },
    { { NODE_FLOW_OUT, NODE_OUT }, UINT32_MAX, JACOBIAN_ENTRY_RESIST },
    { { NODE_FLOW_OUT, NODE_Z }, UINT32_MAX, JACOBIAN_ENTRY_RESIST },
};

static char *td_names[] = { "td" };
static char *gain_names[] = { "gain" };
static char *offset_names[] = { "offset" };

static OsdiParamOpvar parameters[INSTANCE_PARAM_COUNT] = {
    { td_names, 0, "Delay time", "s", PARA_TY_REAL | PARA_KIND_INST, 0 },
    { gain_names, 0, "Input gain", "", PARA_TY_REAL | PARA_KIND_INST, 0 },
    { offset_names, 0, "Input DC offset", "V", PARA_TY_REAL | PARA_KIND_INST, 0 },
};

static OsdiAbsDelay absdelays[] = {
    {
        .y_node = NODE_Y,
        .z_node = NODE_Z,
        .td_offset = offsetof(Instance, td),
        .maxdelay_offset = UINT32_MAX,
    },
};

EXPORT const uint32_t OSDI_VERSION_MAJOR = 0;
EXPORT const uint32_t OSDI_VERSION_MINOR = 5;
EXPORT const uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor);

EXPORT const OsdiDescriptor OSDI_DESCRIPTORS[] = {
    {
        .name = "dummy_absdelay",
        .num_nodes = NUM_NODES,
        .num_terminals = 2,
        .nodes = delay_nodes,
        .num_jacobian_entries = sizeof(delay_entries) / sizeof(delay_entries[0]),
        .jacobian_entries = delay_entries,
        .collapsed_offset = offsetof(Instance, collapsed),
        .num_params = INSTANCE_PARAM_COUNT,
        .num_instance_params = INSTANCE_PARAM_COUNT,
        .param_opvar = parameters,
        .node_mapping_offset = offsetof(Instance, node_mapping),
        .jacobian_ptr_resist_offset = offsetof(Instance, jacobian),
        .bound_step_offset = UINT32_MAX,
        .instance_size = sizeof(Instance),
        .model_size = sizeof(Model),
        .access = access_parameter,
        .setup_model = setup_model,
        .setup_instance = setup_instance,
        .eval = eval,
        .load_spice_rhs_dc = load_spice_rhs_dc,
        .load_spice_rhs_tran = load_spice_rhs_tran,
        .load_jacobian_resist = load_jacobian_resist,
        .load_jacobian_react = load_jacobian_react,
        .load_jacobian_tran = load_jacobian_tran,
        .given_flag_model = given_flag_model,
        .given_flag_instance = given_flag_instance,
        .num_resistive_jacobian_entries = sizeof(delay_entries) / sizeof(delay_entries[0]),
        .num_reactive_jacobian_entries = 0,
        .absdelay_count = 1,
        .absdelays = absdelays,
    },
};

EXPORT const uint32_t OSDI_NUM_DESCRIPTORS = sizeof(OSDI_DESCRIPTORS) / sizeof(OSDI_DESCRIPTORS[0]);
