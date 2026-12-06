/**********
Author: 2013 Francesco Lannutti
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bjtdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/klu-binding.h"

int
BJTbindCSC (GENmodel *inModel, CKTcircuit *ckt)
{
    BJTmodel *model = (BJTmodel *)inModel ;
    BJTinstance *here ;
    BindElement i, *matched, *BindStruct ;
    size_t nz ;

    BindStruct = ckt->CKTmatrix->SMPkluMatrix->KLUmatrixBindStructCOO ;
    nz = (size_t)ckt->CKTmatrix->SMPkluMatrix->KLUmatrixLinkedListNZ ;

    /* loop through all the BJT models */
    for ( ; model != NULL ; model = BJTnextModel(model))
    {
        /* loop through all the instances of the model */
        for (here = BJTinstances(model); here != NULL ; here = BJTnextInstance(here))
        {
            CREATE_KLU_BINDING_TABLE(BJTcollCollCXPtr,         BJTcollCollCXBinding,         BJTcolNode,       BJTcollCXNode);
            CREATE_KLU_BINDING_TABLE(BJTbaseBasePrimePtr,      BJTbaseBasePrimeBinding,      BJTbaseNode,      BJTbasePrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTemitEmitPrimePtr,      BJTemitEmitPrimeBinding,      BJTemitNode,      BJTemitPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTcollCXCollPtr,         BJTcollCXCollBinding,         BJTcollCXNode,    BJTcolNode);
            CREATE_KLU_BINDING_TABLE(BJTcolPrimeBasePrimePtr,  BJTcolPrimeBasePrimeBinding,  BJTcolPrimeNode,  BJTbasePrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTcolPrimeEmitPrimePtr,  BJTcolPrimeEmitPrimeBinding,  BJTcolPrimeNode,  BJTemitPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTbasePrimeBasePtr,      BJTbasePrimeBaseBinding,      BJTbasePrimeNode, BJTbaseNode);
            CREATE_KLU_BINDING_TABLE(BJTbasePrimeColPrimePtr,  BJTbasePrimeColPrimeBinding,  BJTbasePrimeNode, BJTcolPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTbasePrimeEmitPrimePtr, BJTbasePrimeEmitPrimeBinding, BJTbasePrimeNode, BJTemitPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTemitPrimeEmitPtr,      BJTemitPrimeEmitBinding,      BJTemitPrimeNode, BJTemitNode);
            CREATE_KLU_BINDING_TABLE(BJTemitPrimeColPrimePtr,  BJTemitPrimeColPrimeBinding,  BJTemitPrimeNode, BJTcolPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTemitPrimeBasePrimePtr, BJTemitPrimeBasePrimeBinding, BJTemitPrimeNode, BJTbasePrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTcolColPtr,             BJTcolColBinding,             BJTcolNode,       BJTcolNode);
            CREATE_KLU_BINDING_TABLE(BJTbaseBasePtr,           BJTbaseBaseBinding,           BJTbaseNode,      BJTbaseNode);
            CREATE_KLU_BINDING_TABLE(BJTemitEmitPtr,           BJTemitEmitBinding,           BJTemitNode,      BJTemitNode);
            CREATE_KLU_BINDING_TABLE(BJTcolPrimeColPrimePtr,   BJTcolPrimeColPrimeBinding,   BJTcolPrimeNode,  BJTcolPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTbasePrimeBasePrimePtr, BJTbasePrimeBasePrimeBinding, BJTbasePrimeNode, BJTbasePrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTemitPrimeEmitPrimePtr, BJTemitPrimeEmitPrimeBinding, BJTemitPrimeNode, BJTemitPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTsubstSubstPtr,         BJTsubstSubstBinding,         BJTsubstNode,     BJTsubstNode);
            if (model -> BJTsubs == LATERAL) {
              here -> BJTsubstConNode = here -> BJTbasePrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTbasePrimeBasePrimePtr;
            } else {
              here -> BJTsubstConNode = here -> BJTcolPrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTcolPrimeColPrimePtr;
            }
            CREATE_KLU_BINDING_TABLE(BJTsubstConSubstPtr,      BJTsubstConSubstBinding,      BJTsubstConNode,  BJTsubstNode);
            CREATE_KLU_BINDING_TABLE(BJTsubstSubstConPtr,      BJTsubstSubstConBinding,      BJTsubstNode,     BJTsubstConNode);
            CREATE_KLU_BINDING_TABLE(BJTbaseColPrimePtr,       BJTbaseColPrimeBinding,       BJTbaseNode,      BJTcolPrimeNode);
            CREATE_KLU_BINDING_TABLE(BJTcolPrimeBasePtr,       BJTcolPrimeBaseBinding,       BJTcolPrimeNode,  BJTbaseNode);

            CREATE_KLU_BINDING_TABLE(BJTcollCXcollCXPtr,       BJTcollCXcollCXBinding,       BJTcollCXNode,    BJTcollCXNode);

            if(model->BJTintCollResistGiven) {
                CREATE_KLU_BINDING_TABLE(BJTcollCXBasePrimePtr, BJTcollCXBasePrimeBinding, BJTcollCXNode,    BJTbasePrimeNode);
                CREATE_KLU_BINDING_TABLE(BJTbasePrimeCollCXPtr, BJTbasePrimeCollCXBinding, BJTbasePrimeNode, BJTcollCXNode);
                CREATE_KLU_BINDING_TABLE(BJTcolPrimeCollCXPtr,  BJTcolPrimeCollCXBinding,  BJTcolPrimeNode,  BJTcollCXNode);
                CREATE_KLU_BINDING_TABLE(BJTcollCXColPrimePtr,  BJTcollCXColPrimeBinding,  BJTcollCXNode,    BJTcolPrimeNode);
            }
            if (BJTselfheat(here)) {
                CREATE_KLU_BINDING_TABLE(BJTcolTempPtr,         BJTcolTempBinding,         BJTcolNode,        BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTbaseTempPtr,        BJTbaseTempBinding,        BJTbaseNode,       BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTemitTempPtr,        BJTemitTempBinding,        BJTemitNode,       BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTcollCXTempPtr,      BJTcollCXTempBinding,      BJTcollCXNode,     BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTcolPrimeTempPtr,    BJTcolPrimeTempBinding,    BJTcolPrimeNode,   BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTbasePrimeTempPtr,   BJTbasePrimeTempBinding,   BJTbasePrimeNode,  BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTemitPrimeTempPtr,   BJTemitPrimeTempBinding,   BJTemitPrimeNode,  BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTsubstTempPtr,       BJTsubstTempBinding,       BJTsubstNode,      BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTsubstConTempPtr,    BJTsubstConTempBinding,    BJTsubstConNode,    BJTtempNode);
                CREATE_KLU_BINDING_TABLE(BJTtempColPtr,         BJTtempColBinding,         BJTtempNode,       BJTcolNode);
                CREATE_KLU_BINDING_TABLE(BJTtempBasePtr,        BJTtempBaseBinding,        BJTtempNode,       BJTbaseNode);
                CREATE_KLU_BINDING_TABLE(BJTtempEmitPtr,        BJTtempEmitBinding,        BJTtempNode,       BJTemitNode);
                CREATE_KLU_BINDING_TABLE(BJTtempCollCXPtr,      BJTtempCollCXBinding,      BJTtempNode,       BJTcollCXNode);
                CREATE_KLU_BINDING_TABLE(BJTtempColPrimePtr,    BJTtempColPrimeBinding,    BJTtempNode,       BJTcolPrimeNode);
                CREATE_KLU_BINDING_TABLE(BJTtempBasePrimePtr,   BJTtempBasePrimeBinding,   BJTtempNode,       BJTbasePrimeNode);
                CREATE_KLU_BINDING_TABLE(BJTtempEmitPrimePtr,   BJTtempEmitPrimeBinding,   BJTtempNode,       BJTemitPrimeNode);
                CREATE_KLU_BINDING_TABLE(BJTtempSubstPtr,       BJTtempSubstBinding,       BJTtempNode,       BJTsubstNode);
                CREATE_KLU_BINDING_TABLE(BJTtempSubstConPtr,    BJTtempSubstConBinding,    BJTtempNode,        BJTsubstConNode);
                CREATE_KLU_BINDING_TABLE(BJTtempTempPtr,        BJTtempTempBinding,        BJTtempNode,       BJTtempNode);
            }
        }
    }

    return (OK) ;
}

int
BJTbindCSCComplex (GENmodel *inModel, CKTcircuit *ckt)
{
    BJTmodel *model = (BJTmodel *)inModel ;
    BJTinstance *here ;

    NG_IGNORE (ckt) ;

    /* loop through all the BJT models */
    for ( ; model != NULL ; model = BJTnextModel(model))
    {
        /* loop through all the instances of the model */
        for (here = BJTinstances(model); here != NULL ; here = BJTnextInstance(here))
        {
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCollCXPtr,         BJTcollCollCXBinding,         BJTcolNode,       BJTcollCXNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbaseBasePrimePtr,      BJTbaseBasePrimeBinding,      BJTbaseNode,      BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitEmitPrimePtr,      BJTemitEmitPrimeBinding,      BJTemitNode,      BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCXCollPtr,         BJTcollCXCollBinding,         BJTcollCXNode,    BJTcolNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeBasePrimePtr,  BJTcolPrimeBasePrimeBinding,  BJTcolPrimeNode,  BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeEmitPrimePtr,  BJTcolPrimeEmitPrimeBinding,  BJTcolPrimeNode,  BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeBasePtr,      BJTbasePrimeBaseBinding,      BJTbasePrimeNode, BJTbaseNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeColPrimePtr,  BJTbasePrimeColPrimeBinding,  BJTbasePrimeNode, BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeEmitPrimePtr, BJTbasePrimeEmitPrimeBinding, BJTbasePrimeNode, BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitPrimeEmitPtr,      BJTemitPrimeEmitBinding,      BJTemitPrimeNode, BJTemitNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitPrimeColPrimePtr,  BJTemitPrimeColPrimeBinding,  BJTemitPrimeNode, BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitPrimeBasePrimePtr, BJTemitPrimeBasePrimeBinding, BJTemitPrimeNode, BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolColPtr,             BJTcolColBinding,             BJTcolNode,       BJTcolNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbaseBasePtr,           BJTbaseBaseBinding,           BJTbaseNode,      BJTbaseNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitEmitPtr,           BJTemitEmitBinding,           BJTemitNode,      BJTemitNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeColPrimePtr,   BJTcolPrimeColPrimeBinding,   BJTcolPrimeNode,  BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeBasePrimePtr, BJTbasePrimeBasePrimeBinding, BJTbasePrimeNode, BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitPrimeEmitPrimePtr, BJTemitPrimeEmitPrimeBinding, BJTemitPrimeNode, BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTsubstSubstPtr,         BJTsubstSubstBinding,         BJTsubstNode,     BJTsubstNode);
            if (model -> BJTsubs == LATERAL) {
              here -> BJTsubstConNode = here -> BJTbasePrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTbasePrimeBasePrimePtr;
            } else {
              here -> BJTsubstConNode = here -> BJTcolPrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTcolPrimeColPrimePtr;
            }
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTsubstConSubstPtr,      BJTsubstConSubstBinding,      BJTsubstConNode,  BJTsubstNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTsubstSubstConPtr,      BJTsubstSubstConBinding,      BJTsubstNode,     BJTsubstConNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbaseColPrimePtr,       BJTbaseColPrimeBinding,       BJTbaseNode,      BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeBasePtr,       BJTcolPrimeBaseBinding,       BJTcolPrimeNode,  BJTbaseNode);

            CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCXcollCXPtr,       BJTcollCXcollCXBinding,       BJTcollCXNode,    BJTcollCXNode);

            if(model->BJTintCollResistGiven) {
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCXBasePrimePtr, BJTcollCXBasePrimeBinding, BJTcollCXNode,    BJTbasePrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeCollCXPtr, BJTbasePrimeCollCXBinding, BJTbasePrimeNode, BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeCollCXPtr,  BJTcolPrimeCollCXBinding,  BJTcolPrimeNode,  BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCXColPrimePtr,  BJTcollCXColPrimeBinding,  BJTcollCXNode,    BJTcolPrimeNode);
            }
            if (BJTselfheat(here)) {
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolTempPtr,         BJTcolTempBinding,         BJTcolNode,        BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbaseTempPtr,        BJTbaseTempBinding,        BJTbaseNode,       BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitTempPtr,        BJTemitTempBinding,        BJTemitNode,       BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcollCXTempPtr,      BJTcollCXTempBinding,      BJTcollCXNode,     BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTcolPrimeTempPtr,    BJTcolPrimeTempBinding,    BJTcolPrimeNode,   BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTbasePrimeTempPtr,   BJTbasePrimeTempBinding,   BJTbasePrimeNode,  BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTemitPrimeTempPtr,   BJTemitPrimeTempBinding,   BJTemitPrimeNode,  BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTsubstTempPtr,       BJTsubstTempBinding,       BJTsubstNode,      BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTsubstConTempPtr,    BJTsubstConTempBinding,    BJTsubstConNode,    BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempColPtr,         BJTtempColBinding,         BJTtempNode,       BJTcolNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempBasePtr,        BJTtempBaseBinding,        BJTtempNode,       BJTbaseNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempEmitPtr,        BJTtempEmitBinding,        BJTtempNode,       BJTemitNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempCollCXPtr,      BJTtempCollCXBinding,      BJTtempNode,       BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempColPrimePtr,    BJTtempColPrimeBinding,    BJTtempNode,       BJTcolPrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempBasePrimePtr,   BJTtempBasePrimeBinding,   BJTtempNode,       BJTbasePrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempEmitPrimePtr,   BJTtempEmitPrimeBinding,   BJTtempNode,       BJTemitPrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempSubstPtr,       BJTtempSubstBinding,       BJTtempNode,       BJTsubstNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempSubstConPtr,    BJTtempSubstConBinding,    BJTtempNode,        BJTsubstConNode);
                CONVERT_KLU_BINDING_TABLE_TO_COMPLEX(BJTtempTempPtr,        BJTtempTempBinding,        BJTtempNode,       BJTtempNode);
            }
        }
    }

    return (OK) ;
}

int
BJTbindCSCComplexToReal (GENmodel *inModel, CKTcircuit *ckt)
{
    BJTmodel *model = (BJTmodel *)inModel ;
    BJTinstance *here ;

    NG_IGNORE (ckt) ;

    /* loop through all the BJT models */
    for ( ; model != NULL ; model = BJTnextModel(model))
    {
        /* loop through all the instances of the model */
        for (here = BJTinstances(model); here != NULL ; here = BJTnextInstance(here))
        {
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCollCXPtr,         BJTcollCollCXBinding,         BJTcolNode,       BJTcollCXNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbaseBasePrimePtr,      BJTbaseBasePrimeBinding,      BJTbaseNode,      BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitEmitPrimePtr,      BJTemitEmitPrimeBinding,      BJTemitNode,      BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCXCollPtr,         BJTcollCXCollBinding,         BJTcollCXNode,    BJTcolNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeBasePrimePtr,  BJTcolPrimeBasePrimeBinding,  BJTcolPrimeNode,  BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeEmitPrimePtr,  BJTcolPrimeEmitPrimeBinding,  BJTcolPrimeNode,  BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeBasePtr,      BJTbasePrimeBaseBinding,      BJTbasePrimeNode, BJTbaseNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeColPrimePtr,  BJTbasePrimeColPrimeBinding,  BJTbasePrimeNode, BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeEmitPrimePtr, BJTbasePrimeEmitPrimeBinding, BJTbasePrimeNode, BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitPrimeEmitPtr,      BJTemitPrimeEmitBinding,      BJTemitPrimeNode, BJTemitNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitPrimeColPrimePtr,  BJTemitPrimeColPrimeBinding,  BJTemitPrimeNode, BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitPrimeBasePrimePtr, BJTemitPrimeBasePrimeBinding, BJTemitPrimeNode, BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolColPtr,             BJTcolColBinding,             BJTcolNode,       BJTcolNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbaseBasePtr,           BJTbaseBaseBinding,           BJTbaseNode,      BJTbaseNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitEmitPtr,           BJTemitEmitBinding,           BJTemitNode,      BJTemitNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeColPrimePtr,   BJTcolPrimeColPrimeBinding,   BJTcolPrimeNode,  BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeBasePrimePtr, BJTbasePrimeBasePrimeBinding, BJTbasePrimeNode, BJTbasePrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitPrimeEmitPrimePtr, BJTemitPrimeEmitPrimeBinding, BJTemitPrimeNode, BJTemitPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTsubstSubstPtr,         BJTsubstSubstBinding,         BJTsubstNode,     BJTsubstNode);
            if (model -> BJTsubs == LATERAL) {
              here -> BJTsubstConNode = here -> BJTbasePrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTbasePrimeBasePrimePtr;
            } else {
              here -> BJTsubstConNode = here -> BJTcolPrimeNode;
              here -> BJTsubstConSubstConPtr = here -> BJTcolPrimeColPrimePtr;
            }
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTsubstConSubstPtr,      BJTsubstConSubstBinding,      BJTsubstConNode,  BJTsubstNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTsubstSubstConPtr,      BJTsubstSubstConBinding,      BJTsubstNode,     BJTsubstConNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbaseColPrimePtr,       BJTbaseColPrimeBinding,       BJTbaseNode,      BJTcolPrimeNode);
            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeBasePtr,       BJTcolPrimeBaseBinding,       BJTcolPrimeNode,  BJTbaseNode);

            CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCXcollCXPtr,       BJTcollCXcollCXBinding,       BJTcollCXNode,    BJTcollCXNode);

            if(model->BJTintCollResistGiven) {
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCXBasePrimePtr, BJTcollCXBasePrimeBinding, BJTcollCXNode,    BJTbasePrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeCollCXPtr, BJTbasePrimeCollCXBinding, BJTbasePrimeNode, BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeCollCXPtr,  BJTcolPrimeCollCXBinding,  BJTcolPrimeNode,  BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCXColPrimePtr,  BJTcollCXColPrimeBinding,  BJTcollCXNode,    BJTcolPrimeNode);
            }
            if (BJTselfheat(here)) {
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolTempPtr,         BJTcolTempBinding,         BJTcolNode,        BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbaseTempPtr,        BJTbaseTempBinding,        BJTbaseNode,       BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitTempPtr,        BJTemitTempBinding,        BJTemitNode,       BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcollCXTempPtr,      BJTcollCXTempBinding,      BJTcollCXNode,     BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTcolPrimeTempPtr,    BJTcolPrimeTempBinding,    BJTcolPrimeNode,   BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTbasePrimeTempPtr,   BJTbasePrimeTempBinding,   BJTbasePrimeNode,  BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTemitPrimeTempPtr,   BJTemitPrimeTempBinding,   BJTemitPrimeNode,  BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTsubstTempPtr,       BJTsubstTempBinding,       BJTsubstNode,      BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTsubstConTempPtr,    BJTsubstConTempBinding,    BJTsubstConNode,    BJTtempNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempColPtr,         BJTtempColBinding,         BJTtempNode,       BJTcolNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempBasePtr,        BJTtempBaseBinding,        BJTtempNode,       BJTbaseNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempEmitPtr,        BJTtempEmitBinding,        BJTtempNode,       BJTemitNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempCollCXPtr,      BJTtempCollCXBinding,      BJTtempNode,       BJTcollCXNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempColPrimePtr,    BJTtempColPrimeBinding,    BJTtempNode,       BJTcolPrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempBasePrimePtr,   BJTtempBasePrimeBinding,   BJTtempNode,       BJTbasePrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempEmitPrimePtr,   BJTtempEmitPrimeBinding,   BJTtempNode,       BJTemitPrimeNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempSubstPtr,       BJTtempSubstBinding,       BJTtempNode,       BJTsubstNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempSubstConPtr,    BJTtempSubstConBinding,    BJTtempNode,        BJTsubstConNode);
                CONVERT_KLU_BINDING_TABLE_TO_REAL(BJTtempTempPtr,        BJTtempTempBinding,        BJTtempNode,       BJTtempNode);
            }
        }
    }

    return (OK) ;
}
