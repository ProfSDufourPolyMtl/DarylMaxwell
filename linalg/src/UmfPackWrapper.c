#include "umfpack.h"
#include <ctype.h>
#include <stdio.h>

void umfpack_initialize_ (int *m, int *n, int *ptr, int *ind, double *val, void **Symbolic,
                        double Control [UMFPACK_CONTROL], double Info [UMFPACK_INFO])
{
    umfpack_di_defaults (Control) ;
    (void) umfpack_di_symbolic (*m, *n, ptr, ind, val, Symbolic, Control, Info) ;    
}


void umfpack_factorize_ (int *ptr, int *ind, double *val,void **Symbolic, void **Numeric,
                        double Control [UMFPACK_CONTROL], double Info [UMFPACK_INFO])
{
   (void) umfpack_di_numeric (ptr, ind, val, *Symbolic, Numeric, Control, Info);
   umfpack_di_free_symbolic (Symbolic) ;
}
                        
void umfpack_solve_   (int *sys, double *x, double *b, void **Numeric, 
                       double Control [UMFPACK_CONTROL], double Info [UMFPACK_INFO])
{
    Control [UMFPACK_IRSTEP] = 0 ;
    (void) umfpack_di_solve (*sys, (int *) NULL, (int *) NULL, (double *) NULL, x, b, *Numeric, Control, Info);
}

void umfpack_solve_iterref (int *sys, int *ptr, int *ind, double *val, double *x, 
                            double *b, void **Numeric, double Control [UMFPACK_CONTROL], 
                            double Info [UMFPACK_INFO])
{
    (void) umfpack_di_solve (*sys, ptr, ind, val, x, b, *Numeric, Control, Info) ;
}


void umfpack_finalize_ (void **Numeric)
{
    umfpack_di_free_numeric (Numeric) ;
}
