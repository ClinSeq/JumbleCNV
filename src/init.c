#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_cbs_stat(SEXP x_, SEXP min_width_, SEXP kmax_, SEXP pos_, SEXP min_span_);
SEXP C_cbs_perm(SEXP x_, SEXP nperm_, SEXP min_width_, SEXP kmax_, SEXP v_obs_, SEXP r_, SEXP bdry_, SEXP key_,
                SEXP pos_, SEXP min_span_);
SEXP C_cbs_unif(SEXP key_, SEXP n_);

static const R_CallMethodDef CallEntries[] = {
    {"C_cbs_stat", (DL_FUNC) &C_cbs_stat, 5},
    {"C_cbs_perm", (DL_FUNC) &C_cbs_perm, 10},
    {"C_cbs_unif", (DL_FUNC) &C_cbs_unif, 2},
    {NULL, NULL, 0}
};

void R_init_JumbleCNV(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
