#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* .Call calls */
extern SEXP _QsRutils_rrarefy_cpp(SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"_QsRutils_rrarefy_cpp", (DL_FUNC) &_QsRutils_rrarefy_cpp, 2},
  {NULL, NULL, 0}
};

void R_init_QsRutils(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
