/* Passes R's vectors to the Blood function deseq2_run (see library.blood) and back. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#define COLUMNS 9

extern int32_t deseq2_run(
    const uint64_t *counts, size_t counts_len, const double *lengths, size_t lengths_len, const uint8_t *samples, size_t samples_len,
    const uint8_t *formula, size_t formula_len, const uint8_t *comparison, size_t comparison_len,
    int32_t shrink, double alpha, double minimum, uint64_t threads, double *table, size_t table_len,
    double *factors, size_t factors_len, double *info, size_t info_len, uint8_t *message, size_t message_len);
extern const char *blood_last_trap_msg(void);

/* `counts` is a double matrix with genes as rows, already checked; `lengths` is another like it, or NULL; `texts` holds the sample table,
   design and comparison in UTF-8. Returns list(status, message, table, factors, info). */
static SEXP call_blood(SEXP counts, SEXP lengths, SEXP texts, SEXP shrink, SEXP alpha, SEXP minimum, SEXP threads) {
    size_t genes = (size_t) Rf_nrows(counts), n = (size_t) Rf_ncols(counts);
    const double *from = REAL(counts);
    uint64_t *values = (uint64_t *) R_alloc(genes * n, sizeof(uint64_t));
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < genes; i++) values[i * n + j] = (uint64_t) from[j * genes + i];
    size_t known = Rf_isNull(lengths) ? 0 : genes * n;
    double *across = (double *) R_alloc(known ? known : 1, sizeof(double));
    for (size_t j = 0; known && j < n; j++)
        for (size_t i = 0; i < genes; i++) across[i * n + j] = REAL(lengths)[j * genes + i];
    double *rows = (double *) R_alloc(genes * COLUMNS, sizeof(double));
    const uint8_t *text[3];
    size_t length[3];
    for (int k = 0; k < 3; k++) {
        text[k] = (const uint8_t *) CHAR(STRING_ELT(texts, k));
        length[k] = strlen(CHAR(STRING_ELT(texts, k)));
    }
    uint8_t message[2001] = {0};

    SEXP result = PROTECT(Rf_allocVector(VECSXP, 5));
    SEXP table = Rf_allocMatrix(REALSXP, (int) genes, COLUMNS);
    SET_VECTOR_ELT(result, 2, table);
    SEXP factors = Rf_allocVector(REALSXP, (R_xlen_t) n);
    SET_VECTOR_ELT(result, 3, factors);
    SEXP info = Rf_allocVector(REALSXP, 4);
    SET_VECTOR_ELT(result, 4, info);

    int32_t status = deseq2_run(
        values, genes * n, across, known, text[0], length[0], text[1], length[1], text[2], length[2],
        Rf_asLogical(shrink) == TRUE, Rf_asReal(alpha), Rf_asReal(minimum), (uint64_t) Rf_asReal(threads),
        rows, genes * COLUMNS, REAL(factors), n, REAL(info), 4, message, 2000);
    const char *said = (const char *) message;
    if (status == 0) {
        said = blood_last_trap_msg();
        if (!said) said = "unknown reason";
    }
    double *to = REAL(table);
    for (size_t k = 0; k < COLUMNS; k++)
        for (size_t i = 0; i < genes; i++) {
            double v = status == 1 ? rows[i * COLUMNS + k] : NA_REAL;
            to[k * genes + i] = isnan(v) ? NA_REAL : v;
        }
    SET_VECTOR_ELT(result, 0, Rf_ScalarInteger(status));
    SET_VECTOR_ELT(result, 1, Rf_ScalarString(Rf_mkCharCE(said, CE_UTF8)));
    UNPROTECT(1);
    return result;
}

static const R_CallMethodDef methods[] = {{"call_blood", (DL_FUNC) &call_blood, 7}, {NULL, NULL, 0}};

void R_init_deseq2blood(DllInfo *dll) {
    R_registerRoutines(dll, NULL, methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
