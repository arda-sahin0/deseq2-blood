/* Passes R's vectors to the Blood functions deseq2_run and deseq2_vst (see library.blood) and back. */
#if defined(_WIN32) && defined(__x86_64__)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif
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
extern int32_t deseq2_vst(
    const uint64_t *counts, size_t counts_len, const double *lengths, size_t lengths_len, const uint8_t *samples, size_t samples_len,
    const uint8_t *formula, size_t formula_len, const uint8_t *comparison, size_t comparison_len,
    uint64_t most, uint64_t threads, double *values, size_t values_len,
    double *factors, size_t factors_len, double *info, size_t info_len, uint8_t *message, size_t message_len);
extern const char *blood_last_trap_msg(void);

/* For Intel and AMD processors with AVX2 there is the same code again, but faster (see tools/build_r.sh): on Linux in the
   same library, and on Windows in a second DLL. The answers are identical. PICK chooses. */
static int fast_allowed = 1;
#if defined(__x86_64__) && (defined(__linux__) || defined(_WIN32))
static int has_avx2(void) {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("bmi") && __builtin_cpu_supports("bmi2") && __builtin_cpu_supports("fma");
}
#endif
#if defined(__linux__) && defined(__x86_64__)
extern int32_t deseq2_run_v3(
    const uint64_t *counts, size_t counts_len, const double *lengths, size_t lengths_len, const uint8_t *samples, size_t samples_len,
    const uint8_t *formula, size_t formula_len, const uint8_t *comparison, size_t comparison_len,
    int32_t shrink, double alpha, double minimum, uint64_t threads, double *table, size_t table_len,
    double *factors, size_t factors_len, double *info, size_t info_len, uint8_t *message, size_t message_len);
extern int32_t deseq2_vst_v3(
    const uint64_t *counts, size_t counts_len, const double *lengths, size_t lengths_len, const uint8_t *samples, size_t samples_len,
    const uint8_t *formula, size_t formula_len, const uint8_t *comparison, size_t comparison_len,
    uint64_t most, uint64_t threads, double *values, size_t values_len,
    double *factors, size_t factors_len, double *info, size_t info_len, uint8_t *message, size_t message_len);
extern const char *blood_last_trap_msg_v3(void);
static int use_fast(void) { return fast_allowed && has_avx2(); }
static void load_fast(void) {}
#define PICK(name) (use_fast() ? name##_v3 : name)
#elif defined(_WIN32) && defined(__x86_64__)
static struct {
    __typeof__(&deseq2_run) deseq2_run;
    __typeof__(&deseq2_vst) deseq2_vst;
    __typeof__(&blood_last_trap_msg) blood_last_trap_msg;
} fast;
static int fast_loaded = 0;
static int use_fast(void) { return fast_allowed && fast_loaded; }
/* Loads deseq2_blood_v3.dll from the folder this DLL is in. If anything is missing, the other one is used. */
static void load_fast(void) {
    static const wchar_t name[] = L"deseq2_blood_v3.dll";
    wchar_t path[4096];
    HMODULE self, library;
    if (!has_avx2()) return;
    if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT, (LPCWSTR) &fast, &self)) return;
    DWORD length = GetModuleFileNameW(self, path, 4096);
    if (length == 0 || length >= 4096) return;
    while (length > 0 && path[length - 1] != L'\\' && path[length - 1] != L'/') length--;
    if (length == 0 || length + sizeof name / sizeof *name > 4096) return;
    memcpy(path + length, name, sizeof name);
    library = LoadLibraryExW(path, NULL, LOAD_WITH_ALTERED_SEARCH_PATH);
    if (!library) return;
    fast.deseq2_run = (__typeof__(&deseq2_run)) (void *) GetProcAddress(library, "deseq2_run");
    fast.deseq2_vst = (__typeof__(&deseq2_vst)) (void *) GetProcAddress(library, "deseq2_vst");
    fast.blood_last_trap_msg = (__typeof__(&blood_last_trap_msg)) (void *) GetProcAddress(library, "blood_last_trap_msg");
    fast_loaded = fast.deseq2_run && fast.deseq2_vst && fast.blood_last_trap_msg;
}
#define PICK(name) (use_fast() ? fast.name : name)
#else
static int use_fast(void) { return 0; }
static void load_fast(void) {}
#define PICK(name) name
#endif

typedef struct {
    size_t genes, n, known;
    uint64_t *counts;
    double *lengths;
    const uint8_t *text[3];
    size_t length[3];
} Input;

/* `counts` is a double matrix with genes as rows, already checked; `lengths` is another like it, or NULL; `texts`
   holds the sample table, design and comparison in UTF-8. The library wants the matrices row by row. */
static Input read_input(SEXP counts, SEXP lengths, SEXP texts) {
    Input in;
    in.genes = (size_t) Rf_nrows(counts);
    in.n = (size_t) Rf_ncols(counts);
    in.known = Rf_isNull(lengths) ? 0 : in.genes * in.n;
    in.counts = (uint64_t *) R_alloc(in.genes * in.n, sizeof(uint64_t));
    in.lengths = (double *) R_alloc(in.known ? in.known : 1, sizeof(double));
    const double *from = REAL(counts);
    for (size_t j = 0; j < in.n; j++)
        for (size_t i = 0; i < in.genes; i++) in.counts[i * in.n + j] = (uint64_t) from[j * in.genes + i];
    for (size_t j = 0; in.known && j < in.n; j++)
        for (size_t i = 0; i < in.genes; i++) in.lengths[i * in.n + j] = REAL(lengths)[j * in.genes + i];
    for (int k = 0; k < 3; k++) {
        in.text[k] = (const uint8_t *) CHAR(STRING_ELT(texts, k));
        in.length[k] = strlen(CHAR(STRING_ELT(texts, k)));
    }
    return in;
}

/* list(status, message, table, factors, info), with room for the last three. The caller protects it. */
static SEXP make_result(size_t genes, size_t columns, size_t n, int details) {
    SEXP result = PROTECT(Rf_allocVector(VECSXP, 5));
    SET_VECTOR_ELT(result, 2, Rf_allocMatrix(REALSXP, (int) genes, (int) columns));
    SET_VECTOR_ELT(result, 3, Rf_allocVector(REALSXP, (R_xlen_t) n));
    SET_VECTOR_ELT(result, 4, Rf_allocVector(REALSXP, details));
    UNPROTECT(1);
    return result;
}

/* Fills in the status, the message and the table from `rows`. */
static void finish(SEXP result, int32_t status, const uint8_t *message, const double *rows) {
    const char *said = (const char *) message;
    if (status == 0) {
        said = PICK(blood_last_trap_msg)();
        if (!said) said = "unknown reason";
    }
    SEXP table = VECTOR_ELT(result, 2);
    size_t genes = (size_t) Rf_nrows(table), columns = (size_t) Rf_ncols(table);
    double *to = REAL(table);
    for (size_t k = 0; k < columns; k++)
        for (size_t i = 0; i < genes; i++) {
            double v = status == 1 ? rows[i * columns + k] : NA_REAL;
            to[k * genes + i] = isnan(v) ? NA_REAL : v;
        }
    SET_VECTOR_ELT(result, 0, Rf_ScalarInteger(status));
    SET_VECTOR_ELT(result, 1, Rf_ScalarString(Rf_mkCharCE(said, CE_UTF8)));
}

static SEXP call_blood(SEXP counts, SEXP lengths, SEXP texts, SEXP shrink, SEXP alpha, SEXP minimum, SEXP threads) {
    Input in = read_input(counts, lengths, texts);
    double *rows = (double *) R_alloc(in.genes * COLUMNS, sizeof(double));
    uint8_t message[2001] = {0};
    SEXP result = PROTECT(make_result(in.genes, COLUMNS, in.n, 6));
    int32_t status = PICK(deseq2_run)(
        in.counts, in.genes * in.n, in.lengths, in.known, in.text[0], in.length[0], in.text[1], in.length[1], in.text[2], in.length[2],
        Rf_asLogical(shrink) == TRUE, Rf_asReal(alpha), Rf_asReal(minimum), (uint64_t) Rf_asReal(threads),
        rows, in.genes * COLUMNS, REAL(VECTOR_ELT(result, 3)), in.n, REAL(VECTOR_ELT(result, 4)), 6, message, 2000);
    finish(result, status, message, rows);
    UNPROTECT(1);
    return result;
}

static SEXP call_vst(SEXP counts, SEXP lengths, SEXP texts, SEXP most, SEXP threads) {
    Input in = read_input(counts, lengths, texts);
    double *rows = (double *) R_alloc(in.genes * in.n, sizeof(double));
    uint8_t message[2001] = {0};
    SEXP result = PROTECT(make_result(in.genes, in.n, in.n, 2));
    int32_t status = PICK(deseq2_vst)(
        in.counts, in.genes * in.n, in.lengths, in.known, in.text[0], in.length[0], in.text[1], in.length[1], in.text[2], in.length[2],
        (uint64_t) Rf_asReal(most), (uint64_t) Rf_asReal(threads),
        rows, in.genes * in.n, REAL(VECTOR_ELT(result, 3)), in.n, REAL(VECTOR_ELT(result, 4)), 2, message, 2000);
    finish(result, status, message, rows);
    UNPROTECT(1);
    return result;
}

/* For the tests: allows the faster code or not, and returns whether it will be used. */
static SEXP allow_fast(SEXP allow) {
    fast_allowed = Rf_asLogical(allow) == TRUE;
    return Rf_ScalarLogical(use_fast());
}

static const R_CallMethodDef methods[] = {
    {"call_blood", (DL_FUNC) &call_blood, 7}, {"call_vst", (DL_FUNC) &call_vst, 5}, {"allow_fast", (DL_FUNC) &allow_fast, 1},
    {NULL, NULL, 0}};

void R_init_deseq2blood(DllInfo *dll) {
    R_registerRoutines(dll, NULL, methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
    load_fast();
}
