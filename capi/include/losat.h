/* LOSAT's C interface: one open BLAST database, searched by many calls.
 *
 *   losat_session *session;
 *   losat_result *result;
 *   const char *options[] = {"-evalue", "1e-5"}, *formats[] = {"6"};
 *   if (losat_session_open("blastp", 2, options, "swissprot", &session, &result) == LOSAT_OK) {
 *       losat_result_free(result);
 *       if (losat_session_search(session, fasta, fasta_size, 1, formats, &result) == LOSAT_OK) {
 *           losat_bytes report = losat_result_report(result, 0);
 *           fwrite(report.data, 1, report.size, stdout);
 *       }
 *   }
 *   losat_result_free(result);
 *   losat_session_close(session);
 *
 * Strings (`const char *`) are UTF-8 and end with a NUL; the library keeps none of them. Bytes
 * (`losat_bytes`) have a size and no NUL at their end, and may hold any byte.
 *
 * The library writes nothing to standard output or error (but the text of a panic, see
 * LOSAT_PANICKED), never ends the process, and changes no signal handler, environment variable or
 * working directory. A search runs to its end: no call stops it.
 */
#ifndef LOSAT_H
#define LOSAT_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Grows when a program built with an older header no longer works with the library. Functions,
 * status values and columns may be added without that. */
#define LOSAT_ABI_VERSION 1

/* 0 to 255: the exit status of the `losat` command for the same run. */
typedef int32_t losat_status;
#define LOSAT_OK 0
#define LOSAT_ARGUMENTS 1       /* an option, a format or the query's text */
#define LOSAT_SEARCH_FAILED 256 /* the database or the search; the command's status is not known */
#define LOSAT_BAD_CALL 257      /* a NULL or a string that is not UTF-8 */
#define LOSAT_PANICKED 258      /* a defect of LOSAT; Rust has written its text to standard error */

typedef struct losat_session losat_session;
typedef struct losat_result losat_result;

/* Bytes of a result, which live until losat_result_free. */
typedef struct losat_bytes {
    const uint8_t *data;
    size_t size;
} losat_bytes;

/* LOSAT_ABI_VERSION of the library, and LOSAT's version ("0.3.0"), which lives for ever. */
uint32_t losat_abi_version(void);
const char *losat_version(void);

/* Opens `database` (the command's -db) for searches of `program` ("blastp") with the command's
 * options `argv`, without -query, -db, -out and -outfmt. `*session` is NULL unless the call returns
 * LOSAT_OK. `*result` is set by every call, good or bad, and is the caller's to free; only a call
 * without `result` sets nothing (LOSAT_BAD_CALL). */
losat_status losat_session_open(const char *program, size_t argc, const char *const *argv,
                                const char *database, losat_session **session,
                                losat_result **result);

/* Searches the queries of the FASTA text `query` and makes a report for each of `formats`, which
 * are values of -outfmt ("6", "6 qaccver saccver evalue", "0"). `format_count` is at least 1.
 * `*result` as above. After a failed call the session searches on. Threads may call one session:
 * their calls run one after another. Searches of several sessions run at the same time. After
 * fork() the child may search if no other thread was in a call at the fork. */
losat_status losat_session_search(losat_session *session, const char *query, size_t query_size,
                                  size_t format_count, const char *const *formats,
                                  losat_result **result);

/* Closes the database. No other call may use the session now or later. NULL is allowed. Results
 * stay. */
void losat_session_close(losat_session *session);

/* Why the call failed, in the command's words (empty for LOSAT_OK), and the warnings that the
 * command writes to standard error before that. */
losat_bytes losat_result_message(const losat_result *result);
losat_bytes losat_result_diagnostics(const losat_result *result);

/* The report of `formats[index]`, byte for byte the command's -out file; of a failed call, what was
 * written before the failure. `data` is NULL where there is no such report. */
losat_bytes losat_result_report(const losat_result *result, size_t index);

/* Apache Arrow's C data interface, as its specification gives it for copying. */
#ifndef ARROW_C_DATA_INTERFACE
#define ARROW_C_DATA_INTERFACE

#define ARROW_FLAG_DICTIONARY_ORDERED 1
#define ARROW_FLAG_NULLABLE 2
#define ARROW_FLAG_MAP_KEYS_SORTED 4

struct ArrowSchema {
    const char *format;
    const char *name;
    const char *metadata;
    int64_t flags;
    int64_t n_children;
    struct ArrowSchema **children;
    struct ArrowSchema *dictionary;
    void (*release)(struct ArrowSchema *);
    void *private_data;
};

struct ArrowArray {
    int64_t length;
    int64_t null_count;
    int64_t offset;
    int64_t n_buffers;
    int64_t n_children;
    const void **buffers;
    struct ArrowArray **children;
    struct ArrowArray *dictionary;
    void (*release)(struct ArrowArray *);
    void *private_data;
};

#endif

/* The HSPs of a good call: a struct array of one row per HSP, in the order of the reports, whose
 * columns have -outfmt's names (integers int64, numbers float64 and not rounded, texts large_utf8).
 * Read the columns by name: later versions may add some. Both structs are the caller's, who calls
 * their `release`; they live on after losat_result_free. LOSAT_BAD_CALL for the result of a failed
 * call, which sets neither. */
losat_status losat_result_hsps(const losat_result *result, struct ArrowSchema *schema,
                               struct ArrowArray *array);

/* Frees the result and its bytes. NULL is allowed. */
void losat_result_free(losat_result *result);

#ifdef __cplusplus
}
#endif

#endif
