/* The trial of losat.h, in C11 that is also C++.
 *
 *   trial check DIR    the items below against the files of the `losat` command in DIR (runner.sh)
 *   trial loop DIR N   N calls, with the resident memory on the way
 *   trial time DB QUERY CALLS hsps|report    the time of a call (tests/rust_session.rs in C)
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dirent.h>
#include <fcntl.h>
#include <math.h>
#include <pthread.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#include "losat.h"

#define COUNT(array) (sizeof(array) / sizeof((array)[0]))

static FILE *out;
static int failures;
static const char *directory;

static void item(int good, const char *name) {
    fprintf(out, "%s  %s\n", good ? "PASS" : "FAIL", name);
    failures += !good;
}

typedef struct {
    char *data;
    size_t size;
} text;

static text file(const char *name) {
    char path[4096];
    text read = {NULL, 0};
    snprintf(path, sizeof path, "%s/%s", directory, name);
    FILE *stream = fopen(path, "rb");
    if (stream == NULL) {
        fprintf(out, "no file %s\n", path);
        exit(2);
    }
    fseek(stream, 0, SEEK_END);
    read.size = (size_t)ftell(stream);
    rewind(stream);
    read.data = (char *)calloc(read.size + 1, 1);
    if (fread(read.data, 1, read.size, stream) != read.size) exit(2);
    fclose(stream);
    return read;
}

static const char *database(void) {
    static char path[4096];
    snprintf(path, sizeof path, "%s/db", directory);
    return path;
}

static int equal(losat_bytes given, text expected) {
    return given.size == expected.size && memcmp(given.data, expected.data, given.size) == 0;
}

static const char *const options[] = {"-evalue", "1e-5", "-num_threads", "2"};
static const char *const formats[] = {"6", "0", "5"};

static losat_session *open_db(void) {
    losat_session *session;
    losat_result *result;
    losat_status status =
        losat_session_open("blastp", COUNT(options), options, database(), &session, &result);
    if (status != LOSAT_OK) {
        losat_bytes why = losat_result_message(result);
        fprintf(out, "open: %d %.*s\n", status, (int)why.size, (const char *)why.data);
        exit(2);
    }
    losat_result_free(result);
    return session;
}

/* Whether a search of NAME.faa gives the command's three reports. */
static int reports_equal(losat_session *session, const char *name) {
    char path[256];
    losat_result *result;
    int good = 1;
    snprintf(path, sizeof path, "%s.faa", name);
    text query = file(path);
    losat_status status = losat_session_search(session, query.data, query.size, 3, formats, &result);
    good &= status == LOSAT_OK && losat_result_message(result).size == 0;
    for (size_t at = 0; at < 3; at++) {
        snprintf(path, sizeof path, "%s.out%s", name, formats[at]);
        text expected = file(path);
        good &= equal(losat_result_report(result, at), expected);
        free(expected.data);
    }
    snprintf(path, sizeof path, "%s.err", name);
    text expected = file(path);
    good &= equal(losat_result_diagnostics(result), expected);
    good &= losat_result_report(result, 3).data == NULL;
    free(expected.data);
    free(query.data);
    losat_result_free(result);
    return good;
}

static size_t trimmed(const char *data, size_t size) {
    while (size > 0 && data[size - 1] == '\n') size--;
    return size;
}

/* The command's standard error against the diagnostics and the message, without the last newlines. */
static void as_the_command(losat_status status, const losat_result *result, const char *name) {
    char path[256], title[256];
    losat_bytes before = losat_result_diagnostics(result), why = losat_result_message(result);
    snprintf(path, sizeof path, "%s.err", name);
    text error = file(path);
    snprintf(path, sizeof path, "%s.status", name);
    text exit_status = file(path);
    size_t whole = trimmed(error.data, error.size);
    size_t message = trimmed((const char *)why.data, why.size);
    int starts = whole >= before.size && memcmp(error.data, before.data, before.size) == 0;
    const char *rest = error.data + before.size;
    size_t left = starts ? whole - before.size : 0;
    int same = starts && left == message && memcmp(rest, why.data, message) == 0;
    int with_error = starts && left == message + 7 && memcmp(rest, "Error: ", 7) == 0 &&
                     memcmp(rest + 7, why.data, message) == 0;
    snprintf(title, sizeof title, "%s: message = the command's standard error%s", name,
             with_error ? " after its `Error: `" : "");
    item(message > 0 && (same || with_error), title);
    if (!same && !with_error) {
        fprintf(out, "  command: %.*s\n  library: %.*s | %.*s\n", (int)whole, error.data,
                (int)before.size, (const char *)before.data, (int)message, (const char *)why.data);
    }
    snprintf(title, sizeof title, "%s: status %d, the command's %d", name, status,
             atoi(exit_status.data));
    item(status == atoi(exit_status.data), title);
    free(error.data);
    free(exit_status.data);
}

static void failing_calls(losat_session *session) {
    static const char *const unknown[] = {"-nosuch", "1"};
    losat_session *none = session;
    losat_result *result;
    text query = file("bad.faa");
    losat_status status = losat_session_search(session, query.data, query.size, 1, formats, &result);
    as_the_command(status, result, "bad");
    struct ArrowSchema schema;
    struct ArrowArray array;
    item(losat_result_hsps(result, &schema, &array) == LOSAT_BAD_CALL, "no rows of a failed call");
    losat_result_free(result);
    free(query.data);
    item(reports_equal(session, "hits"), "a good call after the failed one");

    static const char *const no_format[] = {"99"};
    query = file("hits.faa");
    status = losat_session_search(session, query.data, query.size, 1, no_format, &result);
    as_the_command(status, result, "badformat");
    losat_result_free(result);
    free(query.data);

    status = losat_session_open("blastp", 2, unknown, database(), &none, &result);
    as_the_command(status, result, "badoption");
    item(none == NULL, "no session of a failed opening");
    losat_result_free(result);

    char missing[4200];
    snprintf(missing, sizeof missing, "%s/missing", directory);
    status = losat_session_open("blastp", COUNT(options), options, missing, &none, &result);
    as_the_command(status, result, "nodb");
    losat_result_free(result);
}

/* Whether CALL, which sets `result`, is refused with a message. */
#define BAD(call) (status = (call), refused(status, result))

static int refused(losat_status status, losat_result *result) {
    int good = status == LOSAT_BAD_CALL && losat_result_message(result).size > 0;
    losat_result_free(result);
    return good;
}

static void bad_calls(losat_session *session) {
    losat_session *none;
    losat_result *result;
    losat_status status;
    static const char *const holes[] = {"6", NULL};
    static const char *const bytes[] = {"\xff"};
    int good = 1;
    good &= BAD(losat_session_open(NULL, 0, NULL, database(), &none, &result));
    good &= BAD(losat_session_open("blastp", 1, NULL, database(), &none, &result));
    good &= BAD(losat_session_open("blastp", 0, NULL, NULL, &none, &result));
    good &= BAD(losat_session_open("blastp", 0, NULL, database(), NULL, &result));
    good &= losat_session_open("blastp", 0, NULL, database(), &none, NULL) == LOSAT_BAD_CALL;
    good &= BAD(losat_session_search(NULL, ">q\nM\n", 5, 1, formats, &result));
    good &= BAD(losat_session_search(session, NULL, 5, 1, formats, &result));
    good &= BAD(losat_session_search(session, ">q\nM\n", 5, 1, NULL, &result));
    good &= BAD(losat_session_search(session, ">q\nM\n", 5, 2, holes, &result));
    good &= BAD(losat_session_search(session, ">q\nM\n", 5, 1, bytes, &result));
    good &= losat_result_message(NULL).data == NULL && losat_result_report(NULL, 0).data == NULL;
    good &= losat_result_hsps(NULL, NULL, NULL) == LOSAT_BAD_CALL;
    losat_session_close(NULL);
    losat_result_free(NULL);
    item(good, "NULL and non-UTF-8 arguments are refused");
}

/* The column NAME of a struct array without an Arrow library. */
static const struct ArrowArray *column(const struct ArrowSchema *schema,
                                       const struct ArrowArray *array, const char *name,
                                       const char *format) {
    for (int64_t at = 0; at < schema->n_children; at++) {
        if (strcmp(schema->children[at]->name, name) == 0 &&
            strcmp(schema->children[at]->format, format) == 0) {
            return array->children[at];
        }
    }
    fprintf(out, "no column %s\n", name);
    exit(2);
}

/* Whether the rows are those of the tabular report: texts and integers equal, numbers as the
 * report writes them (NCBI's rules for the digits). Needs no more than the specification's layout of each type. */
static int rows_equal(losat_session *session, const char *name, int64_t at_least) {
    static const char *const names[] = {"qaccver",  "saccver", "pident", "length",
                                        "mismatch", "gapopen", "qstart", "qend",
                                        "sstart",   "send",    "evalue", "bitscore"};
    char path[256];
    losat_result *result;
    struct ArrowSchema schema;
    struct ArrowArray array;
    snprintf(path, sizeof path, "%s.faa", name);
    text query = file(path);
    losat_status status = losat_session_search(session, query.data, query.size, 1, formats, &result);
    free(query.data);
    if (status != LOSAT_OK || losat_result_hsps(result, &schema, &array) != LOSAT_OK) return 0;
    losat_bytes report = losat_result_report(result, 0);
    char *lines = (char *)calloc(report.size + 1, 1);
    memcpy(lines, report.data, report.size);
    losat_result_free(result); /* The rows live on. */
    int good = strcmp(schema.format, "+s") == 0 && array.length >= at_least;
    int64_t row = 0;
    int told = 0;
    char *line_end, *field_end;
    for (char *line = strtok_r(lines, "\n", &line_end); line != NULL;
         line = strtok_r(NULL, "\n", &line_end), row++) {
        if (row >= array.length) {
            good = 0;
            break;
        }
        char *field = strtok_r(line, "\t", &field_end);
        for (size_t at = 0; at < COUNT(names) && field != NULL; at++) {
            if (at < 2) {
                const struct ArrowArray *values = column(&schema, &array, names[at], "U");
                const int64_t *offsets = (const int64_t *)values->buffers[1] + values->offset;
                const char *letters = (const char *)values->buffers[2] + offsets[row];
                size_t size = (size_t)(offsets[row + 1] - offsets[row]);
                good &= size == strlen(field) && memcmp(letters, field, size) == 0;
            } else if (at == 2 || at >= 10) {
                const struct ArrowArray *values = column(&schema, &array, names[at], "g");
                double value = ((const double *)values->buffers[1])[values->offset + row];
                double shown = strtod(field, NULL);
                if (at == 2) { /* three digits after the point */
                    good &= fabs(value - shown) <= 0.0005001;
                } else if (at == 11) { /* whole bits, cut and not rounded, above 99.9 */
                    good &= value > 99.9 ? floor(value) == shown : fabs(value - shown) <= 0.0500001;
                } else if (value < 1.0e-180) {
                    good &= strcmp(field, "0.0") == 0;
                } else { /* at least two digits */
                    good &= fabs(value - shown) <= 0.0500001 * value;
                }
            } else {
                const struct ArrowArray *values = column(&schema, &array, names[at], "l");
                good &= ((const int64_t *)values->buffers[1])[values->offset + row] == atoll(field);
            }
            if (!good && !told++) fprintf(out, "      row %lld, %s: %s\n", (long long)row, names[at], field);
            field = strtok_r(NULL, "\t", &field_end);
        }
    }
    good &= row == array.length;
    fprintf(out, "      %s: %lld rows, %lld columns\n", name, (long long)array.length,
            (long long)array.n_children);
    free(lines);
    array.release(&array);
    schema.release(&schema);
    return good && array.release == NULL && schema.release == NULL;
}

static int threads_now(void) {
    DIR *tasks = opendir("/proc/self/task");
    int count = 0;
    for (struct dirent *entry; (entry = readdir(tasks)) != NULL;) count += entry->d_name[0] != '.';
    closedir(tasks);
    return count;
}

static void *ten_calls(void *session) {
    size_t good = 1;
    for (int call = 0; call < 10; call++) {
        good &= (size_t)reports_equal((losat_session *)session, call % 2 ? "multi" : "hits");
    }
    return good ? session : NULL;
}

static int four_threads(losat_session *const *sessions) {
    pthread_t threads[4];
    int good = 1;
    for (int at = 0; at < 4; at++) pthread_create(&threads[at], NULL, ten_calls, sessions[at]);
    for (int at = 0; at < 4; at++) {
        void *ended;
        pthread_join(threads[at], &ended);
        good &= ended != NULL;
    }
    return good;
}

static int forked(losat_session *session) {
    int status;
    pid_t child = fork();
    if (child == 0) {
        alarm(120); /* A child that waits for ever ends here. */
        _exit(reports_equal(session, "hits") ? 0 : 1);
    }
    return waitpid(child, &status, 0) == child && WIFEXITED(status) && WEXITSTATUS(status) == 0 &&
           reports_equal(session, "multi");
}

typedef struct sigaction action;

static int check(void) {
    action before[65], after[65];
    char path[4200];
    int good = 1;
    snprintf(path, sizeof path, "%s/silent", directory);
    int silent = open(path, O_CREAT | O_TRUNC | O_RDWR, 0600);
    dup2(silent, 1);
    dup2(silent, 2);
    for (int at = 1; at <= 64; at++) sigaction(at, NULL, &before[at]);

    item(losat_abi_version() == LOSAT_ABI_VERSION, "the library has the header's ABI version");
    fprintf(out, "      LOSAT %s\n", losat_version());
    losat_session *session = open_db();
    item(reports_equal(session, "hits"), "ten queries with hits: formats 6, 0, 5 = the command's");
    item(reports_equal(session, "none"), "a query without hits: formats 6, 0, 5 = the command's");
    item(reports_equal(session, "multi"), "a query of two HSPs: formats 6, 0, 5 = the command's");
    good = rows_equal(session, "hits", 3);
    good &= rows_equal(session, "none", 0);
    good &= rows_equal(session, "multi", 2);
    item(good, "the HSP rows = the format 6 reports");
    failing_calls(session);
    bad_calls(session);

    losat_session *same[] = {session, session, session, session};
    item(four_threads(same), "4 threads, one session, 40 calls");
    losat_session *own[] = {session, open_db(), open_db(), open_db()};
    item(four_threads(own), "4 threads, a session each, 40 calls");
    for (int at = 1; at < 4; at++) losat_session_close(own[at]);
    item(forked(session), "a child of fork() searches the session of its parent");
    item(threads_now() == 1, "no thread stays after the calls");
    losat_session_close(session);

    good = 1;
    for (int at = 1; at <= 64; at++) {
        sigaction(at, NULL, &after[at]);
        good &= before[at].sa_handler == after[at].sa_handler;
    }
    item(good && after[SIGPIPE].sa_handler == SIG_DFL, "no signal's action changed (SIGPIPE: default)");
    struct stat written;
    fstat(silent, &written);
    item(written.st_size == 0, "nothing on standard output and error");
    fprintf(out, "%d failed\n", failures);
    return failures != 0;
}

static long resident_kib(void) {
    long pages = 0;
    FILE *stream = fopen("/proc/self/statm", "r");
    if (fscanf(stream, "%*s %ld", &pages) != 1) exit(2);
    fclose(stream);
    return pages * (sysconf(_SC_PAGESIZE) / 1024);
}

/* A good call with its rows, and a failing one every tenth time. */
static int loop(int calls) {
    losat_session *session = open_db();
    text query = file("hits.faa"), wrong = file("bad.faa");
    for (int call = 1; call <= calls; call++) {
        losat_result *result;
        struct ArrowSchema schema;
        struct ArrowArray array;
        losat_session_search(session, query.data, query.size, 3, formats, &result);
        if (losat_result_hsps(result, &schema, &array) != LOSAT_OK) return 1;
        schema.release(&schema);
        array.release(&array);
        losat_result_free(result);
        if (call % 10 == 0) {
            losat_session_search(session, wrong.data, wrong.size, 1, formats, &result);
            losat_result_free(result);
        }
        if (call == 1 || call == 10 || call % (calls / 10) == 0) {
            fprintf(out, "      call %d: RSS %ld KiB\n", call, resident_kib());
        }
    }
    losat_session_close(session);
    free(query.data);
    free(wrong.data);
    return 0;
}

static int timed(const char *db, const char *query_file, int calls, int rows) {
    static const char *const one_thread[] = {"-evalue", "1e-5", "-num_threads", "1"};
    losat_session *session;
    losat_result *result;
    struct timespec start, end;
    size_t bytes = 0;
    directory = ".";
    char path[4200];
    snprintf(path, sizeof path, "%s", query_file);
    FILE *stream = fopen(path, "rb");
    static char query[1 << 20];
    size_t size = fread(query, 1, sizeof query, stream);
    fclose(stream);
    if (losat_session_open("blastp", 4, one_thread, db, &session, &result) != LOSAT_OK) return 2;
    losat_result_free(result);
    for (int call = 0; call <= calls; call++) {
        if (call == 1) clock_gettime(CLOCK_MONOTONIC, &start);
        if (losat_session_search(session, query, size, 1, formats, &result) != LOSAT_OK) return 2;
        bytes += losat_result_report(result, 0).size;
        if (rows) {
            struct ArrowSchema schema;
            struct ArrowArray array;
            if (losat_result_hsps(result, &schema, &array) != LOSAT_OK) return 2;
            schema.release(&schema);
            array.release(&array);
        }
        losat_result_free(result);
    }
    clock_gettime(CLOCK_MONOTONIC, &end);
    losat_session_close(session);
    double ms = (double)(end.tv_sec - start.tv_sec) * 1e3 + (double)(end.tv_nsec - start.tv_nsec) / 1e6;
    fprintf(out, "c-%s %.4f ms a call, %zu bytes\n", rows ? "hsps" : "report", ms / calls, bytes);
    return 0;
}

int main(int argc, char **argv) {
    out = fdopen(dup(1), "w");
    setvbuf(out, NULL, _IONBF, 0); /* A child of fork() has nothing to write again. */
    if (argc == 3 && strcmp(argv[1], "check") == 0) {
        directory = argv[2];
        return check();
    }
    if (argc == 4 && strcmp(argv[1], "loop") == 0) {
        directory = argv[2];
        return loop(atoi(argv[3]));
    }
    if (argc == 6 && strcmp(argv[1], "time") == 0) {
        return timed(argv[2], argv[3], atoi(argv[4]), strcmp(argv[5], "hsps") == 0);
    }
    fprintf(stderr, "usage: trial check DIR | loop DIR CALLS | time DB QUERY CALLS hsps|report\n");
    return 2;
}
