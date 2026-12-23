// Hydraulic timing for the EPANET 2.3.5 toolkit. Run in a writable scratch
// directory because EN_createproject briefly creates temporary file names.
#define _POSIX_C_SOURCE 200809L
#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#endif
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "epanet2_2.h"

static uint64_t now_ns(void)
{
#ifdef __APPLE__
    // CLOCK_MONOTONIC rounds to microseconds on macOS, as long as some small solves.
    return clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
#else
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts)) {
        perror("clock_gettime");
        exit(1);
    }
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + ts.tv_nsec;
#endif
}

static void checked(int code, const char *call)
{
    if (code != 0) {
        char message[256] = "";
        EN_geterror(code, message, sizeof(message));
        fprintf(stderr, "%s returned %d %s\n", call, code, message);
        exit(1);
    }
}
#define CHECK(call) checked((call), #call)

static void usage(void)
{
    fprintf(stderr, "Usage: epanet INPUT [--no-collect | --dump PATH] [--raw] [--repeat N]\n");
    exit(2);
}

static int run(const char *input, int collect, const char *dump, int raw)
{
    EN_Project p;
    int version, nodes, links, fixed, warning = 0;
    long duration, interval, start;
    CHECK(EN_getversion(&version));
    if (version != 20305) {
        fprintf(stderr, "Expected EPANET 2.3.5, got %d\n", version);
        return 1;
    }
    CHECK(EN_createproject(&p));

    uint64_t t = now_ns();
    CHECK(EN_open(p, input, "/dev/null", ""));
    uint64_t load = now_ns() - t;

    CHECK(EN_setstatusreport(p, EN_NO_REPORT));
    CHECK(EN_getcount(p, EN_NODECOUNT, &nodes));
    CHECK(EN_getcount(p, EN_LINKCOUNT, &links));
    CHECK(EN_getcount(p, EN_TANKCOUNT, &fixed));
    CHECK(EN_gettimeparam(p, EN_DURATION, &duration));
    CHECK(EN_gettimeparam(p, EN_REPORTSTEP, &interval));
    CHECK(EN_gettimeparam(p, EN_REPORTSTART, &start));
    // Raw hydraulic reports start at zero even if the output file requests a
    // later start or a time statistic. The Rust API returns these same rows.
    if (interval <= 0 || duration < 0 || nodes <= 0 || links <= 0 ||
        (!raw && (start != 0 || duration % interval))) {
        fprintf(stderr, "Invalid dimensions or incompatible report schedule\n");
        return 1;
    }
    const size_t periods = (size_t)(duration / interval) + 1;
    const size_t width = 2 * (size_t)nodes + links;
    if (periods > SIZE_MAX / width / sizeof(double)) {
        fprintf(stderr, "Result array too large\n");
        return 1;
    }

    t = now_ns();
    CHECK(EN_openH(p));
    CHECK(EN_initH(p, EN_NOSAVE));
    uint64_t init = now_ns() - t;

    // Include allocation, conversion and all in-memory results in solve time.
    // The optional --no-collect control isolates toolkit hydraulics.
    t = now_ns();
    double *results = collect ? calloc(periods * width, sizeof(double)) : NULL;
    if (collect && !results) {
        perror("calloc");
        return 1;
    }
    size_t count = 0;
    long elapsed, step;
    do {
        int code = EN_runH(p, &elapsed);
        if (raw && code > 0 && code <= 6) {
            warning |= 1 << (code - 1);
        } else {
            checked(code, "EN_runH");
        }
        // Tanks, controls and smaller hydraulic steps can create extra events.
        if (raw && elapsed % interval != 0) {
            CHECK(EN_nextH(p, &step));
            continue;
        }
        if (count >= periods || elapsed != (long)count * interval) {
            fprintf(stderr, "Expected one hydraulic step per report at %ld s\n",
                    (long)count * interval);
            return 1;
        }
        if (collect) {
            double *flows = results + periods * nodes;
            double *demands = flows + periods * links;
            CHECK(EN_getnodevalues(p, EN_HEAD, results + count * nodes));
            CHECK(EN_getlinkvalues(p, EN_FLOW, flows + count * links));
            CHECK(EN_getnodevalues(p, EN_DEMAND, demands + count * nodes));
        }
        count++;
        CHECK(EN_nextH(p, &step));
    } while (step > 0);
    uint64_t solve = now_ns() - t;
    CHECK(EN_closeH(p));
    CHECK(EN_close(p));
    CHECK(EN_deleteproject(p));
    if (count != periods) {
        fprintf(stderr, "Collected %zu of %zu reports\n", count, periods);
        return 1;
    }

    if (dump) {
        FILE *f = fopen(dump, "wb");
        if (!f || fwrite(results, sizeof(double), periods * width, f) != periods * width ||
            fclose(f)) {
            perror(dump);
            return 1;
        }
    }
    free(results);
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %d %d %zu",
           load, init, solve, nodes, links, count);
    if (raw) printf(" %d %d", nodes - fixed, warning);
    putchar('\n');
    return 0;
}

int main(int argc, char **argv)
{
    int collect = 1, raw = 0;
    long repeats = 1;
    const char *dump = NULL;
    if (argc < 2) usage();
    for (int i = 2; i < argc; i++) {
        if (!strcmp(argv[i], "--no-collect")) collect = 0;
        else if (!strcmp(argv[i], "--raw")) raw = 1;
        else if (!strcmp(argv[i], "--dump") && i + 1 < argc) dump = argv[++i];
        else if (!strcmp(argv[i], "--repeat") && i + 1 < argc) {
            char *end;
            repeats = strtol(argv[++i], &end, 10);
            if (*end || repeats < 1) usage();
        } else usage();
    }
    if (dump && (!collect || repeats != 1)) usage();
    for (long i = 0; i < repeats; i++)
        if (run(argv[1], collect, dump, raw)) return 1;
    return 0;
}
