#include <assert.h>     // assert
#include <stddef.h>     // NULL, size_t
#include <stdint.h>     // intmax_t
#include <stdio.h>      // stderr, fprintf
#include <stdlib.h>     // EXIT_*, free, malloc, rand
#include <string.h>     // memset, strlen


#define MAX(a,b) (((a) > (b)) ? (a) : (b))
#define MIN(a,b) (((a) < (b)) ? (a) : (b))


char dbg_matrix[100][100];


static void
dbg_matrix_print(size_t const m, char const a[static restrict m],
    size_t const n, char const b[static restrict n])
{
    fprintf(stderr, "         ");
    for (size_t i = 0; i < n; ++i)
    {
        fprintf(stderr, "%2zu ", n - i - 1);
    } // for
    fprintf(stderr, "\n         ");
    for (size_t i = 0; i < n; ++i)
    {
        fprintf(stderr, "%2zu ", i);
    } // for
    fprintf(stderr, "\n         ");
    for (size_t i = 0; i < n; ++i)
    {
        fprintf(stderr, "%2c ", b[i]);
    } // for
    fprintf(stderr, "\n");
    for (size_t i = 0; i < m; ++i)
    {
        fprintf(stderr, "%2zu %2zu %2c ", m - i - 1, i, a[i]);
        for (size_t j = 0; j < n; ++j)
        {
            fprintf(stderr, "%2c ", dbg_matrix[i][j]);
        } // for
        fprintf(stderr, "\n");
    } // for
} // dbg_matrix_print


static size_t
bi_compare(size_t const m, char const a[static restrict m],
    size_t const n, char const b[static restrict n])
{
    assert(m <= n);

    memset(dbg_matrix, ' ', 100 * 100);

    size_t const size = m + n + 1;

/*
    // cache locality?
    struct
    {
        int forward;
        int backward;
    }* const restrict fp = malloc(size * sizeof(fp));
    if (fp == NULL)
    {
        return -1;  // OOM
    } // if
*/

    int* const restrict fp_f = malloc(size * sizeof(*fp_f));
    int* const restrict fp_b = malloc(size * sizeof(*fp_b));
    if (fp_f == NULL || fp_b == NULL)
    {
        free(fp_b);
        free(fp_f);
        return -1;  // OOM
    } // if

    // DEBUG
    for (size_t i = 0; i < size; ++i)
    {
        fp_f[i] = -2;
        fp_b[i] = -2;
    } // for


    int const delta = n - m;
    size_t const offset = m;
    for (int k = 0; k <= delta; ++k)
    {
        fp_f[k + offset] = -1;
        fp_b[k + offset] = n;
/*
        fp[k + offset].forward = -1;
        fp[k + offset].backward = n + 1;
*/
    } // for

    // midpoint run of equal elements ("snake")
    int r2b = -1;
    int r2e = -1;
    int rk = 0;

    size_t distance = m + n;
    for (size_t p = 0; 2 * p + delta < distance; ++p)
    {
        fprintf(stderr, "\np: %zu\ndistance=[%zu, %zu]\n===========\n", p, 2 * p + delta, distance);
        // forwards
        {
            int bound = MIN(delta, ((int) distance - 1 - delta) / 2 - 2 * (int) p + 1);
            if (bound >= 0)
            {
                bound = delta;
            } // if
            fprintf(stderr, "forwards: %d -> %d (%d)\n", -(int) p, bound, delta);

/*
            fp[-p - 1 + offset].forward = -1;
            fp[-p - 1 + offset].backward = n + 1;
            fp[delta + p + 1 + offset].forward = -1;
            fp[delta + p + 1 + offset].backward = n + 1;
*/

            fp_f[-p - 1 + offset] = -1;
            fp_f[delta + p + 1 + offset] = -1;
            for (int k = -p; k <= bound; ++k)
            {
                // lower diagonals
                {
                    size_t const t_b = fp_b[k + offset];
                    fprintf(stderr, "k=%d: %zu\n", k, t_b);
                    size_t const t = MAX(fp_f[k - 1 + offset] + 1, fp_f[k + 1 + offset]);
                    size_t j = t;
                    size_t i = j - k;

                    while (i < m && j < n && a[i] == b[j])
                    //while (i < m && j < n - t_b - 1 && a[i] == b[j])
                    {
                        //assert(dbg_matrix[i][j] == ' ');
                        dbg_matrix[i][j] = 'A';
                        i += 1;
                        j += 1;
                    } // while
                    if (i < m && j < n)
                    //if (i < m && j < n - t_b - 1)
                    {
                        //assert(dbg_matrix[i][j] == ' ');
                        dbg_matrix[i][j] = 'a';
                    } // if
                    fp_f[k + offset] = j;

                    //if (t >= t_b && !((k == 0 && t == 0) || (k == delta && t == n)))
                    // if (t >= t_b)
                    if (t > t_b)
                    {
                        assert(k <= delta);
                        int const vf = k > delta ? p + delta - k : p;
                        int const vr = k < 0 ? p - 1 + k : p - 1;
                        distance = 2 * (vf + vr) + delta;
                        fprintf(stderr, "FOUND: %zu\n", distance);
                        rk = k;
                        r2b = t;
                        r2e = j;
                        break;
                    } // if
                }

                // upper diagonals (kd?)
                {
                    int const kd = delta - k;
                    if (kd <= delta)
                    {
                        continue;
                    } // if

                    size_t const t_b = fp_b[kd + offset];
                    fprintf(stderr, "kd=%d: %zu\n", kd, t_b);

                    size_t const t = MAX(fp_f[kd - 1 + offset] + 1, fp_f[kd + 1 + offset]);
                    size_t j = t;
                    size_t i = j - kd;

                    while (i < m && j < n && a[i] == b[j])
                    //while (i < m && j < n - t_b - 1 && a[i] == b[j])
                    {
                        //assert(dbg_matrix[i][j] == ' ');
                        dbg_matrix[i][j] = 'B';
                        i += 1;
                        j += 1;
                    } // while
                    if (i < m && j < n)
                    //if (i < m && j < n - t_b - 1)
                    {
                        //assert(dbg_matrix[i][j] == ' ');
                        dbg_matrix[i][j] = 'b';
                    } // if
                    fp_f[kd + offset] = j;

                    // if (t >= t_b)
                    if (t > t_b)
                    {
                        assert(kd >= delta);
                        int const vf = kd > delta ? p + delta - kd : p;
                        int const vr = kd < 0 ? p - 1 + kd : p - 1;
                        distance = 2 * (vf + vr) + delta;
                        fprintf(stderr, "FOUND: %zu\n", distance);
                        rk = kd;
                        r2b = t;
                        r2e = j;
                        break;
                    } // if
                }
            } // for
        }

        dbg_matrix_print(m, a, n, b);

        // backwards
        {
            int bound = MAX(0, (1 + delta - (int) distance) / 2 + delta + 2 * (int) p);
            if (bound <= delta)
            {
                bound = 0;
            } // if
            fprintf(stderr, "backwards: %d -> %d (%d)\n", (int) p + delta, bound, 0);

            fp_b[-p - 1 + offset] = n;
            fp_b[delta + p + 1 + offset] = n;
            for (int k = p + delta; k >= bound; --k)
            {
                // lower diagonals
                {
                    size_t const t_f = fp_f[k + offset];
                    fprintf(stderr, "k=%d: %zu\n", k, t_f);
                    size_t const t = MIN(fp_b[k - 1 + offset], fp_b[k + 1 + offset] - 1);
                    int j = t;
                    int i = j - k;

                    //while (i > 0 && j > 0 && a[i - 1] == b[j - 1])
                    while (i >= 0 && j >= 0 && a[i] == b[j])
                    //while (i > 0 && j > t_f && a[i - 1] == b[j - 1])
                    {
                        //assert(dbg_matrix[i - 1][j - 1] == ' ');
                        //dbg_matrix[i - 1][j - 1] = 'C';
                        dbg_matrix[i][j] = 'C';
                        i -= 1;
                        j -= 1;
                    } // while
                    //if (i > 0 && j > 0)
                    if (i >= 0 && j >= 0)
                    //if (i > 0 && j > t_f)
                    {
                        //assert(dbg_matrix[i - 1][j - 1] == ' ');
                        //dbg_matrix[i - 1][j - 1] = 'c';
                        dbg_matrix[i][j] = 'c';
                    } // if
                    fp_b[k + offset] = j;

                    // if (t <= t_f && !((k == 0 && t == 0) || (k == delta && t == n)))
                    // if (t <= t_f)
                    if (t < t_f)
                    {
                        int const vf = k > delta ? p + delta - k : p;
                        assert(k >= 0);
                        int const vr = k < 0 ? p + k : p;
                        distance = 2 * (vf + vr) + delta;
                        fprintf(stderr, "FOUND: %zu\n", distance);
                        rk = k;
                        r2b = j;
                        r2e = t;
                        break;
                    } // if
                }

                // upper diagonals
                {
                    int const ku = delta - k;
                    if (ku >= 0)
                    {
                        continue;
                    } // if

                    size_t const t_f = fp_f[ku + offset];
                    fprintf(stderr, "ku=%d: %zu\n", ku, t_f);

                    size_t const t = MIN(fp_b[ku - 1 + offset], fp_b[ku + 1 + offset] - 1);
                    int j = t;
                    int i = j - ku;

                    //while (i > 0 && j > 0 && a[i - 1] == b[j - 1])
                    while (i >= 0 && j >= 0 && a[i] == b[j])
                    //while (i > 0 && j > t_f + 1 && a[i - 1] == b[j - 1])
                    {
                        //assert(dbg_matrix[i - 1][j - 1] == ' ');
                        //dbg_matrix[i - 1][j - 1] = 'D';
                        dbg_matrix[i][j] = 'D';
                        i -= 1;
                        j -= 1;
                    } // while
                    //if (i > 0 && j > 0)
                    if (i >= 0 && j >= 0)
                    //if (i > 0 && j > t_f + 1)
                    {
                        //assert(dbg_matrix[i - 1][j - 1] == ' ');
                        //dbg_matrix[i - 1][j - 1] = 'd';
                        dbg_matrix[i][j] = 'd';
                    } // if
                    fp_b[ku + offset] = j;

                    // if (t <= t_f)
                    if (t < t_f)
                    {
                        assert(ku <= delta);
                        int const vf = ku > delta ? p + delta - ku : p;
                        int const vr = ku < 0 ? p + ku : p;
                        distance = 2 * (vf + vr) + delta;
                        fprintf(stderr, "FOUND: %zu\n", distance);
                        rk = ku;
                        r2b = j;
                        r2e = t;
                        break;
                    } // if
                }
            } // for
        }

        dbg_matrix_print(m, a, n, b);
    } // for

    fprintf(stderr, "\nfinal\n");
    dbg_matrix_print(m, a, n, b);

    for (size_t i = 0; i < size; ++i)
    {
        if (i != m + 1)
        {
            fprintf(stderr, " %2zu ", i);
        } // if
        else
        {
            fprintf(stderr, "[%2zu]", i);
        } // else
    } // for
    fprintf(stderr, "\n");
    for (size_t i = 0; i < size; ++i)
    {
        fprintf(stderr, " %2d ", fp_f[i]);
    } // for
    fprintf(stderr, "\n");
    for (size_t i = 0; i < size; ++i)
    {
        fprintf(stderr, " %2d ", fp_b[i]);
    } // for
    fprintf(stderr, "\n");

    free(fp_b);
    free(fp_f);

//    free(fp);

    int const r1b = r2b - rk;
    int const r1e = r2e - rk;

    fprintf(stderr, "(%d, %d)\n", r1b, r2b);
    fprintf(stderr, "(%d, %d)\n", r1e, r2e);

    return distance;
} // bi_compare


static void
run_tests(void)
{
    struct
    {
        char const* const restrict a;
        char const* const restrict b;
        size_t const distance;
    } const tests[] =
    {
        {"AAGCACCGG",     "GGTGAATTG",           12},
        {"AAACACTG",      "CTTGCCAG",            10},
        {"ACCTGACT",      "ATCTTACTT",            5},
        {"ATTCTTA",       "CGGAGGC",             10},
        {"CATATATCG",     "CTTATAGCAT",           7},
        {"CCCTACGATG",    "CGTAACGGAC",           8},
        {"CGCTACCCGG",    "TCATTAGAGA",          10},
        {"GGAAGCCCT",     "GATCATGAC",            8},
        {"CTTGGATTCT",    "ATTTCTAGGT",          10},
        {"TACGCACGAT",    "ACCTTTCACTCCATTAC",   13},
        {"TCAGTCCA",      "TTCATTCTA",            5},
        {"TCTTAGGTTC",    "TGGATCTTTA",          10},
        {"TTTCGTGAATTAT", "CGGACTAGTTTGGTGCCCA", 16},
        {"AAAAAAA",       "CCCCCCCCCCCCCC",      21},
        {"AA",            "CC",                   4},
        {"",              "",                     0},
        {"",              "A",                    1},
        {"",              "AAA",                  3},
        {"CT",            "CTTACC",               4},
        {"CT",            "AAAACT",               4},
        {"ACGT",          "ACGT",                 0},
    };

    for (size_t i = 0; i < sizeof(tests) / sizeof(*tests); ++i)
    {
        fprintf(stderr, "\n%s (%zu) %s (%zu)\n",
            tests[i].a, strlen(tests[i].a),
            tests[i].b, strlen(tests[i].b));
        assert(
            bi_compare(strlen(tests[i].a), tests[i].a,
                strlen(tests[i].b), tests[i].b) == tests[i].distance);
    } // for
} // run_tests


static inline void
snake(size_t const m, char const a[static restrict m],
    size_t const n, char const b[static restrict n],
    intmax_t const k, intmax_t fp[static restrict m + n + 1])
{
    size_t const offset = m + 1;

    size_t j = MAX(fp[k - 1 + offset] + 1, fp[k + 1 + offset]);
    size_t i = j - k;

    while (i < m && j < n && a[i] == b[j])
    {
        i += 1;
        j += 1;
    } // while

    fp[k + offset] = j;
} // snake


static size_t
compare(size_t const m, char const a[static restrict m],
    size_t const n, char const b[static restrict n])
{
    intmax_t const delta = n - m;  // always non-negative
    size_t const offset = m + 1;
    size_t const size = m + n + 3;

    intmax_t* const restrict fp = malloc(size * sizeof(*fp));
    if (fp == NULL)
    {
        free(fp);
        return -1;
    } // if

    for (intmax_t k = 0; k <= delta; ++k)
    {
        fp[k + offset] = -1;
    } // for

    size_t p = 0;
    while ((size_t) fp[delta + offset] != n)
    {
        fp[-p - 1 + offset] = -1;
        for (intmax_t k = -p; k < delta; ++k)
        {
            snake(m, a, n, b, k, fp);
        } // for
        fp[delta + p + 1 + offset] = -1;
        for (intmax_t k = delta + p; k >= delta; --k)
        {
            snake(m, a, n, b, k, fp);
        } // for
        p += 1;
    } // while

    free(fp);

    return delta + 2 * (p - 1);
} // compare


static inline char*
random_string(size_t const len, char str[static len])
{
    for (size_t i = 0; i < len; ++i)
    {
        str[i] = "ACGT"[rand() % 4];
    } // for
    return str;
} // random_string


static void
run_random_tests(size_t const seed, size_t const len, size_t const k)
{
    assert(len < 100);

    srand(seed);

    char* const restrict a = malloc(100);
    char* const restrict b = malloc(100);
    if (a == NULL || b == NULL)
    {
        free(b);
        free(a);
        return;  // OOM
    } // if

    for (size_t i = 0; i < k; ++i)
    {
        size_t const m = rand() % (len - 1) + 1;
        size_t const n = rand() % (len - m) + m;
        random_string(m, a);
        random_string(n, b);

        size_t const distance = compare(m, a, n, b);
        size_t const bi_distance = bi_compare(m, a, n, b);

        fprintf(stderr, "%.*s %.*s\n", (int) m, a, (int) n, b);
        fprintf(stderr, "%zu %zu\n", distance, bi_distance);
        assert(distance == bi_distance);
    } // for

    free(b);
    free(a);
} // run_random_tests


int
main(int argc, char* argv[static argc])
{
    run_tests();
    run_random_tests(0, 50, 1000);

    if (argc < 3)
    {
        fprintf(stderr, "usage %s a b\n", argv[0]);
        return EXIT_FAILURE;
    } // if

    int const distance = bi_compare(strlen(argv[1]), argv[1],
        strlen(argv[2]), argv[2]);
    fprintf(stderr, "distance: %d\n", distance);

    return EXIT_SUCCESS;
} // main
