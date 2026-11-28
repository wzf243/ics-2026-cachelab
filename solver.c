/*
 * solver.c - Cache Lab Bonus: reverse-engineer an unknown cache.
 *
 * solve() is called once per mystery cache.  It probes the cache with the
 * allowed cache_load / cache_store / cache_flush interface and finally calls
 * report().  The key observations are:
 *
 *   b:  load block 0, then load 1, 2, 4, ...  Every offset that stays in the
 *       same block hits; the first offset that misses is 2^b.
 *   L:  the total number of lines L = 2^s * E.  Load blocks 0..N-1 (all
 *       distinct, all sets balanced) and read them again.  If N <= L nothing
 *       is ever evicted and the second pass hits everywhere; if N > L at
 *       least one block is gone and the second pass misses.  Since L must be
 *       one of the few 2^s * E values, binary search those sorted candidates
 *       for the largest one that does not conflict.
 *   s:  candidates are the s with 2^s | L and E = L / 2^s a legal value.
 *       Load the E+1 blocks 0, 2^s, 2*2^s, ... that all land in set 0 and
 *       read them again.  The set overflows iff s <= s_true, so s_true is
 *       the largest conflicting candidate.
 *   write_allocate: store a cold block, then load it.  A hit means the store
 *       brought the block in.
 *   policy: fill a set with E blocks, touch the first one, then insert one
 *       more block (which evicts a line) and touch the first block again.
 *       LRU never evicts it, FIFO always does; RANDOM sometimes does.
 *
 * The probe count stays far below the 10^6 limit (under 5*10^4 even in the
 * worst case, and a few thousand for most caches).
 */
#include "solver.h"
#include <stdint.h>

/* Legal values of E. */
static const int kEValues[] = { 1, 2, 3, 4, 5, 6, 8, 12, 16 };
#define NUM_E_VALUES ((int)(sizeof(kEValues) / sizeof(kEValues[0])))

static int is_legal_E(int e)
{
    int i;

    for (i = 0; i < NUM_E_VALUES; i++)
        if (kEValues[i] == e)
            return 1;
    return 0;
}

/* The first power of two that leaves block 0. */
static int find_b(void)
{
    int b = 0;

    cache_flush();
    cache_load(0);                     /* compulsory miss: block 0 resident */
    while (b < 31 && cache_load((uint32_t)1 << b))
        b++;
    return b;
}

/* 1 if loading n distinct blocks and re-reading them causes any miss. */
static int blocks_conflict(int b, int n)
{
    int i;

    cache_flush();
    for (i = 0; i < n; i++)
        cache_load((uint32_t)i << b);
    for (i = 0; i < n; i++)
        if (!cache_load((uint32_t)i << b))
            return 1;
    return 0;
}

#define MAX_CANDIDATES 81

/* Every legal value of L = 2^s * E, in increasing order; returns the count. */
static int build_line_candidates(int *cand)
{
    int n = 0;
    int s, k, i, j;

    for (s = 1; s <= 9; s++) {
        for (k = 0; k < NUM_E_VALUES; k++) {
            int lines = kEValues[k] * ((int)1 << s);

            for (i = 0; i < n; i++)
                if (cand[i] == lines)
                    break;
            if (i < n)                 /* already present */
                continue;
            for (j = n; j > 0 && cand[j - 1] > lines; j--)
                cand[j] = cand[j - 1];
            cand[j] = lines;
            n++;
        }
    }
    return n;
}

/* Total number of lines L = 2^s * E. */
static int find_lines(int b)
{
    int cand[MAX_CANDIDATES];
    int n = build_line_candidates(cand);
    int lo = 0;                        /* cand[0] = 2 <= L: no conflict */
    int hi = n;                        /* exclusive upper bound */

    while (lo + 1 < hi) {
        int mid = lo + (hi - lo) / 2;

        if (blocks_conflict(b, cand[mid]))
            hi = mid;
        else
            lo = mid;
    }
    return cand[lo];
}

/* 1 if E+1 blocks that all map to one set (assuming s) overflow it. */
static int set_conflict(int b, int s, int E)
{
    uint32_t stride = (uint32_t)1 << (b + s);
    int i;

    cache_flush();
    for (i = 0; i <= E; i++)
        cache_load((uint32_t)i * stride);
    for (i = 0; i <= E; i++)
        if (!cache_load((uint32_t)i * stride))
            return 1;
    return 0;
}

/* The number of set index bits: the largest candidate whose set overflows. */
static int find_s(int b, int lines)
{
    int s;

    for (s = 9; s >= 1; s--) {
        if ((lines & (((int)1 << s) - 1)) != 0)
            continue;
        if (!is_legal_E(lines >> s))
            continue;
        if (set_conflict(b, s, lines >> s))
            return s;
    }
    return -1;
}

/* 1 if a store miss allocates a line. */
static int find_write_allocate(int b, int s)
{
    uint32_t probe = (uint32_t)1 << (b + s);

    cache_flush();
    cache_store(probe);                /* cold miss; allocates iff wa = 1 */
    return cache_load(probe) ? 1 : 0;
}

/* Replacement policy, using the eviction of a recently touched line. */
static int find_policy(int b, int s, int E)
{
    const int trials = 200;
    uint32_t stride = (uint32_t)1 << (b + s);
    int t, i, hits = 0;

    for (t = 0; t < trials; t++) {
        cache_flush();
        for (i = 0; i < E; i++)
            cache_load((uint32_t)i * stride);      /* fill set 0 */
        cache_load(0);                             /* re-touch a_0 */
        cache_load((uint32_t)E * stride);          /* one more block */
        if (cache_load(0))                         /* a_0 still there? */
            hits++;
    }
    if (hits == trials)
        return POLICY_LRU;
    if (hits == 0)
        return POLICY_FIFO;
    return POLICY_RANDOM;
}

void solve(void)
{
    int b = find_b();
    int lines = find_lines(b);
    int s = find_s(b, lines);
    int E, write_allocate, policy;

    if (s < 1) {                       /* unreachable: keep E sane anyway */
        s = 1;
        E = lines >> s;
        if (E < 1)
            E = 1;
    } else {
        E = lines >> s;
    }

    write_allocate = find_write_allocate(b, s);
    policy = (E > 1) ? find_policy(b, s, E) : POLICY_LRU;
    report(b, s, E, policy, write_allocate);
}
