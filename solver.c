/*
 * solver.c - Cache Lab Bonus: reverse-engineer a cache.
 *
 * The mystery cache has 32-bit addresses, 2^s sets, E lines per set and
 * 2^b-byte blocks (b in 3..7, s in 1..9, E in {1,2,3,4,5,6,8,12,16}).
 * solve() must discover b, s, E, the replacement policy and write_allocate
 * using only cache_load / cache_store / cache_flush, then call report().
 */
#include "solver.h"

/*
 * A stride that is always a tag bit. The set index occupies bits b..b+s-1
 * and b+s <= 7+9 = 16, so bit 24 and above can never be a set-index bit.
 * Addresses j<<24 for j = 0..15 are therefore 16 distinct blocks that all
 * land in set 0, which lets us fill one set to measure its capacity.
 */
#define TAG_STRIDE (1u << 24)
#define REPS_E 200
#define REPS_S 200
#define REPS_P 400

static int find_b(void)
{
    int b = 0;

    /* Load block 0, then walk powers of two; the first address outside
     * block 0 is the block size 2^b. */
    cache_flush();
    cache_load(0);
    while (b < 31 && cache_load(1u << b))
        b++;
    return b;
}

static int find_E(void)
{
    static const int cand[] = {1, 2, 3, 4, 5, 6, 8, 12, 16};
    int i, e, r, j, hits;

    for (i = 0; i < 9; i++) {
        e = cand[i];
        hits = 0;
        for (r = 0; r < REPS_E; r++) {
            cache_flush();
            /* Load e+1 distinct blocks, all in set 0. */
            for (j = 0; j <= e; j++)
                cache_load((uint32_t)j * TAG_STRIDE);
            /* Block 0 survives the fill iff the set holds >= e+1 lines. */
            if (cache_load(0))
                hits++;
        }
        /* The first candidate whose fill evicts block 0 is the capacity. */
        if (hits < REPS_E)
            return e;
    }
    return 16;
}

static int find_s(int b, int E)
{
    int s, r, j, hits;

    for (s = 1; s <= 9; s++) {
        hits = 0;
        for (r = 0; r < REPS_S; r++) {
            cache_flush();
            /* Fill set 0 to capacity with E blocks. */
            for (j = 0; j < E; j++)
                cache_load((uint32_t)j * TAG_STRIDE);
            /* Address 2^(b+s) has set index 2^s mod 2^s_actual: it is in
             * set 0 exactly when s >= s_actual, and then evicts block 0. */
            cache_load(1u << (b + s));
            if (cache_load(0))
                hits++;
        }
        if (hits < REPS_S)
            return s;
    }
    return 9;
}

static int find_policy(int E)
{
    int r, j, hits = 0;

    for (r = 0; r < REPS_P; r++) {
        cache_flush();
        /* Fill set 0 with E blocks (block 0 is the oldest). */
        for (j = 0; j < E; j++)
            cache_load((uint32_t)j * TAG_STRIDE);
        cache_load(0);                     /* touch block 0 (a hit) */
        cache_load((uint32_t)E * TAG_STRIDE); /* miss -> evict */
        /* LRU evicts block 1 (block 0 was just touched); FIFO evicts
         * block 0; RANDOM evicts block 0 with probability 1/E. */
        if (cache_load(0))
            hits++;
    }
    if (hits == REPS_P)
        return POLICY_LRU;
    if (hits == 0)
        return POLICY_FIFO;
    return POLICY_RANDOM;
}

static int find_wa(void)
{
    /* A store miss brings the block in iff write-allocate is on. */
    cache_flush();
    cache_store(0);
    return cache_load(0);
}

void solve(void)
{
    int b, s, E, policy, wa;

    b = find_b();
    E = find_E();
    s = find_s(b, E);
    policy = find_policy(E);
    wa = find_wa();

    report(b, s, E, policy, wa);
}
