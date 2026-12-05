/*
 * solver.c - Starter for Cache Lab Bonus.
 * solve() is called once per mystery cache. See solver.h and README.md.
 */
#include "solver.h"

#define MAX_E 16          /* largest possible associativity */
#define MAX_S 9           /* largest possible number of set index bits */
#define SAME_SET_STRIDE (1u << 16)  /* b + s <= 7 + 9 = 16 */
#define POLICY_TRIALS 64  /* repetitions of each replacement experiment */

/*
 * fits - Flush, load n blocks at addresses 0, stride, 2*stride, ...,
 *     then load them again in the same order. Return 1 if the second pass
 *     hits every time, i.e. all n blocks were in the cache at once.
 */
static int fits(int n, uint32_t stride)
{
    int i, all_hit = 1;

    cache_flush();
    for (i = 0; i < n; i++)
        cache_load((uint32_t)i * stride);
    for (i = 0; i < n; i++)
        if (!cache_load((uint32_t)i * stride))
            all_hit = 0;
    return all_hit;
}

/*
 * after_replacement - Fill one set with E blocks x0..x(E-1), hit x0 once,
 *     then load a new block xE so that one block is replaced. Return
 *     whether block x(probe) is still in the cache.
 *     LRU replaces x1 (x0 was just used); FIFO replaces x0 (loaded first).
 */
static int after_replacement(int E, uint32_t stride, int probe)
{
    int i;

    cache_flush();
    for (i = 0; i < E; i++)
        cache_load((uint32_t)i * stride);
    cache_load(0);                          /* hit on x0 */
    cache_load((uint32_t)E * stride);       /* miss: one block is replaced */
    return cache_load((uint32_t)probe * stride);
}

void solve(void)
{
    int b = 0, s, E, policy = POLICY_LRU, write_allocate;
    int t, x0_kept = 0, x1_kept = 0;

    /* b: load block 0. The first power-of-two offset that misses is the
       block size, because every smaller offset is inside block 0. */
    cache_flush();
    cache_load(0);
    while (b < 31 && cache_load(1u << b))
        b++;

    /* E: addresses 2^16 apart differ only in tag bits, so they all fall in
       set 0. n such blocks fit at once exactly when n <= E. */
    E = 1;
    while (E < MAX_E && fits(E + 1, SAME_SET_STRIDE))
        E++;

    /* s: E + 1 blocks with stride 2^(b+x) all fall in one set when x >= s
       and do not fit. When x < s they spread over 2^(s-x) >= 2 sets, at
       most ceil((E+1)/2) <= E per set, so they fit. The first x at which
       they stop fitting is s. */
    s = 1;
    while (s < MAX_S && fits(E + 1, 1u << (b + s)))
        s++;

    /* write_allocate: a store miss followed by a load of the same address.
       The load hits only if the store brought the block in. */
    cache_flush();
    cache_store(0);
    write_allocate = cache_load(0);

    /* policy: with E = 1 there is no choice to make and it is not graded.
       Otherwise count how often x0 and x1 survive the replacement.
       LRU:    x0 always kept, x1 never kept.
       FIFO:   x0 never kept,  x1 always kept.
       RANDOM: each is kept with probability (E-1)/E, so it matches neither
               pattern except with probability below 2^-64. */
    if (E > 1) {
        uint32_t stride = 1u << (b + s);    /* same set, consecutive tags */
        for (t = 0; t < POLICY_TRIALS; t++) {
            x0_kept += after_replacement(E, stride, 0);
            x1_kept += after_replacement(E, stride, 1);
        }
        if (x0_kept == POLICY_TRIALS && x1_kept == 0)
            policy = POLICY_LRU;
        else if (x0_kept == 0 && x1_kept == POLICY_TRIALS)
            policy = POLICY_FIFO;
        else
            policy = POLICY_RANDOM;
    }

    report(b, s, E, policy, write_allocate);
}
