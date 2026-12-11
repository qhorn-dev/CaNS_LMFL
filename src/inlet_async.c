/* One NetCDF reader worker per I/O aggregator. MPI stays on the main thread.
 * Acquire/release makes all Fortran reader buffers visible before distribution.
 */
#include <pthread.h>
#include <stdatomic.h>

static pthread_t reader;
static void (*read_block)(void);
static atomic_int finished;

static void *run_reader(void *unused) {
    (void)unused;
    read_block();
    atomic_store_explicit(&finished, 1, memory_order_release);
    return NULL;
}

int cans_inlet_start(void (*work)(void)) {
    read_block = work;
    atomic_store_explicit(&finished, 0, memory_order_relaxed);
    return pthread_create(&reader, NULL, run_reader, NULL);
}

int cans_inlet_ready(void) {
    return atomic_load_explicit(&finished, memory_order_acquire);
}

int cans_inlet_join(void) {
    return pthread_join(reader, NULL);
}
