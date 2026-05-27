/**
 * @file pastix_starpu_trace.c
 *
 * @brief Record/replay layer for pastix-StarPU task→worker mapping.
 *
 * See pastix_starpu_trace.h for the public API and the per-codelet key
 * conventions. This file implements:
 *
 *   - pastix_starpu_tracing_init / _finalize     env-var-driven setup/teardown
 *   - pastix_trace_alloc_record / record_callback per-task record + emit
 *   - pastix_starpu_submit_built_task            replay worker-pin wrapper
 *   - replay table                               sorted-vector + bsearch lookup
 *
 * Risk note: MPI builds are not supported in v1. starpu_task_build is the
 * non-MPI builder, and pastix_starpu_insert_task on MPI builds funnels
 * through starpu_mpi_insert_task which has additional MPI-cache priming
 * not present in starpu_task_build. The submit-site macros assume
 * PASTIX_WITH_MPI is off; if PASTIX_WITH_MPI is enabled, the keyed wrapper
 * is a no-op fallback to the legacy macro (see pastix_starpu.h).
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdatomic.h>
#include <pthread.h>
#include <errno.h>

#include <starpu.h>

#include "pastix_starpu_trace.h"

/* Codelet name table — order must match pastix_codelet_id_t enum.
 * Stored names omit the precision letter; codelet_id_from_name() strips
 * the runtime precision letter ([sdcz] at offset 5) before lookup. */
static const char * const pastix_starpu_codelet_names[PASTIX_CL_COUNT] = {
    [PASTIX_CL_CBLK_GEMMSP]  = "cblk_gemmsp",
    [PASTIX_CL_BLOK_GEMMSP]  = "blok_gemmsp",
    [PASTIX_CL_BLOK_TRSMSP]  = "blok_trsmsp",
    [PASTIX_CL_CBLK_POTRFSP] = "cblk_potrfsp",
    [PASTIX_CL_BLOK_POTRFSP] = "blok_potrfsp",
    [PASTIX_CL_CBLK_GETRFSP] = "cblk_getrfsp",
    [PASTIX_CL_BLOK_GETRFSP] = "blok_getrfsp",
    [PASTIX_CL_CBLK_SYTRFSP] = "cblk_sytrfsp",
    [PASTIX_CL_BLOK_SYTRFSP] = "blok_sytrfsp",
    [PASTIX_CL_CBLK_HETRFSP] = "cblk_hetrfsp",
    [PASTIX_CL_BLOK_HETRFSP] = "blok_hetrfsp",
    [PASTIX_CL_CBLK_PXTRFSP] = "cblk_pxtrfsp",
    [PASTIX_CL_BLOK_PXTRFSP] = "blok_pxtrfsp",
    [PASTIX_CL_CBLK_ADD]     = "cblk_add",
    [PASTIX_CL_BLOK_ADD]     = "blok_add",
    [PASTIX_CL_BLOK_SCALO]   = "blok_scalo",
};

/* ------------------------------------------------------------------------- */
/* Module state.                                                              */
/* ------------------------------------------------------------------------- */

typedef struct {
    pastix_task_key_t key;
    int               worker_id;
} replay_entry_t;

static struct {
    int             initialized;
    int             trace_active;   /* PASTIX_TRACE_FILE set */
    int             trace_recording;
    int             replay_active;  /* PASTIX_REPLAY_FILE set */
    FILE           *trace_fp;
    pthread_mutex_t trace_mu;
    uint64_t        submit_seq;     /* protected by submit_seq_mu */
    pthread_mutex_t submit_seq_mu;
    replay_entry_t *replay_tab;     /* sorted by (codelet_id, k0, k1, k2) */
    size_t          replay_n;
} G = {
    .trace_mu      = PTHREAD_MUTEX_INITIALIZER,
    .submit_seq_mu = PTHREAD_MUTEX_INITIALIZER,
};

/* Per-task callback argument: lives from submit to pop-callback. */
typedef struct {
    pastix_task_key_t key;
    uint64_t          submit_seq;
} record_arg_t;

/* ------------------------------------------------------------------------- */
/* Replay table: sorted vector + bsearch.                                     */
/* ------------------------------------------------------------------------- */

static int
replay_cmp( const void *pa, const void *pb )
{
    const pastix_task_key_t *a = pa;
    const pastix_task_key_t *b = pb;
    if ( a->codelet_id != b->codelet_id ) return a->codelet_id - b->codelet_id;
    if ( a->k0         != b->k0         ) return (a->k0 < b->k0) ? -1 : 1;
    if ( a->k1         != b->k1         ) return (a->k1 < b->k1) ? -1 : 1;
    if ( a->k2         != b->k2         ) return (a->k2 < b->k2) ? -1 : 1;
    return 0;
}

static int
replay_entry_cmp( const void *pa, const void *pb )
{
    return replay_cmp( &((const replay_entry_t *)pa)->key,
                       &((const replay_entry_t *)pb)->key );
}

/**
 * Strip the precision letter (s/d/c/z) at offset 5 from "cblk_*" / "blok_*"
 * names, e.g. "cblk_dgemmsp" -> "cblk_gemmsp". Writes into @p out
 * (size >= strlen(name)+1). Always returns @p out.
 */
static const char *
codelet_name_normalize( const char *name, char *out, size_t outsz )
{
    if ( !name || !out || outsz == 0 ) return name;
    size_t n = strlen( name );
    if ( n + 1 > outsz ) n = outsz - 1;
    memcpy( out, name, n );
    out[n] = '\0';
    if ( n > 5 ) {
        char c = out[5];
        if ( c == 's' || c == 'd' || c == 'c' || c == 'z' ) {
            memmove( out + 5, out + 6, n - 5 );
        }
    }
    return out;
}

static int
codelet_id_from_name( const char *name )
{
    char nbuf[64];
    const char *norm = codelet_name_normalize( name, nbuf, sizeof(nbuf) );
    int i;
    for ( i = 0; i < PASTIX_CL_COUNT; i++ ) {
        if ( strcmp( pastix_starpu_codelet_names[i], norm ) == 0 ) {
            return i;
        }
    }
    return -1;
}

/**
 * Parse a single trace line into a replay entry. Returns 0 on success,
 * -1 on parse error.
 *
 * Expected columns (tab-separated):
 *   submit_seq  task_uid  codelet  arch  device_id  k0  k1  k2  worker_id
 */
static int
replay_parse_line( char *line, replay_entry_t *out )
{
    char *tok, *saveptr = NULL;
    long long submit_seq, task_uid, k0, k1, k2;
    int       device_id, worker_id;
    char      codelet[64], arch[16];

    /* submit_seq */
    if ( !(tok = strtok_r( line, "\t", &saveptr )) ) return -1;
    submit_seq = strtoll( tok, NULL, 10 );
    (void)submit_seq;
    /* task_uid */
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    task_uid = strtoll( tok, NULL, 10 );
    (void)task_uid;
    /* codelet */
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    snprintf( codelet, sizeof(codelet), "%s", tok );
    /* arch */
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    snprintf( arch, sizeof(arch), "%s", tok );
    /* device_id */
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    device_id = atoi( tok );
    (void)device_id;
    /* k0, k1, k2, worker_id */
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    k0 = strtoll( tok, NULL, 10 );
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    k1 = strtoll( tok, NULL, 10 );
    if ( !(tok = strtok_r( NULL, "\t", &saveptr )) ) return -1;
    k2 = strtoll( tok, NULL, 10 );
    if ( !(tok = strtok_r( NULL, "\t\n", &saveptr )) ) return -1;
    worker_id = atoi( tok );

    int cid = codelet_id_from_name( codelet );
    if ( cid < 0 ) return -1;

    out->key.codelet_id = cid;
    out->key.k0         = (int64_t)k0;
    out->key.k1         = (int64_t)k1;
    out->key.k2         = (int64_t)k2;
    out->worker_id      = worker_id;
    return 0;
}

/**
 * Load replay file. Entries with duplicate keys are collapsed for compatibility
 * with older multi-iteration traces.
 */
static void
replay_load( const char *path )
{
    FILE *fp = fopen( path, "r" );
    if ( !fp ) {
        fprintf( stderr,
                 "pastix_starpu_trace: PASTIX_REPLAY_FILE=%s: %s\n",
                 path, strerror(errno) );
        return;
    }

    size_t cap = 4096;
    size_t n   = 0;
    replay_entry_t *tab = malloc( cap * sizeof(*tab) );
    if ( !tab ) {
        fprintf( stderr, "pastix_starpu_trace: replay alloc failed\n" );
        fclose( fp );
        return;
    }

    char  *line = NULL;
    size_t lcap = 0;
    ssize_t nrd;
    while ( (nrd = getline( &line, &lcap, fp )) != -1 ) {
        if ( line[0] == '#' || line[0] == '\n' ) continue;
        /* skip header (non-numeric first column) */
        if ( line[0] < '0' || line[0] > '9' ) continue;

        replay_entry_t e;
        if ( replay_parse_line( line, &e ) != 0 ) continue;

        if ( n == cap ) {
            cap *= 2;
            replay_entry_t *t = realloc( tab, cap * sizeof(*tab) );
            if ( !t ) { free(tab); tab = NULL; n = 0; break; }
            tab = t;
        }
        tab[n++] = e;
    }
    free( line );
    fclose( fp );

    if ( !tab ) return;

    /* Sort then dedupe in place. Workspace-generated traces are expected to
     * contain one row per replay key. */
    qsort( tab, n, sizeof(*tab), replay_entry_cmp );
    size_t out = 0;
    for ( size_t i = 0; i < n; i++ ) {
        if ( out > 0 && replay_cmp( &tab[out-1].key, &tab[i].key ) == 0 ) {
            tab[out-1] = tab[i]; /* overwrite: keep last */
        } else {
            tab[out++] = tab[i];
        }
    }

    G.replay_tab = tab;
    G.replay_n   = out;
    fprintf( stderr,
             "pastix_starpu_trace: replay loaded %zu unique tasks from %s\n",
             G.replay_n, path );
}

/**
 * Lookup worker_id for a key. Returns -1 if not found.
 */
int
pastix_replay_lookup_worker( pastix_task_key_t key )
{
    if ( !G.replay_active || G.replay_n == 0 ) return -1;
    replay_entry_t needle = { .key = key, .worker_id = -1 };
    replay_entry_t *hit = bsearch( &needle, G.replay_tab, G.replay_n,
                                    sizeof(*G.replay_tab), replay_entry_cmp );
    return hit ? hit->worker_id : -1;
}

/* Legacy alias kept for any internal references during the refactor. */
static int
replay_lookup( pastix_task_key_t key )
{
    return pastix_replay_lookup_worker( key );
}

/* ------------------------------------------------------------------------- */
/* Recording: post-pop callback writes one TSV line per task.                 */
/* ------------------------------------------------------------------------- */

/* ------------------------------------------------------------------------- */
/* Recording: per-task allocator + post-execution callback (registered via   */
/* STARPU_CALLBACK_WITH_ARG_NFREE in the variadic insert_task args).         */
/* ------------------------------------------------------------------------- */

void *
pastix_trace_alloc_record( pastix_task_key_t key )
{
    if ( !G.trace_active || !G.trace_recording ) return NULL;
    record_arg_t *r = malloc( sizeof(*r) );
    if ( !r ) return NULL;
    uint64_t seq;
    pthread_mutex_lock( &G.submit_seq_mu );
    seq = G.submit_seq++;
    pthread_mutex_unlock( &G.submit_seq_mu );
    r->key        = key;
    r->submit_seq = seq;
    return r;
}

void
pastix_trace_record_callback( void *arg )
{
    record_arg_t *r = arg;
    if ( !r ) return;

    struct starpu_task *task = starpu_task_get_current();
    int wid = -1;
    if ( task && task->execute_on_a_specific_worker ) {
        wid = (int)task->workerid;
    }
    if ( wid < 0 ) {
        wid = starpu_worker_get_id();
    }
    if ( wid < 0 && task ) {
        wid = (int)task->workerid; /* fall back to whatever scheduler assigned */
    }

    const char *arch  = "cpu";
    int         devid = -1;
    if ( wid >= 0 ) {
        enum starpu_worker_archtype t = starpu_worker_get_type( wid );
        switch ( t ) {
            case STARPU_CUDA_WORKER:   arch = "cuda";   break;
            case STARPU_OPENCL_WORKER: arch = "opencl"; break;
            case STARPU_CPU_WORKER:    arch = "cpu";    break;
            default:                   arch = "other";  break;
        }
        devid = starpu_worker_get_devid( wid );
    }

    const char *cname = "?";
    if ( r->key.codelet_id >= 0 && r->key.codelet_id < PASTIX_CL_COUNT ) {
        cname = pastix_starpu_codelet_names[r->key.codelet_id];
    }

    int task_uid = task ? (int)starpu_task_get_job_id(task) : -1;

    pthread_mutex_lock( &G.trace_mu );
    if ( G.trace_fp ) {
        fprintf( G.trace_fp,
                 "%llu\t%d\t%s\t%s\t%d\t%lld\t%lld\t%lld\t%d\n",
                 (unsigned long long)r->submit_seq,
                 task_uid,
                 cname, arch, devid,
                 (long long)r->key.k0,
                 (long long)r->key.k1,
                 (long long)r->key.k2,
                 wid );
    }
    pthread_mutex_unlock( &G.trace_mu );

    if ( getenv("PASTIX_TRACE_DEBUG") ) {
        static _Atomic int cb_counts[PASTIX_CL_COUNT] = {0};
        if ( r->key.codelet_id >= 0 && r->key.codelet_id < PASTIX_CL_COUNT ) {
            int n = ++cb_counts[r->key.codelet_id];
            if ( n <= 3 ) {
                fprintf(stderr, "trace: callback cid=%d (%s) wid=%d arch=%s\n",
                        r->key.codelet_id, cname, wid, arch);
            }
        }
    }

    free( r );
}


/* ------------------------------------------------------------------------- */
/* Public API.                                                                */
/* ------------------------------------------------------------------------- */

void
pastix_starpu_trace_pause( void )
{
    G.trace_recording = 0;
}

void
pastix_starpu_trace_resume( void )
{
    if ( G.trace_active ) {
        G.trace_recording = 1;
    }
}

void
pastix_starpu_tracing_init( void )
{
    if ( G.initialized ) return;
    G.initialized = 1;

    const char *trace_path  = getenv( "PASTIX_TRACE_FILE" );
    const char *replay_path = getenv( "PASTIX_REPLAY_FILE" );

    if ( trace_path && trace_path[0] ) {
        G.trace_fp = fopen( trace_path, "w" );
        if ( !G.trace_fp ) {
            fprintf( stderr,
                     "pastix_starpu_trace: cannot open PASTIX_TRACE_FILE=%s: %s\n",
                     trace_path, strerror(errno) );
        } else {
            fprintf( G.trace_fp, "# pastix_starpu_trace v1\n" );
            fprintf( G.trace_fp,
                     "submit_seq\ttask_uid\tcodelet\tarch\tdevice_id\tk0\tk1\tk2\tworker_id\n" );
            G.trace_active = 1;
            G.trace_recording = 1;
            fprintf( stderr,
                     "pastix_starpu_trace: recording to %s\n", trace_path );
        }
    }

    if ( replay_path && replay_path[0] ) {
        G.replay_active = 1;
        replay_load( replay_path );
        /* If parse produced zero entries, disable. */
        if ( G.replay_n == 0 ) {
            G.replay_active = 0;
            fprintf( stderr,
                     "pastix_starpu_trace: replay disabled (no entries loaded)\n" );
        }
    }
}

void
pastix_starpu_tracing_finalize( void )
{
    if ( !G.initialized ) return;

    pthread_mutex_lock( &G.trace_mu );
    if ( G.trace_fp ) {
        fflush( G.trace_fp );
        fclose( G.trace_fp );
        G.trace_fp = NULL;
    }
    pthread_mutex_unlock( &G.trace_mu );

    if ( G.replay_tab ) {
        free( G.replay_tab );
        G.replay_tab = NULL;
        G.replay_n   = 0;
    }

    G.initialized     = 0;
    G.trace_active    = 0;
    G.trace_recording = 0;
    G.replay_active   = 0;
}

int
pastix_starpu_submit_built_task( struct starpu_task *task,
                                 pastix_task_key_t   key )
{
    int replay_wid;

    if ( !task ) return -1;

    if ( G.replay_active ) {
        replay_wid = pastix_replay_lookup_worker( key );
        if ( replay_wid >= 0 ) {
            task->execute_on_a_specific_worker = 1;
            task->workerid                     = (unsigned)replay_wid;
        }
    }

    return starpu_task_submit( task );
}
