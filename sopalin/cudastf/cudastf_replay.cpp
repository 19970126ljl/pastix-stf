#include "cudastf_replay.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>

namespace pastix_cudastf {
namespace {

struct key_hash {
    std::size_t operator()( const pastix_task_key_t& key ) const
    {
        std::size_t h = static_cast<std::size_t>( key.codelet_id );
        h ^= static_cast<std::size_t>( key.k0 ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        h ^= static_cast<std::size_t>( key.k1 ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        h ^= static_cast<std::size_t>( key.k2 ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        return h;
    }
};

struct key_equal {
    bool operator()( const pastix_task_key_t& a, const pastix_task_key_t& b ) const
    {
        return ( a.codelet_id == b.codelet_id ) &&
               ( a.k0 == b.k0 ) &&
               ( a.k1 == b.k1 ) &&
               ( a.k2 == b.k2 );
    }
};

std::unordered_map<pastix_task_key_t, replay_entry, key_hash, key_equal> replay_map;
bool replay_loaded = false;
bool replay_active = false;
bool replay_debug = false;

int codelet_id_from_name( const std::string& name )
{
    static const char *names[] = {
        "cblk_gemmsp",
        "blok_gemmsp",
        "blok_trsmsp",
        "cblk_potrfsp",
        "blok_potrfsp",
        "cblk_getrfsp",
        "blok_getrfsp",
        "cblk_sytrfsp",
        "blok_sytrfsp",
        "cblk_hetrfsp",
        "blok_hetrfsp",
        "cblk_pxtrfsp",
        "blok_pxtrfsp",
        "cblk_add",
        "blok_add",
        "blok_scalo"
    };

    for ( int i = 0; i < PASTIX_CL_COUNT; ++i ) {
        if ( name == names[i] ) {
            return i;
        }
    }
    return -1;
}

} // namespace

bool replay_enabled()
{
    replay_load_from_env();
    return replay_active;
}

bool replay_debug_enabled()
{
    replay_load_from_env();
    return replay_debug;
}

bool replay_lookup( pastix_task_key_t key, replay_entry& entry )
{
    replay_load_from_env();
    auto it = replay_map.find( key );
    if ( it == replay_map.end() ) {
        return false;
    }
    entry = it->second;
    return true;
}

void replay_load_from_env()
{
    if ( replay_loaded ) {
        return;
    }
    replay_loaded = true;
    replay_debug = std::getenv( "PASTIX_CUDASTF_REPLAY_DEBUG" ) != nullptr;

    const char *path = std::getenv( "PASTIX_REPLAY_FILE" );
    if ( path == nullptr || path[0] == '\0' ) {
        return;
    }

    std::ifstream input( path );
    if ( !input ) {
        std::cerr << "pastix_cudastf: cannot open replay file " << path << '\n';
        return;
    }

    std::string line;
    while ( std::getline( input, line ) ) {
        if ( line.empty() || line[0] == '#' || line.rfind( "submit_seq", 0 ) == 0 ) {
            continue;
        }

        long long submit_seq = 0;
        long long task_uid = 0;
        std::string codelet;
        std::string arch;
        replay_entry entry;
        pastix_task_key_t key{ -1, -1, -1, -1 };

        std::istringstream row( line );
        row >> submit_seq >> task_uid >> codelet >> arch >> entry.device_id
            >> key.k0 >> key.k1 >> key.k2 >> entry.worker_id;
        if ( !row ) {
            continue;
        }

        if ( arch == "cuda" ) {
            entry.arch = PastixCudastfReplayArchCUDA;
        }
        else if ( arch == "cpu" ) {
            entry.arch = PastixCudastfReplayArchCPU;
        }
        else {
            continue;
        }

        key.codelet_id = codelet_id_from_name( codelet );
        if ( key.codelet_id < 0 ) {
            continue;
        }
        replay_map[key] = entry;
    }

    replay_active = true;
    if ( replay_debug ) {
        std::size_t cpu_count = 0;
        std::size_t cuda_count = 0;
        for ( const auto& kv : replay_map ) {
            if ( kv.second.arch == PastixCudastfReplayArchCPU ) {
                cpu_count++;
            }
            else if ( kv.second.arch == PastixCudastfReplayArchCUDA ) {
                cuda_count++;
            }
        }
        std::cerr << "pastix_cudastf: replay loaded " << replay_map.size()
                  << " task mappings from " << path
                  << " (cpu=" << cpu_count
                  << ", cuda=" << cuda_count << ")\n";
    }
}

} // namespace pastix_cudastf

extern "C" int
pastix_cudastf_replay_enabled( void )
{
    return pastix_cudastf::replay_enabled() ? 1 : 0;
}

extern "C" int
pastix_cudastf_replay_debug_enabled( void )
{
    return pastix_cudastf::replay_debug_enabled() ? 1 : 0;
}

extern "C" int
pastix_cudastf_replay_lookup( pastix_task_key_t key,
                              pastix_cudastf_replay_entry_t *entry )
{
    pastix_cudastf::replay_entry found;
    if ( !pastix_cudastf::replay_lookup( key, found ) ) {
        return 0;
    }
    if ( entry != nullptr ) {
        entry->device_id = found.device_id;
        entry->worker_id = found.worker_id;
        entry->arch = found.arch;
    }
    return 1;
}

extern "C" void
pastix_cudastf_replay_load_from_env( void )
{
    pastix_cudastf::replay_load_from_env();
}
