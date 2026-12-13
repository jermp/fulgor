#pragma once
// Experimental POSIX cache. No heap allocation for cache keys, values or metadata.
// Internal helpers: use threshold_cache_context, with one immutable index per worker.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <mutex>
#include <new>
#include <stdexcept>
#include <sys/mman.h>
#include <unistd.h>
#include <vector>

namespace fulgor {
enum class result_cache_mode { off, keys, on };
struct weighted_cache_key {
    struct pair { uint32_t id, weight; };
    static constexpr uint32_t max_pairs = 16;
    uint64_t threshold = 0;
    uint32_t size = 0;
    std::array<pair, max_pairs> pairs{};
    bool operator==(weighted_cache_key const& other) const {
        if (threshold != other.threshold || size != other.size) return false;
        for (uint32_t i = 0; i < size; ++i) {
            if (pairs[i].id != other.pairs[i].id || pairs[i].weight != other.pairs[i].weight)
                return false;
        }
        return true;
    }
    uint64_t hash() const {
        uint64_t h = 1469598103934665603ULL;
        auto mix = [&](uint64_t x) {
            x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27; x *= 0x94d049bb133111ebULL; x ^= x >> 31;
            h = (h ^ x) * 1099511628211ULL;
        };
        mix(threshold); mix(size);
        for (uint32_t i = 0; i < size; ++i)
            mix((uint64_t(pairs[i].id) << 32) | pairs[i].weight);
        return h;
    }
};
// Internal storage: keys have <=16 pairs, values <=64 IDs; store only after a miss.
struct fixed_result_cache {
    static constexpr uint32_t max_slots = 4096;
    static constexpr uint32_t max_values = 64;
    struct entry {
        uint64_t hash;
        weighted_cache_key key;
        std::array<uint32_t, max_values> values;
        uint32_t size;
        bool valid;
    };
    std::array<entry, max_slots> entries;
    std::array<uint8_t, max_slots / 2> next_victim;
    uint32_t slots;
    explicit fixed_result_cache(uint32_t count) : slots(count) {
        if (count < 2 || count > max_slots || (count & (count - 1)))
            throw std::invalid_argument("cache slots must be a power of two in [2,4096]");
        clear();
    }
    void clear() {
        for (auto& e : entries) e.valid = false;
        next_victim.fill(0);
    }
    uint32_t bucket(uint64_t hash) const { return uint32_t(hash) & (slots / 2 - 1); }
    bool lookup(weighted_cache_key const& key, uint64_t hash, std::vector<uint32_t>& output) {
        uint32_t b = bucket(hash);
        for (uint32_t way = 0; way < 2; ++way) {
            auto const& e = entries[2 * b + way];
            if (e.valid && e.hash == hash && e.key == key) {
                output.assign(e.values.begin(), e.values.begin() + e.size);
                next_victim[b] = uint8_t(1 - way);
                return true;
            }
        }
        return false;
    }
    bool store(weighted_cache_key const& key, uint64_t hash,
               std::vector<uint32_t> const& output) {
        uint32_t b = bucket(hash), way = next_victim[b];
        if (!entries[2 * b].valid) way = 0;
        else if (!entries[2 * b + 1].valid) way = 1;
        auto& e = entries[2 * b + way];
        bool evicted = e.valid;
        e.hash = hash; e.key = key; e.size = uint32_t(output.size());
        std::copy(output.begin(), output.end(), e.values.begin());
        e.valid = true; next_victim[b] = uint8_t(1 - way);
        return evicted;
    }
};
inline std::mutex result_cache_report_mutex;

struct threshold_cache_context {
    static constexpr uint64_t total_budget = 64ULL << 20;
    result_cache_mode mode;
    const void* owner;
    fixed_result_cache* cache = nullptr;
    size_t mapped_bytes = 0;
    weighted_cache_key key{};
    uint64_t key_hash = 0;
    uint64_t prepared = 0, hits = 0, misses = 0, stores = 0, evictions = 0;
    uint64_t key_bypass = 0, value_bypass = 0, empty_bypass = 0, scope_resets = 0;
    uint64_t checksum = 0;
    bool ready = false, forced_collisions = false, budget_disabled = false, allocation_failed = false;
    static size_t mapping_size() {
        long page = ::sysconf(_SC_PAGESIZE);
        if (page <= 0) throw std::runtime_error("cannot read system page size");
        return ((sizeof(fixed_result_cache) + size_t(page) - 1) / size_t(page)) * size_t(page);
    }
    static size_t bytes_per_worker() { return mapping_size() + sizeof(threshold_cache_context); }
    static bool fits_budget(uint64_t workers) {
        return workers > 0 && workers <=
            (total_budget - sizeof(result_cache_report_mutex)) / bytes_per_worker();
    }
    threshold_cache_context(result_cache_mode requested, const void* index_owner,
                            uint64_t workers, uint32_t slots = 4096, bool collide = false)
        : mode(requested), owner(index_owner), forced_collisions(collide) {
        if (mode != result_cache_mode::on) return;
        if (!fits_budget(workers)) { mode = result_cache_mode::off; budget_disabled = true; return; }
        if (slots < 2 || slots > fixed_result_cache::max_slots || (slots & (slots - 1)))
            throw std::invalid_argument("invalid cache slot count");
        size_t bytes = mapping_size();
        void* memory = ::mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                              MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (memory == MAP_FAILED) { mode = result_cache_mode::off; allocation_failed = true; return; }
        cache = new(memory) fixed_result_cache(slots);
        mapped_bytes = bytes;
    }
    threshold_cache_context(threshold_cache_context const&) = delete;
    threshold_cache_context& operator=(threshold_cache_context const&) = delete;
    ~threshold_cache_context() {
        if (cache) { cache->~fixed_result_cache(); ::munmap(cache, mapped_bytes); }
    }
    // Not thread safe. Destroy the context before mutating/destroying its index.
    // Scope is an immutable index lifetime, owned by the CLI query worker.
    // Passing another index invalidates all entries, including its name mapping.
    void bind(const void* index_owner) {
        if (owner != index_owner) {
            owner = index_owner; if (cache) cache->clear(); ++scope_resets; ready = false;
        }
    }
    template <typename WeightedIds>
    bool prepare(const void* index_owner, WeightedIds const& ids, uint64_t threshold) {
        bind(index_owner); ready = false; key.size = 0; key.threshold = threshold;
        if (mode == result_cache_mode::off) return false;
        if (ids.empty()) { ++empty_bypass; return false; }
        for (size_t i = 0; i < ids.size();) {
            uint32_t id = uint32_t(ids[i].item), weight = 0;
            if (key.size == weighted_cache_key::max_pairs ||
                (key.size && id <= key.pairs[key.size - 1].id)) { ++key_bypass; return false; }
            do { weight += ids[i++].score; }
            while (i < ids.size() && uint32_t(ids[i].item) == id);
            key.pairs[key.size++] = {id, weight};
        }
        key_hash = forced_collisions ? 0 : key.hash();
        checksum ^= key_hash; ++prepared; ready = true;
        return true;
    }
    bool lookup(std::vector<uint32_t>& output) {
        if (!ready || !cache) return false;
        if (cache->lookup(key, key_hash, output)) { ++hits; return true; }
        ++misses; return false;
    }
    void store(std::vector<uint32_t> const& output) {
        if (!ready || !cache) return;
        if (output.size() > fixed_result_cache::max_values) { ++value_bypass; return; }
        evictions += cache->store(key, key_hash, output); ++stores;
    }
    void report() const {
        if (mode == result_cache_mode::off && !budget_disabled && !allocation_failed) return;
        std::lock_guard<std::mutex> lock(result_cache_report_mutex);
        std::cerr << "CACHE_STATS mode=" << int(mode) << " prepared=" << prepared
                  << " hits=" << hits << " misses=" << misses << " stores=" << stores
                  << " evictions=" << evictions << " key_bypass=" << key_bypass
                  << " value_bypass=" << value_bypass << " empty_bypass=" << empty_bypass
                  << " scope_resets=" << scope_resets << " checksum=" << checksum
                  << " mapped_bytes=" << mapped_bytes << " context_bytes=" << sizeof(*this)
                  << " budget_disabled=" << budget_disabled << " allocation_failed=" << allocation_failed
                  << '\n';
    }
};
}  // namespace fulgor
