#pragma once
#include <algorithm>
#include <bit>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <stdexcept>

#include "include/profiling.hpp"

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace fulgor {

/* The flat meta color-set array stores partial-set ids in [0, N-1] and per-set size prefixes in
   [1, P]; derive the width from both ranges. */
inline uint64_t meta_color_set_width(const uint64_t num_partial_color_sets,
                                     const uint64_t num_partitions) {
    const uint64_t max_value =
        std::max<uint64_t>(num_partial_color_sets - 1, num_partitions);
    return std::max<uint64_t>(1, std::bit_width(max_value));
}

/* Flat open-addressing map used for the partial-color-set dedup table.
   Stores the full 128-bit hash and a 32-bit local id in a single contiguous
   slot array, with linear probing. There are no deletes, so no tombstones. */
class flat_id_map {
public:
    static constexpr uint32_t empty_id = 0xFFFFFFFFu;

    struct slot {
        uint64_t lo = 0;
        uint64_t hi = 0;
        uint32_t id = empty_id;
    };

    uint32_t find(__uint128_t key) const {
        if (m_slots.empty()) return empty_id;
        const size_t cap = m_slots.size();
        const uint64_t lo = static_cast<uint64_t>(key);
        const uint64_t hi = static_cast<uint64_t>(key >> 64);
        size_t i = index_of(mix(lo, hi), cap);
        for (;;) {
            slot const& s = m_slots[i];
            if (s.id == empty_id) return empty_id;
            if (s.lo == lo && s.hi == hi) return s.id;
            if (++i == cap) i = 0;
        }
    }

    void insert(__uint128_t key, uint32_t id) {
        assert(id != empty_id);
        if (m_slots.empty() || (m_size + 1) * 4 > m_slots.size() * 3) grow();
        insert_no_grow(static_cast<uint64_t>(key), static_cast<uint64_t>(key >> 64), id);
    }

    size_t size() const { return m_size; }
    size_t bytes() const { return m_slots.size() * sizeof(slot); }

private:
    static uint64_t mix(uint64_t lo, uint64_t hi) {
        return lo ^ (hi * 0x9E3779B97F4A7C15ULL);
    }

    static size_t index_of(uint64_t h, size_t cap) {
        return static_cast<size_t>((static_cast<__uint128_t>(h) * cap) >> 64);
    }

    void insert_no_grow(uint64_t lo, uint64_t hi, uint32_t id) {
        const size_t cap = m_slots.size();
        size_t i = index_of(mix(lo, hi), cap);
        while (m_slots[i].id != empty_id) {
            if (m_slots[i].lo == lo && m_slots[i].hi == hi) return;
            if (++i == cap) i = 0;
        }
        m_slots[i] = slot{lo, hi, id};
        ++m_size;
    }

    void grow() {
        const size_t new_cap =
            m_slots.empty() ? 16 : std::max<size_t>(16, (m_size * 3) / 2 + 1);
        std::vector<slot> old = std::move(m_slots);
        m_slots.assign(new_cap, slot{});
        m_size = 0;
        for (auto const& s : old) {
            if (s.id != empty_id) insert_no_grow(s.lo, s.hi, s.id);
        }
    }

    std::vector<slot> m_slots;
    size_t m_size = 0;
};

template <typename ColorSets>
struct meta {
    static constexpr index_t type = META;

    struct partition_endpoint {
        template <typename Visitor>
        void visit(Visitor& visitor) {
            visitor.visit(min_color);
            visitor.visit(num_color_sets_before);
        }
        uint32_t min_color;
        uint32_t num_color_sets_before;
    };

    struct builder {
        explicit builder(const uint64_t num_colors, util::external_saver& saver,
                         const std::vector<uint32_t>& partition_starts,
                         const std::string& tmp_dirname, const uint64_t max_RAM_bytes = 8,
                         const bool verbose = false)
            : m_offset(0)
            , m_tmp_dirname(tmp_dirname)
            , m_max_RAM_bytes(max_RAM_bytes)
            , m_verbose(verbose) {
            m_meta_color_sets_offsets.push_back(0);
            init(num_colors, saver, partition_starts);
        }

        void init(const uint64_t num_colors, util::external_saver& saver,
                  std::vector<uint32_t> const& partition_starts) {
            m_num_colors = num_colors;
            m_saver = &saver;

            const uint32_t num_partitions = partition_starts.size() - 1;
            /* One output stream stays open per partition; raise the file
               descriptor limit before opening them. A cached cdbg build skips
               cdbg's own RLIMIT_NOFILE raise, so this cannot be relied upon. */
            util::ensure_open_files(static_cast<uint64_t>(num_partitions) + 64);
            m_partitions_mutex.reserve(num_partitions);
            m_partitions_cv.reserve(num_partitions);
            m_partition_savers.reserve(num_partitions);
            m_hashes.resize(num_partitions);
            m_in_flight.resize(num_partitions);
            m_waiters.assign(num_partitions, 0);
            m_partition_starts = partition_starts;

            for (uint64_t partition_id = 0; partition_id < num_partitions; ++partition_id) {
                m_partitions_mutex.push_back(std::make_unique<std::mutex>());
                m_partitions_cv.push_back(std::make_unique<std::condition_variable>());

                m_partition_savers.emplace_back(partition_filename(partition_id));
                if (!m_partition_savers.back().is_open()) {
                    throw std::runtime_error("cannot open partition file " +
                                             partition_filename(partition_id) +
                                             " (RLIMIT_NOFILE is too low)");
                }
                const uint32_t num_colors_in_partition =
                    partition_starts[partition_id + 1] - partition_starts[partition_id];

                m_color_sets_builders.emplace_back(num_colors_in_partition,
                                                   m_partition_savers.back());
                m_color_sets_builders[partition_id].set_verbose(m_verbose);
                m_color_sets_builders[partition_id].set_max_RAM_bytes(
                    64 * 1024);  // bigger than a page size.
            }
        }

        /* Writes a bits::compact_vector-compatible bit array sequentially to a
           saver without materializing the whole array in RAM. The serialized
           layout is:
             u64 n, u64 width, u64 mask, u64 n_words, u64 words[n_words]
           with the same little-endian in-word packing as
           bits::compact_vector::builder::push_back. */
        struct meta_color_set_stream {
            static constexpr size_t flush_words = 8192;  // 64 KiB

            void begin(util::external_saver& out_, uint64_t n_, uint64_t width_) {
                assert(width_ > 0 && width_ < 64);
                out = &out_;
                n = n_;
                width = width_;
                mask = (uint64_t(1) << width) - 1;
                n_words = essentials::words_for(n * width) + 1;
                count = 0;
                words_written = 0;
                cur = 0;
                shift = 0;
                buf.clear();
                buf.reserve(flush_words);
                out->write(n);
                out->write(width);
                out->write(mask);
                out->write(n_words);
            }

            void push(uint64_t v) {
                assert(count < n);
                const uint64_t vv = v & mask;
                cur |= vv << shift;
                const uint64_t used = 64 - shift;
                if (width > used) {
                    emit_word(cur);
                    cur = (vv >> used) & mask;
                    shift = width - used;
                } else {
                    shift += width;
                    if (shift == 64) {
                        emit_word(cur);
                        cur = 0;
                        shift = 0;
                    }
                }
                ++count;
            }

            void finish() {
                assert(count == n);
                if (shift != 0) {
                    emit_word(cur);
                    cur = 0;
                    shift = 0;
                }
                while (words_written < n_words) emit_word(0);
                flush_buf();
            }

            uint64_t width = 0;
            size_t buffer_bytes() const { return buf.capacity() * sizeof(uint64_t); }

        private:
            void emit_word(uint64_t w) {
                buf.push_back(w);
                ++words_written;
                if (buf.size() >= flush_words) flush_buf();
            }

            void flush_buf() {
                if (buf.empty()) return;
                out->write_vec_data(buf);
                buf.clear();
            }

            util::external_saver* out = nullptr;
            uint64_t mask = 0;
            uint64_t n = 0;
            uint64_t n_words = 0;
            uint64_t count = 0;
            uint64_t words_written = 0;
            uint64_t cur = 0;
            uint64_t shift = 0;
            std::vector<uint64_t> buf;
        };

        void init_meta_color_sets_builder(const uint64_t num_integers_in_metacolor_sets)  //
        {
            const uint32_t num_partitions = m_hashes.size();

            uint64_t num_partial_color_sets = 0;
            m_partial_sets_starts.push_back(0);
            for (auto& ids : m_hashes) {
                num_partial_color_sets += ids.size();
                m_partial_sets_starts.push_back(num_partial_color_sets);
            }

            assert(m_partition_starts.size() == m_partial_sets_starts.size());
            m_partition_endpoints.reserve(num_partitions + 1);
            for (uint32_t partition_id = 0; partition_id != m_partition_starts.size();
                 ++partition_id) {
                m_partition_endpoints.push_back(
                    {m_partition_starts[partition_id], m_partial_sets_starts[partition_id]});
            }
            m_g_partial_starts.set(m_partial_sets_starts.capacity() * sizeof(uint32_t) +
                                   m_partition_endpoints.capacity() *
                                       sizeof(partition_endpoint));

            const uint64_t width = meta_color_set_width(num_partial_color_sets, num_partitions);

            /* The dedup maps are no longer needed: encoding is finished and
               every later step works from m_partial_sets_starts. Release them
               before starting the meta color-set stream. */
            std::vector<flat_id_map>().swap(m_hashes);
            std::vector<std::vector<__uint128_t>>().swap(m_in_flight);
            m_g_hashes.set(0);
#if defined(__GLIBC__)
            ::malloc_trim(0);
#endif

            assert(m_saver != nullptr);
            m_saver->write(m_num_colors);
            m_meta_stream.begin(*m_saver, num_integers_in_metacolor_sets, width);
            m_g_metacolor.set(m_meta_stream.buffer_bytes());
        }

        [[deprecated("External memory construction makes this useless")]]
        void reserve_num_bits(uint64_t partition_id, uint64_t num_bits) {
            assert(partition_id < m_color_sets_builders.size());
            m_color_sets_builders[partition_id].reserve_num_bits(num_bits);
        }

        uint32_t num_partitions() const { return m_color_sets_builders.size(); }

        std::vector<uint32_t> encode(std::vector<uint32_t>& color_set) {
            uint32_t partition_id = 0;
            uint32_t part_end = m_partition_starts[1];
            std::vector<uint32_t> metacolor_set;
            metacolor_set.reserve(num_partitions() * 2);

            const std::span data(color_set);
            uint32_t span_start = 0;
            for (uint64_t i = 0; i < data.size(); ++i) {
                const uint32_t color = data[i];
                while (color >= part_end) {
                    auto partition_view = data.subspan(span_start, i - span_start);
                    if (!partition_view.empty()) {
                        const uint32_t partial_color_set_id =
                            encode_partial_color_set(partition_id, partition_view);
                        metacolor_set.push_back(partition_id);
                        metacolor_set.push_back(partial_color_set_id);
                    }

                    ++partition_id;
                    part_end = m_partition_starts[partition_id + 1];
                    span_start = i;
                }
                assert(color >= m_partition_starts[partition_id]);
            }
            const auto final_view = data.subspan(span_start);
            if (!final_view.empty()) {
                const uint32_t partial_color_set_id =
                    encode_partial_color_set(partition_id, final_view);
                metacolor_set.push_back(partition_id);
                metacolor_set.push_back(partial_color_set_id);
            }
            return metacolor_set;
        }

        void encode_metacolor_set(std::span<std::pair<uint32_t, uint32_t>> metacolor_set) {
            const uint64_t size = metacolor_set.size();
            assert(size < (1ULL << m_meta_stream.width));
            m_meta_stream.push(size);
            for (auto& [partition_id, partial_cs_id] : metacolor_set) {
                m_meta_stream.push(partial_cs_id + m_partial_sets_starts[partition_id]);
            }
            m_offset += size + 1;
            m_meta_color_sets_offsets.push_back(m_offset);
            m_g_offsets.set(m_meta_color_sets_offsets.capacity() * sizeof(uint64_t));
        }

        void flush() {
            if (m_is_flushing.exchange(true)) {
                return;
            }

            for (auto& builder : m_color_sets_builders) {
                builder.flush();
            }
            m_g_partial.set(num_bytes());
            m_is_flushing = false;
        }

        uint64_t num_bytes() const {
            uint64_t size = 0;
            for (const auto& builder : m_color_sets_builders) {
                size += builder.size();
            }
            return size;
        }

        void build() {
            flush();
            assert(m_saver != nullptr);
            m_meta_stream.finish();

            {
                bits::elias_fano offsets;
                offsets.encode(m_meta_color_sets_offsets.begin(), m_meta_color_sets_offsets.size(),
                               m_meta_color_sets_offsets.back());
                m_saver->visit(offsets);
            }

            const size_t num_parts = num_partitions();
            m_saver->visit(num_parts);
            for (uint64_t partition_id = 0; partition_id < num_parts; ++partition_id) {
                m_color_sets_builders[partition_id].build();
                m_partition_savers[partition_id].close();

                std::ifstream part_colors(partition_filename(partition_id), std::ios::binary);
                m_saver->append(part_colors);
            }

            m_saver->visit(m_partition_endpoints);
        }

        ~builder() {
            for (uint64_t i = 0; i != m_color_sets_builders.size(); ++i) {
                std::remove(partition_filename(i).c_str());
            }
        }

    private:
        meta_color_set_stream m_meta_stream;
        std::vector<typename ColorSets::builder> m_color_sets_builders;
        std::vector<util::external_saver> m_partition_savers;
        util::external_saver* m_saver = nullptr;

        std::vector<std::unique_ptr<std::mutex>> m_partitions_mutex;
        std::vector<std::unique_ptr<std::condition_variable>> m_partitions_cv;
        std::vector<flat_id_map> m_hashes;                  // completed: hash -> partial-set id
        std::vector<std::vector<__uint128_t>> m_in_flight;  // hashes currently being encoded
        std::vector<uint32_t> m_waiters;  // waiting threads per partition (under its mutex)
        std::vector<uint32_t> m_partition_starts;
        std::vector<uint32_t> m_partial_sets_starts;

        uint32_t m_num_colors;
        uint64_t m_offset;
        std::vector<uint64_t> m_meta_color_sets_offsets;
        std::vector<partition_endpoint> m_partition_endpoints;

        std::atomic<bool> m_is_flushing{false};

        std::string m_tmp_dirname;
        uint64_t m_max_RAM_bytes;
        bool m_verbose;

        /* ---- profiling (construction-profiling branch) ---- */
        prof::gauge m_g_hashes{"meta.hashes"};
        prof::gauge m_g_partial{"meta.partial_builders"};
        prof::gauge m_g_metacolor{"meta.metacolor_builder"};
        prof::gauge m_g_offsets{"meta.offsets"};
        prof::gauge m_g_partial_starts{"meta.partial_sets_starts"};

        std::string partition_filename(const uint64_t partition_id) const {
            return m_tmp_dirname + "/partial_sets_" + std::to_string(partition_id) + ".bin";
        }

        uint32_t encode_partial_color_set(const uint64_t partition_id,
                                          std::span<uint32_t> partial_color_set) {
            assert(partition_id < m_color_sets_builders.size());
            assert(!partial_color_set.empty());

            auto partition_begin = m_partition_starts[partition_id];
            auto hash = util::hash128(reinterpret_cast<char const*>(partial_color_set.data()),
                                      partial_color_set.size() * sizeof(uint32_t));

            auto& partition_mutex = *m_partitions_mutex[partition_id];
            auto& partition_cv = *m_partitions_cv[partition_id];
            auto& ids = m_hashes[partition_id];
            auto& in_flight = m_in_flight[partition_id];

            /*
             * Fast path: an already-encoded partial set is returned under the
             * partition lock, without waiting for unrelated encodes.
             *
             * If the same hash is currently being encoded by another thread,
             * wait on a partition-wide condition variable; in_flight holds at
             * most one hash per currently-encoding thread. The owner inserts
             * the id and erases the in-flight marker under the same lock, so a
             * waiter either sees the id or is guaranteed to be woken.
             */
            std::unique_lock<std::mutex> lock(partition_mutex);
            for (;;) {
                const uint32_t existing_id = ids.find(hash);
                if (existing_id != flat_id_map::empty_id) return existing_id;

                if (std::find(in_flight.begin(), in_flight.end(), hash) == in_flight.end()) {
                    in_flight.push_back(hash);
                    break;  // this thread owns the encode
                }

                ++m_waiters[partition_id];
                partition_cv.wait(lock);
                --m_waiters[partition_id];
            }
            lock.unlock();

            uint32_t partial_color_set_id = 0;
            try {
                std::ranges::transform(
                    partial_color_set, partial_color_set.begin(),
                    [partition_begin](const uint32_t n) { return n - partition_begin; });
                const uint64_t partial_before = m_color_sets_builders[partition_id].size();
                partial_color_set_id =
                    m_color_sets_builders[partition_id].encode(partial_color_set);
                m_g_partial.add(static_cast<int64_t>(
                                    m_color_sets_builders[partition_id].size()) -
                                static_cast<int64_t>(partial_before));
            } catch (...) {
                lock.lock();
                in_flight.erase(std::find(in_flight.begin(), in_flight.end(), hash));
                const bool wake = m_waiters[partition_id] != 0;
                lock.unlock();
                if (wake) partition_cv.notify_all();
                throw;
            }

            lock.lock();
            const uint64_t ids_bytes_before = ids.bytes();
            ids.insert(hash, partial_color_set_id);
            m_g_hashes.add(static_cast<int64_t>(ids.bytes()) -
                           static_cast<int64_t>(ids_bytes_before));
            in_flight.erase(std::find(in_flight.begin(), in_flight.end(), hash));
            const bool wake = m_waiters[partition_id] != 0;
            lock.unlock();
            /* Only wake when somebody is actually waiting on this partition. */
            if (wake) partition_cv.notify_all();

            /*  Note: at this stage, partial_color_set_id is relative
             *  to its partition (is not global yet). */
            if (num_bytes() > m_max_RAM_bytes) {
                flush();
            }
            return partial_color_set_id;
        }
    };

    struct iterator_sentinel {};

    struct forward_iterator {
        using sentinel_type = iterator_sentinel;
        using partition_type = ColorSets;

        forward_iterator(meta<ColorSets> const* ptr, uint64_t begin)
            : m_ptr(ptr)
            , m_begin(begin)
            , m_meta_color_set_size((m_ptr->m_meta_color_sets)[m_begin]) {
            rewind();
        }

        void rewind() {
            init();
            assert(m_meta_color_set_size > 0);
            change_partition();
        }

        void init() {
            m_pos_in_meta_color_list = 0;
            m_partition_id = 0;
            m_partition_min_color = 0;
        }

        uint64_t value() const { return m_curr_val; }
        uint64_t operator*() const { return value(); }

        bool has_next() const { return m_pos_in_curr_partition != m_curr_partition_size; }
        void next_in_partition() {
            m_pos_in_curr_partition += 1;
            m_curr_partition_it.next();
            update_curr_val();
        }

        void next() {
            if (m_pos_in_curr_partition == m_curr_partition_size - 1) {
                if (m_pos_in_meta_color_list == meta_color_set_size() - 1) {  // saturate
                    m_curr_val = num_colors();
                    return;
                }
                m_pos_in_meta_color_list += 1;
                change_partition();
            } else {
                next_in_partition();
            }
        }
        void operator++() { next(); }

        bool operator==(iterator_sentinel) const { return m_curr_val == num_colors(); }

        /* update the state of the iterator to the element
           which is greater-than or equal-to lower_bound */
        void next_geq(const uint64_t lower_bound) {
            assert(lower_bound <= num_colors());
            while (value() < lower_bound) next();
            assert(value() >= lower_bound);
        }

        /* Warning: this might be slow. */
        uint32_t size() const {
            uint64_t n = 0;
            for (uint32_t i = 0, partition_id = 0; i != meta_color_set_size(); ++i) {
                uint32_t meta_color = (m_ptr->m_meta_color_sets)[m_begin + 1 + i];
                partition_id = update_partition_id(meta_color, partition_id);
                uint32_t num_color_sets_before =
                    (m_ptr->m_partition_endpoints)[partition_id].num_color_sets_before;
                n += (m_ptr->m_partial_color_sets)[partition_id]
                         .color_set(meta_color - num_color_sets_before)
                         .size();
            }
            return n;
        }

        uint32_t partial_set_size() const { return m_curr_partition_it.size(); }

        uint32_t meta_color() const { return m_curr_meta_color; }

        void read_partition_id() {
            m_curr_meta_color = (m_ptr->m_meta_color_sets)[m_begin + 1 + m_pos_in_meta_color_list];
            m_partition_id = update_partition_id(m_curr_meta_color, m_partition_id);
        }

        void next_partition_id() {
            m_pos_in_meta_color_list += 1;
            if (m_pos_in_meta_color_list == meta_color_set_size()) {  // saturate
                m_partition_id = num_partitions();
                return;
            }
            read_partition_id();
        }

        void next_geq_partition_id(const uint32_t lower_bound) {
            assert(lower_bound <= num_partitions());
            while (partition_id() < lower_bound) next_partition_id();
            assert(partition_id() >= lower_bound);
        }

        void update_partition() {
            /* update partition min/max color */
            auto const& endpoints = m_ptr->m_partition_endpoints;
            m_partition_min_color = endpoints[m_partition_id].min_color;
            m_partition_max_color = endpoints[m_partition_id + 1].min_color;

            uint32_t num_color_sets_before = endpoints[m_partition_id].num_color_sets_before;
            m_curr_partition_it = (m_ptr->m_partial_color_sets)[m_partition_id].color_set(
                m_curr_meta_color - num_color_sets_before);
            m_curr_partition_size = m_curr_partition_it.size();
            assert(m_curr_partition_size > 0);
            m_pos_in_curr_partition = 0;

            update_curr_val();
        }

        void change_partition() {
            read_partition_id();
            update_partition();
        }

        ColorSets::iterator_type curr_partition() { return m_curr_partition_it; }

        uint32_t partition_id() const { return m_partition_id; }
        uint32_t meta_color_set_size() const { return m_meta_color_set_size; }
        uint32_t num_colors() const { return m_ptr->num_colors(); }
        uint32_t num_partitions() const { return m_ptr->num_partitions(); }
        uint32_t partition_min_color() const { return m_partition_min_color; }
        uint32_t partition_max_color() const { return m_partition_max_color; }
        uint32_t num_color_sets_before() const {
            return m_ptr->m_partition_endpoints[m_partition_id].num_color_sets_before;
        }

    private:
        meta<ColorSets> const* m_ptr;
        typename ColorSets::iterator_type m_curr_partition_it;
        uint64_t m_begin;
        uint32_t m_curr_meta_color, m_curr_val;
        uint32_t m_meta_color_set_size, m_pos_in_meta_color_list;
        uint32_t m_curr_partition_size, m_pos_in_curr_partition;
        uint32_t m_partition_id;
        uint32_t m_partition_min_color, m_partition_max_color;

        void update_curr_val() { m_curr_val = m_curr_partition_it.value() + m_partition_min_color; }

        uint32_t update_partition_id(const uint32_t meta_color, uint32_t partition_id) const {
            auto const& endpoints = m_ptr->m_partition_endpoints;
            while (partition_id + 1 < endpoints.size() and
                   meta_color >= endpoints[partition_id + 1].num_color_sets_before) {
                partition_id += 1;
            }
            assert(partition_id < m_ptr->num_partitions());
            return partition_id;
        }
    };

    typedef forward_iterator iterator_type;

    forward_iterator color_set(uint64_t color_set_id) const {
        assert(color_set_id < num_color_sets());
        uint64_t begin = m_meta_color_sets_offsets.access(color_set_id);
        return forward_iterator(this, begin);
    }

    essentials::owning_span<ColorSets> const& partial_colors() const {
        return m_partial_color_sets;
    }

    uint32_t num_colors() const { return m_num_colors; }
    uint64_t num_color_sets() const { return m_meta_color_sets_offsets.size() - 1; }
    uint64_t num_partitions() const { return m_partition_endpoints.size() - 1; }

    uint64_t num_bits() const {
        uint64_t num_bits_colors = sizeof(size_t) * 8;  // for std::vector::size
        for (auto const& c : m_partial_color_sets) num_bits_colors += c.num_bits();
        return num_bits_colors +
               (m_meta_color_sets_offsets.num_bytes() + m_meta_color_sets.num_bytes() +
                essentials::vec_bytes(m_partition_endpoints) + sizeof(m_num_colors)) *
                   8;
    }

    void print_stats() const;

    template <typename Visitor>
    void visit(Visitor& visitor) {
        visit_impl(visitor, *this);
    }

    template <typename Visitor>
    void visit(Visitor& visitor) const {
        visit_impl(visitor, *this);
    }

private:
    template <typename Visitor, typename T>
    static void visit_impl(Visitor& visitor, T&& t) {
        visitor.visit(t.m_num_colors);
        visitor.visit(t.m_meta_color_sets);
        visitor.visit(t.m_meta_color_sets_offsets);
        visitor.visit(t.m_partial_color_sets);
        visitor.visit(t.m_partition_endpoints);
    }

    uint32_t m_num_colors = 0;
    bits::compact_vector m_meta_color_sets;
    bits::elias_fano<false, false> m_meta_color_sets_offsets;
    essentials::owning_span<ColorSets> m_partial_color_sets;
    essentials::owning_span<partition_endpoint> m_partition_endpoints;
};

}  // namespace fulgor