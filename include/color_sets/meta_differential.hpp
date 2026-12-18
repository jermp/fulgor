#pragma once

#include "include/profiling.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <vector>

namespace fulgor {

struct meta_differential {
    static const index_t type = index_t::META_DIFF;

    struct canonical_huffman {
        // mode 0 = Huffman, mode 1 = fixed-width symbols (fallback when Huffman is not worth its
        // codebook cost).
        uint8_t mode = 0;
        uint8_t fixed_width = 0;

        // Code lengths are serialized bit-packed; the unpacked vector is only needed while
        // building or initializing the runtime lookup tables.
        bits::compact_vector serialized_lengths;
        std::vector<uint8_t> lengths;

        // Runtime state used for encoding/decoding.
        std::vector<uint64_t> reversed_codes;
        std::vector<uint32_t> sorted_symbols;
        std::array<uint64_t, 65> first_code{};
        std::array<uint32_t, 65> first_symbol_offset{};
        std::array<uint32_t, 65> length_counts{};
        uint32_t max_length = 0;

        template <typename Visitor>
        void visit(Visitor& visitor) {
            visitor.visit(mode);
            visitor.visit(fixed_width);
            visitor.visit(serialized_lengths);
        }

        template <typename Visitor>
        void visit(Visitor& visitor) const {
            visitor.visit(mode);
            visitor.visit(fixed_width);
            visitor.visit(serialized_lengths);
        }

        void serialize_lengths() {
            uint64_t max_len = 0;
            for (uint8_t len : lengths) max_len = std::max<uint64_t>(max_len, len);
            const uint64_t width = max_len == 0 ? 1 : std::bit_width(max_len);
            serialized_lengths.build(lengths.begin(), lengths.size(), width);
        }

        void load_lengths() {
            if (mode != 0 || !lengths.empty() || serialized_lengths.size() == 0) return;
            lengths.resize(serialized_lengths.size());
            for (size_t i = 0; i != lengths.size(); ++i) {
                lengths[i] = static_cast<uint8_t>(serialized_lengths.access(i));
            }
        }

        static uint64_t total_bits(std::vector<uint32_t> const& frequencies) {
            uint64_t bits = 0;
            for (uint32_t c : frequencies) bits += c;
            return bits;
        }

        void use_fixed(uint8_t width) {
            mode = 1;
            fixed_width = width;
            lengths.clear();
            reversed_codes.clear();
            sorted_symbols.clear();
            bits::compact_vector empty;
            serialized_lengths.swap(empty);
            max_length = 0;
            first_code.fill(0);
            first_symbol_offset.fill(0);
            length_counts.fill(0);
        }

        static uint64_t reverse_bits(uint64_t x, uint32_t len) {
            uint64_t r = 0;
            for (uint32_t i = 0; i != len; ++i) {
                r = (r << 1) | (x & 1);
                x >>= 1;
            }
            return r;
        }

        static canonical_huffman build(std::vector<uint32_t> const& frequencies) {
            const size_t num_symbols = frequencies.size();
            canonical_huffman codebook;
            if (num_symbols == 0) return codebook;
            const uint64_t refs = total_bits(frequencies);
            const uint8_t width = static_cast<uint8_t>(bits::util::msbll(num_symbols) + 1);
            codebook.lengths.assign(num_symbols, 0);
            if (num_symbols == 1) {
                codebook.lengths[0] = 1;
            } else {
                struct node {
                    uint64_t weight;
                    uint32_t left, right;
                };
                std::vector<node> nodes;
                nodes.reserve(2 * num_symbols - 1);
                using queue_item = std::pair<uint64_t, uint32_t>;
                std::priority_queue<queue_item, std::vector<queue_item>,
                                    std::greater<queue_item>>
                    queue;
                for (size_t symbol = 0; symbol != num_symbols; ++symbol) {
                    nodes.push_back({frequencies[symbol], UINT32_MAX, UINT32_MAX});
                    queue.push({frequencies[symbol], static_cast<uint32_t>(symbol)});
                }
                while (queue.size() > 1) {
                    auto [weight_a, a] = queue.top();
                    queue.pop();
                    auto [weight_b, b] = queue.top();
                    queue.pop();
                    uint32_t parent = static_cast<uint32_t>(nodes.size());
                    nodes.push_back({weight_a + weight_b, a, b});
                    queue.push({weight_a + weight_b, parent});
                }
                std::vector<uint32_t> depth(nodes.size(), 0);
                for (int64_t idx = static_cast<int64_t>(nodes.size()) - 1;
                     idx >= static_cast<int64_t>(num_symbols); --idx) {
                    node const& n = nodes[idx];
                    depth[n.left] = depth[idx] + 1;
                    depth[n.right] = depth[idx] + 1;
                }
                for (size_t symbol = 0; symbol != num_symbols; ++symbol) {
                    if (depth[symbol] == 0 || depth[symbol] > 64) {
                        throw std::runtime_error("Huffman code length out of range");
                    }
                    codebook.lengths[symbol] = static_cast<uint8_t>(depth[symbol]);
                }
            }
            codebook.init_encoder();
            codebook.serialize_lengths();
            uint64_t huffman_bits = 0;
            for (size_t symbol = 0; symbol != num_symbols; ++symbol) {
                huffman_bits += uint64_t(frequencies[symbol]) * codebook.lengths[symbol];
            }
            const uint64_t huffman_total =
                huffman_bits + (2 + codebook.serialized_lengths.num_bytes()) * 8;
            const uint64_t fixed_total = refs * width + (2 + 32) * 8;
            if (fixed_total <= huffman_total) {
                codebook.use_fixed(width);
            } else {
                codebook.mode = 0;
                codebook.fixed_width = 0;
            }
            return codebook;
        }

        void init_tables() {
            if (mode != 0) return;
            load_lengths();
            first_code.fill(0);
            first_symbol_offset.fill(0);
            length_counts.fill(0);
            max_length = 0;
            for (uint8_t len : lengths) {
                if (len > max_length) max_length = len;
                length_counts[len]++;
            }
            if (max_length == 0) return;
            if (max_length > 64) throw std::runtime_error("Huffman code length out of range");
            uint64_t code = 0;
            for (uint32_t len = 1; len <= max_length; ++len) {
                code = (code + length_counts[len - 1]) << 1;
                first_code[len] = code;
            }
            uint32_t offset = 0;
            for (uint32_t len = 1; len <= max_length; ++len) {
                first_symbol_offset[len] = offset;
                offset += length_counts[len];
            }
        }

        void init_encoder() {
            if (mode != 0) return;
            init_tables();
            reversed_codes.assign(lengths.size(), 0);
            auto next_code = first_code;
            for (size_t symbol = 0; symbol != lengths.size(); ++symbol) {
                uint32_t len = lengths[symbol];
                if (len == 0) continue;
                uint64_t code = next_code[len]++;
                reversed_codes[symbol] = reverse_bits(code, len);
            }
        }

        void init_decoder() {
            if (mode != 0) return;
            init_tables();
            sorted_symbols.resize(lengths.size());
            auto cursor = first_symbol_offset;
            for (uint32_t symbol = 0; symbol != lengths.size(); ++symbol) {
                uint32_t len = lengths[symbol];
                if (len == 0) continue;
                sorted_symbols[cursor[len]++] = symbol;
            }
            lengths.clear();
            lengths.shrink_to_fit();
        }

        void encode(bits::bit_vector::builder& builder, uint32_t symbol) const {
            if (mode == 1) {
                assert(fixed_width > 0);
                builder.append_bits(symbol, fixed_width);
                return;
            }
            assert(symbol < lengths.size());
            const uint32_t len = lengths[symbol];
            assert(len > 0);
            builder.append_bits(reversed_codes[symbol], len);
        }

        uint64_t encoded_bits(std::vector<uint32_t> const& frequencies) const {
            uint64_t bits = 0;
            if (mode == 1) {
                uint64_t refs = 0;
                for (uint32_t c : frequencies) refs += c;
                bits = refs * fixed_width;
            } else {
                for (size_t symbol = 0; symbol != frequencies.size(); ++symbol) {
                    bits += uint64_t(frequencies[symbol]) * lengths[symbol];
                }
            }
            return bits;
        }

        uint32_t decode(bits::bit_vector::iterator& it) const {
            if (mode == 1) {
                assert(fixed_width > 0);
                return static_cast<uint32_t>(it.take(fixed_width));
            }
            uint64_t code = 0;
            for (uint32_t len = 1; len <= max_length; ++len) {
                code = (code << 1) | it.take(1);
                const uint64_t begin = first_code[len];
                const uint32_t count = length_counts[len];
                if (code >= begin && code < begin + count) {
                    return sorted_symbols[first_symbol_offset[len] +
                                           static_cast<uint32_t>(code - begin)];
                }
            }
            throw std::runtime_error("invalid Huffman code");
        }

        uint64_t num_bits() const { return (2 + serialized_lengths.num_bytes()) * 8; }
    };

    struct partition_endpoint {
        template <typename Visitor>
        void visit(Visitor& visitor) {
            visitor.visit(min_color);
            visitor.visit(num_color_sets);
        }
        uint64_t min_color;
        uint64_t num_color_sets;
    };

    struct builder {
        explicit builder(build_configuration build_config = build_configuration())
            : m_prev_docs(0), m_build_config(std::move(build_config)) {
            m_partition_sets_offsets.push_back(0);
            m_relative_colors_offsets.push_back(0);
        }

        void init(uint64_t num_colors, uint64_t num_partitions) {
            m_num_colors = num_colors;
            m_partition_endpoints.reserve(num_partitions);
            m_partial_color_sets.reserve(num_partitions);
        }

        void init_meta_color_partition_sets(uint64_t num_sets) {
            m_num_partition_sets = num_sets;
            m_partition_sets_offsets.reserve(num_sets);
        }

        void process_meta_color_partition_set(std::vector<uint32_t>& partition_set) {
            m_curr_partition_set = partition_set;
            uint64_t size = partition_set.size();
            uint32_t prev_val = partition_set[0];

            if (m_partition_sets_partitions.num_bits() != 0) {
                m_partition_sets_partitions.set(m_partition_sets_partitions.num_bits() - 1);
            }

            bits::util::write_delta(m_partition_sets, size);
            bits::util::write_delta(m_partition_sets, prev_val);
            for (uint64_t i = 1; i < size; i++) {
                assert(prev_val < partition_set[i]);
                bits::util::write_delta(m_partition_sets, partition_set[i] - prev_val);
                prev_val = partition_set[i];
            }

            m_partition_sets_offsets.push_back(m_partition_sets.num_bits());
        }

        void process_partition(differential& d) {
            m_partial_color_sets.push_back(d);
            m_partition_endpoints.push_back({m_prev_docs, d.num_color_sets()});
            m_prev_docs += d.num_colors();
        }

        void init_relative_codebooks(std::vector<std::vector<uint32_t>> const& frequencies) {
            assert(frequencies.size() == m_partition_endpoints.size());
            m_relative_codebooks.resize(frequencies.size());
            uint64_t total_refs = 0;
            uint64_t fixed_bits = 0;
            uint64_t huffman_bits = 0;
            double entropy_bits = 0.0;
            uint64_t codebook_bits = sizeof(size_t) * 8;
            for (uint64_t partition_id = 0; partition_id != frequencies.size(); ++partition_id) {
                auto const& freq = frequencies[partition_id];
                assert(freq.size() == m_partition_endpoints[partition_id].num_color_sets);
                m_relative_codebooks[partition_id] = canonical_huffman::build(freq);
                codebook_bits += m_relative_codebooks[partition_id].num_bits();
                uint64_t refs = 0;
                for (uint32_t c : freq) refs += c;
                uint64_t width = freq.empty() ? 0 : bits::util::msbll(freq.size()) + 1;
                total_refs += refs;
                fixed_bits += refs * width;
                for (size_t symbol = 0; symbol != freq.size(); ++symbol) {
                    if (freq[symbol] == 0) continue;
                    double p = static_cast<double>(freq[symbol]) / refs;
                    entropy_bits -= static_cast<double>(freq[symbol]) * std::log2(p);
                }
                huffman_bits += m_relative_codebooks[partition_id].encoded_bits(freq);
            }
            std::string fields;
            fields += "\"num_partitions\":" + std::to_string(frequencies.size());
            fields += ",\"num_references\":" + std::to_string(total_refs);
            fields += ",\"fixed_bits\":" + std::to_string(fixed_bits);
            fields += ",\"entropy_bits\":" +
                      std::to_string(static_cast<uint64_t>(std::llround(entropy_bits)));
            fields += ",\"encoded_bits\":" + std::to_string(huffman_bits);
            fields += ",\"codebook_bits\":" + std::to_string(codebook_bits);
            profiling::emit("meta_relative_encoding", fields);
        }

        void process_metacolor_set(std::vector<uint32_t>& relative_colors) {
            assert(m_curr_partition_set.size() == relative_colors.size());
            m_partition_sets_partitions.push_back(false);

            uint64_t size = m_curr_partition_set.size();
            for (uint64_t i = 0; i < size; i++) {
                uint32_t partition_id = m_curr_partition_set[i];
                uint32_t relative_id = relative_colors[i];
                m_relative_codebooks[partition_id].encode(m_relative_colors, relative_id);
            }
            m_relative_colors_offsets.push_back(m_relative_colors.num_bits());
        }

        void build(meta_differential& m) {
            m.m_num_colors = m_num_colors;
            m.m_num_partition_sets = m_num_partition_sets;
            m.m_partial_color_sets.swap(m_partial_color_sets);

            m_relative_colors.build(m.m_relative_colors);
            m_partition_sets.build(m.m_partition_sets);
            m_partition_sets_partitions.build(m.m_partition_sets_partitions);
            m.m_partition_sets_partitions_rank1_index.build(m.m_partition_sets_partitions);

            m.m_partition_sets_offsets.encode(m_partition_sets_offsets.begin(),
                                              m_partition_sets_offsets.size(),
                                              m_partition_sets_offsets.back());
            m.m_relative_colors_offsets.encode(m_relative_colors_offsets.begin(),
                                               m_relative_colors_offsets.size(),
                                               m_relative_colors_offsets.back());

            m.m_partition_endpoints.swap(m_partition_endpoints);
            m.m_relative_color_codebooks.swap(m_relative_codebooks);
            m.init_relative_color_decoders();
        }

    private:
        std::vector<differential> m_partial_color_sets;
        std::vector<canonical_huffman> m_relative_codebooks;

        bits::bit_vector::builder m_relative_colors;
        bits::bit_vector::builder m_partition_sets;
        bits::bit_vector::builder m_partition_sets_partitions;

        std::vector<uint64_t> m_partition_sets_offsets;
        std::vector<uint64_t> m_relative_colors_offsets;
        std::vector<uint32_t> m_curr_partition_set;

        uint64_t m_num_colors, m_prev_docs;
        uint64_t m_num_partition_sets;

        std::vector<partition_endpoint> m_partition_endpoints;

        build_configuration m_build_config;
    };

    struct forward_iterator {
        using partition_type = differential;

        forward_iterator(meta_differential const* ptr,  //
                         uint64_t begin_partition_set, uint64_t begin_rel)
            : m_ptr(ptr)
            , m_begin_partition_set(begin_partition_set)
            , m_begin_rel(begin_rel)  //
        {
            rewind();
            assert(m_meta_color_set_size > 0);
        }

        void rewind() {
            init();
            change_partition();
        }

        void init() {
            m_num_color_sets_before = 0;
            m_pos_in_meta_color = 0;
            m_pos_in_partial_color = 0;
            m_curr_partition_id = 0;
            m_partition_set_id = (m_ptr->m_partition_sets).get_iterator_at(m_begin_partition_set);
            m_relative_colors_it = (m_ptr->m_relative_colors).get_iterator_at(m_begin_rel);
            m_meta_color_set_size = bits::util::read_delta(m_partition_set_id);
        }

        uint64_t value() const { return m_curr_val; }
        uint64_t operator*() const { return value(); }

        bool has_next() const { return m_pos_in_partial_color != m_curr_partition_size; }

        void next() {
            if (m_pos_in_partial_color == m_curr_partition_size - 1) {
                if (m_pos_in_meta_color == meta_color_set_size() - 1) {  // saturate
                    m_curr_val = num_colors();
                    return;
                }
                m_pos_in_meta_color += 1;
                change_partition();
            } else {
                next_in_partition();
            }
        }
        void operator++() { next(); }

        /* update the state of the iterator to the element
           which is greater-than or equal-to lower_bound */
        void next_geq(const uint64_t lower_bound) {
            assert(lower_bound <= num_colors());
            while (value() < lower_bound) next();
            assert(value() >= lower_bound);
        }

        void next_in_partition() {
            m_pos_in_partial_color += 1;
            ++m_curr_partition_it;
            update_curr_val();
        }

        void change_partition() {
            read_partition_id();
            update_partition();
        }

        void next_partition_id() {
            m_pos_in_meta_color += 1;
            if (m_pos_in_meta_color == meta_color_set_size()) {
                m_curr_partition_id = num_partitions();
                return;
            }
            read_partition_id();
        }

        void read_partition_id() {
            uint64_t delta = bits::util::read_delta(m_partition_set_id);
            for (uint64_t i = 0; i < delta; i++) {
                m_num_color_sets_before +=
                    m_ptr->m_partition_endpoints[m_curr_partition_id + i].num_color_sets;
            }
            m_curr_partition_id += delta;
            m_curr_relative_color =
                m_ptr->m_relative_color_codebooks[m_curr_partition_id].decode(m_relative_colors_it);
        }

        void next_geq_partition_id(const uint32_t min_color) {
            assert(min_color <= num_partitions());
            while (partition_id() < min_color) next_partition_id();
            assert(partition_id() >= min_color);
        }

        void update_partition() {
            m_partition_min_color = m_ptr->m_partition_endpoints[m_curr_partition_id].min_color;

            m_pos_in_partial_color = 0;
            m_curr_partition_it =
                m_ptr->m_partial_color_sets[m_curr_partition_id].color_set(m_curr_relative_color);
            m_curr_partition_size = m_curr_partition_it.size();

            update_curr_val();
        }

        uint64_t size() const {
            uint64_t size = 0;
            auto partition_set_it =  //
                (m_ptr->m_partition_sets).get_iterator_at(m_begin_partition_set);
            auto rel_it =  //
                (m_ptr->m_relative_colors).get_iterator_at(m_begin_rel);
            uint64_t partition_id = 0;
            bits::util::read_delta(partition_set_it);
            for (uint64_t i = 0; i != m_meta_color_set_size; ++i) {
                partition_id += bits::util::read_delta(partition_set_it);
                uint64_t relative_color =
                    m_ptr->m_relative_color_codebooks[partition_id].decode(rel_it);
                size += m_ptr->m_partial_color_sets[partition_id].color_set(relative_color).size();
            }
            return size;
        }

        uint32_t partial_set_size() const { return m_curr_partition_it.size(); }

        uint32_t partition_id() const { return m_curr_partition_id; }
        uint32_t partition_min_color() const { return m_partition_min_color; }
        uint32_t partition_max_color() const {
            return m_partition_min_color + m_curr_partition_it.num_colors();
        }
        uint32_t meta_color() const { return m_num_color_sets_before + m_curr_relative_color; }
        uint32_t num_colors() const { return m_ptr->num_colors(); }
        uint32_t num_partitions() const { return m_ptr->num_partitions(); }
        uint64_t meta_color_set_size() const { return m_meta_color_set_size; }

        differential::iterator_type partition_it() const { return m_curr_partition_it; }

    private:
        meta_differential const* m_ptr;

        differential::iterator_type m_curr_partition_it;
        bits::bit_vector::iterator m_partition_set_id, m_relative_colors_it;

        uint64_t m_meta_color_set_size;
        uint64_t m_begin_partition_set, m_begin_rel;
        uint64_t m_pos_in_meta_color, m_pos_in_partial_color;
        uint64_t m_curr_relative_color;
        uint64_t m_curr_partition_id, m_curr_partition_size;
        uint64_t m_curr_val;
        uint64_t m_partition_min_color;
        uint64_t m_num_color_sets_before;

        void update_curr_val() { m_curr_val = m_partition_min_color + *m_curr_partition_it; }
    };

    typedef forward_iterator iterator_type;

    forward_iterator color_set(uint64_t color_set_id) const {
        assert(color_set_id < num_color_sets());
        uint64_t begin_partition_set =
            m_partition_sets_offsets.access(m_partition_sets_partitions_rank1_index.rank1(
                m_partition_sets_partitions, color_set_id));
        uint64_t begin_rel = m_relative_colors_offsets.access(color_set_id);
        return forward_iterator(this, begin_partition_set, begin_rel);
    }

    uint32_t num_colors() const { return m_num_colors; }
    uint64_t num_color_sets() const { return m_relative_colors_offsets.size() - 1; }
    uint64_t num_partitions() const { return m_partition_endpoints.size(); }
    uint64_t num_partition_sets() const { return m_num_partition_sets; }

    void init_relative_color_decoders() {
        for (auto& codebook : m_relative_color_codebooks) codebook.init_decoder();
    }

    uint64_t num_bits() const {
        uint64_t num_bits_partial_color_sets = 0;
        for (auto const& c : m_partial_color_sets) num_bits_partial_color_sets += c.num_bits();
        uint64_t num_bits_codebooks = sizeof(size_t) * 8;
        for (auto const& codebook : m_relative_color_codebooks) {
            num_bits_codebooks += codebook.num_bits();
        }
        return num_bits_partial_color_sets +  //
               (sizeof(size_t) + sizeof(m_num_colors) + sizeof(m_num_partition_sets) +
                m_relative_colors_offsets.num_bytes() + m_partition_sets_offsets.num_bytes() +
                essentials::vec_bytes(m_partition_endpoints) + m_relative_colors.num_bytes() +
                m_partition_sets.num_bytes() + m_partition_sets_partitions.num_bytes() +
                m_partition_sets_partitions_rank1_index.num_bytes()) *
                   8 +
               num_bits_codebooks;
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
        visitor.visit(t.m_num_partition_sets);
        visitor.visit(t.m_partition_sets_offsets);
        visitor.visit(t.m_relative_colors_offsets);
        visitor.visit(t.m_partition_endpoints);
        visitor.visit(t.m_partial_color_sets);
        visitor.visit(t.m_relative_color_codebooks);
        visitor.visit(t.m_relative_colors);
        visitor.visit(t.m_partition_sets);
        visitor.visit(t.m_partition_sets_partitions);
        visitor.visit(t.m_partition_sets_partitions_rank1_index);
        if constexpr (requires(Visitor& v) { v.is_mmap(); }) {
            t.init_relative_color_decoders();
        }
    }

    uint32_t m_num_colors = 0;
    uint32_t m_num_partition_sets = 0;
    bits::elias_fano<false, false> m_partition_sets_offsets, m_relative_colors_offsets;
    std::vector<partition_endpoint> m_partition_endpoints;
    std::vector<differential> m_partial_color_sets;
    std::vector<canonical_huffman> m_relative_color_codebooks;
    bits::bit_vector m_relative_colors;
    bits::bit_vector m_partition_sets;
    bits::bit_vector m_partition_sets_partitions;
    bits::rank9 m_partition_sets_partitions_rank1_index;
};

}  // namespace fulgor
