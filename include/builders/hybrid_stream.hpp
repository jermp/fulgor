#pragma once

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "external/cdbg-builder/external/bits/include/elias_fano.hpp"
#include "external/cdbg-builder/external/bits/include/integer_codes.hpp"
#include "external/cdbg-builder/external/bits/include/streaming_bit_vector.hpp"
#include "include/color_sets/hybrid.hpp"
#include "include/filenames.hpp"

namespace fulgor {

struct hybrid_color_set {
    uint64_t unitig_start{};
    uint64_t num_unitigs{};
    uint64_t color_set_id{};
    std::vector<uint32_t> color_set;
};

/* The hybrid index starts with the color sets, followed by filenames, then the unitig graph
   (u2c, rank9, k2u) and the 3-byte version number at the end. */
struct hybrid_index_prefix {
    uint32_t num_colors{};
    uint32_t sparse_threshold{};
    uint32_t very_dense_threshold{};
    bits::elias_fano<false, false> color_set_offsets;
    uint64_t num_color_sets{};
    uint64_t filenames_offset{};
    uint64_t u2c_offset{};
    uint64_t num_unitigs{};
    uint64_t file_size{};

    static hybrid_index_prefix from_index_path(std::string const& index_path);
};

inline hybrid_index_prefix hybrid_index_prefix::from_index_path(std::string const& index_path) {
    std::ifstream in(index_path, std::ios::binary);
    constexpr uint64_t header_bytes = 12 + 16;  // metadata + bit-vector header

    hybrid_index_prefix prefix;
    uint64_t color_words = 0;
    in.read(reinterpret_cast<char*>(&prefix.num_colors), sizeof(prefix.num_colors));
    in.read(reinterpret_cast<char*>(&prefix.sparse_threshold), sizeof(prefix.sparse_threshold));
    in.read(reinterpret_cast<char*>(&prefix.very_dense_threshold),
            sizeof(prefix.very_dense_threshold));
    in.ignore(sizeof(uint64_t));  // color bit-vector length
    in.read(reinterpret_cast<char*>(&color_words), sizeof(color_words));

    in.seekg(static_cast<std::streamoff>(header_bytes + color_words * sizeof(uint64_t)),
             std::ios::beg);
    essentials::generic_loader loader(in);
    loader.visit(prefix.color_set_offsets);
    prefix.num_color_sets = prefix.color_set_offsets.size() - 1;
    prefix.filenames_offset = static_cast<uint64_t>(in.tellg());

    uint64_t num_filename_offsets = 0;
    uint64_t num_filename_chars = 0;
    in.read(reinterpret_cast<char*>(&num_filename_offsets), sizeof(num_filename_offsets));
    in.seekg(static_cast<std::streamoff>(num_filename_offsets * sizeof(uint32_t)),
             std::ios::cur);
    in.read(reinterpret_cast<char*>(&num_filename_chars), sizeof(num_filename_chars));
    in.seekg(static_cast<std::streamoff>(num_filename_chars), std::ios::cur);
    prefix.u2c_offset = static_cast<uint64_t>(in.tellg());

    in.read(reinterpret_cast<char*>(&prefix.num_unitigs), sizeof(prefix.num_unitigs));
    in.ignore(sizeof(uint64_t));  // u2c bit-vector words
    prefix.file_size = std::filesystem::file_size(index_path);
    return prefix;
}

inline filenames load_hybrid_filenames(std::string const& index_path, uint64_t filenames_offset) {
    std::ifstream in(index_path, std::ios::binary);
    in.seekg(static_cast<std::streamoff>(filenames_offset), std::ios::beg);
    filenames result;
    essentials::generic_loader loader(in);
    loader.visit(result);
    return result;
}

class hybrid_stream {
public:
    explicit hybrid_stream(std::string const& index_path, hybrid_index_prefix const& prefix,
                           size_t chunk_size_bytes = 64 * 1024 * 1024)
        : m_num_colors(prefix.num_colors)
        , m_num_color_sets(prefix.num_color_sets)
        , m_sparse_threshold(prefix.sparse_threshold)
        , m_very_dense_threshold(prefix.very_dense_threshold)
        , m_offsets(prefix.color_set_offsets) {
        m_color_reader = std::make_unique<bits::streaming_bit_vector>(
            std::ifstream(index_path, std::ios::binary), 12, chunk_size_bytes);
        m_u2c_reader = std::make_unique<bits::streaming_bit_vector>(
            std::ifstream(index_path, std::ios::binary),
            static_cast<std::streamoff>(prefix.u2c_offset), chunk_size_bytes);
        m_u2c_iterator = m_u2c_reader->begin();
    }

    std::optional<hybrid_color_set> get() {
        bits::bit_vector encoded_color_set;
        hybrid_color_set record;
        {
            std::lock_guard guard(m_mutex);
            if (m_parsed_sets >= m_num_color_sets) return std::nullopt;

            record.color_set_id = m_parsed_sets++;
            record.unitig_start = m_u2c_iterator.position();
            record.num_unitigs = m_u2c_iterator.skip_zeros() + 1;

            const uint64_t begin = m_offsets.access(record.color_set_id);
            const uint64_t end = m_offsets.access(record.color_set_id + 1);
            m_color_reader->get_iterator_at(begin).span(encoded_color_set, end - begin);
        }
        auto it = encoded_color_set.begin();
        record.color_set =
            hybrid::decode_color_set(it, m_num_colors, m_sparse_threshold, m_very_dense_threshold);
        return record;
    }

private:
    std::unique_ptr<bits::streaming_bit_vector> m_color_reader;
    std::unique_ptr<bits::streaming_bit_vector> m_u2c_reader;
    bits::streaming_bit_vector::iterator m_u2c_iterator;
    uint32_t m_num_colors{};
    uint64_t m_num_color_sets{};
    uint32_t m_sparse_threshold{};
    uint32_t m_very_dense_threshold{};
    uint64_t m_parsed_sets{};
    bits::elias_fano<false, false> m_offsets;
    std::mutex m_mutex;
};

}  // namespace fulgor
