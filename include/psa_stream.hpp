#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fulgor {

class streaming_bit_vector {
public:
    // chunk_size_bytes defaults to 64MB for high-throughput block reads
    explicit streaming_bit_vector(std::ifstream&& stream, const std::streamoff skip = 0,
                                  size_t chunk_size_bytes = 64 * 1024 * 1024)
        : m_stream(std::move(stream))
        , m_chunk_size_words(std::max<size_t>(1, chunk_size_bytes / sizeof(uint64_t))) {
        m_stream.seekg(skip);
        m_stream.read(reinterpret_cast<char*>(&m_num_bits), sizeof(uint64_t));
        m_stream.read(reinterpret_cast<char*>(&m_num_words), sizeof(uint64_t));
        if (!m_stream) throw std::runtime_error("truncated compressed bit-vector header");
        m_payload_offset = m_stream.tellg();
        if (m_payload_offset < 0) throw std::runtime_error("cannot determine bit-vector payload offset");
        m_words.resize(m_chunk_size_words);
    }

    uint64_t read_delta() {
        const uint64_t b = read_gamma();
        if (b >= 64) throw std::runtime_error("invalid delta code in compressed input");
        const uint64_t suffix = b == 0 ? 0 : take(b);
        return (suffix | (uint64_t(1) << b)) - 1;
    }

    uint64_t take(const uint64_t l) {
        if (l > 64) throw std::invalid_argument("cannot take more than 64 bits at once");
        if (l == 0) return 0;
        if (m_pos > m_num_bits || l > m_num_bits - m_pos)
            throw std::runtime_error("unexpected end of compressed input");

        const uint64_t word_idx = m_pos >> 6;
        const uint64_t shift = m_pos & 63;
        ensure_word(word_idx);
        uint64_t word = word_at(word_idx) >> shift;
        if (shift != 0 && shift + l > 64) {
            ensure_word(word_idx + 1);
            word |= word_at(word_idx + 1) << (64 - shift);
        }
        if (l < 64) word &= (uint64_t(1) << l) - 1;
        m_pos += l;
        return word;
    }

    /*
       Skip all zeros from the current position and move past the next 1.
       Return the number of skipped zeros.
    */
    uint64_t skip_zeros() {
        const uint64_t old_pos = m_pos;
        const uint64_t pos = find_next_set_bit();
        m_pos = pos + 1;
        return pos - old_pos;
    }

    /*
       Return the global position of the next 1 from the current position
       and move to the position immediately after it.
    */
    uint64_t next() {
        const uint64_t pos = find_next_set_bit();
        m_pos = pos + 1;
        return pos;
    }

    uint64_t position() const { return m_pos; }

    void skip_to(const uint64_t pos) {
        if (pos > m_num_bits) throw std::runtime_error("invalid position in compressed input");
        m_pos = pos;
    }

    bool eof() const { return m_pos >= m_num_bits; }

private:
    uint64_t read_gamma() {
        const uint64_t b = skip_zeros();
        if (b >= 64) throw std::runtime_error("invalid gamma code in compressed input");
        const uint64_t suffix = b == 0 ? 0 : take(b);
        return (suffix | (uint64_t(1) << b)) - 1;
    }

    uint64_t find_next_set_bit() {
        if (m_pos >= m_num_bits) throw std::runtime_error("unexpected end of compressed input");

        uint64_t p = m_pos;
        while (p < m_num_bits) {
            const uint64_t word_idx = p >> 6;
            const uint64_t bit_idx = p & 63;
            ensure_word(word_idx);
            uint64_t word = word_at(word_idx) & (~uint64_t(0) << bit_idx);
            if (word != 0) {
                const uint64_t pos =
                    (word_idx << 6) + static_cast<uint64_t>(__builtin_ctzll(word));
                if (pos < m_num_bits) return pos;
            }
            const uint64_t next_p = (word_idx + 1) << 6;
            if (next_p <= p) break;
            p = next_p;
        }
        throw std::runtime_error("unexpected end of compressed input");
    }

    void ensure_word(const uint64_t word_idx) {
        if (word_idx >= m_num_words)
            throw std::runtime_error("unexpected end of compressed input");
        if (m_window_words != 0 && word_idx >= m_window_start_word &&
            word_idx - m_window_start_word < m_window_words) {
            return;
        }
        load_window(word_idx);
    }

    uint64_t word_at(const uint64_t word_idx) const {
        assert(word_idx >= m_window_start_word &&
               word_idx - m_window_start_word < m_window_words);
        return m_words[static_cast<size_t>(word_idx - m_window_start_word)];
    }

    void load_window(const uint64_t start_word) {
        if (start_word >= m_num_words) {
            m_window_start_word = start_word;
            m_window_words = 0;
            return;
        }

        const uint64_t words_to_read =
            std::min<uint64_t>(m_chunk_size_words, m_num_words - start_word);
        const std::streamoff offset =
            m_payload_offset +
            static_cast<std::streamoff>(start_word) * static_cast<std::streamoff>(sizeof(uint64_t));

        m_stream.clear();
        m_stream.seekg(offset);
        if (!m_stream) throw std::runtime_error("cannot seek in compressed input");
        m_stream.read(reinterpret_cast<char*>(m_words.data()),
                      static_cast<std::streamsize>(words_to_read * sizeof(uint64_t)));
        const uint64_t words_read =
            static_cast<uint64_t>(m_stream.gcount()) / sizeof(uint64_t);
        if (words_read != words_to_read)
            throw std::runtime_error("truncated compressed payload");

        m_window_start_word = start_word;
        m_window_words = words_read;
    }

    std::ifstream m_stream;
    size_t m_chunk_size_words;
    std::vector<uint64_t> m_words;
    std::streamoff m_payload_offset = 0;
    uint64_t m_num_bits = 0;
    uint64_t m_num_words = 0;
    uint64_t m_window_start_word = 0;
    uint64_t m_window_words = 0;
    uint64_t m_pos = 0;
};

}  // namespace fulgor
