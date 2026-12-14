#pragma once

#include <fstream>
#include <vector>
#include <algorithm>
#include "external/sshash/external/pthash/external/bits/include/bit_vector.hpp"
#include "external/sshash/external/pthash/external/bits/include/elias_fano.hpp"
#include "external/sshash/external/pthash/external/bits/include/integer_codes.hpp"
#include "external/sshash/external/pthash/external/bits/include/util.hpp"

namespace fulgor {
class streaming_bit_vector {
public:
    // chunk_size_bytes defaults to 64MB for high-throughput block reads
    explicit streaming_bit_vector(std::ifstream&& stream, const std::streamoff skip = 0,
                                  size_t chunk_size_bytes = 64 * 1024 * 1024)
        : m_stream(std::move(stream)), m_chunk_size_words(chunk_size_bytes / sizeof(uint64_t)) {
        m_stream.seekg(skip);
        init();
    }

    /**
     * Call this before starting to decode a new color set.
     * If the remaining bits in the current bit_vector chunk fall below the safe margin,
     * it shifts unconsumed bits to the front and appends new words from the stream.
     */
    void ensure_bits_available(uint64_t safe_margin_bits = 16 * 1024 * 1024) {
        const uint64_t current_pos = m_it.position();
        const uint64_t total_bits = m_bv.num_bits();

        if (total_bits - current_pos < safe_margin_bits && !m_stream.eof()) {
            m_consumed_bits += current_pos;
            uint64_t remaining_bits = total_bits - current_pos;
            bits::bit_vector::builder builder;

            // DRY: Reuse the iterator's native take() to seamlessly transfer
            // remaining unconsumed bits to the front of the next chunk.
            while (remaining_bits > 0) {
                const uint64_t grab = std::min<uint64_t>(64, remaining_bits);
                const uint64_t val = m_it.take(grab);
                builder.append_bits(val, grab);
                remaining_bits -= grab;
            }

            // Calculate how many free words are available in the chunk to fill up
            const size_t words_to_read = m_chunk_size_words - builder.data().size();
            if (words_to_read > 0) {
                std::vector<uint64_t> read_buf(words_to_read, 0);
                m_stream.read(reinterpret_cast<char*>(read_buf.data()),
                              words_to_read * sizeof(uint64_t));
                const size_t words_read = m_stream.gcount() / sizeof(uint64_t);

                for (size_t i = 0; i < words_read; ++i) { builder.append_bits(read_buf[i], 64); }
            }

            // Build the new chunk and point our iterator back to the beginning (0)
            builder.build(m_bv);
            m_it = m_bv.begin();
        }
    }

    uint64_t read_delta() {
        ensure_bits_available(64);
        m_it.skip_to(m_it.position());
        return bits::util::read_delta(m_it);
    }

    uint64_t take(const uint64_t l) {
        ensure_bits_available(l);
        return m_it.take(l);
    }

    uint64_t skip_zeros() { return m_it.skip_zeros(); }

    uint64_t next() { return m_it.next(); }
    uint64_t position() const { return m_it.position(); }
    void skip_to(const uint64_t pos) { m_it.skip_to(pos); }

    bits::bit_vector::iterator& iterator() { return m_it; }
    void span(bits::bit_vector& bv, uint64_t len) {
        bits::bit_vector::builder builder;
        while (len >= 64) {
            builder.append_bits(take(64), 64);
            len -= 64;
        }
        builder.append_bits(take(len), len);

        builder.build(bv);
    }

    bool eof() const {
        return m_consumed_bits + m_it.position() >= m_num_bits;
    }

private:
    void init() {
        bits::bit_vector::builder builder;
        builder.data().resize(m_chunk_size_words);
        m_stream.read(reinterpret_cast<char*>(&m_num_bits), sizeof(uint64_t));
        m_stream.seekg(8, std::ios::cur);  // skip bv metadata (num_bits, num_words)

        // Highly optimized word-aligned block read from file
        m_stream.read(reinterpret_cast<char*>(builder.data().data()),
                      m_chunk_size_words * sizeof(uint64_t));
        const size_t words_read = m_stream.gcount() / sizeof(uint64_t);

        builder.data().resize(words_read);
        builder.resize(words_read * 64);
        builder.build(m_bv);

        m_it = m_bv.begin();
    }

    std::ifstream m_stream;
    size_t m_chunk_size_words;
    bits::bit_vector m_bv;
    bits::bit_vector::iterator m_it;
    uint64_t m_num_bits;
    uint64_t m_consumed_bits = 0;
};


}  // namespace fulgor
