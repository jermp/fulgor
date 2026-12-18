#pragma once

#include "external/sketch/include/sketch/hll.h"

namespace fulgor {

inline void build_reference_sketches(const uint64_t num_colors,
                                     const uint64_t p,            // use 2^p bytes per HLL sketch
                                     const uint64_t num_threads,  // num. threads for construction
                                     std::string const& input_basename,
                                     std::string const& output_filename) {
    assert(num_threads > 0);

    std::vector sketches(num_colors, sketch::hll_t(p));  // 10^6 colors & p == 10 -> 1GB

    cdbg::unitigs_color_set_stream stream(input_basename);
    const cdbg::metadata metadata(cdbg::metadata_filename(input_basename));

    std::atomic<uint64_t> processed_sets = 0;

    auto process = [&] {
        typename sketch::hll_t::HashType hasher;
        std::vector<uint64_t> hashes;
        for (auto opt = stream.get(); opt != std::nullopt; opt = stream.get()) {
            auto& [unitig_start, num_unitigs, cs_id, color_set] = opt.value();

            hashes.clear();
            hashes.reserve(num_unitigs);
            for (uint64_t unitig_id = unitig_start; unitig_id < unitig_start + num_unitigs;
                 ++unitig_id) {
                hashes.push_back(hasher.hash(unitig_id));
            }

            for (const auto color : color_set) {
                for (const auto hash : hashes) {
                    sketches[color].add(hash);
                }
            }

            const uint64_t done = processed_sets.fetch_add(1) + 1;
            if (done % 10000 == 0) {
                auto progress =
                    std::format("\r[sketch-references] {}/{} ({:.2f}%)", done,
                                metadata.num_color_sets, 100. * done / metadata.num_color_sets);
                std::cout << progress << std::flush;
            }
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(num_threads - 1);
    for (uint64_t thread_id = 1; thread_id != num_threads; ++thread_id) {
        threads.emplace_back(process);
    }
    process();  // the calling thread is worker 0
    for (auto& t : threads) {
        if (t.joinable()) t.join();
    }

    assert(processed_sets == metadata.num_color_sets);
    auto progress =
        std::format("\r[sketch-references] {}/{} ({:.2f}%)", processed_sets.load(),
                    metadata.num_color_sets, 100. * processed_sets / metadata.num_color_sets);
    std::cout << progress << std::endl;

    std::ofstream out(output_filename, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("cannot open file");
    const uint64_t num_bytes = 1ULL << p;
    out.write(reinterpret_cast<char const*>(&num_bytes), 8);
    out.write(reinterpret_cast<char const*>(&num_colors), 8);
    for (auto const& x : sketches) {
        assert(x.m() == num_bytes);
        assert(x.m() == x.core().size());
        uint8_t const* data = x.data();
        out.write(reinterpret_cast<char const*>(data), num_bytes);
    }
    out.close();
}

template <typename Index>
void build_colors_sketches(Index const& index, uint64_t p,
                           uint64_t num_threads,           // num. threads for construction
                           std::string output_filename,    // where sketches are serialized
                           std::vector<uint64_t> const& color_set_ids)
{
    assert(num_threads > 0);
    const uint64_t num_colors = index.num_colors();
    const uint64_t partition_size = color_set_ids.size();

    std::ofstream out(output_filename, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("cannot open file");
    const uint64_t num_bytes = 1ULL << p;
    out.write(reinterpret_cast<char const*>(&num_bytes), 8);
    out.write(reinterpret_cast<char const*>(&num_colors), 8);
    out.write(reinterpret_cast<char const*>(&partition_size), 8);
    if (partition_size == 0) {
        out.close();
        return;
    }

    num_threads = std::min(num_threads, partition_size);
    uint64_t load = 0;
    for (uint64_t color_id : color_set_ids) {
        load += index.color_set(color_id).size();
    }
    const uint64_t load_per_thread = std::max<uint64_t>(1, load / num_threads);

    struct slice {
        uint64_t begin, end;  // [..)
    };
    std::vector<slice> thread_slices;
    {
        slice s{.begin = 0, .end = 0};
        uint64_t curr_load = 0;
        for (uint64_t i = 0; i != partition_size; ++i) {
            curr_load += index.color_set(color_set_ids[i]).size();
            if ((curr_load >= load_per_thread && thread_slices.size() + 1 < num_threads) ||
                i == partition_size - 1) {
                s.end = i + 1;
                thread_slices.push_back(s);
                s.begin = i + 1;
                curr_load = 0;
            }
        }
        assert(thread_slices.size() <= num_threads);
    }
    num_threads = thread_slices.size();
    std::vector<std::vector<sketch::hll_t>> thread_sketches(num_threads);

    auto exe = [&](uint64_t thread_id) {
        assert(thread_id < thread_slices.size());
        auto& sketches = thread_sketches[thread_id];
        auto const& s = thread_slices[thread_id];
        sketches = std::vector<sketch::hll_t>(s.end - s.begin, sketch::hll_t(p));

        for (uint64_t i = s.begin; i != s.end; ++i) {
            auto it = index.color_set(color_set_ids[i]);
            const uint64_t size = it.size();
            assert(size > 0);
            for (uint64_t j = 0; j < size; ++j, ++it) {
                uint64_t ref_id = *it;
                assert(ref_id < num_colors);
                sketches[i - s.begin].addh(ref_id);
            }
        }
    };

    std::vector<std::thread> threads(num_threads);
    for (uint64_t thread_id = 0; thread_id != num_threads; ++thread_id) {
        threads[thread_id] = std::thread(exe, thread_id);
    }
    for (auto& t : threads) {
        if (t.joinable()) t.join();
    }

    for (auto const color_id : color_set_ids) {
        out.write(reinterpret_cast<char const*>(&color_id), 8);
    }
    for (auto const& sketch_group : thread_sketches) {
        for (auto const& x : sketch_group) {
            assert(x.m() == num_bytes);
            assert(x.m() == x.core().size());
            uint8_t const* data = x.data();
            out.write(reinterpret_cast<char const*>(data), num_bytes);
        }
    }
    out.close();
}

}  // namespace fulgor
