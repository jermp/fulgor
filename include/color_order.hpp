#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fulgor {
namespace color_order {

struct slice_range {
    uint64_t begin, end;
};

template <typename Index>
std::vector<slice_range> split_cluster_groups(
    Index const& index, std::vector<std::pair<uint32_t, uint32_t>> const& permutation,
    uint32_t num_threads) {
    const uint64_t num_color_sets = permutation.size();
    if (num_color_sets == 0) return {};

    num_threads = std::max<uint32_t>(1, num_threads);
    uint64_t load = 0;
    for (auto const& item : permutation) load += index.color_set(item.second).size();
    const uint64_t load_per_thread = std::max<uint64_t>(1, load / num_threads);

    std::vector<slice_range> slices;
    slice_range slice{0, 0};
    uint64_t curr_load = 0;
    uint32_t prev_cluster = permutation[0].first;
    for (uint64_t i = 0; i != num_color_sets; ++i) {
        auto const& [cluster_id, color_set_id] = permutation[i];
        if (cluster_id != prev_cluster && curr_load >= load_per_thread &&
            slices.size() + 1 < num_threads) {
            slice.end = i;
            slices.push_back(slice);
            slice.begin = i;
            curr_load = 0;
        }
        curr_load += index.color_set(color_set_id).size();
        prev_cluster = cluster_id;
    }
    slice.end = num_color_sets;
    slices.push_back(slice);
    return slices;
}

template <typename Iterator>
uint64_t symmetric_difference(Iterator& it, std::vector<uint32_t> const& representative,
                              std::vector<uint32_t>& diff_set) {
    uint64_t const it_size = it.size();
    uint64_t i = 0, j = 0;
    diff_set.clear();
    while (i < it_size && j < representative.size()) {
        uint32_t const value = *it;
        if (value == representative[j]) {
            ++i;
            ++j;
            ++it;
        } else if (value < representative[j]) {
            diff_set.push_back(value);
            ++i;
            ++it;
        } else {
            diff_set.push_back(representative[j]);
            ++j;
        }
    }
    while (i < it_size) {
        diff_set.push_back(*it);
        ++i;
        ++it;
    }
    while (j < representative.size()) {
        diff_set.push_back(representative[j]);
        ++j;
    }
    return it_size;
}

template <typename Index>
std::vector<uint64_t> compute_residual_color_frequencies(
    Index const& index, std::vector<std::pair<uint32_t, uint32_t>> const& permutation,
    uint32_t num_threads, uint64_t& total_diff_ints) {
    const uint64_t num_colors = index.num_colors();
    const auto slices = split_cluster_groups(index, permutation, num_threads);

    std::vector<std::vector<uint64_t>> thread_freq(slices.size(),
                                                   std::vector<uint64_t>(num_colors, 0));
    std::vector<uint64_t> thread_diff_ints(slices.size(), 0);
    std::vector<std::thread> threads;
    threads.reserve(slices.size());

    auto worker = [&](uint64_t thread_id) {
        auto& freq = thread_freq[thread_id];
        uint64_t& diff_ints = thread_diff_ints[thread_id];
        auto const& [begin, end] = slices[thread_id];
        if (begin == end) return;

        std::vector<uint32_t> group_endpoints;
        uint64_t curr_group = permutation[begin].first + 1;
        for (uint64_t i = begin; i != end; ++i) {
            uint32_t const cluster_id = permutation[i].first;
            if (cluster_id != curr_group) {
                group_endpoints.push_back(i);
                curr_group = cluster_id;
            }
        }
        group_endpoints.push_back(end);

        std::vector<uint32_t> distribution(num_colors, 0);
        std::vector<uint32_t> representative;
        representative.reserve(num_colors);
        std::vector<uint32_t> diff;
        diff.reserve(num_colors);

        for (uint64_t g = 0; g + 1 != group_endpoints.size(); ++g) {
            uint64_t const g_begin = group_endpoints[g];
            uint64_t const g_end = group_endpoints[g + 1];

            for (uint64_t i = g_begin; i != g_end; ++i) {
                auto it = index.color_set(permutation[i].second);
                uint64_t const it_size = it.size();
                for (uint64_t pos = 0; pos != it_size; ++pos, ++it) {
                    distribution[*it]++;
                }
            }

            representative.clear();
            uint64_t const g_size = g_end - g_begin;
            for (uint64_t color = 0; color != num_colors; ++color) {
                if (2ULL * distribution[color] > g_size + 1) {
                    representative.push_back(static_cast<uint32_t>(color));
                }
            }

            for (uint64_t i = g_begin; i != g_end; ++i) {
                auto it = index.color_set(permutation[i].second);
                symmetric_difference(it, representative, diff);
                for (uint32_t const color : diff) freq[color]++;
                diff_ints += diff.size();
            }
            std::fill(distribution.begin(), distribution.end(), 0);
        }
    };

    for (uint64_t thread_id = 0; thread_id != slices.size(); ++thread_id) {
        threads.emplace_back(worker, thread_id);
    }
    for (auto& t : threads) {
        if (t.joinable()) t.join();
    }

    std::vector<uint64_t> freq(num_colors, 0);
    total_diff_ints = 0;
    for (uint64_t thread_id = 0; thread_id != slices.size(); ++thread_id) {
        total_diff_ints += thread_diff_ints[thread_id];
        for (uint64_t color = 0; color != num_colors; ++color) {
            freq[color] += thread_freq[thread_id][color];
        }
    }
    return freq;
}

inline std::vector<uint32_t> identity_base_to_old(uint64_t num_colors) {
    std::vector<uint32_t> base_to_old(num_colors);
    for (uint64_t color = 0; color != num_colors; ++color) {
        base_to_old[color] = static_cast<uint32_t>(color);
    }
    return base_to_old;
}

inline uint64_t adaptive_sketch_precision(uint64_t num_colors) {
    uint64_t bits = 0;
    uint64_t capacity = 1;
    while (capacity < num_colors) {
        capacity <<= 1;
        ++bits;
    }
    if (bits <= 14) return 7;
    return std::min<uint64_t>(10, bits - 7);
}

inline std::vector<uint32_t> build_frequency_order(uint64_t num_colors,
                                                   std::vector<uint64_t> const& freq,
                                                   std::vector<uint32_t> const& base_to_old,
                                                   std::vector<uint64_t> const& block_sizes) {
    assert(base_to_old.size() == num_colors);
    std::vector<uint32_t> old_to_base(num_colors);
    for (uint64_t base_id = 0; base_id != num_colors; ++base_id) {
        old_to_base[base_to_old[base_id]] = static_cast<uint32_t>(base_id);
    }

    std::vector<uint32_t> old_to_new(num_colors);
    std::vector<uint32_t> colors;
    uint64_t block_start = 0;
    for (uint64_t const block_size : block_sizes) {
        if (block_size == 0) continue;
        colors.clear();
        colors.reserve(block_size);
        for (uint64_t offset = 0; offset != block_size; ++offset) {
            colors.push_back(base_to_old[block_start + offset]);
        }
        std::sort(colors.begin(), colors.end(), [&](uint32_t a, uint32_t b) {
            if (freq[a] != freq[b]) return freq[a] > freq[b];
            return old_to_base[a] < old_to_base[b];
        });
        for (uint64_t offset = 0; offset != block_size; ++offset) {
            old_to_new[colors[offset]] = static_cast<uint32_t>(block_start + offset);
        }
        block_start += block_size;
    }
    assert(block_start == num_colors);
    return old_to_new;
}

template <typename MetaIndex, typename Index>
bool extract_meta_color_order(MetaIndex const& meta_index, Index const& index,
                              std::vector<uint32_t>& base_to_old,
                              std::vector<uint64_t>& block_sizes) {
    const uint64_t num_colors = index.num_colors();
    if (meta_index.num_colors() != num_colors) return false;

    std::unordered_map<std::string, uint32_t> old_by_filename;
    old_by_filename.reserve(num_colors * 2);
    for (uint64_t old_color = 0; old_color != num_colors; ++old_color) {
        auto const [it, inserted] = old_by_filename.emplace(std::string(index.filename(old_color)),
                                                            static_cast<uint32_t>(old_color));
        if (!inserted) return false;
    }

    base_to_old.resize(num_colors);
    std::vector<uint8_t> used(num_colors, 0);
    for (uint64_t meta_color = 0; meta_color != num_colors; ++meta_color) {
        auto const it = old_by_filename.find(std::string(meta_index.filename(meta_color)));
        if (it == old_by_filename.end() || used[it->second]) return false;
        used[it->second] = 1;
        base_to_old[meta_color] = it->second;
    }

    block_sizes.clear();
    uint64_t total = 0;
    auto const& partial_colors = meta_index.get_color_sets().partial_colors();
    for (auto const& partial : partial_colors) {
        uint64_t const size = partial.num_colors();
        if (size != 0) block_sizes.push_back(size);
        total += size;
    }
    return total == num_colors && !block_sizes.empty();
}

}  // namespace color_order
}  // namespace fulgor
