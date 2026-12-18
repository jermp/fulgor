#pragma once

#include <utility>

#include "include/color_order.hpp"
#include "include/index.hpp"
#include "include/build_util.hpp"

namespace fulgor {

template <typename ColorSets>
struct index<ColorSets>::meta_differential_builder {
    meta_differential_builder() = default;

    explicit meta_differential_builder(build_configuration build_config)
        : m_build_config(std::move(build_config)) {}

    void build(index& idx) {
        if (idx.m_k2u.num_kmers() != 0) throw std::runtime_error("index already built");

        essentials::logger("step 1. loading index to be partitioned");
        util::load_index(meta_index, m_build_config.index_filename_to_partition, false, false);
        essentials::logger("DONE");
        const uint32_t num_threads = m_build_config.num_threads;

        essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds> timer;
        const uint64_t num_partitions = meta_index.get_color_sets().num_partitions();
        const uint64_t num_color_sets = meta_index.num_color_sets();

        meta_differential::builder builder;
        builder.init(meta_index.num_colors(), num_partitions);

        std::vector<std::vector<uint32_t>> partial_permutations(num_partitions);
        std::vector<std::vector<uint32_t>> partial_color_orders(num_partitions);

        {
            essentials::logger("step 2. building differential partial/meta color sets");
            timer.start();

            essentials::owning_span<hybrid> const& pc =
                meta_index.get_color_sets().partial_colors();
            assert(pc.size() == num_partitions);

            for (uint64_t meta_partition_id = 0; meta_partition_id < num_partitions;
                 meta_partition_id++) {
                std::cout << " Partition " << meta_partition_id << " / " << num_partitions - 1
                          << std::endl;
                auto& meta_partition = pc[meta_partition_id];
                const uint64_t num_partition_color_sets = meta_partition.num_color_sets();
                const uint64_t num_partition_colors = meta_partition.num_colors();

                differential_permuter dp(m_build_config);
                dp.set_profile_context("meta_diff", meta_partition_id);
                dp.permute(meta_partition);
                auto const& permutation = dp.permutation();
                partial_permutations[meta_partition_id].resize(num_partition_color_sets);

                essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds>
                    sub_timer;
                sub_timer.start();

                {
                    uint64_t residual_ints = 0;
                    std::vector<uint64_t> const freq =
                        color_order::compute_residual_color_frequencies(meta_partition, permutation,
                                                                        num_threads, residual_ints);
                    std::vector<uint32_t> const base_to_old =
                        color_order::identity_base_to_old(num_partition_colors);
                    std::vector<uint64_t> const block_sizes = {num_partition_colors};
                    partial_color_orders[meta_partition_id] = color_order::build_frequency_order(
                        num_partition_colors, freq, base_to_old, block_sizes);

                    std::string fields;
                    fields += "\"context\":\"meta_diff\"";
                    fields += ",\"partition\":" + std::to_string(meta_partition_id);
                    fields += ",\"mode\":\"freq\"";
                    fields += ",\"num_colors\":" + std::to_string(num_partition_colors);
                    fields += ",\"num_blocks\":1";
                    fields += ",\"max_block_size\":" + std::to_string(num_partition_colors);
                    fields += ",\"residual_occ_int_count\":" + std::to_string(residual_ints);
                    profiling::emit("color_reorder", fields);
                }

                struct slice {
                    uint64_t begin, end;
                };
                std::vector<slice> thread_slices;

                uint64_t load = 0;
                for (uint32_t color_set_id = 0; color_set_id < num_partition_color_sets;
                     ++color_set_id) {
                    load += meta_partition.color_set(color_set_id).size();
                }
                const uint64_t load_per_thread = std::max<uint64_t>(1, load / num_threads);

                slice s = {.begin = 0, .end = 0};
                uint64_t curr_load = 0;
                uint64_t prev_cluster = permutation[0].first;
                for (uint64_t i = 0; i < num_partition_color_sets; ++i) {
                    auto& [cluster_id, color_set_id] = permutation[i];
                    if (cluster_id != prev_cluster && curr_load >= load_per_thread &&
                        thread_slices.size() + 1 < num_threads) {
                        s.end = i;
                        thread_slices.push_back(s);
                        s.begin = i;
                        curr_load = 0;
                    }
                    curr_load += meta_partition.color_set(color_set_id).size();
                    prev_cluster = cluster_id;
                }
                s.end = num_partition_color_sets;
                thread_slices.push_back(s);
                assert(thread_slices.size() <= num_threads);

                std::vector<differential::builder> thread_builders(
                    thread_slices.size(), differential::builder(num_partition_colors));
                std::vector<std::thread> threads(thread_slices.size());

                auto const& color_mapping = partial_color_orders[meta_partition_id];
                auto encode_color_sets = [&thread_builders, &thread_slices, &permutation,
                                          &meta_partition, &color_mapping,
                                          num_partition_colors](uint64_t thread_id) {
                    auto& color_sets_builder = thread_builders[thread_id];
                    auto& [begin, end] = thread_slices[thread_id];

                    std::vector<uint64_t> group_endpoints;
                    uint64_t curr_group =
                        permutation[begin].first + 1;  // different from first group
                    for (uint64_t i = begin; i < end; ++i) {
                        auto& [group_id, color_set_id] = permutation[i];
                        if (group_id != curr_group) {
                            group_endpoints.push_back(i);
                            curr_group = group_id;
                        }
                    }
                    group_endpoints.push_back(end);

                    std::vector<uint32_t> distribution(num_partition_colors, 0);
                    std::vector<uint32_t> representative;
                    representative.reserve(num_partition_colors);
                    std::vector<uint32_t> mapped_representative;
                    mapped_representative.reserve(num_partition_colors);
                    std::vector<uint32_t> diff;
                    diff.reserve(num_partition_colors);
                    for (uint64_t group = 0; group < group_endpoints.size() - 1; ++group) {
                        uint64_t g_begin = group_endpoints[group];
                        uint64_t g_end = group_endpoints[group + 1];
                        representative.clear();

                        for (uint64_t i = g_begin; i < g_end; ++i) {
                            auto& [group_id, color_set_id] = permutation[i];
                            auto it = meta_partition.color_set(color_set_id);
                            uint64_t it_size = it.size();
                            for (uint64_t pos = 0; pos < it_size; ++pos, ++it) {
                                distribution[*it]++;
                            }
                        }
                        uint64_t g_size = g_end - g_begin;
                        for (uint64_t color = 0; color < num_partition_colors; ++color) {
                            if (2ULL * distribution[color] > g_size + 1)
                                representative.push_back(color);
                        }
                        mapped_representative.clear();
                        for (uint32_t const color : representative) {
                            mapped_representative.push_back(color_mapping[color]);
                        }
                        std::sort(mapped_representative.begin(), mapped_representative.end());
                        color_sets_builder.process_partition(mapped_representative);

                        for (uint64_t i = g_begin; i < g_end; ++i) {
                            auto& [group_id, color_set_id] = permutation[i];
                            auto it = meta_partition.color_set(color_set_id);
                            uint64_t const it_size =
                                color_order::symmetric_difference(it, representative, diff);
                            for (uint32_t& value : diff) value = color_mapping[value];
                            std::sort(diff.begin(), diff.end());
                            color_sets_builder.process_color_set(diff, it_size);
                        }
                        std::fill(distribution.begin(), distribution.end(), 0);
                    }
                };

                for (uint64_t i = 0; i < num_partition_color_sets; i++) {
                    auto& [group_id, color_set_id] = permutation[i];
                    partial_permutations[meta_partition_id][color_set_id] = i;
                }

                for (uint64_t thread_id = 0; thread_id < thread_slices.size(); thread_id++) {
                    threads[thread_id] = std::thread(encode_color_sets, thread_id);
                }
                for (auto& t : threads) {
                    if (t.joinable()) t.join();
                }

                for (uint64_t thread_id = 1; thread_id < thread_builders.size(); thread_id++) {
                    thread_builders[0].append(thread_builders[thread_id]);
                }
                differential d;
                thread_builders[0].set_profile_index(meta_partition_id);
                thread_builders[0].build(d);
                builder.process_partition(d);

                sub_timer.stop();
                std::cout << "  ** building the color sets for partition " << meta_partition_id
                          << " took " << sub_timer.elapsed() << " seconds / "
                          << sub_timer.elapsed() / 60 << " minutes" << std::endl;
            }

            timer.stop();
            std::cout << "** building partial/meta color sets took " << timer.elapsed()
                      << " seconds / " << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }

        std::vector<uint32_t> permutation(num_color_sets);

        {
            essentials::logger("step 5. build differential-meta color sets");
            timer.start();

            std::vector<uint32_t> endpoints = {0};
            std::vector<meta<hybrid>::iterator_type> iterators;
            std::queue<std::pair<uint32_t, uint32_t>> slices;
            slices.emplace(0, num_color_sets);

            for (uint64_t color_set_id = 0; color_set_id < num_color_sets; color_set_id++) {
                permutation[color_set_id] = color_set_id;
                iterators.push_back(meta_index.color_set(color_set_id));
            }
            while (!slices.empty()) {
                auto [start, end] = slices.front();
                slices.pop();

                std::sort(permutation.begin() + start, permutation.begin() + end,
                          [&](const int a, const int b) {
                              const auto& it_a = iterators[a];
                              const auto& it_b = iterators[b];
                              const uint32_t val_a = it_a.partition_id();
                              const uint32_t val_b = it_b.partition_id();

                              return val_a < val_b;
                          });

                uint32_t prev = iterators[permutation[start]].partition_id();
                bool broken = false;

                if (prev == num_partitions) continue;

                iterators[permutation[start]].next_partition_id();
                for (uint64_t pos = start + 1; pos < end; pos++) {
                    uint32_t color_set_id = permutation[pos];
                    auto& it = iterators[color_set_id];
                    uint32_t partition_id = it.partition_id();

                    if (partition_id != prev) {
                        endpoints.push_back(pos);
                        slices.emplace(start, pos);
                        prev = partition_id;
                        start = pos;
                    }

                    if (partition_id == num_partitions) {
                        broken = true;
                        break;
                    }

                    it.next_partition_id();
                }

                if (!broken) {
                    slices.emplace(start, end);
                }
            }

            std::sort(endpoints.begin(), endpoints.end());
            assert(endpoints.front() == 0);
            endpoints.push_back(num_color_sets);
            builder.init_meta_color_partition_sets(endpoints.size() - 1);

            std::vector<std::vector<uint32_t>> relative_frequencies(num_partitions);
            for (uint64_t partition_id = 0; partition_id != num_partitions; ++partition_id) {
                relative_frequencies[partition_id].assign(
                    partial_permutations[partition_id].size(), 0);
            }
            for (uint64_t color_set_id = 0; color_set_id != num_color_sets; ++color_set_id) {
                auto color_it = meta_index.color_set(color_set_id);
                const uint64_t size = color_it.meta_color_set_size();
                for (uint64_t i = 0; i != size; ++i) {
                    const uint64_t partition_id = color_it.partition_id();
                    const uint64_t relative_id =
                        color_it.meta_color() - color_it.num_color_sets_before();
                    const uint32_t permuted_id =
                        partial_permutations[partition_id][relative_id];
                    relative_frequencies[partition_id][permuted_id]++;
                    if (i + 1 != size) color_it.next_partition_id();
                }
            }
            builder.init_relative_codebooks(relative_frequencies);
            relative_frequencies.clear();
            relative_frequencies.shrink_to_fit();

            for (uint64_t partition_set_id = 0; partition_set_id < endpoints.size() - 1;
                 ++partition_set_id) {
                const uint64_t begin = endpoints[partition_set_id];
                if (begin >= num_color_sets) break;  // empty input
                const uint64_t end = endpoints[partition_set_id + 1];

                auto partition_it = meta_index.color_set(permutation[begin]);
                const uint32_t partition_set_size = partition_it.meta_color_set_size();
                std::vector<uint32_t> partition_set(partition_set_size);
                for (uint32_t i = 0; i != partition_set_size;
                     ++i, partition_it.next_partition_id()) {
                    partition_set[i] = partition_it.partition_id();
                }
                builder.process_meta_color_partition_set(partition_set);

                for (uint64_t permuted_id = begin; permuted_id < end; ++permuted_id) {
                    auto color_it = meta_index.color_set(permutation[permuted_id]);
                    const uint64_t size = color_it.meta_color_set_size();
                    std::vector<uint32_t> relative_colors;
                    relative_colors.reserve(size);

                    for (uint64_t i = 0; i != size; ++i) {
                        const uint64_t partition_id = color_it.partition_id();
                        relative_colors.push_back(
                            partial_permutations[partition_id][color_it.meta_color() -
                                                               color_it.num_color_sets_before()]);
                        if (i + 1 != size) color_it.next_partition_id();
                    }
                    builder.process_metacolor_set(relative_colors);
                }
            }

            builder.build(idx.m_color_sets);

            timer.stop();
            std::cout << "** building differential-meta color sets took " << timer.elapsed()
                      << " seconds / " << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }

        {
            essentials::logger("step 6. build u2c and k2u");
            timer.start();

            const std::string permuted_unitigs_filename =
                m_build_config.tmp_filename("permuted_unitigs.fa");
            util::file_guard permuted_unitigs_guard(permuted_unitigs_filename);
            std::ofstream out(permuted_unitigs_filename.c_str());
            if (!out.is_open()) throw std::runtime_error("cannot open output file");

            auto const& u2c = meta_index.get_u2c();
            bits::darray1 d;  // for select_1 on u2c
            d.build(u2c);

            const uint64_t num_unitigs = u2c.num_bits();
            bits::bit_vector::builder u2c_builder(num_unitigs, 0);

            auto const& dict = meta_index.get_k2u();
            const uint64_t k = dict.k();

            uint64_t pos = 0;
            for (uint64_t new_color_id = 0; new_color_id != num_color_sets; ++new_color_id) {
                uint64_t old_color_id = permutation[new_color_id];
                uint64_t old_unitig_id_end = num_unitigs;
                if (old_color_id < num_color_sets - 1) {
                    old_unitig_id_end = d.select(u2c, old_color_id) + 1;
                }
                uint64_t old_unitig_id_begin = 0;
                if (old_color_id > 0) old_unitig_id_begin = d.select(u2c, old_color_id - 1) + 1;

                // num. unitigs that have the same color
                pos += old_unitig_id_end - old_unitig_id_begin;
                // cout << "[" << new_color_id << "] " << pos << "\n";
                assert(pos - 1 < u2c_builder.num_bits());

                u2c_builder.set(pos - 1, 1);

                std::string kmer(k, 0);
                for (uint64_t i = old_unitig_id_begin; i != old_unitig_id_end; ++i) {
                    auto it = dict.at_string_id(i);
                    out << ">\n";
                    auto [_, uint_kmer] = it.next();
                    sshash::util::uint_kmer_to_string<kmer_type>(uint_kmer, kmer.data(), k);
                    out << kmer;
                    while (it.has_next()) {
                        auto [_, uint_kmer] = it.next();
                        out << kmer_type::uint64_to_char(uint_kmer.at(k - 1));  // overlaps!
                    }
                    out << '\n';
                }
            }

            assert(pos == num_unitigs);
            out.close();
            u2c_builder.build(idx.m_u2c);
            assert(idx.m_u2c.num_bits() == num_unitigs);
            idx.m_u2c_rank1_index.build(idx.m_u2c);

            /* build a new sshash::dictionary on the permuted unitigs */
            sshash::build_configuration sshash_config;
            sshash_config.k = dict.k();
            sshash_config.m = dict.m();
            // assert(dict.canonical() == true);
            sshash_config.verbose = m_build_config.verbose;
            sshash_config.tmp_dirname = m_build_config.tmp_dirname;
            sshash_config.num_threads = m_build_config.num_threads;
            sshash_config.print();
            idx.m_k2u.build(permuted_unitigs_filename, sshash_config);
            assert(idx.get_k2u().num_kmers() == dict.num_kmers());

            timer.stop();
            std::cout << "** building u2c and k2u took " << timer.elapsed() << " seconds / "
                      << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }

        {
            essentials::logger("step 7. permuting filenames");
            timer.start();
            std::vector<std::string> permuted_filenames(meta_index.num_colors());
            uint64_t color_offset = 0;
            auto const& partial_colors = meta_index.get_color_sets().partial_colors();
            for (uint64_t partition_id = 0; partition_id != num_partitions; ++partition_id) {
                uint64_t const num_partition_colors = partial_colors[partition_id].num_colors();
                auto const& color_mapping = partial_color_orders[partition_id];
                assert(color_mapping.size() == num_partition_colors);
                for (uint64_t old_color = 0; old_color != num_partition_colors; ++old_color) {
                    permuted_filenames[color_offset + color_mapping[old_color]] =
                        std::string(meta_index.filename(color_offset + old_color));
                }
                color_offset += num_partition_colors;
            }
            assert(color_offset == meta_index.num_colors());
            filenames fn;
            fn.build(permuted_filenames);
            idx.m_filenames = std::move(fn);
            timer.stop();
            std::cout << "** permuting filenames took " << timer.elapsed() << " seconds / "
                      << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }
    }

private:
    build_configuration m_build_config;
    mfur_index_t meta_index;
};

}  // namespace fulgor
