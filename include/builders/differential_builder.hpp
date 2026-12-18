#pragma once

#include "include/color_order.hpp"
#include "include/index.hpp"
#include "include/profiling.hpp"
#include <algorithm>
#include <string>

namespace fulgor {

struct differential_permuter {
    differential_permuter(build_configuration const& build_config)
        : m_build_config(build_config)
        , m_num_partitions(0)
        , m_sketch_p(7)
        , m_profile_context("differential")
        , m_profile_partition(-1) {}

    void set_profile_context(std::string const& context, int64_t partition = -1) {
        m_profile_context = context;
        m_profile_partition = partition;
    }

    template <typename Index>
    void permute(Index const& index) {
        essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds> timer;
        const uint64_t num_colors = index.num_colors();
        const uint64_t num_color_sets = index.num_color_sets();

        // Small universes (e.g. meta partitions) contain many near-full sets, so uniform
        // slices keep dense sets together. Larger universes can have highly skewed set
        // sizes; quantile slices keep the slice root MSE from being dominated by the
        // largest sets, which otherwise collapses sparse sets into one giant cluster.
        constexpr uint64_t small_universe_threshold = 4096;
        constexpr uint64_t num_small_slices = 16;
        constexpr uint64_t num_large_slices = 6;
        std::vector<std::vector<uint64_t>> slice_color_sets;
        if (num_colors < small_universe_threshold) {
            slice_color_sets.resize(num_small_slices);
            for (uint64_t id = 0; id != num_color_sets; ++id) {
                const uint64_t size = index.color_set(id).size();
                assert(size > 0 && size <= num_colors);
                const uint64_t slice =
                    std::min(num_small_slices - 1, (size * num_small_slices - 1) / num_colors);
                slice_color_sets[slice].push_back(id);
            }
        } else {
            std::vector<uint32_t> sizes(num_color_sets);
            for (uint64_t id = 0; id != num_color_sets; ++id) {
                sizes[id] = static_cast<uint32_t>(index.color_set(id).size());
                assert(sizes[id] > 0 && sizes[id] <= num_colors);
            }
            auto sorted_sizes = sizes;
            std::sort(sorted_sizes.begin(), sorted_sizes.end());
            std::vector<uint32_t> upper_bounds;
            for (uint64_t q = 1; q != num_large_slices; ++q) {
                const uint32_t bound = sorted_sizes[(q * num_color_sets) / num_large_slices];
                if (bound < num_colors && (upper_bounds.empty() || bound > upper_bounds.back())) {
                    upper_bounds.push_back(bound);
                }
            }
            slice_color_sets.resize(upper_bounds.size() + 1);
            for (uint64_t id = 0; id != num_color_sets; ++id) {
                const uint64_t slice = std::lower_bound(upper_bounds.begin(), upper_bounds.end(),
                                                        sizes[id]) -
                                       upper_bounds.begin();
                slice_color_sets[slice].push_back(id);
            }
        }
        const uint64_t num_slices = slice_color_sets.size();

        {
            essentials::logger("step 2. build sketches");

            uint64_t const p = color_order::adaptive_sketch_precision(index.num_colors());
            m_sketch_p = p;
            std::cout << "** sketch precision p = " << p << " for " << index.num_colors()
                      << " colors" << std::endl;
            for (uint64_t slice_id = 0; slice_id != num_slices; slice_id++) {
                timer.start();
                build_colors_sketches(
                    index, p, m_build_config.num_threads,
                    m_build_config.tmp_filename(std::format("sketches_{}.bin", slice_id)),
                    slice_color_sets[slice_id]);
                timer.stop();
                std::cout << "** building sketches took " << timer.elapsed() << " seconds / "
                          << timer.elapsed() / 60 << " minutes" << std::endl;
                timer.reset();
            }
        }
        slice_color_sets.clear();
        slice_color_sets.shrink_to_fit();

        {
            essentials::logger("step 3. clustering sketches");

            std::vector<uint64_t> color_set_ids;
            std::vector<kmeans::cluster_data> clustering_data(num_slices);
            std::vector<uint64_t> num_points(num_slices);

            for (uint64_t slice_id = 0; slice_id < num_slices; slice_id++) {
                num_points[slice_id] =
                    cluster(m_build_config.tmp_filename(std::format("sketches_{}.bin", slice_id)),
                            clustering_data[slice_id], color_set_ids);
            }

            timer.start();

            m_num_partitions = 0;
            for (uint64_t slice_id = 0; slice_id < num_slices; ++slice_id) {
                if (num_points[slice_id] == 0) continue;
                m_num_partitions += clustering_data[slice_id].num_clusters;
            }

            m_partition_size.resize(m_num_partitions + 1, 0);

            uint64_t prev_num_clusters = 0;
            for (uint64_t slice_id = 0; slice_id < num_slices; slice_id++) {
                if (num_points[slice_id] == 0) continue;
                for (auto c : clustering_data[slice_id].clusters) {
                    m_partition_size[c + prev_num_clusters] += 1;
                }
                prev_num_clusters += clustering_data[slice_id].num_clusters;
            }

            /* prefix sum */
            {
                uint64_t val = 0;
                for (auto& size : m_partition_size) {
                    uint64_t tmp = size;
                    size = val;
                    val += tmp;
                }
            }

            m_num_colors = index.num_colors();
            std::vector<uint32_t> color_sets_ids;
            color_sets_ids.resize(num_color_sets);

            auto clusters_pos = m_partition_size;
            uint64_t clusters_size = 0;
            for (uint64_t slice_id = 0; slice_id < num_slices; ++slice_id) {
                if (num_points[slice_id] == 0) continue;
                clusters_size += clustering_data[slice_id].clusters.size();
            }
            assert(clusters_size == num_color_sets);
            (void)clusters_size;

            std::vector<uint32_t> permutation(num_color_sets);
            prev_num_clusters = 0;
            uint64_t prev_num_color_sets = 0;
            for (uint64_t slice_id = 0; slice_id < num_slices; slice_id++) {
                uint64_t num_cc = num_points[slice_id];
                for (uint64_t color_set_id = 0; color_set_id != num_cc; ++color_set_id) {
                    uint64_t cluster_id =
                        clustering_data[slice_id].clusters[color_set_id] + prev_num_clusters;
                    permutation[color_set_id + prev_num_color_sets] = clusters_pos[cluster_id];
                    clusters_pos[cluster_id] += 1;
                }
                prev_num_clusters += clustering_data[slice_id].num_clusters;
                prev_num_color_sets += num_cc;
            }

            for (uint64_t i = 0; i != num_color_sets; ++i) {
                color_sets_ids[permutation[i]] = color_set_ids[i];
            }

            std::cout << "Computed " << m_num_partitions << " partitions\n";

            m_permutation.resize(num_color_sets);
            for (uint64_t i = 0, cluster_id = 0; i != num_color_sets + 1; ++i) {
                if (i == m_partition_size[cluster_id + 1]) {
                    cluster_id++;
                    if (i == num_color_sets) break;
                }
                m_permutation[i] = {cluster_id, color_sets_ids[i]};
            }

            {
                std::vector<uint64_t> density_counts(11, 0), density_ints(11, 0);
                uint64_t total_input_ints = 0;
                for (uint64_t id = 0; id != num_color_sets; ++id) {
                    uint64_t sz = index.color_set(id).size();
                    total_input_ints += sz;
                    uint64_t bucket =
                        m_num_colors == 0 ? 0 : std::min<uint64_t>(10, (sz * 10) / m_num_colors);
                    density_counts[bucket] += 1;
                    density_ints[bucket] += sz;
                }
                uint64_t min_c = UINT64_MAX, max_c = 0, singleton_clusters = 0;
                uint64_t sum_c = 0;
                std::vector<uint64_t> cluster_hist(8, 0);
                for (uint64_t cid = 0; cid != m_num_partitions; ++cid) {
                    uint64_t sz = m_partition_size[cid + 1] - m_partition_size[cid];
                    if (sz < min_c) min_c = sz;
                    if (sz > max_c) max_c = sz;
                    sum_c += sz;
                    if (sz == 1) singleton_clusters += 1;
                    uint64_t b = 0;
                    if (sz == 1) b = 0;
                    else if (sz == 2) b = 1;
                    else if (sz <= 5) b = 2;
                    else if (sz <= 10) b = 3;
                    else if (sz <= 50) b = 4;
                    else if (sz <= 100) b = 5;
                    else if (sz <= 500) b = 6;
                    else b = 7;
                    cluster_hist[b] += 1;
                }
                if (m_num_partitions == 0) min_c = 0;
                double avg_c = m_num_partitions == 0 ? 0.0 : double(sum_c) / m_num_partitions;
                std::string fields;
                fields += "\"context\":\"" + m_profile_context + "\"";
                fields += ",\"partition\":" + std::to_string(m_profile_partition);
                fields += ",\"num_colors\":" + std::to_string(m_num_colors);
                fields += ",\"sketch_p\":" + std::to_string(m_sketch_p);
                fields += ",\"num_color_sets\":" + std::to_string(num_color_sets);
                fields += ",\"num_clusters\":" + std::to_string(m_num_partitions);
                fields += ",\"min_cluster_size\":" + std::to_string(min_c);
                fields += ",\"max_cluster_size\":" + std::to_string(max_c);
                fields += ",\"avg_cluster_size\":" + std::to_string(avg_c);
                fields += ",\"singleton_clusters\":" + std::to_string(singleton_clusters);
                fields += ",\"cluster_size_hist\":" + profiling::array_json(cluster_hist);
                fields += ",\"total_input_ints\":" + std::to_string(total_input_ints);
                fields += ",\"density_counts\":" + profiling::array_json(density_counts);
                fields += ",\"density_ints\":" + profiling::array_json(density_ints);
                profiling::emit("differential_cluster", fields);
            }

            timer.stop();
            std::cout << "  ** OTHER operations took " << timer.elapsed() << " seconds / "
                      << timer.elapsed() / 60 << " minutes" << std::endl;
        }
    }

    uint64_t num_partitions() const { return m_num_partitions; }
    uint64_t num_colors() const { return m_num_colors; }
    std::vector<std::pair<uint32_t, uint32_t>>& permutation() { return m_permutation; }

private:
    build_configuration m_build_config;
    uint64_t m_num_partitions, m_sketch_p, m_num_colors;
    std::string m_profile_context;
    int64_t m_profile_partition;
    std::vector<std::pair<uint32_t, uint32_t>> m_permutation;
    std::vector<uint32_t> m_partition_size;

    uint64_t cluster(const std::string& filename, kmeans::cluster_data& clustering_data,
                     std::vector<uint64_t>& color_set_ids) const {
        essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds> timer;
        timer.start();

        std::vector<kmeans::point> points;
        std::vector<uint64_t> group_color_set_ids;
        uint64_t num_points = 0;
        {
            util::file_guard sketch_guard(filename);
            std::ifstream in(filename, std::ios::binary);
            if (!in.is_open()) throw std::runtime_error("error in opening file");

            uint64_t num_bytes_per_point = 0;
            uint64_t num_colors = 0;
            in.read(reinterpret_cast<char*>(&num_bytes_per_point), sizeof(uint64_t));
            in.read(reinterpret_cast<char*>(&num_colors), sizeof(uint64_t));
            in.read(reinterpret_cast<char*>(&num_points), sizeof(uint64_t));
            points.resize(num_points, kmeans::point(num_bytes_per_point));
            group_color_set_ids.resize(num_points);
            for (uint64_t i = 0; i != num_points; ++i) {
                in.read(reinterpret_cast<char*>(&group_color_set_ids[i]), sizeof(uint64_t));
            }
            for (auto& point : points) {
                in.read(reinterpret_cast<char*>(point.data()), num_bytes_per_point);
            }
            in.close();
        }

        {
            essentials::timer<std::chrono::high_resolution_clock, std::chrono::milliseconds> timer;
            timer.start();
            if (num_points == 0) {
                std::cout << "Found empty partition" << std::endl;
                clustering_data.num_clusters = 0;
                clustering_data.clusters = {};
                return 0;
            } else {
                kmeans::clustering_parameters params;
                float min_delta = 0.0001;
                float max_iteration = 10;
                uint64_t min_cluster_size = 0;
                uint64_t seed = 0;
                params.set_min_delta(min_delta);
                params.set_max_iteration(max_iteration);
                params.set_min_cluster_size(min_cluster_size);
                params.set_random_seed(seed);
                params.set_num_threads(m_build_config.num_threads);
                clustering_data = kmeans::kmeans_divisive(points.begin(), points.end(), params);
            }
            timer.stop();
            std::cout << "  ** ONLY clustering sketches took " << timer.elapsed() / 1000
                      << " seconds / " << timer.elapsed() / (60 * 1000) << " minutes" << std::endl;
        }

        color_set_ids.insert(color_set_ids.end(), group_color_set_ids.begin(),
                             group_color_set_ids.end());

        timer.stop();
        std::cout << "** clustering sketches took " << timer.elapsed() << " seconds / "
                  << timer.elapsed() / 60 << " minutes" << std::endl;

        return num_points;
    }
};

template <typename ColorSets>
struct index<ColorSets>::differential_builder {
    differential_builder() = default;

    explicit differential_builder(build_configuration build_config)
        : m_build_config(std::move(build_config)) {}

    void build(index& idx) {
        if (idx.m_k2u.num_kmers() != 0) throw std::runtime_error("index already built");

        const uint32_t num_threads = m_build_config.num_threads;

        essentials::logger("step 1. loading index to be differentiated...");
        util::load_index(index, m_build_config.index_filename_to_partition, false, false);
        essentials::logger("DONE");

        essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds> timer;

        differential_permuter p(m_build_config);
        p.set_profile_context("diff", -1);
        p.permute(index);
        std::swap(permutation, p.permutation());
        const uint64_t num_partitions = p.num_partitions();
        const uint64_t num_color_sets = index.num_color_sets();
        const uint64_t num_colors = index.num_colors();
        std::cout << "num_partitions = " << num_partitions << std::endl;

        std::vector<uint32_t> base_to_old = color_order::identity_base_to_old(num_colors);
        std::vector<uint64_t> block_sizes = {num_colors};
        std::string reorder_mode = "freq";
        {
            std::filesystem::path meta_path = m_build_config.index_filename_to_partition;
            meta_path.replace_extension(constants::mfur_filename_extension);
            if (std::filesystem::exists(meta_path)) {
                try {
                    mfur_index_t meta_index;
                    util::load_index(meta_index, meta_path.string(), true, false);
                    std::vector<uint32_t> meta_base_to_old;
                    std::vector<uint64_t> meta_block_sizes;
                    if (color_order::extract_meta_color_order(meta_index, index, meta_base_to_old,
                                                              meta_block_sizes)) {
                        base_to_old.swap(meta_base_to_old);
                        block_sizes.swap(meta_block_sizes);
                        reorder_mode = "meta_freq";
                        std::cout << "** using meta color order from '" << meta_path << "' ("
                                  << block_sizes.size() << " blocks)" << std::endl;
                    } else {
                        std::cerr << "warning: meta index '" << meta_path
                                  << "' does not match the index filenames; using global "
                                     "frequency order"
                                  << std::endl;
                    }
                } catch (std::exception const& e) {
                    std::cerr << "warning: could not use meta index '" << meta_path
                              << "': " << e.what() << "; using global frequency order" << std::endl;
                }
            } else {
                std::cout << "** meta index '" << meta_path
                          << "' not found; using global residual-frequency order" << std::endl;
            }
        }

        std::vector<uint32_t> color_mapping;
        {
            essentials::timer<std::chrono::high_resolution_clock, std::chrono::seconds> freq_timer;
            freq_timer.start();
            uint64_t residual_ints = 0;
            std::vector<uint64_t> const freq = color_order::compute_residual_color_frequencies(
                index, permutation, num_threads, residual_ints);
            color_mapping =
                color_order::build_frequency_order(num_colors, freq, base_to_old, block_sizes);
            freq_timer.stop();
            std::cout << "** computing residual color frequencies took " << freq_timer.elapsed()
                      << " seconds / " << freq_timer.elapsed() / 60 << " minutes" << std::endl;

            uint64_t max_block_size = 0;
            for (uint64_t block_size : block_sizes) {
                max_block_size = std::max(max_block_size, block_size);
            }
            std::string fields;
            fields += "\"context\":\"diff\"";
            fields += ",\"mode\":\"" + reorder_mode + "\"";
            fields += ",\"num_colors\":" + std::to_string(num_colors);
            fields += ",\"num_blocks\":" + std::to_string(block_sizes.size());
            fields += ",\"max_block_size\":" + std::to_string(max_block_size);
            fields += ",\"residual_occ_int_count\":" + std::to_string(residual_ints);
            profiling::emit("color_reorder", fields);
        }

        {
            essentials::logger("step 4. building differential color sets");
            timer.start();

            struct slice {
                uint64_t begin, end;
            };
            std::vector<slice> thread_slices;

            uint64_t load = 0;
            for (uint32_t color_set_id = 0; color_set_id < num_color_sets; ++color_set_id) {
                load += index.color_set(color_set_id).size();
            }
            const uint64_t load_per_thread = std::max<uint64_t>(1, load / num_threads);

            slice s = {.begin = 0, .end = 0};
            uint64_t curr_load = 0;
            uint64_t prev_cluster = permutation[0].first;
            for (uint64_t i = 0; i < num_color_sets; ++i) {
                auto& [cluster_id, color_set_id] = permutation[i];
                if (cluster_id != prev_cluster && curr_load >= load_per_thread &&
                    thread_slices.size() + 1 < num_threads) {
                    s.end = i;
                    thread_slices.push_back(s);
                    s.begin = i;
                    curr_load = 0;
                }
                curr_load += index.color_set(color_set_id).size();
                prev_cluster = cluster_id;
            }
            s.end = num_color_sets;
            thread_slices.push_back(s);
            assert(thread_slices.size() <= num_threads);

            std::vector<typename ColorSets::builder> thread_builders(
                thread_slices.size(), typename ColorSets::builder(num_colors));
            std::vector<std::thread> threads(thread_slices.size());

            auto encode_color_sets = [&](uint64_t thread_id) {
                auto& color_sets_builder = thread_builders[thread_id];
                auto& [begin, end] = thread_slices[thread_id];

                std::vector<uint64_t> group_endpoints;
                uint64_t curr_group = permutation[begin].first + 1;  // different from first group
                for (uint64_t i = begin; i < end; ++i) {
                    auto& [group_id, color_set_id] = permutation[i];
                    if (group_id != curr_group) {
                        group_endpoints.push_back(i);
                        curr_group = group_id;
                    }
                }
                group_endpoints.push_back(end);

                std::vector<uint32_t> distribution(num_colors, 0);
                std::vector<uint32_t> representative;
                representative.reserve(num_colors);
                std::vector<uint32_t> mapped_representative;
                mapped_representative.reserve(num_colors);
                std::vector<uint32_t> diff;
                diff.reserve(num_colors);
                for (uint64_t group = 0; group < group_endpoints.size() - 1; ++group) {
                    uint64_t g_begin = group_endpoints[group];
                    uint64_t g_end = group_endpoints[group + 1];
                    representative.clear();

                    for (uint64_t i = g_begin; i < g_end; ++i) {
                        auto& [group_id, color_set_id] = permutation[i];
                        auto it = index.color_set(color_set_id);
                        uint64_t it_size = it.size();
                        for (uint64_t pos = 0; pos < it_size; ++pos, ++it) {
                            distribution[*it]++;
                        }
                    }
                    uint64_t g_size = g_end - g_begin;
                    for (uint64_t color = 0; color < num_colors; ++color) {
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
                        auto it = index.color_set(color_set_id);
                        uint64_t const it_size =
                            color_order::symmetric_difference(it, representative, diff);
                        for (uint32_t& value : diff) value = color_mapping[value];
                        std::sort(diff.begin(), diff.end());
                        color_sets_builder.process_color_set(diff, it_size);
                    }
                    std::fill(distribution.begin(), distribution.end(), 0);
                }
            };

            for (uint64_t thread_id = 0; thread_id < thread_slices.size(); thread_id++) {
                threads[thread_id] = std::thread(encode_color_sets, thread_id);
            }
            for (auto& t : threads) {
                if (t.joinable()) t.join();
            }

            for (uint64_t thread_id = 1; thread_id < thread_builders.size(); thread_id++) {
                thread_builders[0].append(thread_builders[thread_id]);
            }
            thread_builders[0].set_profile_index(-1);
            thread_builders[0].build(idx.m_color_sets);

            timer.stop();
            std::cout << "** building color sets took " << timer.elapsed() << " seconds / "
                      << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }

        {
            essentials::logger("step 5. permute unitigs and rebuild k2u");
            timer.start();

            const std::string permuted_unitigs_filename =
                m_build_config.tmp_filename("permuted_unitigs.fa");
            util::file_guard permuted_unitigs_guard(permuted_unitigs_filename);
            std::ofstream out(permuted_unitigs_filename.c_str());
            if (!out.is_open()) throw std::runtime_error("cannot open output file");

            auto const& u2c = index.get_u2c();
            bits::darray1 d;  // for select_1 on u2c
            d.build(u2c);

            const uint64_t num_unitigs = u2c.num_bits();
            bits::bit_vector::builder u2c_builder(num_unitigs, 0);

            auto const& dict = index.get_k2u();
            const uint64_t k = dict.k();

            uint64_t pos = 0;
            for (uint64_t new_color_set_id = 0; new_color_set_id != num_color_sets;
                 ++new_color_set_id) {
                auto [_, old_color_set_id] = permutation[new_color_set_id];
                uint64_t old_unitig_id_end = num_unitigs;
                if (old_color_set_id < num_color_sets - 1) {
                    old_unitig_id_end = d.select(u2c, old_color_set_id) + 1;
                }
                uint64_t old_unitig_id_begin = 0;
                if (old_color_set_id > 0)
                    old_unitig_id_begin = d.select(u2c, old_color_set_id - 1) + 1;

                // num. unitigs that have the same color
                pos += old_unitig_id_end - old_unitig_id_begin;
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
            std::cout << "** permuting unitigs and rebuilding k2u took " << timer.elapsed()
                      << " seconds / " << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }

        {
            essentials::logger("step 6. building filenames");
            timer.start();
            std::vector<std::string> permuted_filenames(num_colors);
            for (uint64_t old_color = 0; old_color != num_colors; ++old_color) {
                permuted_filenames[color_mapping[old_color]] =
                    std::string(index.filename(old_color));
            }
            filenames fn;
            fn.build(permuted_filenames);
            idx.m_filenames = std::move(fn);
            timer.stop();
            std::cout << "** building filenames took " << timer.elapsed() << " seconds / "
                      << timer.elapsed() / 60 << " minutes" << std::endl;
            timer.reset();
        }
    }

private:
    build_configuration m_build_config;
    hfur_index_t index;
    std::vector<std::pair<uint32_t, uint32_t>> permutation;
};

}  // namespace fulgor
