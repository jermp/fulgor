// Regression test for the production FQFeeder-backed query reader.
// Before the fix, threshold mode performs one unused fetch per parsed record.
// Check with a spy index: default/full modes fetch; threshold mode must not.
#include <algorithm>
#include <atomic>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>
#include "external/FQFeeder/src/FastxParser.cpp"
#include "src/ps_utils.cpp"

static void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
struct MockIndex {
    std::atomic<uint64_t> calls{0};
    static std::vector<uint32_t> expected(const std::string& seq) {
        uint32_t hash = 2166136261u;
        for (unsigned char c : seq) hash = (hash ^ c) * 16777619u;
        return {static_cast<uint32_t>(seq.size()), hash};
    }
    void fetch_color_set_ids(const std::string& seq, std::vector<uint32_t>& cids) {
        ++calls;
        // Appending checks that the reader clears old values on reused query objects.
        const auto values = expected(seq);
        cids.insert(cids.end(), values.begin(), values.end());
    }
};
struct Observed {
    uint32_t id;
    std::string seq;
    std::vector<uint32_t> cids;
};
static void run(std::string filename, const std::vector<std::string>& sequences,
                const std::string& mode, unsigned workers) {
    MockIndex index;
    using Reader = fulgor::fastq_query_reader<MockIndex>;
    std::unique_ptr<Reader> reader;
    if (mode != "default") {
        using Algorithm = fulgor::pseudoalignment_algorithm;
        const auto algo = mode == "threshold" ? Algorithm::THRESHOLD_UNION
                                              : Algorithm::FULL_INTERSECTION;
        reader = std::make_unique<Reader>(filename, workers + 1, index, algo);
    } else {
        reader = std::make_unique<Reader>(filename, workers + 1, index);
    }
    std::vector<Observed> records;
    std::mutex mutex;
    std::atomic<uint64_t> groups{0};
    std::vector<std::thread> threads;
    for (unsigned worker = 0; worker < workers; ++worker) {
        threads.emplace_back([&] {
            auto group = reader->get_query_group();
            Reader::query_t query;
            while (group.refill()) {
                ++groups;
                while (group.has_next()) {
                    query.cids = {0xdeadbeef};
                    group.value(query);
                    {
                        std::lock_guard<std::mutex> lock(mutex);
                        records.push_back({query.id, query.seq, query.cids});
                    }
                    group.next();
                }
            }
        });
    }
    for (auto& thread : threads) thread.join();
    reader.reset();
    std::sort(records.begin(), records.end(),
              [](const auto& a, const auto& b) { return a.id < b.id; });
    std::cout << "mode=" << mode << " workers=" << workers << " parser_threads=1"
              << " records=" << records.size() << " groups=" << groups
              << " fetch_calls=" << index.calls << '\n';
    if (mode == "default" && workers == 1) {
        for (size_t i = 0; i < std::min<size_t>(records.size(), 9); ++i)
            std::cout << "  id=" << records[i].id << " sequence='" << records[i].seq << "'\n";
    }
    require(records.size() == sequences.size(),
            "record count differs: empty records may have changed");
    require(groups >= 3, "fixture did not cross multiple default 1000-record parser groups");
    const bool skip_fetch = mode == "threshold";
    require(index.calls == (skip_fetch ? 0 : sequences.size()),
            "unexpected unweighted lookup count");
    for (size_t i = 0; i < records.size(); ++i) {
        require(records[i].id == i, "ordinal gap/duplicate at " + std::to_string(i));
        require(records[i].seq == sequences[i], "sequence mismatch at " + std::to_string(i));
        const auto expected = skip_fetch ? std::vector<uint32_t>{}
                                         : MockIndex::expected(sequences[i]);
        require(records[i].cids == expected,
                "incorrect or stale cids at " + std::to_string(i));
    }
}
int main(int argc, char** argv) {
    try {
        require(argc == 2, "usage: fastq_query_reader_test <temporary-fasta-path>");
        // Reverse complements, repeated sequences/headers, Ns, short and empty records.
        std::vector<std::string> sequences{"ACGTTAGC", "GCTAACGT", "NNNNNNNN", "AC", "", "ACGTTAGC",
                                           "ACGTNNACGT", "aCgT", ""};
        while (sequences.size() < 2007) sequences.push_back(sequences[sequences.size() % 7]);
        sequences.push_back(""); // Exercise empty final record too.
        std::ofstream out(argv[1]);
        require(bool(out), "cannot create fixture");
        for (const auto& seq : sequences) out << ">duplicate header\n" << seq << '\n';
        out.close();
        for (unsigned workers : {1u, 2u}) {
            for (const auto& mode : {"default", "full", "threshold"}) {
                run(argv[1], sequences, mode, workers);
            }
        }
        std::cout << "PASS: ordinal, payload, reuse, lookup-count and multi-group invariants\n";
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}
