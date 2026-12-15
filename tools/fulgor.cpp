#include <iostream>
#include <filesystem>

#include "external/sshash/external/gz/zip_stream.hpp"
#include "external/sshash/external/gz/zip_stream.cpp"
#include "external/sshash/src/build.cpp"
#include "external/sshash/src/dictionary.cpp"
#include "external/sshash/src/info.cpp"
#include "external/sshash/external/pthash/external/cmd_line_parser/include/parser.hpp"
#include "external/FQFeeder/include/FastxParser.hpp"
#include "external/FQFeeder/src/FastxParser.cpp"

#include "include/index_types.hpp"
#include "src/index.cpp"
#include "src/color_sets.cpp"

#include "util.cpp"
#include "build.cpp"
#include "permute.cpp"
#include "pseudoalign.cpp"
#include "kmer_conservation.cpp"
#include "kmer_matches.cpp"
#include "extract_output.cpp"

int help(char* arg0) {
    std::cout << "== Fulgor: a colored de Bruijn graph index"
              << " (v"
              << essentials::version_number(constants::current_version_number::major,
                                            constants::current_version_number::minor,
                                            constants::current_version_number::patch)
                     .to_string()
              << ')' << " ======================================="  //
              << std::endl
              << std::endl;

    std::cout << "Usage: " << arg0 << " <tool> ...\n\n";

    std::cout << "Construction:\n"
              << "  build              build an index\n"
              << "  color              build a meta- or a diff- or a meta-diff- index\n"
              << "  permute            permute the reference names of an index\n"
              << std::endl;

    std::cout << "Queries:\n"
              << "  pseudoalign        perform pseudoalignment to an index\n"
              << "  kmer-conservation  print color set info for each positive kmer in query\n"
              << "  kmer-matches       print positive kmers per query and number of kmer matches "
                 "per color\n"
              << "  extract-output     convert pseudoalignment output to ascii or binary format\n"
              << std::endl;

    std::cout
        << "Debug:\n"
        << "  check              perform an in-depth check to verify that an index was built "
           "correctly\n"
        << "  verify             verify that index works correctly with current library version\n"
        << "  stats              print index statistics\n"
        << "  print-filenames    print all reference filenames\n"
        << "  dump               write unitigs and color sets of an index in text format\n"
        << "  load               build an index from dump output\n"
        << std::endl;

    std::cout << "Other:\n"
              << "  help               print this helper and exit gracefully\n"
              << std::endl;

    return 1;
}

int main(int argc, char** argv) {
    if (argc < 2) return help(argv[0]);

    auto tool = std::string(argv[1]);

    /* basic tools */
    if (tool == "help") {
        help(argv[0]);
        return 0;
    } else if (tool == "build") {
        return build(argc - 1, argv + 1);
    } else if (tool == "pseudoalign") {
        return pseudoalign(argc - 1, argv + 1);
    } else if (tool == "kmer-conservation") {
        return kmer_conservation(argc - 1, argv + 1);
    } else if (tool == "kmer-matches") {
        return kmer_matches(argc - 1, argv + 1);
    } else if (tool == "extract-output") {
        return uncompress_psa_output(argc - 1, argv + 1);
    } else if (tool == "check") {
        return check(argc - 1, argv + 1);
    } else if (tool == "verify") {
        return verify(argc - 1, argv + 1);
    } else if (tool == "stats") {
        return stats(argc - 1, argv + 1);
    } else if (tool == "print-filenames") {
        return print_filenames(argc - 1, argv + 1);
    }

    /* advanced tools */
    else if (tool == "permute") {
        return permute(argc - 1, argv + 1);
    } else if (tool == "dump") {
        return dump(argc - 1, argv + 1);
    } else if (tool == "load") {
        return load(argc - 1, argv + 1);
    } else if (tool == "color") {
        return color(argc - 1, argv + 1);
    }

    std::cout << "Unsupported tool '" << tool << "'.\n" << std::endl;

    return help(argv[0]);
}
