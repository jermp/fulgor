#pragma once

#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace fulgor {
namespace profiling {

inline std::string array_json(std::vector<uint64_t> const& values) {
    std::string out = "[";
    for (size_t i = 0; i != values.size(); ++i) {
        if (i) out += ",";
        out += std::to_string(values[i]);
    }
    out += "]";
    return out;
}

inline void emit(std::string const& kind, std::string const& fields) {
    // Leading newline keeps PROFILE records on their own line even after progress output.
    std::cout << "\nPROFILE {\"kind\":\"" << kind << "\"";
    if (!fields.empty()) std::cout << "," << fields;
    std::cout << "}" << std::endl;
}

}  // namespace profiling
}  // namespace fulgor
