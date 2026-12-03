// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include <string>
#include <string_view>
#include <unordered_map>
#include <cctype>
#include <cmath>
#include <sstream>

namespace fluxspice {

class ExpressionParser {
public:
    // Parses standard SPICE engineering suffix notation
    // 10p -> 10e-12, 5n -> 5e-9, 2u -> 2e-6, 1m -> 1e-3, 10k -> 10e3, 5meg -> 5e6, 100f -> 100e-15
    static double parse_value_with_units(std::string_view str) {
        if (str.empty()) return 0.0;

        // Skip leading whitespace
        size_t start = 0;
        while (start < str.size() && std::isspace(str[start])) ++start;
        if (start >= str.size()) return 0.0;

        // Extract numeric part
        size_t end = start;
        if (str[end] == '+' || str[end] == '-') ++end;
        bool has_dot = false;
        bool has_e = false;

        while (end < str.size()) {
            char c = str[end];
            if (std::isdigit(c)) {
                ++end;
            } else if (c == '.' && !has_dot && !has_e) {
                has_dot = true;
                ++end;
            } else if ((c == 'e' || c == 'E') && !has_e) {
                has_e = true;
                ++end;
                if (end < str.size() && (str[end] == '+' || str[end] == '-')) ++end;
            } else {
                break;
            }
        }

        std::string num_str(str.substr(start, end - start));
        double val = 0.0;
        try {
            val = std::stod(num_str);
        } catch (...) {
            return 0.0;
        }

        // Check suffix
        std::string suffix;
        for (size_t i = end; i < str.size(); ++i) {
            char c = std::tolower(str[i]);
            if (std::isalpha(c)) suffix += c;
        }

        if (suffix.empty()) return val;

        if (suffix.starts_with("meg")) return val * 1e6;
        if (suffix.starts_with("mil")) return val * 25.4e-6;

        char s0 = suffix[0];
        switch (s0) {
            case 'f': return val * 1e-15; // femto
            case 'p': return val * 1e-12; // pico
            case 'n': return val * 1e-9;  // nano
            case 'u': return val * 1e-6;  // micro
            case 'm': return val * 1e-3;  // milli
            case 'k': return val * 1e3;   // kilo
            case 'g': return val * 1e9;   // giga
            case 't': return val * 1e12;  // tera
            default:  return val;
        }
    }
};

} // namespace fluxspice
