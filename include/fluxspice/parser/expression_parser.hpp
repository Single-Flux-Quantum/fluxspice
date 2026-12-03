// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include <string>
#include <string_view>
#include <unordered_map>
#include <cctype>
#include <cmath>
#include <cstdlib>

namespace fluxspice {

class ExpressionParser {
public:
    using ParamMap = std::unordered_map<std::string, double>;

    static std::string to_upper(std::string_view sv) {
        std::string out(sv);
        for (char& c : out) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return out;
    }

    // Parses SPICE numeric literal with engineering suffixes or mathematical expressions with .param variables.
    static double parse_value_with_units(std::string_view str, const ParamMap* params = nullptr) {
        if (str.empty()) return 0.0;
        // Strip surrounding whitespace and optional SPICE expression braces {...}
        while (!str.empty() && std::isspace(static_cast<unsigned char>(str.front()))) str.remove_prefix(1);
        while (!str.empty() && std::isspace(static_cast<unsigned char>(str.back()))) str.remove_suffix(1);
        if (str.size() >= 2 && str.front() == '{' && str.back() == '}') {
            str.remove_prefix(1);
            str.remove_suffix(1);
        }
        if (str.empty()) return 0.0;

        ExprEval eval{str, 0, params};
        double val = eval.parse_expr();
        return std::isfinite(val) ? val : 0.0;
    }

private:
    struct ExprEval {
        std::string_view s;
        size_t pos = 0;
        const ParamMap* params = nullptr;

        void skip_ws() {
            while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
        }

        double parse_expr() {
            double v = parse_term();
            while (true) {
                skip_ws();
                if (pos >= s.size()) break;
                char op = s[pos];
                if (op == '+' || op == '-') {
                    ++pos;
                    double r = parse_term();
                    v = (op == '+') ? (v + r) : (v - r);
                } else {
                    break;
                }
            }
            return v;
        }

        double parse_term() {
            double v = parse_factor();
            while (true) {
                skip_ws();
                if (pos >= s.size()) break;
                char op = s[pos];
                if (op == '*' || op == '/') {
                    ++pos;
                    double r = parse_factor();
                    if (op == '*') v *= r;
                    else v = (r != 0.0) ? (v / r) : 0.0;
                } else {
                    break;
                }
            }
            return v;
        }

        double parse_factor() {
            skip_ws();
            if (pos >= s.size()) return 0.0;
            char c = s[pos];
            if (c == '+') {
                ++pos;
                return parse_factor();
            }
            if (c == '-') {
                ++pos;
                return -parse_factor();
            }
            if (c == '(') {
                ++pos;
                double v = parse_expr();
                skip_ws();
                if (pos < s.size() && s[pos] == ')') ++pos;
                return v;
            }
            if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
                return parse_number_with_units();
            }
            if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
                size_t start = pos;
                while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) {
                    ++pos;
                }
                std::string ident = to_upper(s.substr(start, pos - start));
                if (ident == "PI") return 3.14159265358979323846;
                if (params) {
                    auto it = params->find(ident);
                    if (it != params->end()) return it->second;
                }
                return 0.0;
            }
            return 0.0;
        }

        double parse_number_with_units() {
            size_t start = pos;
            bool has_dot = false;
            bool has_e = false;
            while (pos < s.size()) {
                char ch = s[pos];
                if (std::isdigit(static_cast<unsigned char>(ch))) {
                    ++pos;
                } else if (ch == '.' && !has_dot && !has_e) {
                    has_dot = true;
                    ++pos;
                } else if ((ch == 'e' || ch == 'E') && !has_e) {
                    has_e = true;
                    ++pos;
                    if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) ++pos;
                } else {
                    break;
                }
            }
            double val = 0.0;
            try {
                val = std::stod(std::string(s.substr(start, pos - start)));
            } catch (...) {
                return 0.0;
            }

            size_t suf_start = pos;
            while (pos < s.size() && std::isalpha(static_cast<unsigned char>(s[pos]))) ++pos;
            if (pos == suf_start) return val;

            std::string suffix;
            for (size_t i = suf_start; i < pos; ++i) {
                suffix += static_cast<char>(std::tolower(static_cast<unsigned char>(s[i])));
            }
            if (suffix.starts_with("meg")) return val * 1e6;
            if (suffix.starts_with("mil")) return val * 25.4e-6;
            switch (suffix[0]) {
                case 'f': return val * 1e-15;
                case 'p': return val * 1e-12;
                case 'n': return val * 1e-9;
                case 'u': return val * 1e-6;
                case 'm': return val * 1e-3;
                case 'k': return val * 1e3;
                case 'g': return val * 1e9;
                case 't': return val * 1e12;
                default:  return val;
            }
        }
    };
};

} // namespace fluxspice
