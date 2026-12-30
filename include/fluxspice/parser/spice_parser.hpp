// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/parser/expression_parser.hpp"
#include "fluxspice/devices/jj_table.hpp"
#include "fluxspice/devices/inductor_table.hpp"
#include "fluxspice/devices/resistor_table.hpp"
#include "fluxspice/devices/capacitor_table.hpp"
#include "fluxspice/devices/transmission_line_table.hpp"
#include "fluxspice/devices/source_table.hpp"
#include "fluxspice/graph/multigraph.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <filesystem>
#include <sstream>
#include <iostream>
#include <fstream>
#include <algorithm>

namespace fluxspice {

struct JJModelDef {
    std::string name;
    int rtype = 1;
    double vg = 2.8e-3;
    double cap = 0.07e-12;
    double r0 = 160.0;
    double rn = 16.0;
    double icrit = 0.1e-3;
    double delv = 0.1e-3;
    double phi_off = 0.0;
};

struct TransientConfig {
    double tstep = 0.25e-12; // Nominal step size
    double tstop = 100e-12;  // Stop time
    double tstart = 0.0;     // Start recording time
    double tmax = 0.5e-12;   // Maximum allowed step
    double temp_kelvin = constants::DEFAULT_TEMP_KELVIN;
    bool enable_noise = false;
    uint64_t noise_seed = 42;
};

struct SubcircuitDef {
    std::string name;
    std::vector<std::string> ports;
    std::vector<std::string> lines;
};

class SpiceParser {
public:
    using ParamMap = ExpressionParser::ParamMap;
    struct ExpandedLine {
        std::string text;
        int32_t env_id = 0;
    };

    std::unordered_map<std::string, JJModelDef> models;
    std::unordered_map<std::string, SubcircuitDef> subcircuits;
    std::vector<ParamMap> param_envs;
    TransientConfig tran;
    std::vector<std::string> print_variables;

    std::string resolve_include_path(const std::string& filename, const std::string& base_dir) {
        std::vector<std::filesystem::path> search_paths = {
            std::filesystem::path(base_dir) / filename,
            std::filesystem::path(filename),
            std::filesystem::path(base_dir) / ".." / "pdk" / filename,
            std::filesystem::path("pdk") / filename,
            std::filesystem::path("../pdk") / filename,
            std::filesystem::path("release/pdk") / filename,
            std::filesystem::path("../release/pdk") / filename
        };

        for (const auto& p : search_paths) {
            std::error_code ec;
            if (std::filesystem::exists(p, ec) && !std::filesystem::is_directory(p, ec)) {
                return p.string();
            }
        }
        return "";
    }

    void load_lines_recursive(
        const std::string& content,
        const std::string& base_dir,
        std::vector<std::string>& lines,
        std::unordered_set<std::string>& visited) 
    {
        std::istringstream stream(content);
        std::string raw_line;

        while (std::getline(stream, raw_line)) {
            size_t start = raw_line.find_first_not_of(" \t\r\n");
            if (start == std::string::npos) continue;
            size_t end = raw_line.find_last_not_of(" \t\r\n");
            std::string line = raw_line.substr(start, end - start + 1);

            if (line[0] == '*' || line[0] == '#') continue;

            if (line[0] == '+' && !lines.empty()) {
                lines.back() += " " + line.substr(1);
                continue;
            }

            auto tokens = tokenize(line);
            if (!tokens.empty()) {
                std::string cmd = to_upper(tokens[0]);
                if ((cmd == ".INCLUDE" || cmd == ".INC") && tokens.size() >= 2) {
                    std::string inc_name = tokens[1];
                    if (inc_name.front() == '"' || inc_name.front() == '\'') inc_name.erase(0, 1);
                    if (!inc_name.empty() && (inc_name.back() == '"' || inc_name.back() == '\'')) inc_name.pop_back();

                    std::string resolved = resolve_include_path(inc_name, base_dir);
                    if (!resolved.empty() && visited.insert(resolved).second) {
                        std::ifstream inc_file(resolved);
                        if (inc_file.is_open()) {
                            std::string inc_content((std::istreambuf_iterator<char>(inc_file)),
                                                     std::istreambuf_iterator<char>());
                            std::filesystem::path p(resolved);
                            load_lines_recursive(inc_content, p.parent_path().string(), lines, visited);
                        }
                    } else if (resolved.empty()) {
                        std::cerr << "[FluxSPICE Warning] Could not resolve include file: " << inc_name << "\n";
                    }
                    continue;
                }
            }

            lines.push_back(line);
        }
    }

    bool parse_file(
        const std::string& filepath,
        CircuitMultigraph& graph,
        JJTable<double>& jj_table,
        InductorTable<double>& ind_table,
        ResistorTable<double>& res_table,
        CapacitorTable<double>& cap_table,
        TransmissionLineTable<double>& tx_table,
        SourceTable<double>& src_table) 
    {
        std::ifstream file(filepath);
        if (!file.is_open()) {
            std::cerr << "[FluxSPICE Error] Failed to open netlist file: " << filepath << "\n";
            return false;
        }

        std::string content((std::istreambuf_iterator<char>(file)),
                             std::istreambuf_iterator<char>());

        std::filesystem::path p(filepath);
        std::string base_dir = p.has_parent_path() ? p.parent_path().string() : ".";
        std::unordered_set<std::string> visited;
        std::error_code ec;
        if (std::filesystem::exists(p, ec)) {
            visited.insert(std::filesystem::canonical(p, ec).string());
        }

        std::vector<std::string> lines;
        load_lines_recursive(content, base_dir, lines, visited);
        return parse_lines(lines, graph, jj_table, ind_table, res_table, cap_table, tx_table, src_table);
    }

    bool parse_string(
        const std::string& netlist_str,
        CircuitMultigraph& graph,
        JJTable<double>& jj_table,
        InductorTable<double>& ind_table,
        ResistorTable<double>& res_table,
        CapacitorTable<double>& cap_table,
        TransmissionLineTable<double>& tx_table,
        SourceTable<double>& src_table) 
    {
        std::unordered_set<std::string> visited;
        std::vector<std::string> lines;
        load_lines_recursive(netlist_str, ".", lines, visited);
        return parse_lines(lines, graph, jj_table, ind_table, res_table, cap_table, tx_table, src_table);
    }

    bool parse_lines(
        const std::vector<std::string>& lines,
        CircuitMultigraph& graph,
        JJTable<double>& jj_table,
        InductorTable<double>& ind_table,
        ResistorTable<double>& res_table,
        CapacitorTable<double>& cap_table,
        TransmissionLineTable<double>& tx_table,
        SourceTable<double>& src_table) 
    {

        // 2. First Pass: Collect models, global .param, and subcircuit definitions
        param_envs.clear();
        param_envs.emplace_back(); // env_id = 0 is global scope
        std::vector<std::string> flat_lines;
        for (size_t i = 0; i < lines.size(); ++i) {
            auto tokens = tokenize(lines[i]);
            if (tokens.empty()) continue;

            std::string upper_cmd = to_upper(tokens[0]);
            if (upper_cmd == ".MODEL") {
                parse_model_card(tokens, &param_envs[0]);
            } else if (upper_cmd == ".PARAM") {
                parse_param_line(lines[i], param_envs[0]);
            } else if (upper_cmd == ".SUBCKT") {
                if (tokens.size() >= 2) {
                    SubcircuitDef subckt;
                    subckt.name = to_upper(tokens[1]);
                    for (size_t p = 2; p < tokens.size(); ++p) {
                        subckt.ports.push_back(to_upper(tokens[p]));
                    }
                    ++i;
                    while (i < lines.size()) {
                        auto sub_tokens = tokenize(lines[i]);
                        if (!sub_tokens.empty() && to_upper(sub_tokens[0]) == ".ENDS") {
                            break;
                        }
                        if (!sub_tokens.empty() && to_upper(sub_tokens[0]) == ".MODEL") {
                            parse_model_card(sub_tokens, &param_envs[0]);
                        } else {
                            subckt.lines.push_back(lines[i]);
                        }
                        ++i;
                    }
                    subcircuits[subckt.name] = std::move(subckt);
                }
            } else {
                flat_lines.push_back(lines[i]);
            }
        }

        // 3. Second Pass: Hierarchical Subcircuit Expansion (with scoped .param)
        std::vector<ExpandedLine> expanded_lines;
        for (const auto& line : flat_lines) {
            auto tokens = tokenize(line);
            if (tokens.empty()) continue;

            if (tokens[0][0] == 'X' || tokens[0][0] == 'x') {
                expand_subcircuit_instance(tokens, "", 0, expanded_lines);
            } else {
                expanded_lines.push_back({line, 0});
            }
        }

        // 4. Third Pass: Instantiate components into DOD tables
        // Defer mutual inductance (K) cards until all inductors (L) exist regardless of netlist order.
        std::vector<ExpandedLine> deferred_mutual_lines;
        for (const auto& eline : expanded_lines) {
            auto tokens = tokenize(eline.text);
            if (tokens.empty()) continue;
            const ParamMap* env = &param_envs[eline.env_id];

            char first_char = static_cast<char>(std::toupper(static_cast<unsigned char>(tokens[0][0])));
            if (tokens[0][0] == '.') {
                parse_control_card(tokens, env);
            } else {
                switch (first_char) {
                    case 'B': parse_jj(tokens, graph, jj_table, env); break;
                    case 'L': parse_inductor(tokens, graph, ind_table, env); break;
                    case 'K': deferred_mutual_lines.push_back(eline); break;
                    case 'R': parse_resistor(tokens, graph, res_table, env); break;
                    case 'C': parse_capacitor(tokens, graph, cap_table, env); break;
                    case 'T': parse_tx(tokens, graph, tx_table, res_table, env); break;
                    case 'I':
                    case 'V':
                    case 'P': parse_source(tokens, graph, src_table, env); break;
                    default: break;
                }
            }
        }

        // 5. Fourth Pass: Bind mutual inductances after all inductors are registered
        for (const auto& kline : deferred_mutual_lines) {
            auto tokens = tokenize(kline.text);
            if (tokens.empty()) continue;
            const ParamMap* env = &param_envs[kline.env_id];
            if (!parse_mutual(tokens, ind_table, env)) {
                return false;
            }
        }

        return true;
    }

private:
    static std::vector<std::string> tokenize(const std::string& line) {
        std::vector<std::string> tokens;
        std::string current;
        int paren_depth = 0;

        for (char c : line) {
            if (c == '(' || c == '{') ++paren_depth;
            else if ((c == ')' || c == '}') && paren_depth > 0) --paren_depth;

            if ((c == ' ' || c == '\t' || c == ',') && paren_depth == 0) {
                if (!current.empty()) {
                    tokens.push_back(current);
                    current.clear();
                }
            } else {
                current += c;
            }
        }
        if (!current.empty()) tokens.push_back(current);
        return tokens;
    }

    static std::string to_upper(std::string s) {
        for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return s;
    }

    static void parse_param_line(const std::string& line, ParamMap& env) {
        size_t pos = line.find_first_not_of(" \t");
        if (pos == std::string::npos) return;
        while (pos < line.size() && !std::isspace(static_cast<unsigned char>(line[pos]))) ++pos; // skip .param
        std::string rest = line.substr(pos);

        // Extract top-level key=expr pairs (ignoring '=' inside parentheses/braces)
        std::vector<std::string> stmts;
        std::string cur;
        int depth = 0;
        for (char c : rest) {
            if (c == '(' || c == '{') ++depth;
            else if ((c == ')' || c == '}') && depth > 0) --depth;
            if ((c == ' ' || c == '\t' || c == ',') && depth == 0) {
                if (!cur.empty()) { stmts.push_back(cur); cur.clear(); }
            } else {
                cur += c;
            }
        }
        if (!cur.empty()) stmts.push_back(cur);

        for (const auto& st : stmts) {
            size_t eq = st.find('=');
            if (eq == std::string::npos || eq == 0) continue;
            std::string key = to_upper(st.substr(0, eq));
            std::string val_expr = st.substr(eq + 1);
            env[key] = ExpressionParser::parse_value_with_units(val_expr, &env);
        }
    }

    void parse_model_card(const std::vector<std::string>& tokens, const ParamMap* env) {
        if (tokens.size() < 3) return;
        JJModelDef model;
        model.name = to_upper(tokens[1]);

        // Format: .model <name> jj(rtype=1, vg=2.8mV, ...)
        std::string params_str;
        for (size_t i = 2; i < tokens.size(); ++i) {
            params_str += tokens[i] + " ";
        }

        auto clean_param = [](std::string s) {
            s.erase(std::remove(s.begin(), s.end(), '('), s.end());
            s.erase(std::remove(s.begin(), s.end(), ')'), s.end());
            s.erase(std::remove(s.begin(), s.end(), ','), s.end());
            return s;
        };
        params_str = clean_param(params_str);
        std::istringstream pstream(params_str);
        std::string kv;

        while (pstream >> kv) {
            size_t eq_pos = kv.find('=');
            if (eq_pos != std::string::npos) {
                std::string k = to_upper(kv.substr(0, eq_pos));
                std::string v = kv.substr(eq_pos + 1);

                if (k == "RTYPE") model.rtype = std::stoi(v);
                else if (k == "VG") model.vg = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "CAP") model.cap = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "R0") model.r0 = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "RN") model.rn = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "ICRIT" || k == "IC") model.icrit = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "DELV") model.delv = ExpressionParser::parse_value_with_units(v, env);
                else if (k == "PHI_OFF") model.phi_off = ExpressionParser::parse_value_with_units(v, env);
            }
        }
        models[model.name] = model;
    }

    void expand_subcircuit_instance(
        const std::vector<std::string>& tokens,
        const std::string& prefix,
        int32_t parent_env_id,
        std::vector<ExpandedLine>& out_lines)
    {
        if (tokens.size() < 3) return;
        std::string inst_name = prefix.empty() ? tokens[0] : prefix + "_" + tokens[0];
        std::string subckt_name = to_upper(tokens.back());

        auto it = subcircuits.find(subckt_name);
        if (it == subcircuits.end()) {
            std::cerr << "[FluxSPICE Warning] Subcircuit not found: " << tokens.back() << "\n";
            return;
        }

        const auto& subckt = it->second;
        size_t num_ports = subckt.ports.size();
        if (tokens.size() - 2 < num_ports) return;

        // Allocate scoped parameter environment inheriting from parent scope
        ParamMap local_params = param_envs[parent_env_id];
        int32_t local_env_id = static_cast<int32_t>(param_envs.size());
        for (const auto& line : subckt.lines) {
            auto st = tokenize(line);
            if (!st.empty() && to_upper(st[0]) == ".PARAM") {
                parse_param_line(line, local_params);
            }
        }
        param_envs.push_back(std::move(local_params));

        std::unordered_map<std::string, std::string> node_map;
        for (size_t p = 0; p < num_ports; ++p) {
            node_map[subckt.ports[p]] = tokens[1 + p];
        }

        auto map_node = [&](const std::string& raw) -> std::string {
            std::string up = to_upper(raw);
            auto mit = node_map.find(up);
            if (mit != node_map.end()) return mit->second;
            if (up == "0" || up == "GND") return "0";
            return up + "_" + inst_name;
        };

        for (const auto& line : subckt.lines) {
            auto sub_tokens = tokenize(line);
            if (sub_tokens.empty()) continue;
            std::string cmd = to_upper(sub_tokens[0]);
            if (cmd == ".PARAM" || cmd == ".MODEL") continue;

            if (sub_tokens[0][0] == 'X' || sub_tokens[0][0] == 'x') {
                std::vector<std::string> remapped_sub = sub_tokens;
                if (remapped_sub.size() >= 3) {
                    for (size_t i = 1; i + 1 < remapped_sub.size(); ++i) {
                        remapped_sub[i] = map_node(remapped_sub[i]);
                    }
                }
                expand_subcircuit_instance(remapped_sub, inst_name, local_env_id, out_lines);
            } else {
                std::string new_line = sub_tokens[0] + "_" + inst_name;
                char kind = static_cast<char>(std::toupper(static_cast<unsigned char>(sub_tokens[0][0])));
                for (size_t i = 1; i < sub_tokens.size(); ++i) {
                    if (kind == 'K' && (i == 1 || i == 2)) {
                        // Mutual coupling references local inductor names, not electrical nodes
                        new_line += " " + sub_tokens[i] + "_" + inst_name;
                    } else if (i == 1 || i == 2 || ((kind == 'T') && (i == 3 || i == 4))) {
                        new_line += " " + map_node(sub_tokens[i]);
                    } else {
                        new_line += " " + sub_tokens[i];
                    }
                }
                out_lines.push_back({std::move(new_line), local_env_id});
            }
        }
    }

    void parse_control_card(const std::vector<std::string>& tokens, const ParamMap* env) {
        std::string cmd = to_upper(tokens[0]);
        if (cmd == ".TRAN") {
            if (tokens.size() >= 2) tran.tstep = ExpressionParser::parse_value_with_units(tokens[1], env);
            if (tokens.size() >= 3) tran.tstop = ExpressionParser::parse_value_with_units(tokens[2], env);
            if (tokens.size() >= 4) tran.tstart = ExpressionParser::parse_value_with_units(tokens[3], env);
            if (tokens.size() >= 5) tran.tmax = ExpressionParser::parse_value_with_units(tokens[4], env);
            else tran.tmax = tran.tstep * 2.0;
        } else if (cmd == ".PRINT" || cmd == ".PLOT") {
            if (tokens.size() >= 3) {
                std::string mode = to_upper(tokens[1]);
                if (mode == "NODEV") {
                    if (tokens.size() >= 4 && to_upper(tokens[3]) != "0" && to_upper(tokens[3]) != "GND") {
                        print_variables.push_back("V(" + tokens[2] + "," + tokens[3] + ")");
                    } else {
                        print_variables.push_back("V(" + tokens[2] + ")");
                    }
                    return;
                } else if (mode == "DEVV") {
                    print_variables.push_back("V(" + tokens[2] + ")");
                    return;
                } else if (mode == "DEVI") {
                    print_variables.push_back("I(" + tokens[2] + ")");
                    return;
                } else if (mode == "PHASE" || mode == "DEVP") {
                    print_variables.push_back("P(" + tokens[2] + ")");
                    return;
                }
            }
            for (size_t i = 1; i < tokens.size(); ++i) {
                if (to_upper(tokens[i]) != "TRAN") {
                    print_variables.push_back(tokens[i]);
                }
            }
        } else if (cmd == ".OPTION" || cmd == ".OPTIONS") {
            for (size_t i = 1; i < tokens.size(); ++i) {
                std::string tok = to_upper(tokens[i]);
                if (tok == "NOISE") {
                    tran.enable_noise = true;
                    continue;
                }
                size_t eq_pos = tok.find('=');
                if (eq_pos == std::string::npos) continue;
                std::string k = tok.substr(0, eq_pos);
                std::string v = tok.substr(eq_pos + 1);
                if (k == "TEMP" || k == "TNOM") {
                    tran.temp_kelvin = ExpressionParser::parse_value_with_units(v, env);
                    if (tran.temp_kelvin <= 0.0) tran.enable_noise = false;
                } else if (k == "NOISE") {
                    tran.enable_noise = (std::stod(v) != 0.0);
                } else if (k == "SEED") {
                    tran.noise_seed = static_cast<uint64_t>(std::stoull(v));
                }
            }
        }
    }

    void parse_jj(const std::vector<std::string>& tokens, CircuitMultigraph& graph, JJTable<double>& jj_table, const ParamMap* env) {
        if (tokens.size() < 4) return;
        std::string label = tokens[0];
        NodeId pos = graph.get_or_create_node(tokens[1]);
        NodeId neg = graph.get_or_create_node(tokens[2]);
        std::string model_name = to_upper(tokens[3]);

        double area = 1.0;
        double ic_override = -1.0;

        for (size_t i = 4; i < tokens.size(); ++i) {
            std::string t = to_upper(tokens[i]);
            if (t.starts_with("AREA=")) {
                area = ExpressionParser::parse_value_with_units(t.substr(5), env);
            } else if (t.starts_with("IC=")) {
                ic_override = ExpressionParser::parse_value_with_units(t.substr(3), env);
            } else if (i == 4 && t.find('=') == std::string::npos) {
                // Support standard SPICE/JoSIM positional numeric/param area scaling: B1 1 0 mod 2.5
                double parsed = ExpressionParser::parse_value_with_units(tokens[i], env);
                if (parsed > 0.0) area = parsed;
            }
        }
        if (area <= 0.0) area = 1.0;

        JJModelDef m;
        auto it = models.find(model_name);
        if (it != models.end()) m = it->second;

        double ic = (ic_override > 0.0) ? ic_override : (m.icrit * area);
        double cap = m.cap * area;
        double rn = m.rn / area;
        double r0 = m.r0 / area;

        jj_table.add_junction(label, pos, neg, ic, cap, rn, r0, m.vg, m.delv, m.phi_off, 1.0, 0.0, m.rtype);
        graph.add_edge(label, BranchType::Junction, pos, neg, static_cast<int32_t>(jj_table.count - 1));
    }

    void parse_inductor(const std::vector<std::string>& tokens, CircuitMultigraph& graph, InductorTable<double>& ind_table, const ParamMap* env) {
        if (tokens.size() < 4) return;
        std::string label = tokens[0];
        NodeId pos = graph.get_or_create_node(tokens[1]);
        NodeId neg = graph.get_or_create_node(tokens[2]);
        double val = ExpressionParser::parse_value_with_units(tokens[3], env);
        double init_flux = 0.0;
        for (size_t i = 4; i < tokens.size(); ++i) {
            std::string t = to_upper(tokens[i]);
            if (t.starts_with("IC=")) {
                init_flux = val * ExpressionParser::parse_value_with_units(t.substr(3), env);
            } else if (t.starts_with("PHI=") || t.starts_with("PHI0=")) {
                size_t eq = t.find('=');
                init_flux = ExpressionParser::parse_value_with_units(t.substr(eq + 1), env);
            }
        }

        ind_table.add_inductor(label, pos, neg, val, init_flux);
        graph.add_edge(label, BranchType::Inductor, pos, neg, static_cast<int32_t>(ind_table.count - 1));
    }

    bool parse_mutual(const std::vector<std::string>& tokens, InductorTable<double>& ind_table, const ParamMap* env) {
        if (tokens.size() < 4) return true;
        std::string label = tokens[0];
        std::string l1 = tokens[1];
        std::string l2 = tokens[2];
        double k_val = ExpressionParser::parse_value_with_units(tokens[3], env);
        if (!ind_table.add_mutual_coupling(label, l1, l2, k_val)) {
            std::cerr << "[FluxSPICE Error] Invalid mutual inductance card '" << label
                      << " " << l1 << " " << l2 << " " << k_val
                      << "' (inductor not found, self-coupled, or |k| >= 1).\n";
            return false;
        }
        return true;
    }

    void parse_resistor(const std::vector<std::string>& tokens, CircuitMultigraph& graph, ResistorTable<double>& res_table, const ParamMap* env) {
        if (tokens.size() < 4) return;
        std::string label = tokens[0];
        NodeId pos = graph.get_or_create_node(tokens[1]);
        NodeId neg = graph.get_or_create_node(tokens[2]);
        double val = ExpressionParser::parse_value_with_units(tokens[3], env);

        res_table.add_resistor(label, pos, neg, val);
        graph.add_edge(label, BranchType::Resistor, pos, neg, static_cast<int32_t>(res_table.count - 1));
    }

    void parse_capacitor(const std::vector<std::string>& tokens, CircuitMultigraph& graph, CapacitorTable<double>& cap_table, const ParamMap* env) {
        if (tokens.size() < 4) return;
        std::string label = tokens[0];
        NodeId pos = graph.get_or_create_node(tokens[1]);
        NodeId neg = graph.get_or_create_node(tokens[2]);
        double val = ExpressionParser::parse_value_with_units(tokens[3], env);
        double init_v = 0.0;
        for (size_t i = 4; i < tokens.size(); ++i) {
            std::string t = to_upper(tokens[i]);
            if (t.starts_with("IC=")) {
                init_v = ExpressionParser::parse_value_with_units(t.substr(3), env);
            }
        }

        cap_table.add_capacitor(label, pos, neg, val, init_v);
        graph.add_edge(label, BranchType::Capacitor, pos, neg, static_cast<int32_t>(cap_table.count - 1));
    }

    void parse_tx(const std::vector<std::string>& tokens, CircuitMultigraph& graph, TransmissionLineTable<double>& tx_table, ResistorTable<double>& res_table, const ParamMap* env) {
        if (tokens.size() < 7) return;
        std::string label = tokens[0];
        NodeId p1 = graph.get_or_create_node(tokens[1]);
        NodeId n1 = graph.get_or_create_node(tokens[2]);
        NodeId p2 = graph.get_or_create_node(tokens[3]);
        NodeId n2 = graph.get_or_create_node(tokens[4]);

        double z0 = 10.0;
        double td = 10e-12;

        for (size_t i = 5; i < tokens.size(); ++i) {
            std::string t = to_upper(tokens[i]);
            if (t.starts_with("Z0=")) z0 = ExpressionParser::parse_value_with_units(t.substr(3), env);
            else if (t.starts_with("TD=")) td = ExpressionParser::parse_value_with_units(t.substr(3), env);
        }

        // Register Norton port conductances (1/Z0, explicitly noiseless) so TL ports integrate into tree/cutsets cleanly
        res_table.add_resistor(label + "_Z0_P1", p1, n1, z0, 0.0, true);
        int32_t r1_idx = static_cast<int32_t>(res_table.count - 1);
        graph.add_edge(label + "_Z0_P1", BranchType::Resistor, p1, n1, r1_idx, true);

        res_table.add_resistor(label + "_Z0_P2", p2, n2, z0, 0.0, true);
        int32_t r2_idx = static_cast<int32_t>(res_table.count - 1);
        graph.add_edge(label + "_Z0_P2", BranchType::Resistor, p2, n2, r2_idx, true);

        tx_table.add_transmission_line(label, p1, n1, p2, n2, z0, td, tran.tstep, r1_idx, r2_idx);
    }

    void parse_source(const std::vector<std::string>& tokens, CircuitMultigraph& graph, SourceTable<double>& src_table, const ParamMap* env) {
        if (tokens.size() < 4) return;
        std::string label = tokens[0];
        char kind = std::toupper(label[0]);
        NodeId pos = graph.get_or_create_node(tokens[1]);
        NodeId neg = graph.get_or_create_node(tokens[2]);

        SourceWaveform<double> wf;
        std::string func_str = to_upper(tokens[3]);

        if (func_str == "DC" && tokens.size() >= 5) {
            wf.type = WaveformType::DC;
            wf.dc_value = ExpressionParser::parse_value_with_units(tokens[4], env);
        } else if (func_str.starts_with("PWL(") || func_str == "PWL") {
            wf.type = WaveformType::PWL;
            std::string full_pwl;
            for (size_t i = 3; i < tokens.size(); ++i) full_pwl += tokens[i] + " ";
            for (char& ch : full_pwl) {
                if (ch == '(' || ch == ')' || ch == ',') ch = ' ';
            }

            std::istringstream ss(full_pwl);
            std::string dummy, t_str, v_str;
            ss >> dummy; // "PWL"
            while (ss >> t_str >> v_str) {
                wf.pwl_time.push_back(ExpressionParser::parse_value_with_units(t_str, env));
                wf.pwl_val.push_back(ExpressionParser::parse_value_with_units(v_str, env));
            }
        } else if (func_str.starts_with("PULSE(") || func_str == "PULSE") {
            wf.type = WaveformType::PULSE;
            std::string full_pulse;
            for (size_t i = 3; i < tokens.size(); ++i) full_pulse += tokens[i] + " ";
            for (char& ch : full_pulse) {
                if (ch == '(' || ch == ')' || ch == ',') ch = ' ';
            }

            std::istringstream ss(full_pulse);
            std::string dummy, s_v1, s_v2, s_td, s_tr, s_tf, s_pw, s_per;
            ss >> dummy >> s_v1 >> s_v2 >> s_td >> s_tr >> s_tf >> s_pw >> s_per;
            if (!s_v1.empty()) wf.v1 = ExpressionParser::parse_value_with_units(s_v1, env);
            if (!s_v2.empty()) wf.v2 = ExpressionParser::parse_value_with_units(s_v2, env);
            if (!s_td.empty()) wf.td = ExpressionParser::parse_value_with_units(s_td, env);
            if (!s_tr.empty()) wf.tr = ExpressionParser::parse_value_with_units(s_tr, env);
            if (!s_tf.empty()) wf.tf = ExpressionParser::parse_value_with_units(s_tf, env);
            if (!s_pw.empty()) wf.pw = ExpressionParser::parse_value_with_units(s_pw, env);
            if (!s_per.empty()) wf.per = ExpressionParser::parse_value_with_units(s_per, env);
        } else if (func_str.starts_with("SIN(") || func_str == "SIN") {
            wf.type = WaveformType::SINUSOID;
            std::string full_sin;
            for (size_t i = 3; i < tokens.size(); ++i) full_sin += tokens[i] + " ";
            for (char& ch : full_sin) {
                if (ch == '(' || ch == ')' || ch == ',') ch = ' ';
            }

            std::istringstream ss(full_sin);
            std::string dummy, s_vo, s_va, s_freq, s_td, s_theta, s_phase;
            ss >> dummy >> s_vo >> s_va >> s_freq >> s_td >> s_theta >> s_phase;
            if (!s_vo.empty()) wf.vo = ExpressionParser::parse_value_with_units(s_vo, env);
            if (!s_va.empty()) wf.va = ExpressionParser::parse_value_with_units(s_va, env);
            if (!s_freq.empty()) wf.freq = ExpressionParser::parse_value_with_units(s_freq, env);
            if (!s_td.empty()) wf.td = ExpressionParser::parse_value_with_units(s_td, env);
            if (!s_theta.empty()) wf.theta = ExpressionParser::parse_value_with_units(s_theta, env);
            if (!s_phase.empty()) wf.phase_rad = ExpressionParser::parse_value_with_units(s_phase, env) * (constants::PI / 180.0);
        } else {
            // Default DC numeric
            wf.type = WaveformType::DC;
            wf.dc_value = ExpressionParser::parse_value_with_units(tokens[3], env);
        }

        src_table.add_source(label, kind, pos, neg, wf);
        BranchType bt = (kind == 'I') ? BranchType::CurrentSource : BranchType::VoltageSource;
        graph.add_edge(label, bt, pos, neg, static_cast<int32_t>(src_table.count - 1));
    }
};

} // namespace fluxspice
