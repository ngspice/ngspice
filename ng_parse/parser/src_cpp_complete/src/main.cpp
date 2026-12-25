// main.cpp - command line driver, for development and for comparing outputs.
#include "params.h"
#include "preprocess.h"
#include "subckt.h"
#include "util.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <fcntl.h>
#include <io.h>
#include <shellapi.h>
#endif

using namespace ngparse;

static int usage(const char *prog) {
    std::fprintf(stderr,
                 "usage: %s [flags] <command> <deck>\n"
                 "  lines   <deck>          logical lines: comments stripped, continuations joined\n"
                 "  flatten <deck>          expand .inc/.lib\n"
                 "  resolve <deck>          flatten, then evaluate expressions with global parameters\n"
                 "  expand  <deck>          full expansion, as ngspice receives it\n"
                 "  getp    <deck> <param>  value of a global parameter or expression\n"
                 "flags:\n"
                 "  --strict        fail if a parameter could not be resolved\n"
                 "  --pspice        PSpice dialect (ngbehavior=ps)\n"
                 "  --topo-reduce   remove dangling two-terminal R/C\n"
                 "  --cores <n>     worker threads, default 1\n"
                 "environment:\n"
                 "  NGPARSE_DEBUG_DROP=1  list every dropped parameter\n",
                 prog);
    return 2;
}

// Arguments in UTF-8.
static std::vector<std::string> arguments(int argc, char **argv) {
    std::vector<std::string> out;
#ifdef _WIN32
    int n = 0;
    if (LPWSTR *w = CommandLineToArgvW(GetCommandLineW(), &n)) {
        for (int i = 0; i < n; i++) {
            int len = WideCharToMultiByte(CP_UTF8, 0, w[i], -1, nullptr, 0, nullptr, nullptr);
            std::string s(std::size_t(std::max(len, 1)), '\0');
            WideCharToMultiByte(CP_UTF8, 0, w[i], -1, s.data(), len, nullptr, nullptr);
            s.resize(s.size() - 1);
            out.push_back(std::move(s));
        }
        LocalFree(w);
        return out;
    }
#endif
    out.assign(argv, argv + argc);
    return out;
}

static void print(const std::string &s) {
    std::fwrite(s.data(), 1, s.size(), stdout);
    std::fputc('\n', stdout);
}

static double seconds() {
    using clock = std::chrono::steady_clock;
    static const auto t0 = clock::now();
    return std::chrono::duration<double>(clock::now() - t0).count();
}

static int run(const std::vector<std::string> &argv) {
    Config cfg;
    bool strict = false;
    std::vector<std::string> args;
    for (std::size_t i = 1; i < argv.size(); i++) {
        const std::string &a = argv[i];
        if (a == "--strict") {
            strict = true;
        } else if (a == "--pspice") {
            cfg.compat = Compat::Pspice;
        } else if (a == "--topo-reduce") {
            cfg.topo_reduce = true;
        } else if (a == "--cores" || starts_with(a, "--cores=")) {
            std::string v = a.size() > 7 ? a.substr(8) : i + 1 < argv.size() ? argv[++i] : "";
            auto n = parse_usize(v);
            if (!n || !*n) {
                std::fprintf(stderr, "ngparse: --cores: expected a positive integer, got %s\n",
                             debug_str(v).c_str());
                return 2;
            }
            cfg.cores = *n;
        } else if (!starts_with(a, "--")) {
            args.push_back(a);
        }
    }
    if (args.size() < 2)
        return usage(argv.empty() ? "ngparse" : argv[0].c_str());
    const std::string &cmd = args[0], &path = args[1];
    seconds();

    if (cmd == "lines") {
        std::string err;
        auto src = read_file(std::filesystem::u8path(path), err);
        if (src && !is_utf8(*src))
            err = "not valid UTF-8";
        if (!err.empty()) {
            std::fprintf(stderr, "ngparse: cannot read %s: %s\n", path.c_str(), err.c_str());
            return 1;
        }
        auto lines = logical_lines(*src, std::make_shared<const std::string>(path));
        for (const auto &l : lines)
            print(l.text);
        std::fprintf(stderr, "ngparse: %zu logical lines\n", lines.size());
        return 0;
    }
    if (cmd != "flatten" && cmd != "resolve" && cmd != "expand" && cmd != "getp")
        return usage(argv[0].c_str());

    Expander ex;
    auto flat = ex.expand_file(path);
    const double t_flat = seconds();

    if (cmd == "flatten") {
        for (const auto &l : flat)
            print(l.text);
        std::fprintf(stderr, "ngparse: flattened to %zu cards in %.3fs\n", flat.size(), t_flat);
        return 0;
    }
    if (cmd == "expand") {
        const Expanded r = expand_subckts(std::move(flat), cfg);
        const double t = seconds();
        print(ex.title()); // whoever reads the deck takes line 1 as the title
        for (const auto &c : r.cards)
            print(c);
        std::fprintf(stderr, "ngparse: expand done in %.3fs (flatten %.3fs) -> %zu cards\n", t,
                     t_flat, r.cards.size());
        if (r.drops.empty())
            return 0;
        std::fprintf(stderr,
                     "ngparse: WARNING: %zu parameter(s) could not be resolved and were DROPPED;\n"
                     "  the affected device/model silently falls back to its DEFAULT value.\n",
                     r.drops.size());
        for (std::size_t i = 0; i < r.drops.size() && i < 10; i++)
            std::fprintf(stderr, "    %s\n", r.drops[i].c_str());
        if (r.drops.size() > 10)
            std::fprintf(stderr, "    ... and %zu more (NGPARSE_DEBUG_DROP=1 to see every one)\n",
                         r.drops.size() - 10);
        std::fprintf(stderr, strict ? "ngparse: --strict: dropped parameters are an error\n"
                                    : "  (use --strict to make this an error)\n");
        return strict ? 1 : 0;
    }

    ParamTable table;
    table.collect(flat);
    if (cmd == "getp") {
        const std::string name = args.size() > 2 ? args[2] : "";
        std::fprintf(stderr, "collected %zu params\n", table.param_count());
        auto v = table.eval_str(name);
        print(v ? name + " = " + fmt_shortest(*v) : name + " : ERROR " + v.error());
        return 0;
    }
    SubstStats stats;
    std::size_t n_param = 0;
    print(ex.title());
    for (const auto &l : flat) {
        if (istarts_with(l.text, ".param"))
            n_param++;
        else
            print(substitute_line(table, l.text, stats));
    }
    std::fprintf(stderr,
                 "ngparse: resolve done in %.3fs (flatten %.3fs)\n"
                 "ngparse: %zu .param cards, %zu inline exprs (%zu failed to evaluate)\n",
                 seconds(), t_flat, n_param, stats.total, stats.failed);
    return 0;
}

int main(int argc, char **argv) {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    try {
        return run(arguments(argc, argv));
    } catch (const std::exception &e) {
        std::fprintf(stderr, "ngparse: %s\n", e.what());
        return 1;
    }
}
