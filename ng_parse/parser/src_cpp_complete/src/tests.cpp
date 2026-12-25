// tests.cpp - unit tests, ported from the Rust sources.  No framework needed:
// returns 0 if all checks pass.
#include "ngparse.h"

#include "cards.h"
#include "preprocess.h"
#include "subckt.h"
#include "table.h"
#include "util.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

using namespace ngparse;
namespace fs = std::filesystem;

static int checks = 0, failures = 0;
static void check(bool ok, const char *what, int line, const std::string &info = "") {
    checks++;
    if (!ok) {
        failures++;
        std::printf("tests.cpp:%d: FAILED: %s\n%s", line, what, info.c_str());
    }
}
#define CHECK(c) check((c), #c, __LINE__)
#define CHECK_IN(c, deck) check((c), #c, __LINE__, join((deck).cards, "\n") + "\n")

// --- helpers ------------------------------------------------------------------

static const Config PS{1, Compat::Pspice, false};

static Expanded expand(const Cards &cards, const Config &cfg = {}) {
    std::vector<LogicalLine> l;
    auto file = std::make_shared<const std::string>("test");
    for (const auto &c : cards)
        l.push_back({c, file, 1});
    return expand_subckts(std::move(l), cfg);
}
// First card starting with prefix (any case); empty if there is none.
static std::string card(const Expanded &e, sv prefix) {
    for (const auto &c : e.cards)
        if (istarts_with(c, prefix))
            return c;
    return "";
}
static std::size_t count(const Expanded &e, sv text) {
    std::size_t n = 0;
    for (const auto &c : e.cards)
        for (std::size_t p = c.find(text); p != npos; p = c.find(text, p + 1))
            n++;
    return n;
}

struct MapEnv : Env {
    std::unordered_map<std::string, double> vars;
    Result<double> var(const std::string &n) const override {
        auto it = vars.find(key(n));
        return it == vars.end() ? Result<double>::fail("unknown " + n) : it->second;
    }
    std::optional<Result<double>> call_user(const std::string &,
                                            const std::vector<double> &) const override {
        return std::nullopt;
    }
};
static double ev(const char *s, std::unordered_map<std::string, double> vars = {}) {
    MapEnv env;
    env.vars = std::move(vars);
    auto e = parse(s);
    return e ? eval(**e, env).value_or(NAN) : NAN;
}

static fs::path dir() {
    static const fs::path d = fs::temp_directory_path() / "ngparse_cpp_tests";
    fs::create_directories(d);
    return d;
}
static std::string file(const char *name, const std::string &body) {
    fs::path p = dir() / name;
    std::ofstream(p, std::ios::binary) << body;
    return p.string();
}
static Cards flatten(const std::string &path, std::string *title = nullptr) {
    Expander ex;
    Cards out;
    for (auto &l : ex.expand_file(path))
        out.push_back(l.text);
    if (title)
        *title = ex.title();
    return out;
}

// --- tests ----------------------------------------------------------------------

static void test_reader() {
    auto ll = [](const char *s) {
        Cards out;
        for (auto &l : logical_lines(s, std::make_shared<const std::string>("t")))
            out.push_back(l.text);
        return out;
    };
    CHECK(ll("R1 a b 1k\n.param\n+ x = 1\n+ y = 2\n") == (Cards{"R1 a b 1k", ".param x = 1 y = 2"}));
    CHECK(ll("* a comment\nR1 a b 1k $ inline note\n") == Cards{"R1 a b 1k"});
    CHECK(ll("V1 n 0 1\n* note\n+ ac 1\n") == Cards{"V1 n 0 1 ac 1"});
    CHECK(ll("M1 d g s b nch l=10u$ no separator\n") == Cards{"M1 d g s b nch l=10u"});
    CHECK(ll("R1 a b 1k ; trailing\n") == Cards{"R1 a b 1k"});
    CHECK(ll("R1 a b 1k // trailing\n") == Cards{"R1 a b 1k"});
    CHECK(ll("# a comment\nR1 a b 1k\n") == Cards{"R1 a b 1k"});
    CHECK(ll("echo \"value = $&x\" $ real comment\n") == Cards{"echo \"value = $&x\""});
    CHECK(ll(".control\nforeach n $&tests $ note\nset x = $n_test\n.endc\n") ==
          (Cards{".control", "foreach n $&tests", "set x = $n_test", ".endc"}));
    CHECK(ll("\n   \nR1 a b 1k\n\n") == Cards{"R1 a b 1k"});
    CHECK(ll(".param f(x)='a*(x==m1)+\\\\\n   b*(x==m2)+\\\\\n   c*(x==m3)'\n") ==
          Cards{".param f(x)='a*(x==m1)+ b*(x==m2)+ c*(x==m3)'"});
}

static void test_table() {
    const std::string p =
        file("she.table", "#nf nfin l rth0\n1 1 1e-07 0.0105\n1 1 1.5e-07 0.0108\n"
                          "1 1 2e-07 0.0083\n1 2 1e-07 0.0146\n1 2 2e-07 0.0200\n2 1 1e-07 0.05\n");
    auto at = [&](std::vector<double> i, std::vector<double> r, std::size_t col = 1) {
        return table_lookup(p, i, r, col);
    };
    CHECK(at({1, 1}, {1e-7}) == 0.0105);
    CHECK(at({2, 1}, {1e-7}) == 0.05);
    CHECK(at({1, 2}, {1e-7}) == 0.0146);
    CHECK(std::fabs(at({1, 1}, {1.25e-7}).value_or(0) - 0.01065) < 1e-12);
    CHECK(at({1, 1}, {1e-9}) == 0.0105); // clamped
    CHECK(at({1, 1}, {1.0}) == 0.0083);
    CHECK(!at({9, 9}, {1e-7}));
    CHECK(!at({1, 1}, {1e-7}, 2));
    CHECK(!at({1, 1}, {1e-7}, 0));
    CHECK(!table_lookup("/nonexistent/x.table", {1}, {1}, 1));
    CHECK(!table_lookup(file("nohdr.table", "1 1 1e-07 0.0105\n"), {1, 1}, {1e-7}, 1));
    CHECK(table_lookup(file("cols.table", "#k a b c\n1 10 20 30\n2 40 50 60\n"), {2}, {}, 3) == 60.0);
}

static void test_preprocess() {
    std::string title;
    CHECK(flatten(file("bare.net", "check scoping\nR1 1 0 1k\n.end\n"), &title) ==
          (Cards{"R1 1 0 1k", ".end"}));
    CHECK(title == "check scoping");
    CHECK(flatten(file("comment.net", "* my title\nR1 1 0 1k\n"), &title) == Cards{"R1 1 0 1k"});
    CHECK(title == "* my title");
    file("first.inc", "R_from_inc 1 0 2k\nC_sub 1 0 1p\n");
    CHECK(flatten(file("inc.net", "* title\n.inc './first.inc'\n.end\n")) ==
          (Cards{"R_from_inc 1 0 2k", "C_sub 1 0 1p", ".end"}));
    file("models.lib",
         ".lib TT\n.inc './sub.inc'\n.lib './corner.lib' TT_core\nR_end 1 0 1\n.endl TT\n");
    file("sub.inc", "* sub\nC_sub 1 0 1p\n");
    file("corner.lib",
         ".lib TT_core\n.param vth=0.3\n.endl TT_core\n.lib OTHER\n.param unused=1\n.endl OTHER\n");
    CHECK(flatten(file("lib.net", "* t\nV1 1 0 1\n.lib './models.lib' TT\n.end\n")) ==
          (Cards{"V1 1 0 1", "C_sub 1 0 1p", ".param vth=0.3", "R_end 1 0 1", ".end"}));
}

#ifdef _WIN32
// `ngspice -b` passes a temporary file that is still open and will be deleted.
static void test_open_tempfile() {
    fs::path p = fs::u8path(file("open.cir", "* t\nr1 a b 1k\n"));
    HANDLE h = CreateFileW(p.c_str(), GENERIC_READ | GENERIC_WRITE | DELETE,
                           FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr,
                           OPEN_EXISTING, FILE_FLAG_DELETE_ON_CLOSE, nullptr);
    CHECK(h != INVALID_HANDLE_VALUE);
    NgpDeck *d = ngparse_expand_file(p.string().c_str(), 1, 0);
    CHECK(d && ngparse_deck_len(d) == 2);
    ngparse_deck_free(d);
    CloseHandle(h);
}
#endif

static void test_expr() {
    CHECK(ev("2+3*4") == 14 && ev("(2+3)*4") == 20 && ev("-2*3") == -6);
    CHECK(ev("2**3**2") == 512 && ev("-2**2") == -4 && ev("(-2)**2") == 4);
    CHECK(ev("pwr(-8, 1/3)") == -2 && ev("pwr(4, 0.5)") == 2 && ev("pwr(-2.7e-27, 0.97)") <= 0);
    CHECK(ev("pow(-2, 2.9)") == -8 && ev("pow(2, 0.5)") == std::sqrt(2.0));
    CHECK(ev("m==m1", {{"m", 5}, {"m1", 5}}) == 1);
    CHECK(ev("a>b ? 10 : 20", {{"a", 1}, {"b", 2}}) == 20);
    CHECK(ev("max(3,7)") == 7 && ev("sqrt(16)") == 4 && ev("if(1>0, 2, 3)") == 2);
    CHECK(ev("agauss(1.5, 0.2, 3)") == 1.5 && ev("limit(-0.5, 0.5)") == -0.5);
    CHECK(ev("a-1", {{"a", 5}}) == 4);
    CHECK(parse("(a>0 | b>0)") && parse("(a>0 & b>0)"));
    CHECK(ev("1k") == 1e3 && ev("550n") == 550e-9 && ev("1meg") == 1e6 && ev("1mil") == 25.4e-6);
    CHECK(ev("1kohm") == 1e3 && ev("2\xC2\xB5") == 2e-6 && ev("2\xCE\xBC") == 2e-6);
    auto v = parse("v(vin+,vin-)");
    CHECK(v && (*v)->args.size() == 2 && (*v)->args[0]->name == "vin+");
    CHECK(bool(parse("limit(g*v(vin+,vin-),v(vp-,vin-),v(vp+,vin-))")));
    auto s = parse("str(\"./x.table\")");
    CHECK(s && *str_arg(**s) == "./x.table");
    CHECK(!parse("str(\"unterminated"));
    CHECK(std::isnan(ev("table_param(str(\"/nonexistent/x.table\"), 1, 1, 0, 1)")));
    // these crash or hang the Rust version
    CHECK(!parse("v((a))"));
    CHECK(!parse("1+\xC2\xB5"));
}

static void test_params() {
    auto show = [](const char *s) {
        Cards out;
        for (auto &a : parse_assignments(s))
            out.push_back(a.name + "|" + a.rhs);
        return out;
    };
    CHECK(show("r=0.2 0 0.2 g=0 0 0 length=24") == (Cards{"r|0.2 0 0.2", "g|0 0 0", "length|24"}));
    CHECK(show("i = -2m*v(a) + 1m*v(a)*v(a)") == Cards{"i|-2m*v(a) + 1m*v(a)*v(a)"});
    CHECK(show("v = 2 * v(x) -1 tc1=0.5 m=2") == (Cards{"v|2 * v(x) -1", "tc1|0.5", "m|2"}));
    CHECK(show("r = v(a) >= 1 ? 1k : 2k") == Cards{"r|v(a) >= 1 ? 1k : 2k"});
    CHECK(show(" a=0 b = 1 c=nonfet_mm d = 'a+b' ") ==
          (Cards{"a|0", "b|1", "c|nonfet_mm", "d|a+b"}));
    auto f = parse_func_def("baz1(n,vp) 'n+i(vp)+vp'");
    CHECK(f && f->name == "baz1" && *f->args == (Cards{"n", "vp"}) && f->rhs == "n+i(vp)+vp");
    f = parse_func_def("g(x) = {x*2}");
    CHECK(f && f->rhs == "x*2");

    ParamTable t;
    t.collect(logical_lines(".param x={2*y} y=10 p=q q=p\n.param sel(m)='ka*(m==1)+kb*(m==2)'\n"
                            ".param ka=10 kb=20 fclk=150e6\n",
                            std::make_shared<const std::string>("t")));
    CHECK(t.eval_str("x").value_or(0) == 20);
    CHECK(t.eval_str("sel(2)").value_or(0) == 20);
    CHECK(!t.eval_str("p")); // cycle
    SubstStats st;
    CHECK(starts_with(substitute_line(t, "L1 a b {(2.7e-9)*(150e6/fclk)}", st), "L1 a b 2.7"));
    CHECK(st.failed == 0);
}

// "nodes/controlling devices", with d for a dropped marker, p for POLY
static std::string shape(const char *line) {
    auto [inst, rest] = split_first(line);
    int n = 0, c = 0;
    std::string x;
    for (const Role &r : dev_roles(inst[0], split_positional(rest).first)) {
        n += r.kind == Role::Node;
        c += r.kind == Role::Inst;
        if (r.kind == Role::Poly)
            x += "p" + std::to_string(r.dim);
        if (r.kind == Role::Drop && !contains(x, "d"))
            x += "d";
    }
    return std::to_string(n) + "/" + std::to_string(c) + x;
}

static void test_nodes() {
    static const std::pair<const char *, const char *> cases[] = {
        {"r1 a b 1k", "2/0"}, {"v1 a b dc 1", "2/0"}, {"b1 a b v=1", "2/0"},
        {"j1 d g s jmod", "3/0"}, {"u1 a b umod", "3/0"}, {"e1 a b c d 2.0", "4/0"},
        {"t1 a b c d z0=50", "4/0"}, {"s1 a b c d smod", "4/0"}, {"y1 a b c d ymod", "4/0"},
        {"f1 a b vsen 1.0", "2/1"}, {"w1 a b vsen wmod", "2/1"}, {"k1 l1 l2 0.5", "0/2"},
        {"e1 a b poly(2) c1 c2 c3 c4 0 1 1", "6/0p2"},
        {"e1 a b poly( 2 ) c1 c2 c3 c4 0 1 1", "6/0p2d"},
        {"e1 a b POLY ( 2 ) c1 c2 c3 c4 0 1 1", "6/0p2d"},
        {"e1 a b Poly(2) c1 c2 c3 c4 0 1 1", "4/0"},
        {"f1 a b poly(2) vs1 vs2 0 1 1", "2/2p2"},
        {"e4 a b vcvs c1 c2 2.0", "4/0d"}, {"h4 a b ccvs vs1 2.0", "2/1d"},
        {"e4 a b vccs c1 c2 2.0", "4/0"},
        {"q1 c b e qmod", "3/0"}, {"q2 c b e s qmod", "4/0"}, {"q3 c b e s t qmod", "5/0"},
        {"q4 c b e s qmod 2.0", "4/0"}, {"q6 c b e qmod off", "3/0"},
        {"q7 c b e s qmod 1e-6", "4/0"},
        {"m2 d g s b nch off", "4/0"}, {"m4 d g s e t bsimbulk", "5/0"},
        {"m6 d g s e p1 p2 p3 b4soi", "7/0"}, {"m7 d g s nch", "3/0"},
        {"m8 d g s b nch.1 l=1u", "4/0"},
        {"d1 a b dmod", "2/0"}, {"d4 a b t dmod thermal", "3/0"}, {"d6 a b dmod 1e-6", "2/0"},
        {"m1 1 2 3 4 nch", "4/0"}, {"a1 %v(a b) amod", "0/0"},
    };
    for (const auto &[line, want] : cases)
        check(shape(line) == want, line, __LINE__, "got " + shape(line) + "\n");
}

static void test_cards() {
    CHECK(mif_tokens("%vnam ( V1 ) %id ( out 0 ) m") ==
          (Cards{"%", "vnam", "V1", "%", "id", "out", "0", "m"}));
    CHECK(mif_tokens("[p1] ~a \"q str\" b") == (Cards{"[", "p1", "]", "~", "a", "q str", "b"}));
    for (const char *n : {"0", "null", "NULL"})
        CHECK(map_node(n, {}, "x1", {}) == n);
    CHECK(map_node("foo", {}, "x1", {}) == "x1.foo");
    CHECK(rename_inst("rs2", "x1.x2") == "r.x1.x2.rs2" && rename_inst("rs2", "") == "rs2");
    CHECK(normalize_eq("a>=b && c=d") == "a>=b && c==d" && normalize_eq("a != b") == "a != b");
    CHECK(is_bare_word("acme_corp") && is_bare_word("\"x.txt\"") && !is_bare_word("3.3.0"));
    CHECK(!r_assignment("rsh=5 r=1"));
    std::vector<BinDef> bins{{"n.0", 0, 1e-7, 0, 1}, {"n.1", 1e-7, 1e-6, 0, 1}};
    CHECK(select_bin(bins, 1.2e-7, 1e-6, 1, 1)->name == "n.1");
    CHECK(select_bin(bins, 1.2e-7, 1e-6, 1, 0.5)->name == "n.0");
    CHECK(select_bin(bins, 1e-7, 1e-6, 1, 1)->name == "n.1");
}

static void test_expand() {
    auto d = expand({"b1 b1 0 v=ln(v(1))"});
    CHECK_IN(contains(card(d, "b1 "), "v(1)"), d);

    d = expand({".subckt s 1 2", ".param g=2", "g1 1 2 value={if(v(1,2)>0, g*v(1,2), 0)}", ".ends",
                "xs a b s"});
    CHECK_IN(contains(card(d, "b.xs.bg1"), "ternary_fcn("), d);

    d = expand({".param sel = 0", ".if(sel == 1)", "r1 a 0 111", ".elseif(sel == 2)", "r1 a 0 222",
                ".else", "r1 a 0 333", ".endif"});
    CHECK_IN(count(d, "r1 ") == 1 && contains(card(d, "r1"), "3.33"), d);

    d = expand({".SUBCKT inner 1 2 PARAMS: r=1k", "r1 1 2 'r'", ".ENDS",
                ".SUBCKT outer a b PARAMS: rr=2k", "x1 a b inner PARAMS: r={rr}", ".ENDS",
                "xo n1 n2 outer PARAMS: rr=5k"});
    CHECK_IN(card(d, "r.xo.x1") == "r.xo.x1.r1 n1 n2 5.000000000000000e3", d);

    d = expand({".model c d_osc(cntl_array = [-2 -1 1 2] duty_cycle = 0.1)", "a5 cntl clk c",
                ".subckt filt in out", "r1 in mid 1k", ".ic v(out)=2.5 v(mid)=1.25", ".ends",
                "x1 a b filt"});
    CHECK_IN(contains(card(d, ".model c"), "[-2 -1 1 2] duty_cycle"), d);
    CHECK_IN(contains(card(d, ".ic"), "v(b)") && contains(card(d, ".ic"), "v(x1.mid)"), d);

    // behavioral resistor, named as by ngspice
    d = expand({".subckt rmac a b", "r1 a b 'v(a,b)*10+50' noisy=1", ".ends", "xr1 n1 0 rmac"});
    CHECK_IN(!card(d, "b.xr1.br1 ").empty() && !card(d, "b.xr1.br1_1 ").empty(), d);
    CHECK_IN(!card(d, "r.xr1.rr1_2 ").empty() && card(d, "v.xr1.vr1_3 ") == "v.xr1.vr1_3 xr1.r1_3 0 0", d);
    d = expand({".subckt th n1 n2", "rt n1 n2 R = {4.7k*exp(v(n1))} m=2", ".ends", "x1 a 0 th"});
    CHECK_IN(contains(card(d, "b.x1.brt "), "m=2"), d);

    d = expand({".subckt s a b", "e1 a b TABLE {v(a)} = (0,0) (1,2)", ".ends", "x1 n1 n2 s"});
    CHECK_IN(contains(card(d, "e.x1.e1 "), "x1.e1_int1 0 1"), d);
    CHECK_IN(contains(card(d, "b.x1.be1 "), "v(n1)") && !card(d, "a.x1.ae1 ").empty(), d);
    CHECK_IN(contains(card(d, ".model x1:xfer_e1 "), "[0 1] y_array=[0 2]"), d);

    d = expand({".subckt s a b", "rs1 a b '6*i(rs2)'", "rs2 a b 1", ".ends", "x1 n1 0 s"});
    CHECK_IN(count(d, "i(r.x1.rs2)") == 1, d);

    for (const char *w : {"VDMOS nchan Vto=4", "VDMOS nchan", "d (version=3.3.0)", "d (mfg=acme)"}) {
        d = expand({std::string(".model mn ") + w, "m1 d g s mn"});
        sv lit = sv(w).substr(0, sv(w).find(" Vto"));
        CHECK_IN(contains(card(d, ".model"), lit) && d.drops.empty(), d);
    }
    d = expand({".model dm d (is='1.0+nosuch')", "d1 n1 0 dm"});
    CHECK_IN(d.drops.size() == 1, d);

    const Cards dangling{"r2 0 R2_2 10e3", "r1 R1_1 R1_2 1000", "v1 IN 0 1", "rload IN 0 1k",
                         "rchain IN chx 1k", "cchain chx chy 1p", "rsaved IN saved_n 1k",
                         ".save v(saved_n)"};
    CHECK(!card(expand(dangling), "r1 ").empty());
    d = expand(dangling, {1, Compat::Default, true});
    CHECK_IN(card(d, "r1 ").empty() && card(d, "rchain").empty() && !card(d, "rsaved").empty(), d);
    CHECK_IN(!card(d, "* ngparse: topo-reduce removed 4 ").empty(), d);
}

static void test_statistics() {
    auto d = expand({".model nch nmos (vth0=agauss(0.5,0.01,3))", "m1 d g s b nch"});
    CHECK_IN(contains(card(d, ".model nch"), "agauss("), d);

    // one draw per instance of a subckt parameter
    d = expand({".param parl1=agauss(0,1,1)", ".subckt dev a b", ".param temp4='parl1'",
                ".param flag='0.5*temp4'", "r1 a m r='1000*(1+0.01*flag)'",
                "r2 m b r='1000*(1+0.01*flag)'", ".ends", "x1 1 0 dev", "x2 1 0 dev"});
    CHECK_IN(count(d, "_d=agauss(") == 2, d);
    for (const char *x : {"x1", "x2"}) {
        std::string r1 = card(d, cat({"r.", x, ".r1"})), r2 = card(d, cat({"r.", x, ".r2"}));
        CHECK_IN(contains(r1, "ngpmc__") && r1.substr(r1.find("ngpmc__"), 23) ==
                                                r2.substr(r2.find("ngpmc__"), 23), d);
    }
    // none if it is switched off
    d = expand({".param parl1=agauss(0,1,1) off=0", ".subckt dev a b", ".param t='parl1'",
                "r1 a b r='1+t*off'", ".ends", "x1 1 0 dev"});
    CHECK_IN(count(d, "ngpmc__") == 0, d);
    // a global one is drawn at each use, and a leading sign is put in parentheses
    d = expand({".param dvth=-agauss(0,0.01,3)", ".subckt dev a b", "r1 a b r='0.5+dvth'", ".ends",
                "x1 1 0 dev"});
    CHECK_IN(contains(card(d, "b.x1.br1"), "+(-(agauss("), d);
}

static void test_pspice() {
    const Cards fn{".subckt s 1 2", "b1 1 2 v={pwr(v(1),2)+stp(v(1))+int(v(1))}", ".ends", "xs a b s"};
    auto d = expand(fn, PS);
    CHECK_IN(contains(card(d, "b.xs"), "pow(") && contains(card(d, "b.xs"), "floor("), d);
    CHECK(contains(card(expand(fn), "b.xs"), "pwr("));

    d = expand({".subckt amp 1 2 3", ".MODEL QP350 PNP(IS=1.4E-15 BF=70 RB=350)",
                ".MODEL QP AKO:QP350 PNP(BF=150 VA=100)", "Q1 1 2 3 QP 2", ".ends", "x1 a b c amp",
                "d1 a b dm 7", ".model dm d(is=1e-14)"},
               PS);
    std::string m = to_lower(card(d, ".model x1:qp "));
    CHECK_IN(m.find("bf=7") < m.find("bf=1.5") && contains(m, "rb=") && contains(m, "va="), d);
    CHECK_IN(contains(card(d, "q.x1.q1"), "area=2") && contains(card(d, "d1"), "area=7"), d);

    d = expand({".param drift='2e-6*(TEMP-27)'", "e1 a 0 VALUE={0.5+drift}",
                "g1 a 0 VALUE={LIMIT(v(a),-1,1)}", ".model rn res(t_abs=-273.15)", "r1 a 0 rn 1k"},
               PS);
    CHECK_IN(d.drops.empty() && contains(card(d, "be1"), "temper"), d);
    CHECK_IN(contains(card(d, "bg1"), "ternary_fcn") && contains(card(d, ".model rn"), "(temp="), d);

    d = expand({"e1 out 0 value={table(v(a,b), 1, 10, 3, 30)}"}, PS);
    CHECK_IN(contains(card(d, "e1"), "v(table_new_0)"), d);
    CHECK_IN(contains(card(d, "btable_new_0"), "v=pwl(v(a,b)"), d);

    d = expand({".model msw VSWITCH(Ron=1 Roff=1e9 Von=0.9 Voff=0.8)", "s1 p n cp cn msw"}, PS);
    CHECK_IN(card(d, "as1") == "as1 %gd(cp cn) %gd(p n) amsw", d);
    CHECK_IN(contains(card(d, ".model amsw pswitch("), "log=TRUE"), d);
    d = expand({".model msw2 VSWITCH(vt=1.5 vh=0.3 ron=1 roff=1e9)", "s1 a b c d msw2"}, PS);
    CHECK_IN(!card(d, ".model msw2 sw (").empty() && !card(d, "s1 ").empty(), d);
}

static void test_parallel() {
    Cards deck{".param g=2 z=agauss(0,1,1)", ".subckt cell a b", ".param t=z", "r1 a b {1k*g+t}", ".ends"};
    for (int i = 0; i < 50; i++) {
        std::string n = std::to_string(i);
        deck.push_back("x" + n + " n" + n + " 0 cell");
        deck.push_back("v" + n + " n" + n + " 0 {" + n + "**0.37}");
    }
    for (const char *c : {".control", "let x = 0", "run", ".endc"})
        deck.push_back(c);
    auto one = expand(deck);
    for (std::size_t cores : {2, 3, 4, 8, 500})
        CHECK(expand(deck, {cores, Compat::Default, false}).cards == one.cards);
}

static void test_ffi() {
    std::string p = file("ok.cir", "* my title\n.param r=2k\nr1 n1 0 {r}\n.end\n");
    for (int cores : {0, 1, 4}) {
        NgpDeck *d = ngparse_expand_file(p.c_str(), cores, 0);
        CHECK(d && ngparse_deck_len(d) == 4 && ngparse_deck_drop_count(d) == 0);
        CHECK(d && std::string(ngparse_deck_card(d, 0)) == "* my title");
        CHECK(d && std::string(ngparse_deck_card(d, 2)) == "r1 n1 0 2.000000000000000e3");
        CHECK(!ngparse_deck_card(d, 999) && !ngparse_deck_drop(d, 0));
        ngparse_deck_free(d);
    }
    CHECK(!ngparse_expand_file("/nonexistent/deck.net", 1, 0));
    CHECK(contains(ngparse_last_error(), "nonexistent"));
    CHECK(!ngparse_expand_file(nullptr, 1, 0) && !ngparse_expand_file("\xff", 1, 0));
    CHECK(ngparse_deck_len(nullptr) == 0 && !ngparse_deck_card(nullptr, 0));
    ngparse_deck_free(nullptr);
}

int main() {
    test_reader();
    test_table();
    test_preprocess();
    test_expr();
    test_params();
    test_nodes();
    test_cards();
    test_expand();
    test_statistics();
    test_pspice();
    test_parallel();
    test_ffi();
#ifdef _WIN32
    test_open_tempfile();
#endif
    std::error_code ec;
    fs::remove_all(dir(), ec);
    std::printf("%d checks, %d failed\n", checks, failures);
    return failures != 0;
}
