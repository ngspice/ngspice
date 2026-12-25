// ngparse_ffi.cpp - the C interface declared in ng_parse/include/ngparse.h.
//
// No exception may reach the C caller: every failure returns NULL and is reported
// by ngparse_last_error().
#include "ngparse.h"

#include "preprocess.h"
#include "subckt.h"
#include "util.h"

#include <cstdlib>
#include <exception>
#include <memory>
#include <string>
#include <vector>

struct NgpDeck {
    std::vector<std::string> cards; // title first
    std::vector<std::string> drops;
};

static thread_local std::string last_error;
static thread_local bool have_error = false;

static NgpDeck *fail(const std::string &msg) {
    last_error = msg;
    have_error = true;
    return nullptr;
}

extern "C" {

const char *ngparse_last_error(void) { return have_error ? last_error.c_str() : nullptr; }

NgpDeck *ngparse_expand_file(const char *path, int cores, int compat) {
    try {
        if (!path)
            return fail("ngparse_expand_file: path is NULL");
        if (!ngparse::is_utf8(path))
            return fail("ngparse_expand_file: path is not valid UTF-8");
        ngparse::Config cfg;
        cfg.cores = cores > 1 ? std::size_t(cores) : 1;
        cfg.compat = compat == 1 ? ngparse::Compat::Pspice : ngparse::Compat::Default;
        const char *topo = std::getenv("NGPARSE_TOPO_REDUCE");
        cfg.topo_reduce = topo && *topo && std::string(topo) != "0";

        ngparse::Expander ex;
        std::vector<ngparse::LogicalLine> flat;
        try {
            flat = ex.expand_file(path);
        } catch (const ngparse::ExpandError &e) {
            return fail(std::string("ngparse: ") + path + ": " + e.what());
        }
        auto res = ngparse::expand_subckts(std::move(flat), cfg);
        // Card 0 is the title: if_inpdeck starts the netlist at card 1.
        auto deck = std::make_unique<NgpDeck>();
        deck->cards.reserve(res.cards.size() + 1);
        deck->cards.push_back(ex.title());
        for (auto &c : res.cards)
            deck->cards.push_back(std::move(c));
        deck->drops = std::move(res.drops);
        return deck.release();
    } catch (const std::exception &e) {
        return fail(std::string("ngparse: internal error: ") + e.what());
    } catch (...) {
        return fail("ngparse: internal error");
    }
}

size_t ngparse_deck_len(const NgpDeck *d) { return d ? d->cards.size() : 0; }

const char *ngparse_deck_card(const NgpDeck *d, size_t i) {
    return d && i < d->cards.size() ? d->cards[i].c_str() : nullptr;
}

size_t ngparse_deck_drop_count(const NgpDeck *d) { return d ? d->drops.size() : 0; }

const char *ngparse_deck_drop(const NgpDeck *d, size_t i) {
    return d && i < d->drops.size() ? d->drops[i].c_str() : nullptr;
}

void ngparse_deck_free(NgpDeck *d) { delete d; }

const char *ngparse_version(void) { return "0.1.0"; }

} // extern "C"
