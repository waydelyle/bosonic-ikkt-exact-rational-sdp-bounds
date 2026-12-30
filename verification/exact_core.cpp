// Standalone Exact GMP Verification Core (C++20)
// Bosonic D-Matrix Yang-Mills (IKKT) Kappa-Free Exact-Rational Dual SDP Verifier
//
// Zero assert() statements: all checks throw std::runtime_error and return
// explicit error messages through the C ABI.
//
// Capabilities exposed via C ABI:
//   1. cr_init_tables(max_L): builds matching <-> index and dihedral orbit tables up to max_L <= 16.
//   2. cr_bareiss_psd_check(n, num_strs, den_strs, err_buf, err_cap):
//      exact rational symmetry + fraction-free Bareiss LDL^T with diagonal pivoting.
//   3. cr_eval_cert_blocks_and_loops(req_buf, out_buf_ptr, err_buf, err_cap):
//      - Checks exact symmetry and PSD of every PSD block Z.
//      - Computes exact Brauer G = P^T P from brauer_P.
//      - Contracts every (i, j) operator pair with G into canonical C-orbits.
//      - Applies exact recursive peeling transform Phi_D to map C-orbits -> A_orb(P).
//      - Evaluates every covariant Schwinger-Dyson loop equation Eq. (4) from scratch.
//      - Returns exact rational polynomial coefficients for every (slot, monomial).
//   4. cr_bruteforce_single_C(L, D, pairs_flat, out_buf_ptr, err_buf, err_cap):
//      uncached brute-force enumeration of ALL (L-1)!! matchings P with direct
//      cycle counting D^loops(C, P) for independent spot-checking of Phi_D.

#include <gmp.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

// RAII wrapper around mpz_t
struct BigZ {
    mpz_t v;
    BigZ() { mpz_init(v); }
    explicit BigZ(long x) { mpz_init_set_si(v, x); }
    BigZ(const BigZ& o) { mpz_init_set(v, o.v); }
    BigZ(BigZ&& o) noexcept {
        mpz_init(v);
        mpz_swap(v, o.v);
    }
    BigZ& operator=(const BigZ& o) {
        if (this != &o) mpz_set(v, o.v);
        return *this;
    }
    BigZ& operator=(BigZ&& o) noexcept {
        if (this != &o) mpz_swap(v, o.v);
        return *this;
    }
    ~BigZ() { mpz_clear(v); }
};

// RAII wrapper around mpq_t
struct BigQ {
    mpq_t v;
    BigQ() { mpq_init(v); }
    BigQ(const BigQ& o) {
        mpq_init(v);
        mpq_set(v, o.v);
    }
    BigQ(BigQ&& o) noexcept {
        mpq_init(v);
        mpq_swap(v, o.v);
    }
    BigQ& operator=(const BigQ& o) {
        if (this != &o) mpq_set(v, o.v);
        return *this;
    }
    BigQ& operator=(BigQ&& o) noexcept {
        if (this != &o) mpq_swap(v, o.v);
        return *this;
    }
    ~BigQ() { mpq_clear(v); }
};

static void parse_mpq_strict(mpq_t out, const std::string& s) {
    if (s.empty()) {
        throw std::runtime_error("Empty rational string");
    }
    if (mpq_set_str(out, s.c_str(), 10) != 0) {
        throw std::runtime_error("Invalid rational string: " + s);
    }
    if (mpz_sgn(mpq_denref(out)) == 0) {
        throw std::runtime_error("Zero denominator in rational string: " + s);
    }
    mpq_canonicalize(out);
}

static std::string mpq_to_str(const mpq_t q) {
    char* cstr = mpq_get_str(nullptr, 10, q);
    std::string res(cstr);
    std::free(cstr);
    return res;
}

static constexpr uint32_t DFACT[17] = {
    1,       // 0
    1,       // 1
    1,       // 2: 1!!
    1,       // 3
    3,       // 4: 3!!
    1,       // 5
    15,      // 6: 5!!
    1,       // 7
    105,     // 8: 7!!
    1,       // 9
    945,     // 10: 9!!
    1,       // 11
    10395,   // 12: 11!!
    1,       // 13
    135135,  // 14: 13!!
    1,       // 15
    2027025  // 16: 15!!
};

static inline uint32_t encode_matching(const uint8_t* mate, int n) {
    uint32_t avail = (1u << n) - 1u;
    uint32_t idx = 0;
    for (int step = n; step >= 2; step -= 2) {
        int v = __builtin_ctz(avail);
        int u = mate[v];
        uint32_t mask_lt_u = (1u << u) - 1u;
        uint32_t rank = static_cast<uint32_t>(__builtin_popcount(avail & mask_lt_u)) - 1u;
        idx += rank * DFACT[step - 2];
        avail ^= (1u << v) | (1u << u);
    }
    return idx;
}

static inline void decode_matching(uint32_t idx, int n, uint8_t* mate) {
    uint8_t rem[16];
    for (int i = 0; i < n; ++i) rem[i] = static_cast<uint8_t>(i);
    int len = n;
    for (int step = n; step >= 2; step -= 2) {
        uint32_t block = DFACT[step - 2];
        uint32_t rank = idx / block;
        idx %= block;
        uint8_t v = rem[0];
        uint8_t u = rem[1 + rank];
        mate[v] = u;
        mate[u] = v;
        int pos = 0;
        for (int i = 1; i < len; ++i) {
            if (static_cast<uint32_t>(i) == 1u + rank) continue;
            rem[pos++] = rem[i];
        }
        len -= 2;
    }
}

// Canonical dihedral orbit key packed in uint64_t (4 bits per vertex, pairs sorted)
static inline uint64_t canon_orbit_u64(const uint8_t* mate, int n) {
    if (n == 0) return 0ULL;
    uint64_t best = ~0ULL;
    uint8_t mapped[16];
    uint8_t inv[16];
    for (int rev = 0; rev < 2; ++rev) {
        for (int rot = 0; rot < n; ++rot) {
            for (int x = 0; x < n; ++x) {
                int y = rev ? (n - 1 - x) : x;
                y += rot;
                if (y >= n) y -= n;
                mapped[x] = static_cast<uint8_t>(y);
                inv[y] = static_cast<uint8_t>(x);
            }
            uint64_t key = 0;
            uint32_t seen = 0;
            for (int y = 0; y < n; ++y) {
                if ((seen >> y) & 1u) continue;
                uint8_t z = mapped[mate[inv[y]]];
                seen |= (1u << y) | (1u << z);
                key = (key << 8) | (static_cast<uint64_t>(y) << 4) | static_cast<uint64_t>(z);
            }
            if (key < best) best = key;
        }
    }
    return best;
}

static inline void unpack_u64_to_mate(uint64_t key, int n, uint8_t* mate) {
    int m = n / 2;
    for (int k = m - 1; k >= 0; --k) {
        uint8_t b = static_cast<uint8_t>(key & 0xFu);
        key >>= 4;
        uint8_t a = static_cast<uint8_t>(key & 0xFu);
        key >>= 4;
        mate[a] = b;
        mate[b] = a;
    }
}

static std::string orbit_u64_to_str(uint64_t key, int n) {
    if (n == 0) return "";
    int m = n / 2;
    std::string out;
    out.reserve(m * 6);
    for (int k = m - 1; k >= 0; --k) {
        uint8_t a = static_cast<uint8_t>((key >> (8 * k + 4)) & 0xFu);
        uint8_t b = static_cast<uint8_t>((key >> (8 * k)) & 0xFu);
        if (k < m - 1) out.push_back(',');
        out += std::to_string(a);
        out.push_back('-');
        out += std::to_string(b);
    }
    return out;
}

struct OrbitTable {
    int n = 0;
    bool built = false;
    std::vector<uint32_t> matching_to_orb;  // size DFACT[n]
    std::vector<uint64_t> orb_keys;         // unique canonical u64 keys
    std::vector<std::string> orb_strs;      // formatted orbit strings
};

static OrbitTable G_ORBITS[17];

static void ensure_orbit_table(int n) {
    if (n < 2 || n > 16 || (n % 2) != 0) {
        throw std::runtime_error("Unsupported orbit length: " + std::to_string(n));
    }
    OrbitTable& tbl = G_ORBITS[n];
    if (tbl.built) return;
    tbl.n = n;
    uint32_t total = DFACT[n];
    tbl.matching_to_orb.resize(total);
    std::unordered_map<uint64_t, uint32_t> key_to_id;
    key_to_id.reserve(total / (2 * n) + 1024);

    uint8_t mate[16];
    for (uint32_t idx = 0; idx < total; ++idx) {
        decode_matching(idx, n, mate);
        uint64_t ck = canon_orbit_u64(mate, n);
        auto it = key_to_id.find(ck);
        uint32_t oid;
        if (it == key_to_id.end()) {
            oid = static_cast<uint32_t>(tbl.orb_keys.size());
            key_to_id.emplace(ck, oid);
            tbl.orb_keys.push_back(ck);
            tbl.orb_strs.push_back(orbit_u64_to_str(ck, n));
        } else {
            oid = it->second;
        }
        tbl.matching_to_orb[idx] = oid;
    }
    tbl.built = true;
}

// Exact recursive peeling transform on full array of size DFACT[n]:
// F[P] = sum_{C in M_n} W[C] * D^{loops(C, P)}
static void peel_rec(int n, const BigZ* W, unsigned long D, BigZ* F) {
    if (n == 2) {
        mpz_mul_ui(F[0].v, W[0].v, D);
        return;
    }
    uint32_t total = DFACT[n];
    for (uint32_t i = 0; i < total; ++i) {
        mpz_set_ui(F[i].v, 0);
    }
    uint32_t sub_sz = DFACT[n - 2];
    std::vector<BigZ> sub_F(sub_sz);
    uint8_t lift[16];
    uint8_t sub_mate[16];
    uint8_t full_mate[16];
    uint8_t pair_a[8];
    uint8_t pair_b[8];

    for (int u = 1; u < n; ++u) {
        const BigZ* W_u = W + static_cast<size_t>(u - 1) * sub_sz;
        bool any_nz = false;
        for (uint32_t i = 0; i < sub_sz; ++i) {
            if (mpz_sgn(W_u[i].v) != 0) {
                any_nz = true;
                break;
            }
        }
        if (!any_nz) continue;

        peel_rec(n - 2, W_u, D, sub_F.data());

        for (int k = 0; k < n - 2; ++k) {
            lift[k] = static_cast<uint8_t>((k + 1 < u) ? (k + 1) : (k + 2));
        }
        int half_sub = (n - 2) / 2;

        for (uint32_t idx_sub = 0; idx_sub < sub_sz; ++idx_sub) {
            if (mpz_sgn(sub_F[idx_sub].v) == 0) continue;

            // 1. Loop creation: P = {(0, u)} U lift(P')
            uint32_t p_loop_idx = static_cast<uint32_t>(u - 1) * sub_sz + idx_sub;
            mpz_addmul_ui(F[p_loop_idx].v, sub_F[idx_sub].v, D);

            // 2. Edge insertion on each pair of lift(P')
            decode_matching(idx_sub, n - 2, sub_mate);
            full_mate[0] = static_cast<uint8_t>(u);
            full_mate[u] = 0;
            int np = 0;
            for (int k = 0; k < n - 2; ++k) {
                int m = sub_mate[k];
                if (k < m) {
                    uint8_t la = lift[k];
                    uint8_t lb = lift[m];
                    full_mate[la] = lb;
                    full_mate[lb] = la;
                    pair_a[np] = la;
                    pair_b[np] = lb;
                    ++np;
                }
            }
            for (int p = 0; p < half_sub; ++p) {
                uint8_t la = pair_a[p];
                uint8_t lb = pair_b[p];
                // Variant 1: (0, la), (u, lb)
                full_mate[0] = la;
                full_mate[la] = 0;
                full_mate[u] = lb;
                full_mate[lb] = u;
                uint32_t idx1 = encode_matching(full_mate, n);
                mpz_add(F[idx1].v, F[idx1].v, sub_F[idx_sub].v);

                // Variant 2: (0, lb), (u, la)
                full_mate[0] = lb;
                full_mate[lb] = 0;
                full_mate[u] = la;
                full_mate[la] = u;
                uint32_t idx2 = encode_matching(full_mate, n);
                mpz_add(F[idx2].v, F[idx2].v, sub_F[idx_sub].v);

                // Restore
                full_mate[0] = static_cast<uint8_t>(u);
                full_mate[u] = 0;
                full_mate[la] = lb;
                full_mate[lb] = la;
            }
        }
    }
}

// Top-level peeling directly into dihedral orbit sums (avoids allocating DFACT[16] mpz_t array)
static void peel_sparse_to_orbits(
    int n,
    const std::vector<std::pair<uint32_t, BigZ>>& sparse_W,
    unsigned long D,
    std::vector<BigZ>& out_orb
) {
    ensure_orbit_table(n);
    const OrbitTable& tbl = G_ORBITS[n];
    out_orb.assign(tbl.orb_keys.size(), BigZ());
    if (sparse_W.empty()) return;

    if (n == 2) {
        for (const auto& kv : sparse_W) {
            mpz_addmul_ui(out_orb[0].v, kv.second.v, D);
        }
        return;
    }

    uint32_t sub_sz = DFACT[n - 2];
    std::vector<std::vector<std::pair<uint32_t, const BigZ*>>> by_u(n);
    for (const auto& kv : sparse_W) {
        if (mpz_sgn(kv.second.v) == 0) continue;
        uint32_t u = 1u + (kv.first / sub_sz);
        uint32_t sub_idx = kv.first % sub_sz;
        by_u[u].emplace_back(sub_idx, &kv.second);
    }

    std::vector<BigZ> sub_W(sub_sz);
    std::vector<BigZ> sub_F(sub_sz);
    uint8_t lift[16];
    uint8_t sub_mate[16];
    uint8_t full_mate[16];
    uint8_t pair_a[8];
    uint8_t pair_b[8];

    for (int u = 1; u < n; ++u) {
        if (by_u[u].empty()) continue;
        for (uint32_t i = 0; i < sub_sz; ++i) {
            mpz_set_ui(sub_W[i].v, 0);
        }
        for (const auto& item : by_u[u]) {
            mpz_add(sub_W[item.first].v, sub_W[item.first].v, item.second->v);
        }

        peel_rec(n - 2, sub_W.data(), D, sub_F.data());

        for (int k = 0; k < n - 2; ++k) {
            lift[k] = static_cast<uint8_t>((k + 1 < u) ? (k + 1) : (k + 2));
        }
        int half_sub = (n - 2) / 2;

        for (uint32_t idx_sub = 0; idx_sub < sub_sz; ++idx_sub) {
            if (mpz_sgn(sub_F[idx_sub].v) == 0) continue;

            // 1. Loop creation
            uint32_t p_loop_idx = static_cast<uint32_t>(u - 1) * sub_sz + idx_sub;
            uint32_t oid_loop = tbl.matching_to_orb[p_loop_idx];
            mpz_addmul_ui(out_orb[oid_loop].v, sub_F[idx_sub].v, D);

            // 2. Edge insertion
            decode_matching(idx_sub, n - 2, sub_mate);
            full_mate[0] = static_cast<uint8_t>(u);
            full_mate[u] = 0;
            int np = 0;
            for (int k = 0; k < n - 2; ++k) {
                int m = sub_mate[k];
                if (k < m) {
                    uint8_t la = lift[k];
                    uint8_t lb = lift[m];
                    full_mate[la] = lb;
                    full_mate[lb] = la;
                    pair_a[np] = la;
                    pair_b[np] = lb;
                    ++np;
                }
            }
            for (int p = 0; p < half_sub; ++p) {
                uint8_t la = pair_a[p];
                uint8_t lb = pair_b[p];

                full_mate[0] = la;
                full_mate[la] = 0;
                full_mate[u] = lb;
                full_mate[lb] = u;
                uint32_t oid1 = tbl.matching_to_orb[encode_matching(full_mate, n)];
                mpz_add(out_orb[oid1].v, out_orb[oid1].v, sub_F[idx_sub].v);

                full_mate[0] = lb;
                full_mate[lb] = 0;
                full_mate[u] = la;
                full_mate[la] = u;
                uint32_t oid2 = tbl.matching_to_orb[encode_matching(full_mate, n)];
                mpz_add(out_orb[oid2].v, out_orb[oid2].v, sub_F[idx_sub].v);

                full_mate[0] = static_cast<uint8_t>(u);
                full_mate[u] = 0;
                full_mate[la] = lb;
                full_mate[lb] = la;
            }
        }
    }
}

// Exact rational symmetry + fraction-free Bareiss LDL^T PSD check with diagonal pivoting
static void bareiss_psd_check_matrix(
    int n,
    const std::vector<BigQ>& Z_flat,
    const std::string& block_name
) {
    if (n <= 0 || static_cast<int>(Z_flat.size()) != n * n) {
        throw std::runtime_error("Block " + block_name + ": invalid matrix dimensions");
    }
    // 1. Exact symmetry check
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (mpq_cmp(Z_flat[i * n + j].v, Z_flat[j * n + i].v) != 0) {
                throw std::runtime_error(
                    "Block " + block_name + ": Z matrix asymmetric at (" +
                    std::to_string(i) + "," + std::to_string(j) + ")"
                );
            }
        }
    }

    // 2. Clear common positive denominator to obtain exact symmetric integer matrix A
    BigZ lcm_den(1);
    for (int i = 0; i < n * n; ++i) {
        mpz_lcm(lcm_den.v, lcm_den.v, mpq_denref(Z_flat[i].v));
    }
    if (mpz_sgn(lcm_den.v) <= 0) {
        throw std::runtime_error("Block " + block_name + ": non-positive LCM denominator");
    }

    std::vector<BigZ> A(static_cast<size_t>(n) * n);
    BigZ quot;
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            const mpq_t& q = Z_flat[i * n + j].v;
            mpz_divexact(quot.v, lcm_den.v, mpq_denref(q));
            mpz_mul(A[i * n + j].v, mpq_numref(q), quot.v);
            if (i != j) {
                mpz_set(A[j * n + i].v, A[i * n + j].v);
            }
        }
    }

    // 3. Fraction-free Bareiss LDL^T with diagonal pivoting
    BigZ prev_d(1);
    BigZ prod1, prod2, diff, rem;
    for (int k = 0; k < n; ++k) {
        int best_piv = -1;
        size_t best_bits = 0;
        for (int i = k; i < n; ++i) {
            int s = mpz_sgn(A[i * n + i].v);
            if (s < 0) {
                throw std::runtime_error(
                    "Block " + block_name + ": negative diagonal pivot at step " +
                    std::to_string(k) + " (row " + std::to_string(i) + ") -> NOT PSD"
                );
            }
            if (s > 0) {
                size_t bits = mpz_sizeinbase(A[i * n + i].v, 2);
                if (best_piv == -1 || bits < best_bits) {
                    best_piv = i;
                    best_bits = bits;
                }
            }
        }

        if (best_piv == -1) {
            // All remaining diagonals are 0; verify all remaining off-diagonals are strictly 0
            for (int i = k; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    if (mpz_sgn(A[i * n + j].v) != 0) {
                        throw std::runtime_error(
                            "Block " + block_name + ": nonzero off-diagonal (" +
                            std::to_string(i) + "," + std::to_string(j) +
                            ") with zero diagonals at step " + std::to_string(k) + " -> NOT PSD"
                        );
                    }
                }
            }
            break;
        }

        if (best_piv != k) {
            // Swap rows k and best_piv, then cols k and best_piv
            for (int j = k; j < n; ++j) {
                mpz_swap(A[k * n + j].v, A[best_piv * n + j].v);
            }
            for (int i = k; i < n; ++i) {
                mpz_swap(A[i * n + k].v, A[i * n + best_piv].v);
            }
        }

        const mpz_t& dk = A[k * n + k].v;
        for (int i = k + 1; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                mpz_mul(prod1.v, dk, A[i * n + j].v);
                mpz_mul(prod2.v, A[i * n + k].v, A[j * n + k].v);
                mpz_sub(diff.v, prod1.v, prod2.v);
                mpz_tdiv_qr(A[i * n + j].v, rem.v, diff.v, prev_d.v);
                if (mpz_sgn(rem.v) != 0) {
                    throw std::runtime_error(
                        "Block " + block_name + ": Bareiss exact division failed at step " +
                        std::to_string(k)
                    );
                }
                if (i != j) {
                    mpz_set(A[j * n + i].v, A[i * n + j].v);
                }
            }
        }
        mpz_set(prev_d.v, dk);
    }
}

struct OpTerm {
    BigQ coeff;
    int length = 0;
    std::vector<std::pair<int, int>> internal_pairs;
    std::vector<int> free_positions;
};

struct BrauerTerm {
    BigQ coeff;
    std::vector<std::pair<int, int>> pairs;
};

// Compute G = P^T P in exact rational arithmetic
static std::vector<std::pair<std::vector<std::pair<int, int>>, BigQ>> compute_brauer_gram(
    int rank,
    unsigned long D,
    const std::vector<BrauerTerm>& P_terms,
    const std::string& block_name
) {
    if (rank == 0) {
        std::vector<std::pair<std::vector<std::pair<int, int>>, BigQ>> res(1);
        mpq_set_ui(res[0].second.v, 1, 1);
        return res;
    }
    if (P_terms.empty()) {
        // Default identity: (0, rank), (1, rank+1), ..., (rank-1, 2*rank-1)
        std::vector<std::pair<std::vector<std::pair<int, int>>, BigQ>> res(1);
        for (int i = 0; i < rank; ++i) {
            res[0].first.emplace_back(i, rank + i);
        }
        mpq_set_ui(res[0].second.v, 1, 1);
        return res;
    }

    int two_r = 2 * rank;
    // Validate every matching in P_terms
    std::vector<std::vector<int>> adjs(P_terms.size(), std::vector<int>(two_r, -1));
    for (size_t idx = 0; idx < P_terms.size(); ++idx) {
        if (static_cast<int>(P_terms[idx].pairs.size()) != rank) {
            throw std::runtime_error("Block " + block_name + ": brauer_P pairing wrong size");
        }
        for (const auto& pr : P_terms[idx].pairs) {
            int a = pr.first;
            int b = pr.second;
            if (a < 0 || a >= two_r || b < 0 || b >= two_r || a == b) {
                throw std::runtime_error("Block " + block_name + ": brauer_P vertex out of range");
            }
            if (adjs[idx][a] != -1 || adjs[idx][b] != -1) {
                throw std::runtime_error("Block " + block_name + ": brauer_P vertex duplicated");
            }
            adjs[idx][a] = b;
            adjs[idx][b] = a;
        }
    }

    // Map canonical sorted pairs key (packed into string/u64) -> BigQ
    std::unordered_map<uint64_t, BigQ> acc;
    std::unordered_map<uint64_t, std::vector<std::pair<int, int>>> key_to_pairs;
    BigQ prod, dpow_q;
    BigZ dpow_z;

    for (size_t i1 = 0; i1 < P_terms.size(); ++i1) {
        const auto& adj1 = adjs[i1];
        for (size_t i2 = 0; i2 < P_terms.size(); ++i2) {
            const auto& adj2 = adjs[i2];
            uint32_t vis_ext = 0;
            uint32_t vis_int1 = 0;
            uint32_t vis_int2 = 0;
            std::vector<std::pair<int, int>> pairs;
            pairs.reserve(rank);

            for (int ext = 0; ext < two_r; ++ext) {
                if ((vis_ext >> ext) & 1u) continue;
                int side = (ext < rank) ? 1 : 2;
                int cur = (ext < rank) ? (ext + rank) : ext;
                while (true) {
                    int nxt = (side == 1) ? adj1[cur] : adj2[cur];
                    if (nxt >= rank) {
                        int other_ext = (side == 1) ? (nxt - rank) : nxt;
                        vis_ext |= (1u << ext) | (1u << other_ext);
                        int lo = std::min(ext, other_ext);
                        int hi = std::max(ext, other_ext);
                        pairs.emplace_back(lo, hi);
                        break;
                    } else {
                        if (side == 1) vis_int1 |= (1u << nxt);
                        else vis_int2 |= (1u << nxt);
                        side = (side == 1) ? 2 : 1;
                        cur = nxt;
                        if (side == 1) vis_int1 |= (1u << cur);
                        else vis_int2 |= (1u << cur);
                    }
                }
            }

            // Count internal closed loops among 0..rank-1
            unsigned long loops = 0;
            for (int side_start = 1; side_start <= 2; ++side_start) {
                for (int v = 0; v < rank; ++v) {
                    uint32_t& vis_ref = (side_start == 1) ? vis_int1 : vis_int2;
                    if ((vis_ref >> v) & 1u) continue;
                    ++loops;
                    int cs = side_start;
                    int cv = v;
                    while (true) {
                        uint32_t& vr = (cs == 1) ? vis_int1 : vis_int2;
                        if ((vr >> cv) & 1u) break;
                        vr |= (1u << cv);
                        cv = (cs == 1) ? adj1[cv] : adj2[cv];
                        vr |= (1u << cv);
                        cs = (cs == 1) ? 2 : 1;
                    }
                }
            }

            std::sort(pairs.begin(), pairs.end());
            uint64_t key = 0;
            for (const auto& pr : pairs) {
                key = (key << 8) | (static_cast<uint64_t>(pr.first) << 4) | static_cast<uint64_t>(pr.second);
            }

            mpq_mul(prod.v, P_terms[i1].coeff.v, P_terms[i2].coeff.v);
            mpz_ui_pow_ui(dpow_z.v, D, loops);
            mpq_set_z(dpow_q.v, dpow_z.v);
            mpq_mul(prod.v, prod.v, dpow_q.v);

            auto it = acc.find(key);
            if (it == acc.end()) {
                acc.emplace(key, prod);
                key_to_pairs.emplace(key, std::move(pairs));
            } else {
                mpq_add(it->second.v, it->second.v, prod.v);
            }
        }
    }

    std::vector<std::pair<std::vector<std::pair<int, int>>, BigQ>> result;
    for (auto& kv : acc) {
        if (mpq_sgn(kv.second.v) != 0) {
            result.emplace_back(std::move(key_to_pairs[kv.first]), std::move(kv.second));
        }
    }
    return result;
}

static inline int count_loops_direct(const uint8_t* mate1, const uint8_t* mate2, int n) {
    uint32_t vis = 0;
    int loops = 0;
    for (int i = 0; i < n; ++i) {
        if ((vis >> i) & 1u) continue;
        ++loops;
        int cur = i;
        while (!((vis >> cur) & 1u)) {
            vis |= (1u << cur);
            cur = mate1[cur];
            vis |= (1u << cur);
            cur = mate2[cur];
        }
    }
    return loops;
}

// Binary stream reader for compact protocol from Python
struct BufReader {
    const char* p;
    const char* end;
    BufReader(const char* data, size_t len) : p(data), end(data + len) {}

    uint32_t read_u32() {
        if (static_cast<size_t>(end - p) < 4) {
            throw std::runtime_error("Unexpected EOF reading u32");
        }
        uint32_t val;
        std::memcpy(&val, p, 4);
        p += 4;
        return val;
    }

    int32_t read_i32() {
        uint32_t u = read_u32();
        int32_t s;
        std::memcpy(&s, &u, 4);
        return s;
    }

    std::string read_str() {
        uint32_t len = read_u32();
        if (static_cast<size_t>(end - p) < len) {
            throw std::runtime_error("Unexpected EOF reading string");
        }
        std::string s(p, len);
        p += len;
        return s;
    }
};

// Accumulate exact rational into map: key -> BigQ
static void add_mpq_map(std::unordered_map<std::string, BigQ>& m, const std::string& k, const mpq_t val) {
    if (mpq_sgn(val) == 0) return;
    auto it = m.find(k);
    if (it == m.end()) {
        BigQ q;
        mpq_set(q.v, val);
        m.emplace(k, std::move(q));
    } else {
        mpq_add(it->second.v, it->second.v, val);
    }
}

static std::string make_monomial_key(const std::string& slot_key, const std::string& orb) {
    // slot_key is either "" (const_1), "V:<var>" (box_var), or "T:<deg>" (poly_t_pow)
    // Return canonical key string for Python to assemble polynomial
    return slot_key + "|" + orb;
}

static std::string eval_cert_core_impl(const char* req_data, size_t req_len) {
    BufReader rd(req_data, req_len);
    uint32_t D = rd.read_u32();
    uint32_t L_max = rd.read_u32();
    uint32_t max_loop_L = rd.read_u32();
    uint32_t n_blocks = rd.read_u32();
    uint32_t n_loops = rd.read_u32();

    if (D < 3) throw std::runtime_error("D < 3");
    if (L_max < 2 || L_max > 16 || (L_max % 2) != 0) {
        throw std::runtime_error("Unsupported L_max: " + std::to_string(L_max));
    }
    if (max_loop_L < 1 || (max_loop_L % 2) != 1 || max_loop_L + 3 > L_max) {
        throw std::runtime_error("Invalid max_loop_L: " + std::to_string(max_loop_L));
    }
    if (D < (max_loop_L + 1) / 2) {
        throw std::runtime_error(
            "Finite-D gauge violation: D=" + std::to_string(D) +
            " < m_loop=" + std::to_string((max_loop_L + 1) / 2)
        );
    }

    // Slot storage for contraction orbits: slot_key -> [L -> (canon_u64 -> BigQ)]
    struct SlotBucket {
        BigQ const_term;
        std::unordered_map<uint64_t, BigQ> by_L[17];
    };
    std::unordered_map<std::string, SlotBucket> slot_buckets;

    // 1. Process every PSD block
    for (uint32_t bi = 0; bi < n_blocks; ++bi) {
        std::string bname = rd.read_str();
        uint32_t rank = rd.read_u32();
        uint32_t n_slot_terms = rd.read_u32();
        std::vector<std::pair<std::string, BigQ>> slot_terms(n_slot_terms);
        for (uint32_t si = 0; si < n_slot_terms; ++si) {
            slot_terms[si].first = rd.read_str();
            parse_mpq_strict(slot_terms[si].second.v, rd.read_str());
        }

        // Brauer P
        uint32_t n_P = rd.read_u32();
        std::vector<BrauerTerm> P_terms(n_P);
        for (uint32_t pi = 0; pi < n_P; ++pi) {
            parse_mpq_strict(P_terms[pi].coeff.v, rd.read_str());
            uint32_t np = rd.read_u32();
            P_terms[pi].pairs.resize(np);
            for (uint32_t k = 0; k < np; ++k) {
                int a = rd.read_i32();
                int b = rd.read_i32();
                P_terms[pi].pairs[k] = {a, b};
            }
        }

        // Basis ops
        uint32_t n_ops = rd.read_u32();
        std::vector<std::vector<OpTerm>> ops(n_ops);
        for (uint32_t oi = 0; oi < n_ops; ++oi) {
            uint32_t nt = rd.read_u32();
            ops[oi].resize(nt);
            for (uint32_t ti = 0; ti < nt; ++ti) {
                OpTerm& t = ops[oi][ti];
                parse_mpq_strict(t.coeff.v, rd.read_str());
                t.length = rd.read_i32();
                uint32_t n_int = rd.read_u32();
                t.internal_pairs.resize(n_int);
                for (uint32_t k = 0; k < n_int; ++k) {
                    int a = rd.read_i32();
                    int b = rd.read_i32();
                    t.internal_pairs[k] = {a, b};
                }
                uint32_t n_free = rd.read_u32();
                if (n_free != rank) {
                    throw std::runtime_error("Block " + bname + ": free_positions len != rank");
                }
                t.free_positions.resize(n_free);
                for (uint32_t k = 0; k < n_free; ++k) {
                    t.free_positions[k] = rd.read_i32();
                }
                // Validate partition of 0..t.length-1
                if (t.length < static_cast<int>(rank) || ((t.length - static_cast<int>(rank)) % 2) != 0) {
                    throw std::runtime_error("Block " + bname + ": invalid op term length");
                }
                if (static_cast<int>(n_int) != (t.length - static_cast<int>(rank)) / 2) {
                    throw std::runtime_error("Block " + bname + ": internal_pairs count mismatch");
                }
                uint32_t used = 0;
                for (int fp : t.free_positions) {
                    if (fp < 0 || fp >= t.length || ((used >> fp) & 1u)) {
                        throw std::runtime_error("Block " + bname + ": invalid free_position");
                    }
                    used |= (1u << fp);
                }
                for (const auto& ip : t.internal_pairs) {
                    if (ip.first < 0 || ip.first >= t.length || ip.second < 0 || ip.second >= t.length ||
                        ip.first == ip.second || ((used >> ip.first) & 1u) || ((used >> ip.second) & 1u)) {
                        throw std::runtime_error("Block " + bname + ": invalid internal_pair");
                    }
                    used |= (1u << ip.first) | (1u << ip.second);
                }
                if (used != ((1u << t.length) - 1u)) {
                    throw std::runtime_error("Block " + bname + ": op term does not partition positions");
                }
            }
        }

        // Z matrix (n_ops x n_ops)
        std::vector<BigQ> Z_flat(static_cast<size_t>(n_ops) * n_ops);
        for (uint32_t i = 0; i < n_ops * n_ops; ++i) {
            parse_mpq_strict(Z_flat[i].v, rd.read_str());
        }

        // Exact symmetry + fraction-free Bareiss PSD check
        bareiss_psd_check_matrix(static_cast<int>(n_ops), Z_flat, bname);

        // Compute G = P^T P
        auto G = compute_brauer_gram(static_cast<int>(rank), D, P_terms, bname);
        if (G.empty()) continue;

        // Clear denominators within block for pure mpz_t contraction accumulation
        BigZ den_Z(1);
        for (const auto& q : Z_flat) mpz_lcm(den_Z.v, den_Z.v, mpq_denref(q.v));
        BigZ den_ops(1);
        for (const auto& op : ops) {
            for (const auto& t : op) mpz_lcm(den_ops.v, den_ops.v, mpq_denref(t.coeff.v));
        }
        BigZ den_G(1);
        for (const auto& g : G) mpz_lcm(den_G.v, den_G.v, mpq_denref(g.second.v));

        std::vector<BigZ> Z_int(Z_flat.size());
        BigZ tmp_q;
        for (size_t i = 0; i < Z_flat.size(); ++i) {
            mpz_divexact(tmp_q.v, den_Z.v, mpq_denref(Z_flat[i].v));
            mpz_mul(Z_int[i].v, mpq_numref(Z_flat[i].v), tmp_q.v);
        }

        std::vector<std::vector<BigZ>> ops_int(n_ops);
        for (uint32_t oi = 0; oi < n_ops; ++oi) {
            ops_int[oi].resize(ops[oi].size());
            for (size_t ti = 0; ti < ops[oi].size(); ++ti) {
                mpz_divexact(tmp_q.v, den_ops.v, mpq_denref(ops[oi][ti].coeff.v));
                mpz_mul(ops_int[oi][ti].v, mpq_numref(ops[oi][ti].coeff.v), tmp_q.v);
            }
        }

        std::vector<BigZ> G_int(G.size());
        for (size_t gi = 0; gi < G.size(); ++gi) {
            mpz_divexact(tmp_q.v, den_G.v, mpq_denref(G[gi].second.v));
            mpz_mul(G_int[gi].v, mpq_numref(G[gi].second.v), tmp_q.v);
        }

        // Accumulate block contraction weights in pure mpz_t
        BigZ block_const(0);
        std::unordered_map<uint64_t, BigZ> block_W[17];
        BigZ w0, w1, wg;
        uint8_t mate[16];
        int ext_pos[16];

        for (uint32_t i = 0; i < n_ops; ++i) {
            for (uint32_t j = 0; j < n_ops; ++j) {
                const BigZ& zij = Z_int[i * n_ops + j];
                if (mpz_sgn(zij.v) == 0) continue;
                for (size_t t1 = 0; t1 < ops[i].size(); ++t1) {
                    const OpTerm& ot1 = ops[i][t1];
                    mpz_mul(w0.v, zij.v, ops_int[i][t1].v);
                    if (mpz_sgn(w0.v) == 0) continue;
                    int L1 = ot1.length;
                    for (size_t t2 = 0; t2 < ops[j].size(); ++t2) {
                        const OpTerm& ot2 = ops[j][t2];
                        int L2 = ot2.length;
                        int Ltot = L1 + L2;
                        if (Ltot > static_cast<int>(L_max)) {
                            throw std::runtime_error(
                                "Block " + bname + ": contraction length " + std::to_string(Ltot) +
                                " exceeds L_max=" + std::to_string(L_max)
                            );
                        }
                        mpz_mul(w1.v, w0.v, ops_int[j][t2].v);
                        if (mpz_sgn(w1.v) == 0) continue;

                        if (Ltot == 0) {
                            for (size_t gi = 0; gi < G.size(); ++gi) {
                                mpz_addmul(block_const.v, w1.v, G_int[gi].v);
                            }
                            continue;
                        }

                        // Fill internal pairs of O_i^\dagger (reversed) and O_j
                        for (const auto& ip : ot1.internal_pairs) {
                            uint8_t a = static_cast<uint8_t>(L1 - 1 - ip.first);
                            uint8_t b = static_cast<uint8_t>(L1 - 1 - ip.second);
                            mate[a] = b;
                            mate[b] = a;
                        }
                        for (const auto& ip : ot2.internal_pairs) {
                            uint8_t a = static_cast<uint8_t>(L1 + ip.first);
                            uint8_t b = static_cast<uint8_t>(L1 + ip.second);
                            mate[a] = b;
                            mate[b] = a;
                        }
                        for (uint32_t r = 0; r < rank; ++r) {
                            ext_pos[r] = L1 - 1 - ot1.free_positions[r];
                            ext_pos[rank + r] = L1 + ot2.free_positions[r];
                        }

                        for (size_t gi = 0; gi < G.size(); ++gi) {
                            for (const auto& gp : G[gi].first) {
                                uint8_t a = static_cast<uint8_t>(ext_pos[gp.first]);
                                uint8_t b = static_cast<uint8_t>(ext_pos[gp.second]);
                                mate[a] = b;
                                mate[b] = a;
                            }
                            uint64_t ck = canon_orbit_u64(mate, Ltot);
                            mpz_mul(wg.v, w1.v, G_int[gi].v);
                            auto it = block_W[Ltot].find(ck);
                            if (it == block_W[Ltot].end()) {
                                block_W[Ltot].emplace(ck, wg);
                            } else {
                                mpz_add(it->second.v, it->second.v, wg.v);
                            }
                        }
                    }
                }
            }
        }

        // Convert block integer totals back to BigQ and add into each weight slot
        BigZ block_den;
        mpz_mul(block_den.v, den_ops.v, den_ops.v);
        mpz_mul(block_den.v, block_den.v, den_Z.v);
        mpz_mul(block_den.v, block_den.v, den_G.v);

        BigQ qval, qscaled;
        if (mpz_sgn(block_const.v) != 0) {
            mpq_set_num(qval.v, block_const.v);
            mpq_set_den(qval.v, block_den.v);
            mpq_canonicalize(qval.v);
            for (const auto& st : slot_terms) {
                mpq_mul(qscaled.v, qval.v, st.second.v);
                mpq_add(slot_buckets[st.first].const_term.v, slot_buckets[st.first].const_term.v, qscaled.v);
            }
        }

        for (int Ltot = 2; Ltot <= static_cast<int>(L_max); Ltot += 2) {
            for (const auto& kv : block_W[Ltot]) {
                if (mpz_sgn(kv.second.v) == 0) continue;
                mpq_set_num(qval.v, kv.second.v);
                mpq_set_den(qval.v, block_den.v);
                mpq_canonicalize(qval.v);
                for (const auto& st : slot_terms) {
                    mpq_mul(qscaled.v, qval.v, st.second.v);
                    auto& dst_map = slot_buckets[st.first].by_L[Ltot];
                    auto it = dst_map.find(kv.first);
                    if (it == dst_map.end()) {
                        dst_map.emplace(kv.first, qscaled);
                    } else {
                        mpq_add(it->second.v, it->second.v, qscaled.v);
                    }
                }
            }
        }
    }

    // 2. Apply exact recursive peeling transform Phi_D for each (slot, L)
    std::unordered_map<std::string, BigQ> out_coeffs;
    out_coeffs.reserve(100000);

    for (auto& skv : slot_buckets) {
        const std::string& slot_key = skv.first;
        SlotBucket& bucket = skv.second;
        if (mpq_sgn(bucket.const_term.v) != 0) {
            add_mpq_map(out_coeffs, make_monomial_key(slot_key, ""), bucket.const_term.v);
        }
        for (int Ltot = 2; Ltot <= static_cast<int>(L_max); Ltot += 2) {
            const auto& cmap = bucket.by_L[Ltot];
            if (cmap.empty()) continue;

            // Common denominator for this (slot, Ltot)
            BigZ lcm_d(1);
            for (const auto& kv : cmap) {
                if (mpq_sgn(kv.second.v) == 0) continue;
                mpz_lcm(lcm_d.v, lcm_d.v, mpq_denref(kv.second.v));
            }

            std::vector<std::pair<uint32_t, BigZ>> sparse_W;
            sparse_W.reserve(cmap.size());
            uint8_t mate[16];
            BigZ tmp_q, tmp_int;
            for (const auto& kv : cmap) {
                if (mpq_sgn(kv.second.v) == 0) continue;
                unpack_u64_to_mate(kv.first, Ltot, mate);
                uint32_t c_idx = encode_matching(mate, Ltot);
                mpz_divexact(tmp_q.v, lcm_d.v, mpq_denref(kv.second.v));
                mpz_mul(tmp_int.v, mpq_numref(kv.second.v), tmp_q.v);
                sparse_W.emplace_back(c_idx, tmp_int);
            }

            std::vector<BigZ> orb_sums;
            peel_sparse_to_orbits(Ltot, sparse_W, D, orb_sums);

            const OrbitTable& tbl = G_ORBITS[Ltot];
            BigQ qres;
            for (size_t oid = 0; oid < orb_sums.size(); ++oid) {
                if (mpz_sgn(orb_sums[oid].v) == 0) continue;
                mpq_set_num(qres.v, orb_sums[oid].v);
                mpq_set_den(qres.v, lcm_d.v);
                mpq_canonicalize(qres.v);
                add_mpq_map(out_coeffs, make_monomial_key(slot_key, tbl.orb_strs[oid]), qres.v);
            }
        }
    }

    // 3. Process exact covariant Schwinger-Dyson loop equations Eq. (4)
    // Group LHS orbital contributions by (slot_key, L_eq) in BigQ to minimize string allocations
    struct LoopSlotAcc {
        std::unordered_map<uint64_t, BigQ> lhs_by_L[17];
    };
    std::unordered_map<std::string, LoopSlotAcc> loop_lhs_acc;

    BigQ lam, neg_lam;
    uint8_t q_pairs_a[10];
    uint8_t q_pairs_b[10];
    uint8_t mate_lhs[16];

    for (uint32_t li = 0; li < n_loops; ++li) {
        uint32_t L = rd.read_u32();
        if (L < 1 || (L % 2) != 1 || L > max_loop_L) {
            throw std::runtime_error("Loop multiplier invalid L: " + std::to_string(L));
        }
        if (D < (L + 1) / 2) {
            throw std::runtime_error("Loop multiplier violates finite-D gauge bound");
        }
        uint32_t m_pairs = (L + 1) / 2;
        uint32_t np = rd.read_u32();
        if (np != m_pairs) {
            throw std::runtime_error("Loop multiplier q pairing wrong length");
        }
        uint32_t used_q = 0;
        for (uint32_t k = 0; k < m_pairs; ++k) {
            int a = rd.read_i32();
            int b = rd.read_i32();
            if (a < 0 || a > static_cast<int>(L) || b < 0 || b > static_cast<int>(L) || a == b) {
                throw std::runtime_error("Loop multiplier q vertex out of range");
            }
            if (((used_q >> a) & 1u) || ((used_q >> b) & 1u)) {
                throw std::runtime_error("Loop multiplier q vertex duplicated");
            }
            used_q |= (1u << a) | (1u << b);
            q_pairs_a[k] = static_cast<uint8_t>(a);
            q_pairs_b[k] = static_cast<uint8_t>(b);
        }
        std::string slot_key = rd.read_str();
        parse_mpq_strict(lam.v, rd.read_str());
        if (mpq_sgn(lam.v) == 0) continue;

        int L_lhs = static_cast<int>(L) + 3;
        auto& lhs_map = loop_lhs_acc[slot_key].lhs_by_L[L_lhs];

        // 3 LHS terms: (sgn, wL, u, v)
        const int specs[3][4] = {
            {1, static_cast<int>(L), static_cast<int>(L) + 1, static_cast<int>(L) + 2},
            {1, static_cast<int>(L) + 2, static_cast<int>(L), static_cast<int>(L) + 1},
            {-2, static_cast<int>(L) + 1, static_cast<int>(L), static_cast<int>(L) + 2}
        };

        BigQ term_D, term_1;
        for (int s = 0; s < 3; ++s) {
            long sgn = specs[s][0];
            uint8_t wL = static_cast<uint8_t>(specs[s][1]);
            uint8_t u = static_cast<uint8_t>(specs[s][2]);
            uint8_t v = static_cast<uint8_t>(specs[s][3]);

            mpq_set_si(term_D.v, sgn * static_cast<long>(D), 1);
            mpq_mul(term_D.v, term_D.v, lam.v);
            mpq_set_si(term_1.v, sgn, 1);
            mpq_mul(term_1.v, term_1.v, lam.v);

            uint8_t qa_t[10];
            uint8_t qb_t[10];
            for (uint32_t k = 0; k < m_pairs; ++k) {
                uint8_t a = (q_pairs_a[k] == L) ? wL : q_pairs_a[k];
                uint8_t b = (q_pairs_b[k] == L) ? wL : q_pairs_b[k];
                qa_t[k] = a;
                qb_t[k] = b;
                mate_lhs[a] = b;
                mate_lhs[b] = a;
            }
            // Loop creation: add pair (u, v)
            mate_lhs[u] = v;
            mate_lhs[v] = u;
            uint64_t ck_loop = canon_orbit_u64(mate_lhs, L_lhs);
            auto it_l = lhs_map.find(ck_loop);
            if (it_l == lhs_map.end()) lhs_map.emplace(ck_loop, term_D);
            else mpq_add(it_l->second.v, it_l->second.v, term_D.v);

            // Edge insertion: replace (a, b) with (a, u),(b, v) and (a, v),(b, u)
            for (uint32_t k = 0; k < m_pairs; ++k) {
                uint8_t a = qa_t[k];
                uint8_t b = qb_t[k];

                mate_lhs[a] = u; mate_lhs[u] = a;
                mate_lhs[b] = v; mate_lhs[v] = b;
                uint64_t ck1 = canon_orbit_u64(mate_lhs, L_lhs);
                auto it1 = lhs_map.find(ck1);
                if (it1 == lhs_map.end()) lhs_map.emplace(ck1, term_1);
                else mpq_add(it1->second.v, it1->second.v, term_1.v);

                mate_lhs[a] = v; mate_lhs[v] = a;
                mate_lhs[b] = u; mate_lhs[u] = b;
                uint64_t ck2 = canon_orbit_u64(mate_lhs, L_lhs);
                auto it2 = lhs_map.find(ck2);
                if (it2 == lhs_map.end()) lhs_map.emplace(ck2, term_1);
                else mpq_add(it2->second.v, it2->second.v, term_1.v);

                // Restore
                mate_lhs[a] = b; mate_lhs[b] = a;
                mate_lhs[u] = v; mate_lhs[v] = u;
            }
        }

        // RHS: find partner p of L in q
        int p_partner = -1;
        for (uint32_t k = 0; k < m_pairs; ++k) {
            if (q_pairs_a[k] == L) { p_partner = q_pairs_b[k]; break; }
            if (q_pairs_b[k] == L) { p_partner = q_pairs_a[k]; break; }
        }
        if (p_partner >= 0 && (p_partner % 2) == 0) {
            int len_l = p_partner;
            int len_r = static_cast<int>(L) - 1 - p_partner;
            bool ok_split = true;
            uint8_t mate_l[16];
            uint8_t mate_r[16];
            for (uint32_t k = 0; k < m_pairs; ++k) {
                uint8_t a = q_pairs_a[k];
                uint8_t b = q_pairs_b[k];
                if (a == L || b == L) continue;
                if (a < p_partner && b < p_partner) {
                    mate_l[a] = b;
                    mate_l[b] = a;
                } else if (a > p_partner && b > p_partner) {
                    uint8_t sa = static_cast<uint8_t>(a - p_partner - 1);
                    uint8_t sb = static_cast<uint8_t>(b - p_partner - 1);
                    mate_r[sa] = sb;
                    mate_r[sb] = sa;
                } else {
                    ok_split = false;
                    break;
                }
            }
            if (ok_split) {
                mpq_neg(neg_lam.v, lam.v);
                std::string ol = (len_l == 0) ? "" : orbit_u64_to_str(canon_orbit_u64(mate_l, len_l), len_l);
                std::string or_ = (len_r == 0) ? "" : orbit_u64_to_str(canon_orbit_u64(mate_r, len_r), len_r);
                std::string rhs_mon;
                if (ol.empty() && or_.empty()) {
                    rhs_mon = "";
                } else if (ol.empty()) {
                    rhs_mon = or_;
                } else if (or_.empty()) {
                    rhs_mon = ol;
                } else {
                    if (ol <= or_) rhs_mon = ol + "*" + or_;
                    else rhs_mon = or_ + "*" + ol;
                }
                add_mpq_map(out_coeffs, make_monomial_key(slot_key, rhs_mon), neg_lam.v);
            }
        }
    }

    // Merge loop LHS into out_coeffs
    for (const auto& skv : loop_lhs_acc) {
        const std::string& slot_key = skv.first;
        for (int L_lhs = 4; L_lhs <= static_cast<int>(L_max); L_lhs += 2) {
            for (const auto& kv : skv.second.lhs_by_L[L_lhs]) {
                if (mpq_sgn(kv.second.v) == 0) continue;
                std::string ostr = orbit_u64_to_str(kv.first, L_lhs);
                add_mpq_map(out_coeffs, make_monomial_key(slot_key, ostr), kv.second.v);
            }
        }
    }

    // Serialize nonzero entries as "key\tnum/den\n"
    std::ostringstream oss;
    for (const auto& kv : out_coeffs) {
        if (mpq_sgn(kv.second.v) == 0) continue;
        oss << kv.first << '\t' << mpq_to_str(kv.second.v) << '\n';
    }
    return oss.str();
}

// Uncached brute-force enumeration of ALL (L-1)!! matchings P for a single C
static std::string bruteforce_single_C_impl(int L, unsigned long D, const int* pairs_flat) {
    if (L < 2 || L > 16 || (L % 2) != 0) {
        throw std::runtime_error("Unsupported brute-force L");
    }
    uint8_t mate_C[16];
    uint32_t used = 0;
    for (int k = 0; k < L / 2; ++k) {
        int a = pairs_flat[2 * k];
        int b = pairs_flat[2 * k + 1];
        if (a < 0 || a >= L || b < 0 || b >= L || a == b || ((used >> a) & 1u) || ((used >> b) & 1u)) {
            throw std::runtime_error("Invalid matching C in bruteforce_single_C");
        }
        used |= (1u << a) | (1u << b);
        mate_C[a] = static_cast<uint8_t>(b);
        mate_C[b] = static_cast<uint8_t>(a);
    }

    BigZ dpow[17];
    for (int k = 0; k <= L / 2; ++k) {
        mpz_ui_pow_ui(dpow[k].v, D, static_cast<unsigned long>(k));
    }

    std::unordered_map<uint64_t, BigZ> orb_acc;
    uint32_t total = DFACT[L];
    uint8_t mate_P[16];
    for (uint32_t idx = 0; idx < total; ++idx) {
        decode_matching(idx, L, mate_P);
        int lp = count_loops_direct(mate_C, mate_P, L);
        uint64_t ck = canon_orbit_u64(mate_P, L);
        auto it = orb_acc.find(ck);
        if (it == orb_acc.end()) {
            orb_acc.emplace(ck, dpow[lp]);
        } else {
            mpz_add(it->second.v, it->second.v, dpow[lp].v);
        }
    }

    // Also compute via peeling transform and verify literal 0 difference inside C++?
    // No: return the brute-force map directly so Python independently compares it!
    std::ostringstream oss;
    for (const auto& kv : orb_acc) {
        char* s = mpz_get_str(nullptr, 10, kv.second.v);
        oss << orbit_u64_to_str(kv.first, L) << '\t' << s << '\n';
        std::free(s);
    }
    return oss.str();
}

static std::string peel_single_C_impl(int L, unsigned long D, const int* pairs_flat) {
    uint8_t mate_C[16];
    for (int k = 0; k < L / 2; ++k) {
        int a = pairs_flat[2 * k];
        int b = pairs_flat[2 * k + 1];
        mate_C[a] = static_cast<uint8_t>(b);
        mate_C[b] = static_cast<uint8_t>(a);
    }
    uint64_t ck = canon_orbit_u64(mate_C, L);
    uint8_t mate_canon[16];
    unpack_u64_to_mate(ck, L, mate_canon);
    uint32_t c_idx = encode_matching(mate_canon, L);

    std::vector<std::pair<uint32_t, BigZ>> sw;
    sw.emplace_back(c_idx, BigZ(1));
    std::vector<BigZ> orb_sums;
    peel_sparse_to_orbits(L, sw, D, orb_sums);

    const OrbitTable& tbl = G_ORBITS[L];
    std::ostringstream oss;
    for (size_t oid = 0; oid < orb_sums.size(); ++oid) {
        if (mpz_sgn(orb_sums[oid].v) == 0) continue;
        char* s = mpz_get_str(nullptr, 10, orb_sums[oid].v);
        oss << tbl.orb_strs[oid] << '\t' << s << '\n';
        std::free(s);
    }
    return oss.str();
}

static void write_err(char* err_buf, size_t err_cap, const std::string& msg) {
    if (!err_buf || err_cap == 0) return;
    size_t n = std::min(msg.size(), err_cap - 1);
    std::memcpy(err_buf, msg.data(), n);
    err_buf[n] = '\0';
}

}  // namespace

extern "C" {

int cr_init_tables(int max_L, char* err_buf, size_t err_cap) {
    try {
        for (int L = 2; L <= max_L; L += 2) {
            ensure_orbit_table(L);
        }
        return 0;
    } catch (const std::exception& e) {
        write_err(err_buf, err_cap, e.what());
        return 1;
    }
}

int cr_eval_cert_core(
    const char* req_data,
    size_t req_len,
    char** out_str_ptr,
    char* err_buf,
    size_t err_cap
) {
    try {
        std::string res = eval_cert_core_impl(req_data, req_len);
        char* buf = static_cast<char*>(std::malloc(res.size() + 1));
        if (!buf) throw std::runtime_error("Out of memory allocating output buffer");
        std::memcpy(buf, res.data(), res.size());
        buf[res.size()] = '\0';
        *out_str_ptr = buf;
        return 0;
    } catch (const std::exception& e) {
        *out_str_ptr = nullptr;
        write_err(err_buf, err_cap, e.what());
        return 1;
    }
}

int cr_bruteforce_single_C(
    int L,
    unsigned long D,
    const int* pairs_flat,
    char** out_str_ptr,
    char* err_buf,
    size_t err_cap
) {
    try {
        std::string res = bruteforce_single_C_impl(L, D, pairs_flat);
        char* buf = static_cast<char*>(std::malloc(res.size() + 1));
        if (!buf) throw std::runtime_error("Out of memory");
        std::memcpy(buf, res.data(), res.size());
        buf[res.size()] = '\0';
        *out_str_ptr = buf;
        return 0;
    } catch (const std::exception& e) {
        *out_str_ptr = nullptr;
        write_err(err_buf, err_cap, e.what());
        return 1;
    }
}

int cr_peel_single_C(
    int L,
    unsigned long D,
    const int* pairs_flat,
    char** out_str_ptr,
    char* err_buf,
    size_t err_cap
) {
    try {
        std::string res = peel_single_C_impl(L, D, pairs_flat);
        char* buf = static_cast<char*>(std::malloc(res.size() + 1));
        if (!buf) throw std::runtime_error("Out of memory");
        std::memcpy(buf, res.data(), res.size());
        buf[res.size()] = '\0';
        *out_str_ptr = buf;
        return 0;
    } catch (const std::exception& e) {
        *out_str_ptr = nullptr;
        write_err(err_buf, err_cap, e.what());
        return 1;
    }
}

void cr_free_str(char* p) {
    if (p) std::free(p);
}

}  // extern "C"
