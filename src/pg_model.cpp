// SPDX-License-Identifier: GPL-3.0-or-later
#include "pg_model.hpp"
#include "parallel.hpp"

#include <algorithm>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/trigamma.hpp>
#include <boost/math/tools/minima.hpp>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <htslib/bgzf.h>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/stat.h>
#include <tuple>
#include <unistd.h>
#include <unordered_map>

namespace ns::pg {
namespace {

using std::runtime_error;
using std::string;
using std::vector;

constexpr std::array<const char*, N_SUB6> SUB6_NAMES = {"C>A", "C>G", "C>T", "T>A", "T>C", "T>G"};
constexpr std::array<const char*, N_SUB12> SUB12_NAMES = {
    "A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G"};
constexpr char NT_CHARS[5] = {'A', 'C', 'G', 'T', 'N'};

constexpr uint32_t SHA256_K[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u,
    0xab1c5ed5u, 0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu,
    0x9bdc06a7u, 0xc19bf174u, 0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu,
    0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau, 0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
    0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu,
    0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u, 0xa2bfe8a1u, 0xa81a664bu,
    0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u, 0x19a4c116u,
    0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u,
    0xc67178f2u};

inline uint32_t rotr32(uint32_t x, unsigned n) { return (x >> n) | (x << (32 - n)); }

double median_copy(vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return (n & 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

double quantile_sorted(const vector<double>& v, double q) {
    if (v.empty()) return 1.0;
    double idx = std::clamp(q, 0.0, 1.0) * double(v.size() - 1);
    size_t lo = size_t(std::floor(idx));
    size_t hi = std::min(v.size() - 1, lo + 1);
    double w = idx - double(lo);
    return v[lo] * (1.0 - w) + v[hi] * w;
}

string upper_ascii(std::string_view s) {
    string out(s);
    for (char& c : out) c = char(std::toupper(static_cast<unsigned char>(c)));
    return out;
}

} // namespace

Sha256::Sha256() {
    state_[0] = 0x6a09e667u;
    state_[1] = 0xbb67ae85u;
    state_[2] = 0x3c6ef372u;
    state_[3] = 0xa54ff53au;
    state_[4] = 0x510e527fu;
    state_[5] = 0x9b05688cu;
    state_[6] = 0x1f83d9abu;
    state_[7] = 0x5be0cd19u;
}

void Sha256::transform(const uint8_t block[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
        w[i] = (uint32_t(block[4 * i]) << 24) | (uint32_t(block[4 * i + 1]) << 16) |
               (uint32_t(block[4 * i + 2]) << 8) | uint32_t(block[4 * i + 3]);
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t s0 = rotr32(w[i - 15], 7) ^ rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3);
        uint32_t s1 = rotr32(w[i - 2], 17) ^ rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = state_[0], b = state_[1], c = state_[2], d = state_[3];
    uint32_t e = state_[4], f = state_[5], g = state_[6], h = state_[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + SHA256_K[i] + w[i];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }
    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
}

void Sha256::update(const void* data, size_t len) {
    const auto* p = static_cast<const uint8_t*>(data);
    bit_len_ += uint64_t(len) * 8ULL;
    while (len > 0) {
        size_t take = std::min(len, 64 - buf_len_);
        std::memcpy(buf_ + buf_len_, p, take);
        buf_len_ += take;
        p += take;
        len -= take;
        if (buf_len_ == 64) {
            transform(buf_);
            buf_len_ = 0;
        }
    }
}

string Sha256::hex() {
    uint8_t pad[64]{};
    pad[0] = 0x80u;
    uint64_t bits = bit_len_;
    size_t pad_len = (buf_len_ < 56) ? (56 - buf_len_) : (120 - buf_len_);
    update(pad, pad_len);
    uint8_t len_be[8];
    for (int i = 0; i < 8; ++i) len_be[7 - i] = uint8_t((bits >> (8 * i)) & 0xffu);
    update(len_be, 8);
    static constexpr char HEX[] = "0123456789abcdef";
    string out(64, '0');
    for (int i = 0; i < 8; ++i) {
        uint32_t v = state_[i];
        for (int j = 0; j < 8; ++j) out[8 * i + (7 - j)] = HEX[(v >> (4 * j)) & 0xfu];
    }
    return out;
}

string sha256_bytes(std::string_view s) {
    Sha256 h;
    h.update_str(s);
    return h.hex();
}

string sha256_file(const string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw runtime_error("cannot read file for checksum: " + path);
    Sha256 h;
    char buf[65536];
    while (f) {
        f.read(buf, sizeof(buf));
        std::streamsize n = f.gcount();
        if (n > 0) h.update(buf, size_t(n));
    }
    if (!f.eof()) throw runtime_error("I/O error checksumming file: " + path);
    return h.hex();
}

int base_to_nt(char c) {
    switch (c) {
    case 'A':
    case 'a':
        return 0;
    case 'C':
    case 'c':
        return 1;
    case 'G':
    case 'g':
        return 2;
    case 'T':
    case 't':
        return 3;
    default:
        return -1;
    }
}

char nt_to_base(int nt) { return (nt >= 0 && nt < 4) ? NT_CHARS[nt] : 'N'; }

int encode_subst12(int ref_nt, int alt_nt) {
    int k = 0;
    for (int r = 0; r < 4; ++r)
        for (int a = 0; a < 4; ++a)
            if (r != a) {
                if (r == ref_nt && a == alt_nt) return k;
                ++k;
            }
    return 0;
}

int encode_subst6(int ref_nt, int alt_nt) {
    int pr = ref_nt, pa = alt_nt;
    if (ref_nt == 0 || ref_nt == 2) {
        pr = 3 - ref_nt;
        pa = 3 - alt_nt;
    }
    if (pr == 1) return pa == 0 ? 0 : (pa == 2 ? 1 : 2);
    return pa == 0 ? 3 : (pa == 1 ? 4 : 5);
}

const char* subst6_name(int s6) {
    return (s6 >= 0 && s6 < N_SUB6) ? SUB6_NAMES[size_t(s6)] : "N>N";
}

const char* subst12_name(int s12) {
    return (s12 >= 0 && s12 < N_SUB12) ? SUB12_NAMES[size_t(s12)] : "N>N";
}

const char* tier_name(uint8_t tier) {
    switch (tier) {
    case TIER_CTX192:
        return "CTX192";
    case TIER_TRI96:
        return "TRINUC96";
    case TIER_SUB6:
        return "SUBST6";
    default:
        return "GLOBAL";
    }
}

int homopolymer_run(std::string_view seq, int64_t idx, char base) {
    int64_t n = int64_t(seq.size());
    int left = 0;
    for (int64_t k = idx; k >= 0 && seq[size_t(k)] == base; --k) ++left;
    int right = 0;
    for (int64_t k = idx + 1; k < n && seq[size_t(k)] == base; ++k) ++right;
    return left + right;
}

int encode_snv_ctx192(char left_base, int ref_nt, int alt_nt, char right_base, int hp_max,
                      int& out_sub6) {
    out_sub6 = encode_subst6(ref_nt, alt_nt);
    int l = base_to_nt(left_base);
    int r = base_to_nt(right_base);
    if (l < 0 || r < 0 || ref_nt < 0 || ref_nt >= 4 || alt_nt < 0 || alt_nt >= 4 ||
        ref_nt == alt_nt)
        return -1;
    if (ref_nt == 0 || ref_nt == 2) {
        int tmp = 3 - r;
        r = 3 - l;
        l = tmp;
    }
    return ((out_sub6 * 4 + l) * 4 + r) * 2 + (hp_max >= 4 ? 1 : 0);
}

string format_ctx_key(int ref_nt, int alt_nt, int ctx192, uint8_t tier) {
    int s6 = encode_subst6(ref_nt, alt_nt);
    if (ctx192 < 0) return string(subst6_name(s6)) + ":" + tier_name(tier);
    int hp = ctx192 & 1;
    int rem = ctx192 >> 1;
    int r = rem & 3;
    int l = (rem >> 2) & 3;
    char pyr_ref = (s6 < 3) ? 'C' : 'T';
    string tri = {nt_to_base(l), pyr_ref, nt_to_base(r)};
    return string(subst6_name(s6)) + "_" + tri + "_HP" + char('0' + hp) + ":" + tier_name(tier);
}

double phred_from_logp(double log_p) {
    if (!std::isfinite(log_p)) return log_p < 0.0 ? 100000.0 : 0.0;
    if (log_p >= 0.0) return 0.0;
    return std::min(100000.0, -10.0 * log_p / std::log(10.0));
}

double predictive_logp(int y_obs, double u_test, int64_t Y_bg, double U_bg, double a_c,
                       double b_c) {
    if (y_obs <= 0) return 0.0;
    if (!(u_test > 0.0) || !(a_c > 0.0) || !(b_c + U_bg > 0.0))
        return -std::numeric_limits<double>::infinity();
    const double alpha = a_c + double(Y_bg);
    const double beta = b_c + U_bg;
    const double denom = beta + u_test;
    const double p = u_test / denom;
    const double q = beta / denom;
    double tail = (p < 0.5) ? boost::math::ibeta(double(y_obs), alpha, p)
                            : boost::math::ibetac(alpha, double(y_obs), q);
    if (tail >= 1e-280) return std::log(std::min(1.0, tail));

    double yy = double(y_obs);
    double logmass = std::lgamma(yy + alpha) - std::lgamma(yy + 1.0) - std::lgamma(alpha) -
                     alpha * std::log1p(u_test / beta) - yy * std::log1p(beta / u_test);
    double sum = 1.0, term = 1.0;
    for (int iter = 0; iter < 5000 && term > 1e-15 * sum; ++iter) {
        term *= p * (yy + alpha) / (yy + 1.0);
        sum += term;
        yy += 1.0;
    }
    return std::min(0.0, logmass + std::log(sum));
}

double predictive_pgq(int y_obs, double u_test, int64_t Y_bg, double U_bg, double a_c, double b_c) {
    return phred_from_logp(predictive_logp(y_obs, u_test, Y_bg, U_bg, a_c, b_c));
}

constexpr int MAX_ZBIN_Y = 64;

struct FoldZBin {
    double cnt = 0.0;
    double ubar = 0.0;
    double v2 = 0.0;
    double y_cnt = 0.0;
    double ubar_y = 0.0;
    double v2_y = 0.0;
};

std::pair<double, double> fit_gamma_prior_mle_core(const int64_t* Y_tot, const double* U_tot,
                                                   size_t n, const FoldZBin* zbins, size_t n_zbins,
                                                   const int64_t* z_hist, double fallback_mu,
                                                   double fallback_a, double hint_log_a) {
    double sum_y = 0.0, sum_u = 0.0;
    size_t n_expl_valid = 0;
    std::array<int64_t, MAX_ZBIN_Y + 1> hist64{};
    vector<int64_t> big_y;
    vector<size_t> nz_idx;
    for (size_t j = 0; j < n; ++j) {
        double u = U_tot[j];
        if (u <= 0.0) continue;
        int64_t y = Y_tot[j];
        sum_y += double(y);
        sum_u += u;
        ++n_expl_valid;
        if (y > 0) {
            nz_idx.push_back(j);
            if (y <= MAX_ZBIN_Y)
                ++hist64[size_t(y)];
            else
                big_y.push_back(y);
        }
    }
    size_t n_valid = n_expl_valid;
    for (size_t z = 0; z < n_zbins; ++z) {
        if (zbins[z].cnt <= 0.0 || zbins[z].ubar <= 0.0) continue;
        n_valid += size_t(zbins[z].cnt);
        sum_u += zbins[z].cnt * zbins[z].ubar;
    }
    if (n_zbins > 0 && z_hist != nullptr) {
        for (int y = 1; y <= MAX_ZBIN_Y; ++y) {
            int64_t hy = z_hist[y];
            if (hy > 0) {
                hist64[size_t(y)] += hy;
                sum_y += double(y) * double(hy);
            }
        }
    }

    double safe_mu = std::clamp(fallback_mu, 1e-8, 5e-2);
    double safe_a = std::clamp(fallback_a, 0.03, 50.0);
    if (n_valid < 20 || sum_u <= 0.0) return {safe_a, safe_a / safe_mu};
    double mu_hat = std::clamp((sum_y + 0.5) / (sum_u + 0.5 / safe_mu), 1e-8, 5e-2);

    std::array<int64_t, MAX_ZBIN_Y> tail64{};
    int64_t run_tail = int64_t(big_y.size());
    for (int r = MAX_ZBIN_Y - 1; r >= 0; --r) {
        run_tail += hist64[size_t(r + 1)];
        tail64[size_t(r)] = run_tail;
    }
    // When all counts are zero, d/da [n*a*ln(a/mu) - a*sum ln(a/mu + u_j)] = sum [ln(1-t_j) + t_j] < 0
    // strictly for all a > 0, so the exact constrained MLE on [0.03, 50.0] is a = 0.03.
    if (run_tail == 0) return {0.03, 0.03 / mu_hat};
    int r_max = 0;
    while (r_max < MAX_ZBIN_Y && tail64[size_t(r_max)] > 0) ++r_max;

    vector<double> u_compact;
    const double* u_ptr = U_tot;
    if (n_expl_valid < n) {
        u_compact.reserve(n_expl_valid);
        for (size_t j = 0; j < n; ++j)
            if (U_tot[j] > 0.0) u_compact.push_back(U_tot[j]);
        u_ptr = u_compact.data();
    }

    // IEEE-754 1/16-octave (exponent + top 4 mantissa bits) 4th-order centered moment summary:
    // Within each bin, u_max / u_min <= 17/16 = 1.0625, so |u - ubar| / (b + ubar) < 1/32 and
    // the 4th-order Taylor expansion of ln(b + u), 1/(b + u), and 1/(b + u)^2 has < 6e-9 error
    // while reducing per-iteration log/division evaluations from O(n_valid) to ~15-35 bins.
    struct ExpMomentBin {
        double cnt = 0.0;
        double ubar = 0.0;
        double v2 = 0.0;
        double v3 = 0.0;
        double v4 = 0.0;
    };
    std::array<ExpMomentBin, 512> mbins{};
    size_t n_mbins = 0;
    bool use_mbins = false;
    if (n_zbins == 0 && n_expl_valid >= 64) {
        auto ubits48 = [](double u) -> uint32_t {
            uint64_t bits = 0;
            std::memcpy(&bits, &u, sizeof(double));
            return uint32_t(bits >> 48);
        };
        uint32_t kmin = ubits48(u_ptr[0]), kmax = kmin;
        for (size_t k = 1; k < n_expl_valid; ++k) {
            uint32_t kb = ubits48(u_ptr[k]);
            if (kb < kmin) kmin = kb;
            if (kb > kmax) kmax = kb;
        }
        if (kmax - kmin < 512u) {
            std::array<uint32_t, 512> bcnt{};
            std::array<double, 512> bsum{};
            for (size_t k = 0; k < n_expl_valid; ++k) {
                uint32_t slot = ubits48(u_ptr[k]) - kmin;
                ++bcnt[slot];
                bsum[slot] += u_ptr[k];
            }
            std::array<uint16_t, 512> remap{};
            const uint32_t span = kmax - kmin + 1u;
            for (uint32_t slot = 0; slot < span; ++slot) {
                if (bcnt[slot] == 0) continue;
                remap[slot] = uint16_t(n_mbins);
                mbins[n_mbins].cnt = double(bcnt[slot]);
                mbins[n_mbins].ubar = bsum[slot] / double(bcnt[slot]);
                ++n_mbins;
            }
            if (n_mbins * 2 < n_expl_valid) {
                for (size_t k = 0; k < n_expl_valid; ++k) {
                    auto& mb = mbins[remap[ubits48(u_ptr[k]) - kmin]];
                    double d = u_ptr[k] - mb.ubar;
                    double d2 = d * d;
                    mb.v2 += d2;
                    mb.v3 += d2 * d;
                    mb.v4 += d2 * d2;
                }
                use_mbins = true;
            }
        }
    }

    auto eval_s1_s2_t1_t2 = [&](double b, double& s1, double& s2, double& t1, double& t2) {
        s1 = 0.0;
        s2 = 0.0;
        t1 = 0.0;
        t2 = 0.0;
        for (size_t z = 0; z < n_zbins; ++z) {
            const auto& zb = zbins[z];
            if (zb.cnt <= 0.0) continue;
            double inv = 1.0 / (b + zb.ubar);
            double inv2 = inv * inv;
            s1 += inv * (zb.cnt + inv2 * zb.v2);
            s2 += inv2 * (zb.cnt + 3.0 * inv2 * zb.v2);
            if (zb.y_cnt > 0.0) {
                double iy = 1.0 / (b + zb.ubar_y);
                double iy2 = iy * iy;
                t1 += iy * (zb.y_cnt + iy2 * zb.v2_y);
                t2 += iy2 * (zb.y_cnt + 3.0 * iy2 * zb.v2_y);
            }
        }
        if (use_mbins) {
            for (size_t m = 0; m < n_mbins; ++m) {
                const auto& mb = mbins[m];
                double q = 1.0 / (b + mb.ubar);
                double q2 = q * q;
                s1 += q * (mb.cnt + q2 * (mb.v2 + q * (-mb.v3 + mb.v4 * q)));
                s2 += q2 * (mb.cnt + q2 * (3.0 * mb.v2 + q * (-4.0 * mb.v3 + 5.0 * mb.v4 * q)));
            }
        } else {
            for (size_t k = 0; k < n_expl_valid; ++k) {
                double inv = 1.0 / (b + u_ptr[k]);
                s1 += inv;
                s2 += inv * inv;
            }
        }
        for (size_t j : nz_idx) {
            double inv = 1.0 / (b + U_tot[j]);
            double y = double(Y_tot[j]);
            t1 += y * inv;
            t2 += y * inv * inv;
        }
    };

    auto eval_s0_t0 = [&](double b, double& s0, double& t0) {
        s0 = 0.0;
        t0 = 0.0;
        for (size_t z = 0; z < n_zbins; ++z) {
            const auto& zb = zbins[z];
            if (zb.cnt <= 0.0) continue;
            double z0 = b + zb.ubar;
            double inv = 1.0 / z0;
            s0 += zb.cnt * std::log(z0) - 0.5 * zb.v2 * (inv * inv);
            if (zb.y_cnt > 0.0) {
                double zy = b + zb.ubar_y;
                double iy = 1.0 / zy;
                t0 += zb.y_cnt * std::log(zy) - 0.5 * zb.v2_y * (iy * iy);
            }
        }
        if (use_mbins) {
            for (size_t m = 0; m < n_mbins; ++m) {
                const auto& mb = mbins[m];
                double z = b + mb.ubar;
                double q = 1.0 / z;
                double q2 = q * q;
                s0 += mb.cnt * std::log(z) +
                      q2 * (-0.5 * mb.v2 + q * ((1.0 / 3.0) * mb.v3 - 0.25 * mb.v4 * q));
            }
        } else {
            for (size_t k = 0; k < n_expl_valid; ++k) s0 += std::log(b + u_ptr[k]);
        }
        for (size_t j : nz_idx) t0 += double(Y_tot[j]) * std::log(b + U_tot[j]);
    };

    // Evaluate exact profile log-likelihood f(log_a) = ell(a, b_hat(a)) and optionally (f', f'').
    // For fixed a, ell(a, exp(theta)) is globally strictly concave in theta = ln(b), so inner
    // Newton on theta converges quadratically to the identical stationary root as fixed-point EM.
    auto eval_profile = [&](double log_a, double& io_mu, bool want_derivs, double& out_d1,
                            double& out_d2) -> double {
        const double a = std::exp(log_a);
        const double b_lo = a / 5e-2, b_hi = a / 1e-8;
        double b = std::clamp(a / io_mu, b_lo, b_hi);
        double s1 = 0.0, s2 = 0.0, t1 = 0.0, t2 = 0.0;
        bool recomputed = false;
        for (int it = 0; it < 8; ++it) {
            eval_s1_s2_t1_t2(b, s1, s2, t1, t2);
            recomputed = true;
            double g_th = double(n_valid) * a - b * (a * s1 + t1);
            if ((b <= b_lo * (1.0 + 1e-14) && g_th <= 0.0) ||
                (b >= b_hi * (1.0 - 1e-14) && g_th >= 0.0)) {
                break;
            }
            if (std::abs(g_th) <= 1e-11 * (double(n_valid) * a + sum_y)) break;
            double h_th = -b * (a * (s1 - b * s2) + (t1 - b * t2));
            if (!(h_th < -1e-18)) break;
            double step = std::clamp(-g_th / h_th, -2.5, 2.5);
            double b_next = std::clamp(b * std::exp(step), b_lo, b_hi);
            double rel_move = std::abs(b_next - b) / b;
            b = b_next;
            recomputed = false;
            if (rel_move <= 1e-11) break;
        }
        io_mu = a / b;

        if (want_derivs && !recomputed) eval_s1_s2_t1_t2(b, s1, s2, t1, t2);

        double s0 = 0.0, sum_y_ln_bu = 0.0;
        eval_s0_t0(b, s0, sum_y_ln_bu);

        double ll_nz = 0.0, dpsi1 = 0.0, dpsi2 = 0.0;
        for (int r = 0; r < r_max; ++r) {
            double cnt_r = double(tail64[size_t(r)]);
            double ar = a + double(r);
            ll_nz += cnt_r * std::log(ar);
            if (want_derivs) {
                double inv = 1.0 / ar;
                dpsi1 += cnt_r * inv;
                dpsi2 -= cnt_r * inv * inv;
            }
        }
        if (!big_y.empty()) {
            const double a64 = a + double(MAX_ZBIN_Y);
            const double lg_base = std::lgamma(a64);
            const double psi_base = want_derivs ? boost::math::digamma(a64) : 0.0;
            const double tri_base = want_derivs ? boost::math::trigamma(a64) : 0.0;
            for (int64_t y : big_y) {
                double ay = a + double(y);
                ll_nz += std::lgamma(ay) - lg_base;
                if (want_derivs) {
                    dpsi1 += boost::math::digamma(ay) - psi_base;
                    dpsi2 += boost::math::trigamma(ay) - tri_base;
                }
            }
        }

        const double ll = double(n_valid) * a * std::log(b) + ll_nz - a * s0 - sum_y_ln_bu;
        if (want_derivs) {
            const double ell_a = double(n_valid) * std::log(b) + dpsi1 - s0;
            double d2_a = dpsi2;
            if (b > b_lo * (1.0 + 1e-12) && b < b_hi * (1.0 - 1e-12)) {
                double ell_ath = double(n_valid) - b * s1;
                double ell_thth = -b * (a * (s1 - b * s2) + (t1 - b * t2));
                if (ell_thth < -1e-18) d2_a -= (ell_ath * ell_ath) / ell_thth;
            }
            out_d1 = a * ell_a;
            out_d2 = a * a * d2_a + a * ell_a;
        } else {
            out_d1 = 0.0;
            out_d2 = 0.0;
        }
        return ll;
    };

    const double full_lo = std::log(0.03), full_hi = std::log(50.0);
    double L = full_lo, R = full_hi;
    double x = std::isfinite(hint_log_a) ? std::clamp(hint_log_a, full_lo, full_hi)
                                         : std::log(safe_a);
    double mu_cur = mu_hat;
    double best_x = x, best_mu = mu_hat;
    double best_ll = -std::numeric_limits<double>::infinity();

    // Instant boundary check when warm-started at or near the upper/lower shape limit
    if (x >= full_hi - 0.02) {
        double d1 = 0.0, d2 = 0.0, m_hi = mu_cur;
        double f_hi = eval_profile(full_hi, m_hi, true, d1, d2);
        if (d1 >= -1e-8) return {50.0, 50.0 / m_hi};
        best_x = full_hi;
        best_ll = f_hi;
        best_mu = m_hi;
        R = full_hi;
        x = (d2 < -1e-12) ? std::clamp(full_hi - d1 / d2, full_lo + 0.05, full_hi - 1e-4)
                          : (full_hi - 0.25);
        mu_cur = m_hi;
    } else if (x <= full_lo + 0.02) {
        double d1 = 0.0, d2 = 0.0, m_lo = mu_cur;
        double f_lo = eval_profile(full_lo, m_lo, true, d1, d2);
        if (d1 <= 1e-8) return {0.03, 0.03 / m_lo};
        best_x = full_lo;
        best_ll = f_lo;
        best_mu = m_lo;
        L = full_lo;
        x = (d2 < -1e-12) ? std::clamp(full_lo - d1 / d2, full_lo + 1e-4, full_hi - 0.05)
                          : (full_lo + 0.25);
        mu_cur = m_lo;
    }

    bool converged = false;
    for (int it = 0; it < 8; ++it) {
        double d1 = 0.0, d2 = 0.0;
        double ll = eval_profile(x, mu_cur, true, d1, d2);
        if (ll > best_ll) {
            best_ll = ll;
            best_x = x;
            best_mu = mu_cur;
        }
        if ((x <= full_lo + 1e-12 && d1 <= 0.0) || (x >= full_hi - 1e-12 && d1 >= 0.0)) {
            best_x = x;
            best_mu = mu_cur;
            converged = true;
            break;
        }
        if (d1 > 0.0)
            L = std::max(L, x);
        else if (d1 < 0.0)
            R = std::min(R, x);
        if (std::abs(d1) <= 1e-7 || (R - L) <= 1e-7) {
            converged = true;
            break;
        }
        double x_next = 0.5 * (L + R);
        bool have_cand = false;
        double cand = x;
        if (d2 < -1e-12) {
            cand = x - d1 / d2;
            have_cand = true;
        } else if (d1 + d2 < -1e-12) {
            // Concave in dispersion phi = 1/a (e.g. large a approaching the Poisson limit):
            // phi_next = phi * (1 + d1 / (d1 + d2))  =>  x_next = x - ln(1 + d1 / (d1 + d2)).
            double ratio = 1.0 + d1 / (d1 + d2);
            if (ratio <= 0.0) {
                cand = full_hi;
                have_cand = true;
            } else {
                cand = x - std::log(ratio);
                have_cand = true;
            }
        }
        if (have_cand) {
            if (d1 > 0.0 && R >= full_hi - 1e-12 && cand >= full_hi) {
                x_next = full_hi;
            } else if (d1 < 0.0 && L <= full_lo + 1e-12 && cand <= full_lo) {
                x_next = full_lo;
            } else if (cand > L + 1e-9 && cand < R - 1e-9 && std::abs(cand - x) <= 2.5) {
                x_next = cand;
            }
        }
        if (std::abs(x_next - x) <= 2e-4) {
            x = x_next;
            double a_fin = std::clamp(std::exp(x), 0.03, 50.0);
            double b_lo = a_fin / 5e-2, b_hi = a_fin / 1e-8;
            double b_fin = std::clamp(a_fin / mu_cur, b_lo, b_hi);
            for (int bit = 0; bit < 2; ++bit) {
                double s1 = 0.0, s2 = 0.0, t1 = 0.0, t2 = 0.0;
                eval_s1_s2_t1_t2(b_fin, s1, s2, t1, t2);
                double g_th = double(n_valid) * a_fin - b_fin * (a_fin * s1 + t1);
                double h_th = -b_fin * (a_fin * (s1 - b_fin * s2) + (t1 - b_fin * t2));
                if (!(h_th < -1e-18) || std::abs(g_th) <= 1e-11 * (double(n_valid) * a_fin + sum_y))
                    break;
                b_fin = std::clamp(b_fin * std::exp(std::clamp(-g_th / h_th, -1.0, 1.0)), b_lo, b_hi);
            }
            best_x = std::log(a_fin);
            best_mu = a_fin / b_fin;
            converged = true;
            break;
        }
        x = x_next;
    }

    if (!converged && (R - L) > 1e-7) {
        std::uintmax_t max_it = 28;
        auto [bx, neg_ll] = boost::math::tools::brent_find_minima(
            [&](double la) {
                double m_tmp = best_mu, d1 = 0.0, d2 = 0.0;
                return -eval_profile(la, m_tmp, false, d1, d2);
            },
            L, R, 26, max_it);
        if (-neg_ll >= best_ll) {
            double d1 = 0.0, d2 = 0.0;
            best_mu = mu_hat;
            eval_profile(bx, best_mu, false, d1, d2);
            best_x = bx;
        }
    }
    double a_c = std::clamp(std::exp(best_x), 0.03, 50.0);
    return {a_c, a_c / best_mu};
}

std::pair<double, double> fit_gamma_prior_mle(const int64_t* Y_tot, const double* U_tot, size_t n,
                                              double fallback_mu, double fallback_a,
                                              double hint_log_a) {
    return fit_gamma_prior_mle_core(Y_tot, U_tot, n, nullptr, 0, nullptr, fallback_mu, fallback_a,
                                    hint_log_a);
}

double excess_variance_weighted(const double* O_don, const double* E_don, size_t n_donors,
                                double chi2_sd_guard) {
    double sum_O = 0.0, sum_E = 0.0, sum_E2 = 0.0;
    int m_pos = 0;
    for (size_t d = 0; d < n_donors; ++d) {
        if (E_don[d] <= 0.0) continue;
        sum_O += O_don[d];
        sum_E += E_don[d];
        sum_E2 += E_don[d] * E_don[d];
        ++m_pos;
    }
    if (m_pos < 2 || sum_E <= 0.0) return 0.0;
    double r_bar = sum_O / sum_E;
    double S = 0.0;
    for (size_t d = 0; d < n_donors; ++d) {
        if (E_don[d] <= 0.0) continue;
        double diff = (O_don[d] / E_don[d]) - r_bar;
        S += E_don[d] * diff * diff;
    }
    double df = double(m_pos - 1);
    double denom = sum_E - (sum_E2 / sum_E);
    if (denom <= 1e-12) return 0.0;
    double noise_floor = df + std::max(0.0, chi2_sd_guard) * std::sqrt(2.0 * df);
    return std::max(0.0, (S - noise_floor) / denom);
}

std::array<double, N_SUB12> MultiplierFoldFit::score_sample(
    const std::array<double, N_SUB12>& O_sample,
    const std::array<double, N_SUB12>& E_sample) const {
    std::array<double, N_SUB12> out{};
    out.fill(1.0);
    if (hard_gated || snapped_identity) return out;
    double o_tot = 0.0, e_tot = 0.0;
    for (int m = 0; m < N_SUB12; ++m) {
        o_tot += O_sample[size_t(m)];
        e_tot += E_sample[size_t(m)];
    }
    double g = 1.0;
    if (kappa0 < 1e17 && e_tot > 0.0 && c0 > 0.0) {
        g = ((o_tot + kappa0) / (e_tot + kappa0)) / c0;
    }
    for (int m = 0; m < N_SUB12; ++m) {
        double km = kappa_m[size_t(m)];
        double cm = c_m[size_t(m)];
        double em = E_sample[size_t(m)];
        double s_raw = g;
        if (km < 1e17 && em > 0.0 && cm > 0.0) {
            s_raw = (g * (O_sample[size_t(m)] + km) / (em * g + km)) / cm;
        }
        out[size_t(m)] = std::clamp(s_raw, 0.1, 20.0);
    }
    return out;
}

MultiplierFoldFit fit_adaptive_multipliers(
    const vector<std::array<double, N_SUB12>>& O_train_libs,
    const vector<std::array<double, N_SUB12>>& E_train_libs, const vector<int>& train_lib_donor,
    int n_train_donors, const AdaptiveMultiplierParams& params) {
    const size_t n_libs = O_train_libs.size();
    MultiplierFoldFit res;
    res.kappa0 = 1e18;
    res.c0 = 1.0;
    res.kappa_m.fill(1e18);
    res.c_m.fill(1.0);
    res.q05_m.fill(1.0);
    res.q95_m.fill(1.0);
    res.s_train_libs.assign(n_libs, {});
    for (auto& a : res.s_train_libs) a.fill(1.0);
    if (n_libs == 0 || n_train_donors <= 0) return res;

    vector<std::array<double, N_SUB12>> O_don(static_cast<size_t>(n_train_donors));
    vector<std::array<double, N_SUB12>> E_don(static_cast<size_t>(n_train_donors));
    for (auto& a : O_don) a.fill(0.0);
    for (auto& a : E_don) a.fill(0.0);
    for (size_t l = 0; l < n_libs; ++l) {
        int d = train_lib_donor[l];
        if (d < 0 || d >= n_train_donors) continue;
        for (int m = 0; m < N_SUB12; ++m) {
            O_don[size_t(d)][size_t(m)] += O_train_libs[l][size_t(m)];
            E_don[size_t(d)][size_t(m)] += E_train_libs[l][size_t(m)];
        }
    }

    vector<double> O_don_tot(size_t(n_train_donors), 0.0);
    vector<double> E_don_tot(size_t(n_train_donors), 0.0);
    vector<double> pos_E_tot;
    pos_E_tot.reserve(size_t(n_train_donors));
    for (int d = 0; d < n_train_donors; ++d) {
        double o = 0.0, e = 0.0;
        for (int m = 0; m < N_SUB12; ++m) {
            o += O_don[size_t(d)][size_t(m)];
            e += E_don[size_t(d)][size_t(m)];
        }
        O_don_tot[size_t(d)] = o;
        E_don_tot[size_t(d)] = e;
        if (e > 0.0) pos_E_tot.push_back(e);
    }

    // Clarification 1, 2, 3: distinct positive-exposure donors and median total expected errors gate
    if (int(pos_E_tot.size()) < params.min_donors ||
        median_copy(pos_E_tot) < params.min_median_total_exp) {
        return res;
    }
    res.hard_gated = false;

    double tau2_0 = excess_variance_weighted(O_don_tot.data(), E_don_tot.data(),
                                             size_t(n_train_donors), params.chi2_sd_guard);
    vector<double> g_lib(n_libs, 1.0);
    if (tau2_0 > 1e-4) {
        res.kappa0 = std::clamp(1.0 / tau2_0, params.kappa_min, params.kappa_max);
        double num = 0.0, den = 0.0;
        for (size_t l = 0; l < n_libs; ++l) {
            double ol = 0.0, el = 0.0;
            for (int m = 0; m < N_SUB12; ++m) {
                ol += O_train_libs[l][size_t(m)];
                el += E_train_libs[l][size_t(m)];
            }
            if (el <= 0.0) continue;
            g_lib[l] = (ol + res.kappa0) / (el + res.kappa0);
            num += el * g_lib[l];
            den += el;
        }
        res.c0 = (den > 0.0 && num > 0.0) ? (num / den) : 1.0;
        for (size_t l = 0; l < n_libs; ++l) g_lib[l] /= res.c0;
    }

    for (int m = 0; m < N_SUB12; ++m) {
        vector<double> O_dm(size_t(n_train_donors), 0.0);
        vector<double> Ep_dm(size_t(n_train_donors), 0.0);
        for (size_t l = 0; l < n_libs; ++l) {
            int d = train_lib_donor[l];
            if (d < 0 || d >= n_train_donors) continue;
            O_dm[size_t(d)] += O_train_libs[l][size_t(m)];
            Ep_dm[size_t(d)] += E_train_libs[l][size_t(m)] * g_lib[l];
        }
        vector<double> pos_ep;
        pos_ep.reserve(size_t(n_train_donors));
        for (double v : Ep_dm)
            if (v > 0.0) pos_ep.push_back(v);

        if (int(pos_ep.size()) < params.min_donors ||
            median_copy(pos_ep) < params.min_median_class_exp) {
            for (size_t l = 0; l < n_libs; ++l)
                res.s_train_libs[l][size_t(m)] = std::clamp(g_lib[l], 0.1, 20.0);
        } else {
            double tau2_m = excess_variance_weighted(O_dm.data(), Ep_dm.data(),
                                                     size_t(n_train_donors), params.chi2_sd_guard);
            if (tau2_m <= 1e-4) {
                for (size_t l = 0; l < n_libs; ++l)
                    res.s_train_libs[l][size_t(m)] = std::clamp(g_lib[l], 0.1, 20.0);
            } else {
                double km = std::clamp(1.0 / tau2_m, params.kappa_min, params.kappa_max);
                res.kappa_m[size_t(m)] = km;
                double num = 0.0, den = 0.0;
                for (size_t l = 0; l < n_libs; ++l) {
                    double el = E_train_libs[l][size_t(m)];
                    double sr = g_lib[l];
                    if (el > 0.0) {
                        sr = g_lib[l] * (O_train_libs[l][size_t(m)] + km) / (el * g_lib[l] + km);
                        num += el * sr;
                        den += el;
                    }
                    res.s_train_libs[l][size_t(m)] = sr;
                }
                double cm = (den > 0.0 && num > 0.0) ? (num / den) : 1.0;
                res.c_m[size_t(m)] = cm;
                for (size_t l = 0; l < n_libs; ++l) {
                    res.s_train_libs[l][size_t(m)] =
                        std::clamp(res.s_train_libs[l][size_t(m)] / cm, 0.1, 20.0);
                }
            }
        }

        // Donor-level training quantile envelope [q05, q95] for S_EXTRAP flagging
        vector<double> don_s_num(size_t(n_train_donors), 0.0);
        vector<double> don_s_den(size_t(n_train_donors), 0.0);
        for (size_t l = 0; l < n_libs; ++l) {
            int d = train_lib_donor[l];
            if (d < 0 || d >= n_train_donors) continue;
            double w = std::max(1e-9, E_train_libs[l][size_t(m)]);
            if (E_train_libs[l][size_t(m)] > 0.0) {
                don_s_num[size_t(d)] += w * res.s_train_libs[l][size_t(m)];
                don_s_den[size_t(d)] += w;
            }
        }
        vector<double> don_vals;
        don_vals.reserve(size_t(n_train_donors));
        for (int d = 0; d < n_train_donors; ++d) {
            if (don_s_den[size_t(d)] > 0.0)
                don_vals.push_back(don_s_num[size_t(d)] / don_s_den[size_t(d)]);
        }
        std::sort(don_vals.begin(), don_vals.end());
        res.q05_m[size_t(m)] = quantile_sorted(don_vals, 0.05);
        res.q95_m[size_t(m)] = quantile_sorted(don_vals, 0.95);
    }

    double max_dev = 0.0;
    for (size_t l = 0; l < n_libs; ++l)
        for (int m = 0; m < N_SUB12; ++m)
            max_dev = std::max(max_dev, std::abs(res.s_train_libs[l][size_t(m)] - 1.0));
    res.snapped_identity = (max_dev <= params.snap_tol);
    if (res.snapped_identity) {
        res.kappa0 = 1e18;
        res.c0 = 1.0;
        res.kappa_m.fill(1e18);
        res.c_m.fill(1.0);
        res.q05_m.fill(1.0);
        res.q95_m.fill(1.0);
        for (auto& a : res.s_train_libs) a.fill(1.0);
    }
    return res;
}

int BlockPlan::block_of(int32_t rid, int64_t pos0) const {
    for (size_t b = 0; b < blocks.size(); ++b) {
        const auto& ivs = blocks[b];
        auto it = std::upper_bound(
            ivs.begin(), ivs.end(), GenomicInterval{rid, pos0, std::numeric_limits<int64_t>::max()},
            [](const GenomicInterval& a, const GenomicInterval& x) {
                return a.rid != x.rid ? a.rid < x.rid : a.begin < x.begin;
            });
        if (it == ivs.begin()) continue;
        --it;
        if (it->rid == rid && it->begin <= pos0 && pos0 < it->end) return int(b);
    }
    return -1;
}

BlockPlan partition_blocks(const vector<GenomicInterval>& merged_targets, bool has_bg_model) {
    if (merged_targets.empty()) throw runtime_error("empty target intervals for PG model");
    int64_t total_span = 0;
    vector<int32_t> distinct_rids;
    for (const auto& iv : merged_targets) {
        total_span += (iv.end - iv.begin);
        if (distinct_rids.empty() || distinct_rids.back() != iv.rid)
            distinct_rids.push_back(iv.rid);
    }
    if (!has_bg_model && total_span < 500) {
        throw runtime_error(
            "callable target span below 500 bp cannot cross-fit a PG model; provide --bg-model");
    }

    BlockPlan plan;
    // Standard panels (>= 8 targeted contigs and >= 50 kb callable span): partition by contig (B <= 24)
    if (distinct_rids.size() >= 8 && total_span >= 50000) {
        size_t B = std::min<size_t>(24, distinct_rids.size());
        plan.blocks.resize(B);
        if (distinct_rids.size() <= 24) {
            std::unordered_map<int32_t, size_t> rid_to_b;
            for (size_t i = 0; i < distinct_rids.size(); ++i) rid_to_b[distinct_rids[i]] = i;
            for (const auto& iv : merged_targets) plan.blocks[rid_to_b[iv.rid]].push_back(iv);
        } else {
            vector<int64_t> rid_span(distinct_rids.size(), 0);
            std::unordered_map<int32_t, size_t> rid_ord;
            for (size_t i = 0; i < distinct_rids.size(); ++i) rid_ord[distinct_rids[i]] = i;
            for (const auto& iv : merged_targets) rid_span[rid_ord[iv.rid]] += (iv.end - iv.begin);
            int64_t cum = 0;
            std::unordered_map<int32_t, size_t> rid_to_b;
            for (size_t i = 0; i < distinct_rids.size(); ++i) {
                size_t b = std::min<size_t>(B - 1, size_t((cum * int64_t(B)) / total_span));
                // Ensure every block index is populated monotonically when contigs >= B
                size_t max_left = distinct_rids.size() - i;
                if (B - b > max_left) b = B - max_left;
                rid_to_b[distinct_rids[i]] = b;
                cum += rid_span[i];
            }
            for (const auto& iv : merged_targets) plan.blocks[rid_to_b[iv.rid]].push_back(iv);
        }
        return plan;
    }

    // Small or few-contig panels (< 50 kb or < 8 contigs)
    const size_t n_iv = merged_targets.size();
    if (n_iv >= 5) {
        size_t B = std::min<size_t>(20, n_iv);
        plan.blocks.resize(B);
        for (size_t i = 0; i < n_iv; ++i) {
            size_t b = (i * B) / n_iv;
            plan.blocks[b].push_back(merged_targets[i]);
        }
        return plan;
    }

    if (!has_bg_model && total_span < 2500) {
        throw runtime_error("small panel has fewer than 5 target intervals and < 2.5 kb span; "
                            "provide --bg-model or at least 5 disjoint target intervals");
    }
    size_t B = has_bg_model ? std::max<size_t>(1, std::min<size_t>(20, size_t(total_span / 500)))
                            : std::clamp<size_t>(size_t(total_span / 500), 5, 20);
    plan.blocks.resize(B);
    auto cut = [&](size_t bi) -> int64_t {
        return (total_span / int64_t(B)) * int64_t(bi) +
               std::min<int64_t>(int64_t(bi), total_span % int64_t(B));
    };
    size_t cur_iv = 0;
    int64_t iv_off = 0;
    for (size_t b = 0; b < B; ++b) {
        int64_t need = cut(b + 1) - cut(b);
        while (need > 0 && cur_iv < n_iv) {
            const auto& iv = merged_targets[cur_iv];
            int64_t avail = (iv.end - iv.begin) - iv_off;
            int64_t take = std::min(need, avail);
            plan.blocks[b].push_back({iv.rid, iv.begin + iv_off, iv.begin + iv_off + take});
            iv_off += take;
            need -= take;
            if (iv.begin + iv_off >= iv.end) {
                ++cur_iv;
                iv_off = 0;
            }
        }
    }
    return plan;
}

CohortGrouping build_cohort_grouping(
    const vector<string>& sample_names, BgUnit bg_unit, const string& donor_map_path,
    const vector<std::pair<int, int>>& tumor_normal_pairs, const string& bg_samples_path,
    const vector<string>* extra_known_samples) {
    const size_t n = sample_names.size();
    if (bg_unit == BgUnit::Library && !donor_map_path.empty()) {
        throw runtime_error("--donor-map cannot be combined with --bg-unit library");
    }

    std::unordered_map<string, size_t> name_to_idx;
    std::set<string> known_names(sample_names.begin(), sample_names.end());
    for (size_t i = 0; i < n; ++i) name_to_idx[sample_names[i]] = i;
    if (extra_known_samples) {
        for (const auto& s : *extra_known_samples) known_names.insert(s);
    }

    CohortGrouping cg;
    cg.sample_names = sample_names;
    cg.donor_names = sample_names;

    if (!donor_map_path.empty()) {
        std::ifstream f(donor_map_path);
        if (!f) throw runtime_error("cannot open donor map: " + donor_map_path);
        std::unordered_map<string, string> seen_map;
        string line;
        bool first_nonempty = true;
        size_t n_rows = 0, n_matched = 0;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            std::istringstream ss(line);
            string s_col, d_col, extra;
            if (!(ss >> s_col) || s_col[0] == '#') continue;
            if (!(ss >> d_col) || (ss >> extra))
                throw runtime_error("expected two columns (SAMPLE DONOR) in " + donor_map_path);
            if (first_nonempty) {
                first_nonempty = false;
                if (!known_names.count(s_col) && upper_ascii(s_col) == "SAMPLE" &&
                    upper_ascii(d_col) == "DONOR") {
                    continue;
                }
            }
            auto [it, inserted] = seen_map.emplace(s_col, d_col);
            if (!inserted && it->second != d_col)
                throw runtime_error("conflicting donor mappings for sample " + s_col);
            auto hit = name_to_idx.find(s_col);
            if (hit != name_to_idx.end()) {
                cg.donor_names[hit->second] = d_col;
                ++n_matched;
            }
            ++n_rows;
        }
        if (!f.eof() || n_rows == 0)
            throw runtime_error("empty or invalid donor map: " + donor_map_path);
        if (n > 0 && n_matched == 0)
            throw runtime_error("no input samples matched --donor-map: " + donor_map_path);

        for (auto [t, norm] : tumor_normal_pairs) {
            if (t >= 0 && norm >= 0 && cg.donor_names[size_t(t)] != cg.donor_names[size_t(norm)]) {
                throw runtime_error("conflicting donor assignment between --donor-map and --pairs "
                                    "for " +
                                    sample_names[size_t(t)] + " and " + sample_names[size_t(norm)]);
            }
        }
    } else if (!tumor_normal_pairs.empty()) {
        // Merge connected tumor/normal components into one biological donor (preferring normal ID)
        vector<size_t> parent(n);
        std::iota(parent.begin(), parent.end(), 0);
        auto find_p = [&](size_t x) {
            while (parent[x] != x) {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            return x;
        };
        vector<uint8_t> is_norm(n, 0);
        for (auto [t, norm] : tumor_normal_pairs) {
            if (norm >= 0) is_norm[size_t(norm)] = 1;
            if (t >= 0 && norm >= 0) {
                size_t rt = find_p(size_t(t)), rn = find_p(size_t(norm));
                if (rt != rn) parent[rt] = rn;
            }
        }
        std::unordered_map<size_t, string> comp_donor;
        for (size_t i = 0; i < n; ++i) {
            size_t r = find_p(i);
            if (!comp_donor.count(r) || is_norm[i]) comp_donor[r] = sample_names[i];
        }
        for (size_t i = 0; i < n; ++i) cg.donor_names[i] = comp_donor[find_p(i)];
    }

    cg.unit_names = (bg_unit == BgUnit::Donor) ? cg.donor_names : cg.sample_names;
    cg.is_bg.assign(n, 1);
    if (!bg_samples_path.empty()) {
        cg.is_bg.assign(n, 0);
        std::ifstream f(bg_samples_path);
        if (!f) throw runtime_error("cannot open --bg-samples file: " + bg_samples_path);
        std::set<string> seen_bg;
        string line;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            std::istringstream ss(line);
            string s_col, extra;
            if (!(ss >> s_col) || s_col[0] == '#') continue;
            if (ss >> extra)
                throw runtime_error("expected one sample name per line in " + bg_samples_path);
            auto it = name_to_idx.find(s_col);
            if (it == name_to_idx.end())
                throw runtime_error("unknown sample in --bg-samples: " + s_col);
            if (!seen_bg.insert(s_col).second)
                throw runtime_error("duplicate sample in --bg-samples: " + s_col);
            cg.is_bg[it->second] = 1;
        }
        if (!f.eof() || seen_bg.empty())
            throw runtime_error("empty or invalid --bg-samples file: " + bg_samples_path);
    }

    cg.sample_to_bg_lib.assign(n, -1);
    std::unordered_map<string, int> unit_to_id;
    for (size_t i = 0; i < n; ++i) {
        if (!cg.is_bg[i]) continue;
        int lib_idx = int(cg.bg_lib_to_sample.size());
        cg.sample_to_bg_lib[i] = lib_idx;
        cg.bg_lib_to_sample.push_back(int(i));
        const string& uname = cg.unit_names[i];
        int uid = 0;
        auto [it, inserted] = unit_to_id.emplace(uname, int(cg.bg_unit_names.size()));
        if (inserted) {
            uid = int(cg.bg_unit_names.size());
            cg.bg_unit_names.push_back(uname);
            cg.unit_to_bg_libs.emplace_back();
        } else {
            uid = it->second;
        }
        cg.bg_lib_to_unit.push_back(uid);
        cg.unit_to_bg_libs[size_t(uid)].push_back(lib_idx);
    }

    const int ext_uid = int(cg.bg_unit_names.size());
    cg.sample_excl_unit.assign(n, ext_uid);
    for (size_t i = 0; i < n; ++i) {
        auto it = unit_to_id.find(cg.unit_names[i]);
        if (it != unit_to_id.end()) cg.sample_excl_unit[i] = it->second;
    }
    return cg;
}

string AlleleSampleScore::bg_stat_str() const {
    string s = insufficient_bg ? "INSUFFICIENT_BG" : (zero_bg_alt ? "ZERO_BG_ALT" : "OK");
    if (suspected_high_af) s += "/SUSPECTED_HIGH_AF_CARRIER";
    if (bg_carriers_excluded) s += "/BG_CARRIERS_EXCLUDED";
    if (!insufficient_bg && s_extrap) s += "/S_EXTRAP";
    return s;
}

namespace {

constexpr int N_RATE_SLOTS = N_CTX192 + N_SUB6;

struct CleanCand {
    uint32_t pos_idx = 0;
    uint16_t block_id = 0;
    int16_t ctx192 = -1;
    uint8_t alt_nt = 0;
    uint8_t sub6 = 0;
    uint8_t sub12 = 0;
    uint8_t n_car = 0;
    uint8_t n_out = 0;
    int16_t car_u = -1;
    int16_t out_u0 = -1;
    int16_t out_u1 = -1;
    int64_t y_sum02 = 0;
    double d_sum02 = 0.0;
    uint32_t nz_begin = 0;
    uint32_t nz_end = 0;
};

struct UnitCount {
    uint16_t unit = 0;
    int32_t y = 0;
};

struct HighWinsorObs {
    uint16_t block_id = 0;
    uint8_t rate_slot = 0;
    uint8_t sub12 = 0;
    uint16_t sample = 0;
    int32_t dp = 0;
    int32_t ao = 0;
};

struct BoundarySampleObs {
    uint32_t cand_idx = 0;
    uint16_t sample = 0;
    int32_t dp = 0;
    int32_t ao = 0;
};

inline bool cand_is_clean_for_excl(const CleanCand& c, int u_excl, int n_bg_units,
                                   int& out_active_outlier_u) {
    int nc = int(c.n_car) - ((u_excl < n_bg_units && int(c.car_u) == u_excl) ? 1 : 0);
    if (nc >= 1) return false;
    bool excl_o0 = (u_excl < n_bg_units && c.n_out >= 1 && int(c.out_u0) == u_excl);
    bool excl_o1 = (u_excl < n_bg_units && c.n_out >= 2 && int(c.out_u1) == u_excl);
    int no = int(c.n_out) - ((excl_o0 || excl_o1) ? 1 : 0);
    if (no >= 2) return false;
    out_active_outlier_u = -1;
    if (c.n_out >= 1 && !excl_o0)
        out_active_outlier_u = c.out_u0;
    else if (c.n_out >= 2 && !excl_o1)
        out_active_outlier_u = c.out_u1;
    return true;
}

struct PriorHierarchyFit {
    double a_glob = 0.5;
    double b_glob = 25000.0;
    std::array<double, N_SUB6> a6{};
    std::array<double, N_SUB6> b6{};
    std::array<uint8_t, N_SUB6> tier6{};
    std::array<double, N_CTX192> a192{};
    std::array<double, N_CTX192> b192{};
    std::array<uint8_t, N_CTX192> tier192{};
};

string compute_contigs_sha256(const vector<std::pair<string, int64_t>>& contigs) {
    Sha256 h;
    for (const auto& [name, len] : contigs) {
        h.update_str(name);
        h.update_str("\t");
        h.update_str(std::to_string(len));
        h.update_str("\n");
    }
    return h.hex();
}

} // namespace

TrainedPgModel fit_panel_model(
    const Options& opt, const vector<std::pair<string, int64_t>>& contigs,
    const string& target_seq_sha256, const vector<GenomicInterval>& full_targets,
    const BlockPlan& block_plan, const CohortGrouping& cohort, const PanelCounts& panel,
    bool fit_all_export_folds, int compute_threads, PgTimings* timings) {
    auto t0 = std::chrono::steady_clock::now();

    const int n_blocks = int(block_plan.blocks.size());
    const int n_bg_units = int(cohort.bg_unit_names.size());
    const int n_bg_libs = int(cohort.bg_lib_to_sample.size());
    const size_t n_samp = cohort.sample_names.size();
    const size_t n_pos = panel.positions.size();
    if (n_bg_units < opt.min_bg_donors) {
        throw runtime_error("need at least " + std::to_string(opt.min_bg_donors) +
                            " distinct background " +
                            (opt.bg_unit == BgUnit::Donor ? "donors" : "libraries") + ", found " +
                            std::to_string(n_bg_units));
    }
    if (n_blocks < 2) {
        throw runtime_error("need at least 2 genomic blocks to cross-fit PG model");
    }

    TrainedPgModel out;
    out.model = opt.model;
    out.bg_unit = opt.bg_unit;
    out.min_dp = opt.min_dp;
    out.min_bg_donors = opt.min_bg_donors;
    out.max_bg_af = opt.max_bg_af;
    out.mapq = opt.mapq;
    out.baseq = opt.baseq;
    out.max_depth = opt.max_depth;
    out.baq = opt.baq;
    out.redo_baq = opt.redo_baq;
    out.overlap = opt.overlap;
    out.contigs = contigs;
    out.contigs_sha256 = compute_contigs_sha256(contigs);
    out.target_seq_sha256 = target_seq_sha256;
    out.targets = full_targets;
    out.block_plan = block_plan;
    out.cohort = cohort;
    out.n_blocks = n_blocks;
    out.n_excl_states = n_bg_units + 1; // [0 .. n_bg_units - 1] plus EXTERNAL = n_bg_units
    out.folds.resize(size_t(out.n_excl_states) * size_t(n_blocks));
    out.cohort_sample_mult.assign(n_samp * size_t(n_blocks) * N_SUB12, 1.0);
    out.ext_pass1_rate192.resize(size_t(n_blocks));
    out.ext_pass1_rate6.resize(size_t(n_blocks));

    vector<uint8_t> active_excl(size_t(out.n_excl_states), fit_all_export_folds ? 1 : 0);
    active_excl[size_t(n_bg_units)] = 1; // always fit EXTERNAL fold
    for (size_t s = 0; s < n_samp; ++s) active_excl[size_t(cohort.sample_excl_unit[s])] = 1;

    const double carrier_cut = opt.max_bg_af;
    const double outlier_cut = std::min(0.02, opt.max_bg_af);

    // Precompute per-position background unit depth D_unit[p * n_bg_units + u] and bg lib depth
    vector<int32_t> pos_unit_dp(n_pos * size_t(n_bg_units), 0);
    vector<int32_t> pos_bg_lib_dp(n_pos * size_t(n_bg_libs), 0);
    vector<int32_t> pos_n_bg_units(n_pos, 0);
    vector<int64_t> pos_tot_udp(n_pos, 0);
    for (size_t p = 0; p < n_pos; ++p) {
        const BaseCell* row = &panel.base_cells[p * n_samp];
        int32_t* ldp = &pos_bg_lib_dp[p * size_t(n_bg_libs)];
        int32_t* udp = &pos_unit_dp[p * size_t(n_bg_units)];
        for (int k = 0; k < n_bg_libs; ++k) {
            int s = cohort.bg_lib_to_sample[size_t(k)];
            int32_t dp = row[size_t(s)].dp;
            if (dp > 0) {
                ldp[size_t(k)] = dp;
                udp[size_t(cohort.bg_lib_to_unit[size_t(k)])] += dp;
            }
        }
        for (int u = 0; u < n_bg_units; ++u) {
            if (udp[size_t(u)] > 0) {
                ++pos_n_bg_units[p];
                pos_tot_udp[p] += udp[size_t(u)];
            }
        }
    }

    // Build CleanCand index + Pass-2 sufficient-statistic accumulators in one linear scan over positions
    const bool want_adaptive = (opt.model == CallingModel::PgLodo);
    vector<CleanCand> cands;
    cands.reserve(n_pos * 3);
    vector<UnitCount> cand_nz_units;
    cand_nz_units.reserve(n_pos);

    // Pass-2 sufficient statistics for always-clean alleles (n_car == 0 && n_out <= 1).
    // Each rate slot (0..197) has two strand orientations (0 = C/T ref, 1 = A/G ref), mapping
    // 1-to-1 to both the Pass-1 context error rate and the 12 directed substitution classes.
    constexpr int N_DIR_SLOTS = N_RATE_SLOTS * 2;
    std::array<int, N_DIR_SLOTS> dir_slot_sub12{};
    {
        auto s6_pyr_sub12 = [](int s6, int purine) {
            int r = (s6 < 3) ? 1 : 3;
            int a = (s6 < 3) ? (s6 == 0 ? 0 : (s6 == 1 ? 2 : 3))
                             : (s6 == 3 ? 0 : (s6 == 4 ? 1 : 2));
            if (purine) {
                r = 3 - r;
                a = 3 - a;
            }
            return encode_subst12(r, a);
        };
        for (int c = 0; c < N_CTX192; ++c) {
            int s6 = c / 32;
            dir_slot_sub12[size_t(2 * c)] = s6_pyr_sub12(s6, 0);
            dir_slot_sub12[size_t(2 * c + 1)] = s6_pyr_sub12(s6, 1);
        }
        for (int s6 = 0; s6 < N_SUB6; ++s6) {
            int rslot = N_CTX192 + s6;
            dir_slot_sub12[size_t(2 * rslot)] = s6_pyr_sub12(s6, 0);
            dir_slot_sub12[size_t(2 * rslot + 1)] = s6_pyr_sub12(s6, 1);
        }
    }

    vector<double> D_bdk;     // [(b * N_DIR_SLOTS + dslot) * n_samp + s]
    vector<double> D_tot_dk;  // [dslot * n_samp + s]
    vector<double> O_low_bmk; // [(b * N_SUB12 + m) * n_samp + s] (1 <= ao <= 4)
    vector<double> O_low_tot_mk;
    vector<HighWinsorObs> high_winsor;
    vector<uint32_t> boundary_cand_indices;
    vector<uint32_t> boundary_obs_ofs;
    vector<BoundarySampleObs> boundary_obs;

    if (want_adaptive) {
        D_bdk.assign(size_t(n_blocks) * N_DIR_SLOTS * n_samp, 0.0);
        D_tot_dk.assign(size_t(N_DIR_SLOTS) * n_samp, 0.0);
        O_low_bmk.assign(size_t(n_blocks) * N_SUB12 * n_samp, 0.0);
        O_low_tot_mk.assign(size_t(N_SUB12) * n_samp, 0.0);
    }

    vector<int32_t> tmp_unit_y(size_t(n_bg_units), 0);
    vector<int> touched_units;
    touched_units.reserve(16);
    std::array<vector<std::pair<uint16_t, int32_t>>, 4> pos_sample_ao;

    for (size_t p = 0; p < n_pos; ++p) {
        const auto& pm = panel.positions[p];
        if (pm.ref_nt >= 4) continue;
        const BaseCell* row = &panel.base_cells[p * n_samp];
        const int32_t* udp = &pos_unit_dp[p * size_t(n_bg_units)];
        int64_t tot_pos_udp = 0;
        for (int u = 0; u < n_bg_units; ++u) tot_pos_udp += udp[size_t(u)];
        if (tot_pos_udp <= 0) continue;

        for (int a = 0; a < 4; ++a) pos_sample_ao[size_t(a)].clear();
        for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
            const auto& ac = panel.alt_cells[ai];
            int32_t ao = ac.plus + ac.minus;
            if (ao > 0 && ac.alt_nt < 4) pos_sample_ao[ac.alt_nt].push_back({ac.sample, ao});
        }

        char left_ch = (pm.flank_l < 4) ? NT_CHARS[pm.flank_l] : 'N';
        char right_ch = (pm.flank_r < 4) ? NT_CHARS[pm.flank_r] : 'N';
        int hp_ref = (pm.hp_mask & (1u << pm.ref_nt)) ? 4 : 1;
        int is_purine = (pm.ref_nt == 0 || pm.ref_nt == 2) ? 1 : 0;

        for (int ant = 0; ant < 4; ++ant) {
            if (ant == int(pm.ref_nt)) continue;
            int hp_alt = (pm.hp_mask & (1u << ant)) ? 4 : 0;
            int sub6 = 0;
            int ctx = encode_snv_ctx192(left_ch, pm.ref_nt, ant, right_ch,
                                        std::max(hp_ref, hp_alt), sub6);
            int sub12 = encode_subst12(pm.ref_nt, ant);

            touched_units.clear();
            for (auto [s_idx, ao] : pos_sample_ao[size_t(ant)]) {
                int bg_lib = cohort.sample_to_bg_lib[s_idx];
                if (bg_lib < 0 || row[s_idx].dp <= 0) continue;
                int u = cohort.bg_lib_to_unit[size_t(bg_lib)];
                if (tmp_unit_y[size_t(u)] == 0) touched_units.push_back(u);
                tmp_unit_y[size_t(u)] += ao;
            }
            if (touched_units.size() > 1) std::sort(touched_units.begin(), touched_units.end());

            uint8_t n_car = 0, n_out = 0;
            int16_t car_u = -1, out_u0 = -1, out_u1 = -1;
            int64_t y_sum02 = 0;
            int64_t d_out_sum = 0;
            uint32_t nz_beg = uint32_t(cand_nz_units.size());
            for (int u : touched_units) {
                int32_t y_u = tmp_unit_y[size_t(u)];
                tmp_unit_y[size_t(u)] = 0;
                int32_t d_u = udp[size_t(u)];
                if (d_u <= 0) continue;
                double af_u = double(y_u) / double(d_u);
                if (af_u > carrier_cut) {
                    if (n_car == 0) car_u = int16_t(u);
                    if (n_car < 250) ++n_car;
                }
                if (af_u > outlier_cut) {
                    if (n_out == 0)
                        out_u0 = int16_t(u);
                    else if (n_out == 1)
                        out_u1 = int16_t(u);
                    if (n_out < 250) ++n_out;
                    d_out_sum += d_u;
                } else {
                    y_sum02 += y_u;
                    cand_nz_units.push_back({uint16_t(u), y_u});
                }
            }
            if (n_car >= 2 || n_out >= 3) {
                cand_nz_units.resize(nz_beg);
                continue;
            }
            double d_sum02 = double(tot_pos_udp - d_out_sum);
            uint32_t nz_end = uint32_t(cand_nz_units.size());
            uint32_t c_idx = uint32_t(cands.size());
            cands.push_back({uint32_t(p), pm.block_id, int16_t(ctx), uint8_t(ant), uint8_t(sub6),
                             uint8_t(sub12), n_car, n_out, car_u, out_u0, out_u1, y_sum02, d_sum02,
                             nz_beg, nz_end});

            if (want_adaptive) {
                int rslot = (ctx >= 0) ? ctx : (N_CTX192 + sub6);
                int dslot = 2 * rslot + is_purine;
                bool always_clean = (n_car == 0 && n_out <= 1);
                if (always_clean) {
                    double* db =
                        &D_bdk[(size_t(pm.block_id) * N_DIR_SLOTS + size_t(dslot)) * n_samp];
                    double* dt = &D_tot_dk[size_t(dslot) * n_samp];
                    for (size_t s = 0; s < n_samp; ++s) {
                        int32_t dp = row[s].dp;
                        if (dp > 0) {
                            db[s] += double(dp);
                            dt[s] += double(dp);
                        }
                    }
                    double* ob =
                        &O_low_bmk[(size_t(pm.block_id) * N_SUB12 + size_t(sub12)) * n_samp];
                    double* ot = &O_low_tot_mk[size_t(sub12) * n_samp];
                    for (auto [s_idx, ao] : pos_sample_ao[size_t(ant)]) {
                        int32_t dp = row[s_idx].dp;
                        if (dp <= 0) continue;
                        if (double(ao) / double(dp) > outlier_cut) {
                            db[s_idx] -= double(dp);
                            dt[s_idx] -= double(dp);
                        } else if (ao <= 4) {
                            ob[s_idx] += double(ao);
                            ot[s_idx] += double(ao);
                        } else {
                            high_winsor.push_back({pm.block_id, uint8_t(rslot), uint8_t(sub12),
                                                   s_idx, dp, ao});
                        }
                    }
                } else {
                    boundary_cand_indices.push_back(c_idx);
                    boundary_obs_ofs.push_back(uint32_t(boundary_obs.size()));
                    for (auto [s_idx, ao] : pos_sample_ao[size_t(ant)]) {
                        if (row[s_idx].dp > 0)
                            boundary_obs.push_back({c_idx, s_idx, row[s_idx].dp, ao});
                    }
                }
            }
        }
    }
    if (want_adaptive) boundary_obs_ofs.push_back(uint32_t(boundary_obs.size()));

    constexpr int N_BKT = N_SUB6 * 33;
    std::array<uint32_t, N_BKT + 1> cand_bkt_ofs{};
    for (const auto& c : cands) {
        int bkt = (c.ctx192 >= 0 && c.ctx192 < N_CTX192)
                      ? ((int(c.ctx192) / 32) * 33 + (int(c.ctx192) % 32))
                      : (int(c.sub6) * 33 + 32);
        ++cand_bkt_ofs[size_t(bkt + 1)];
    }
    for (int bk = 0; bk < N_BKT; ++bk)
        cand_bkt_ofs[size_t(bk + 1)] += cand_bkt_ofs[size_t(bk)];
    if (!cands.empty()) {
        auto cur_ofs = cand_bkt_ofs;
        vector<CleanCand> sorted_cands(cands.size());
        vector<uint32_t> remap_idx(cands.size());
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const auto& c = cands[ci];
            int bkt = (c.ctx192 >= 0 && c.ctx192 < N_CTX192)
                          ? ((int(c.ctx192) / 32) * 33 + (int(c.ctx192) % 32))
                          : (int(c.sub6) * 33 + 32);
            uint32_t dst = cur_ofs[size_t(bkt)]++;
            sorted_cands[dst] = c;
            remap_idx[ci] = dst;
        }
        for (uint32_t& bi : boundary_cand_indices) bi = remap_idx[bi];
        for (auto& bo : boundary_obs) bo.cand_idx = remap_idx[bo.cand_idx];
        cands.swap(sorted_cands);
    }

    // For large panels (> 16,384 clean alleles), pre-aggregate always-clean alleles (n_car == 0,
    // n_out == 0, y_sum02 <= 64, >= 2 positive-depth bg units) into directed 1/8-octave exposure
    // sufficient-statistic bins plus exact per-bucket count histograms, keeping boundary/high-count
    // alleles in explicit_cands so 1,000+ LODO folds evaluate in O(n_bins + n_donor_nz) time.
    constexpr int N_ZSLOTS = N_BKT * 2;
    constexpr uint32_t N_ZBIN_Q = 64;
    const bool use_fast_zbins = (cands.size() > 16384);

    struct DonorZBinObs {
        uint32_t pos_idx = 0;
        uint16_t zb = 0;
        uint16_t block_id = 0;
        uint16_t bkt = 0;
        uint8_t alt_nt = 0;
        uint8_t y_tot = 0;
        uint8_t y_u = 0;
    };

    std::array<uint32_t, N_ZSLOTS + 1> zslot_zb_ofs{};
    size_t n_zb = 0;
    vector<uint8_t> zb_sub12;
    vector<uint32_t> N_z_tot, N_z_blk;
    vector<int64_t> Y_z_tot, Y_z_blk;
    vector<int64_t> D_z_tot, D_z_blk;
    vector<double> D2_z_tot, D2_z_blk, gamma_z_blk;
    vector<int64_t> YD_z_tot, YD_z_blk;
    vector<int64_t> W_lib_tot, W_lib_blk;
    vector<int64_t> WY_lib_tot, WY_lib_blk;
    vector<int32_t> H_z_tot, H_z_blk;
    vector<vector<DonorZBinObs>> donor_zbin_nz;
    vector<CleanCand> explicit_cands;
    std::array<uint32_t, N_BKT + 1> expl_bkt_ofs{};
    vector<uint32_t> explicit_pos_list;
    vector<int32_t> pos_to_expl_rank;

    if (use_fast_zbins) {
        auto ubits49 = [](double u) -> uint32_t {
            uint64_t bits = 0;
            std::memcpy(&bits, &u, sizeof(double));
            return uint32_t(bits >> 49);
        };
        std::array<uint8_t, N_ZSLOTS> zslot_sub12_map{};
        {
            auto s6_pyr_sub12 = [](int s6, int purine) {
                int r = (s6 < 3) ? 1 : 3;
                int a = (s6 < 3) ? (s6 == 0 ? 0 : (s6 == 1 ? 2 : 3))
                                 : (s6 == 3 ? 0 : (s6 == 4 ? 1 : 2));
                if (purine) {
                    r = 3 - r;
                    a = 3 - a;
                }
                return uint8_t(encode_subst12(r, a));
            };
            for (int bk = 0; bk < N_BKT; ++bk) {
                int s6 = bk / 33;
                zslot_sub12_map[size_t(2 * bk)] = s6_pyr_sub12(s6, 0);
                zslot_sub12_map[size_t(2 * bk + 1)] = s6_pyr_sub12(s6, 1);
            }
        }

        vector<uint32_t> k_sample;
        size_t step = std::max<size_t>(1, cands.size() / 4096);
        k_sample.reserve(4200);
        for (size_t ci = 0; ci < cands.size(); ci += step) {
            if (cands[ci].d_sum02 > 0.0) k_sample.push_back(ubits49(cands[ci].d_sum02));
        }
        std::sort(k_sample.begin(), k_sample.end());
        uint32_t k49_med = k_sample.empty() ? 0u : k_sample[k_sample.size() / 2];
        const uint32_t k49_base = (k49_med > N_ZBIN_Q / 2) ? (k49_med - N_ZBIN_Q / 2) : 0u;

        constexpr size_t N_RAW_ZB = size_t(N_ZSLOTS) * size_t(N_ZBIN_Q);
        vector<uint8_t> raw_used(N_RAW_ZB, 0);
        vector<int32_t> cand_raw_zb(cands.size(), -1);
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const auto& c = cands[ci];
            int bkt = (c.ctx192 >= 0 && c.ctx192 < N_CTX192)
                          ? ((int(c.ctx192) / 32) * 33 + (int(c.ctx192) % 32))
                          : (int(c.sub6) * 33 + 32);
            uint8_t rnt = panel.positions[c.pos_idx].ref_nt;
            int is_pur = (rnt == 0 || rnt == 2) ? 1 : 0;
            uint32_t k49 = (c.d_sum02 > 0.0) ? ubits49(c.d_sum02) : 0u;
            if (c.n_car == 0 && c.n_out == 0 && c.y_sum02 >= 0 && c.y_sum02 <= MAX_ZBIN_Y &&
                pos_n_bg_units[c.pos_idx] >= 2 && c.d_sum02 > 0.0 && k49 >= k49_base &&
                (k49 - k49_base) < N_ZBIN_Q) {
                size_t raw_id =
                    size_t(2 * bkt + is_pur) * size_t(N_ZBIN_Q) + size_t(k49 - k49_base);
                raw_used[raw_id] = 1;
                cand_raw_zb[ci] = int32_t(raw_id);
            } else {
                ++expl_bkt_ofs[size_t(bkt + 1)];
            }
        }
        for (int bk = 0; bk < N_BKT; ++bk)
            expl_bkt_ofs[size_t(bk + 1)] += expl_bkt_ofs[size_t(bk)];

        vector<int32_t> raw_to_zb(N_RAW_ZB, -1);
        for (int zs = 0; zs < N_ZSLOTS; ++zs) {
            zslot_zb_ofs[size_t(zs)] = uint32_t(n_zb);
            for (uint32_t q = 0; q < N_ZBIN_Q; ++q) {
                size_t raw_id = size_t(zs) * size_t(N_ZBIN_Q) + size_t(q);
                if (!raw_used[raw_id]) continue;
                raw_to_zb[raw_id] = int32_t(n_zb);
                zb_sub12.push_back(zslot_sub12_map[size_t(zs)]);
                ++n_zb;
            }
        }
        zslot_zb_ofs[N_ZSLOTS] = uint32_t(n_zb);

        N_z_tot.assign(n_zb, 0);
        N_z_blk.assign(size_t(n_blocks) * n_zb, 0);
        Y_z_tot.assign(n_zb, 0);
        Y_z_blk.assign(size_t(n_blocks) * n_zb, 0);
        D_z_tot.assign(n_zb, 0);
        D_z_blk.assign(size_t(n_blocks) * n_zb, 0);
        D2_z_tot.assign(n_zb, 0.0);
        D2_z_blk.assign(size_t(n_blocks) * n_zb, 0.0);
        gamma_z_blk.assign(size_t(n_blocks) * n_zb, 0.0);
        YD_z_tot.assign(n_zb, 0);
        YD_z_blk.assign(size_t(n_blocks) * n_zb, 0);
        W_lib_tot.assign(n_zb * size_t(n_bg_libs), 0);
        W_lib_blk.assign(size_t(n_blocks) * n_zb * size_t(n_bg_libs), 0);
        WY_lib_tot.assign(n_zb * size_t(n_bg_libs), 0);
        WY_lib_blk.assign(size_t(n_blocks) * n_zb * size_t(n_bg_libs), 0);
        H_z_tot.assign(size_t(N_BKT) * (MAX_ZBIN_Y + 1), 0);
        H_z_blk.assign(size_t(n_blocks) * N_BKT * (MAX_ZBIN_Y + 1), 0);
        donor_zbin_nz.resize(size_t(n_bg_units));
        explicit_cands.reserve(expl_bkt_ofs[N_BKT]);
        pos_to_expl_rank.assign(n_pos, -1);

        // cands is already sorted by bkt, so pushing non-zbin items in ci order preserves bkt order
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const auto& c = cands[ci];
            int32_t raw_id = cand_raw_zb[ci];
            if (raw_id < 0) {
                explicit_cands.push_back(c);
                if (pos_to_expl_rank[c.pos_idx] < 0) {
                    pos_to_expl_rank[c.pos_idx] = int32_t(explicit_pos_list.size());
                    explicit_pos_list.push_back(c.pos_idx);
                }
                continue;
            }
            size_t zb = size_t(raw_to_zb[size_t(raw_id)]);
            size_t blk_zb = size_t(c.block_id) * n_zb + zb;
            int bkt = (c.ctx192 >= 0 && c.ctx192 < N_CTX192)
                          ? ((int(c.ctx192) / 32) * 33 + (int(c.ctx192) % 32))
                          : (int(c.sub6) * 33 + 32);
            int64_t di = pos_tot_udp[c.pos_idx];
            double dd = double(di);
            int64_t yt = c.y_sum02;

            ++N_z_tot[zb];
            ++N_z_blk[blk_zb];
            D_z_tot[zb] += di;
            D_z_blk[blk_zb] += di;
            D2_z_tot[zb] += dd * dd;
            D2_z_blk[blk_zb] += dd * dd;
            ++H_z_tot[size_t(bkt) * (MAX_ZBIN_Y + 1) + size_t(yt)];
            ++H_z_blk[(size_t(c.block_id) * N_BKT + size_t(bkt)) * (MAX_ZBIN_Y + 1) + size_t(yt)];

            const int32_t* ldp = &pos_bg_lib_dp[size_t(c.pos_idx) * size_t(n_bg_libs)];
            int64_t* wt = &W_lib_tot[zb * size_t(n_bg_libs)];
            int64_t* wb = &W_lib_blk[blk_zb * size_t(n_bg_libs)];
            if (yt == 0) {
                for (int k = 0; k < n_bg_libs; ++k) {
                    int64_t d = ldp[size_t(k)];
                    wt[size_t(k)] += d;
                    wb[size_t(k)] += d;
                }
            } else {
                Y_z_tot[zb] += yt;
                Y_z_blk[blk_zb] += yt;
                YD_z_tot[zb] += yt * di;
                YD_z_blk[blk_zb] += yt * di;
                int64_t* wyt = &WY_lib_tot[zb * size_t(n_bg_libs)];
                int64_t* wyb = &WY_lib_blk[blk_zb * size_t(n_bg_libs)];
                for (int k = 0; k < n_bg_libs; ++k) {
                    int64_t d = ldp[size_t(k)];
                    wt[size_t(k)] += d;
                    wb[size_t(k)] += d;
                    int64_t yd = yt * d;
                    wyt[size_t(k)] += yd;
                    wyb[size_t(k)] += yd;
                }
                for (uint32_t zi = c.nz_begin; zi < c.nz_end; ++zi) {
                    const auto& uc = cand_nz_units[zi];
                    donor_zbin_nz[uc.unit].push_back({c.pos_idx, uint16_t(zb), c.block_id,
                                                      uint16_t(bkt), c.alt_nt, uint8_t(yt),
                                                      uint8_t(uc.y)});
                }
            }
        }
        for (auto& vec : donor_zbin_nz) {
            std::sort(vec.begin(), vec.end(), [](const DonorZBinObs& a, const DonorZBinObs& x) {
                return a.pos_idx != x.pos_idx ? a.pos_idx < x.pos_idx : a.alt_nt < x.alt_nt;
            });
        }
        for (int b = 0; b < n_blocks; ++b) {
            for (size_t zb = 0; zb < n_zb; ++zb) {
                uint32_t cnt = N_z_tot[zb] - N_z_blk[size_t(b) * n_zb + zb];
                if (cnt <= 1) continue;
                double dbar = double(D_z_tot[zb] - D_z_blk[size_t(b) * n_zb + zb]) / double(cnt);
                if (dbar <= 0.0) continue;
                double m2 = (D2_z_tot[zb] - D2_z_blk[size_t(b) * n_zb + zb]) / double(cnt);
                gamma_z_blk[size_t(b) * n_zb + zb] =
                    std::max(0.0, (m2 - dbar * dbar) / (dbar * dbar));
            }
        }
    }

    auto fit_fold_priors = [&](int b, int u_excl, const double* pos_alt_u_ptr,
                               const FoldParameters* pass3_fp, const PriorHierarchyFit* hint,
                               bool fit_unused_parents, vector<int64_t>& buf_y,
                               vector<double>& buf_u) -> PriorHierarchyFit {
        thread_local vector<FoldZBin> tl_fold_zbins;
        thread_local vector<int64_t> tl_fold_hist;
        thread_local vector<int64_t> tl_zb_Y;
        thread_local vector<double> tl_zb_SYU;
        thread_local vector<double> tl_s_mk;

        if (use_fast_zbins) {
            tl_fold_zbins.resize(n_zb);
            tl_fold_hist.resize(size_t(N_BKT) * (MAX_ZBIN_Y + 1));
            tl_zb_Y.resize(n_zb);
            tl_zb_SYU.resize(n_zb);

            const int32_t* hb = &H_z_blk[size_t(b) * N_BKT * (MAX_ZBIN_Y + 1)];
            for (size_t i = 0; i < tl_fold_hist.size(); ++i)
                tl_fold_hist[i] = int64_t(H_z_tot[i] - hb[i]);

            if (!pass3_fp) {
                for (size_t zb = 0; zb < n_zb; ++zb) {
                    uint32_t cnt = N_z_tot[zb] - N_z_blk[size_t(b) * n_zb + zb];
                    if (cnt == 0) {
                        tl_fold_zbins[zb] = {};
                        tl_zb_Y[zb] = 0;
                        tl_zb_SYU[zb] = 0.0;
                        continue;
                    }
                    int64_t su_i = D_z_tot[zb] - D_z_blk[size_t(b) * n_zb + zb];
                    int64_t syu_i = YD_z_tot[zb] - YD_z_blk[size_t(b) * n_zb + zb];
                    if (u_excl < n_bg_units) {
                        const int64_t* wt = &W_lib_tot[zb * size_t(n_bg_libs)];
                        const int64_t* wb =
                            &W_lib_blk[(size_t(b) * n_zb + zb) * size_t(n_bg_libs)];
                        const int64_t* wyt = &WY_lib_tot[zb * size_t(n_bg_libs)];
                        const int64_t* wyb =
                            &WY_lib_blk[(size_t(b) * n_zb + zb) * size_t(n_bg_libs)];
                        for (int k : cohort.unit_to_bg_libs[size_t(u_excl)]) {
                            su_i -= (wt[size_t(k)] - wb[size_t(k)]);
                            syu_i -= (wyt[size_t(k)] - wyb[size_t(k)]);
                        }
                    }
                    double ubar = double(su_i) / double(cnt);
                    double gam = gamma_z_blk[size_t(b) * n_zb + zb];
                    tl_fold_zbins[zb] = {double(cnt), ubar, double(cnt) * gam * ubar * ubar, 0.0,
                                         0.0, 0.0};
                    tl_zb_Y[zb] = Y_z_tot[zb] - Y_z_blk[size_t(b) * n_zb + zb];
                    tl_zb_SYU[zb] = double(syu_i);
                }
            } else {
                tl_s_mk.assign(size_t(N_SUB12) * size_t(n_bg_libs), 0.0);
                for (int k = 0; k < n_bg_libs; ++k) {
                    if (cohort.bg_lib_to_unit[size_t(k)] == u_excl) continue;
                    for (int m = 0; m < N_SUB12; ++m) {
                        tl_s_mk[size_t(m) * size_t(n_bg_libs) + size_t(k)] =
                            pass3_fp->s_bg_lib[size_t(k) * N_SUB12 + size_t(m)];
                    }
                }
                for (size_t zb = 0; zb < n_zb; ++zb) {
                    uint32_t cnt = N_z_tot[zb] - N_z_blk[size_t(b) * n_zb + zb];
                    if (cnt == 0) {
                        tl_fold_zbins[zb] = {};
                        tl_zb_Y[zb] = 0;
                        tl_zb_SYU[zb] = 0.0;
                        continue;
                    }
                    const double* sm = &tl_s_mk[size_t(zb_sub12[zb]) * size_t(n_bg_libs)];
                    const int64_t* wt = &W_lib_tot[zb * size_t(n_bg_libs)];
                    const int64_t* wb = &W_lib_blk[(size_t(b) * n_zb + zb) * size_t(n_bg_libs)];
                    int64_t y_init = Y_z_tot[zb] - Y_z_blk[size_t(b) * n_zb + zb];
                    double su = 0.0, syu = 0.0;
                    if (y_init > 0) {
                        const int64_t* wyt = &WY_lib_tot[zb * size_t(n_bg_libs)];
                        const int64_t* wyb =
                            &WY_lib_blk[(size_t(b) * n_zb + zb) * size_t(n_bg_libs)];
                        for (int k = 0; k < n_bg_libs; ++k) {
                            double sk = sm[size_t(k)];
                            su += double(wt[size_t(k)] - wb[size_t(k)]) * sk;
                            syu += double(wyt[size_t(k)] - wyb[size_t(k)]) * sk;
                        }
                    } else {
                        for (int k = 0; k < n_bg_libs; ++k) {
                            su += double(wt[size_t(k)] - wb[size_t(k)]) * sm[size_t(k)];
                        }
                    }
                    double ubar = su / double(cnt);
                    double gam = gamma_z_blk[size_t(b) * n_zb + zb];
                    tl_fold_zbins[zb] = {double(cnt), ubar, double(cnt) * gam * ubar * ubar, 0.0,
                                         0.0, 0.0};
                    tl_zb_Y[zb] = y_init;
                    tl_zb_SYU[zb] = syu;
                }
            }

            if (u_excl < n_bg_units) {
                uint32_t cached_pos = std::numeric_limits<uint32_t>::max();
                std::array<double, 4> cached_u{};
                for (const auto& e : donor_zbin_nz[size_t(u_excl)]) {
                    if (int(e.block_id) == b) continue;
                    int64_t* bh = &tl_fold_hist[size_t(e.bkt) * (MAX_ZBIN_Y + 1)];
                    --bh[e.y_tot];
                    ++bh[e.y_tot - e.y_u];
                    double u_c = 0.0;
                    if (!pass3_fp) {
                        u_c = double(pos_tot_udp[e.pos_idx] -
                                     pos_unit_dp[size_t(e.pos_idx) * size_t(n_bg_units) +
                                                 size_t(u_excl)]);
                    } else {
                        if (e.pos_idx != cached_pos) {
                            cached_pos = e.pos_idx;
                            cached_u.fill(0.0);
                            const int r = int(panel.positions[e.pos_idx].ref_nt);
                            const int a0 = (r == 0) ? 1 : 0;
                            const int a1 = (r <= 1) ? 2 : 1;
                            const int a2 = (r <= 2) ? 3 : 2;
                            const double* sm0 =
                                &tl_s_mk[size_t(encode_subst12(r, a0)) * size_t(n_bg_libs)];
                            const double* sm1 =
                                &tl_s_mk[size_t(encode_subst12(r, a1)) * size_t(n_bg_libs)];
                            const double* sm2 =
                                &tl_s_mk[size_t(encode_subst12(r, a2)) * size_t(n_bg_libs)];
                            const int32_t* ldp =
                                &pos_bg_lib_dp[size_t(e.pos_idx) * size_t(n_bg_libs)];
                            double u0 = 0.0, u1 = 0.0, u2 = 0.0;
                            for (int k = 0; k < n_bg_libs; ++k) {
                                double d = double(ldp[size_t(k)]);
                                u0 += d * sm0[size_t(k)];
                                u1 += d * sm1[size_t(k)];
                                u2 += d * sm2[size_t(k)];
                            }
                            cached_u[size_t(a0)] = u0;
                            cached_u[size_t(a1)] = u1;
                            cached_u[size_t(a2)] = u2;
                        }
                        u_c = cached_u[e.alt_nt];
                    }
                    tl_zb_Y[e.zb] -= int64_t(e.y_u);
                    tl_zb_SYU[e.zb] -= double(e.y_u) * u_c;
                }
            }

            for (size_t zb = 0; zb < n_zb; ++zb) {
                auto& fz = tl_fold_zbins[zb];
                int64_t y_zb = tl_zb_Y[zb];
                if (fz.cnt <= 0.0 || y_zb <= 0) continue;
                fz.y_cnt = double(y_zb);
                fz.ubar_y = (tl_zb_SYU[zb] > 0.0) ? (tl_zb_SYU[zb] / double(y_zb)) : fz.ubar;
                double gam = gamma_z_blk[size_t(b) * n_zb + zb];
                fz.v2_y = (y_zb > 1) ? (double(y_zb - 1) * gam * fz.ubar_y * fz.ubar_y) : 0.0;
            }
        }

        std::array<int64_t, MAX_ZBIN_Y + 1> slice_zhist{};
        const FoldZBin* slice_zb_ptr = nullptr;
        size_t slice_zb_cnt = 0;

        auto extract_slice = [&](int bkt_lo, int bkt_hi, size_t& out_n_valid, int64_t& out_nz) {
            const auto& src_cands = use_fast_zbins ? explicit_cands : cands;
            const auto& src_ofs = use_fast_zbins ? expl_bkt_ofs : cand_bkt_ofs;
            uint32_t i_beg = src_ofs[size_t(bkt_lo)];
            uint32_t i_end = src_ofs[size_t(bkt_hi)];
            buf_y.clear();
            buf_u.clear();
            if (buf_y.capacity() < i_end - i_beg) {
                buf_y.reserve(i_end - i_beg);
                buf_u.reserve(i_end - i_beg);
            }
            int64_t nz = 0;
            for (uint32_t ci = i_beg; ci < i_end; ++ci) {
                const auto& c = src_cands[ci];
                if (int(c.block_id) == b) continue;
                size_t pu_idx = use_fast_zbins ? size_t(pos_to_expl_rank[c.pos_idx])
                                               : size_t(c.pos_idx);
                int64_t y_val = c.y_sum02;
                double u_val = 0.0;
                if (c.n_car == 0 && c.n_out == 0) {
                    if (u_excl < n_bg_units) {
                        for (uint32_t zi = c.nz_begin; zi < c.nz_end; ++zi) {
                            if (int(cand_nz_units[zi].unit) == u_excl) {
                                y_val -= cand_nz_units[zi].y;
                                break;
                            }
                        }
                    }
                    if (!pos_alt_u_ptr) {
                        u_val = c.d_sum02;
                        if (u_excl < n_bg_units) {
                            u_val -= double(pos_unit_dp[size_t(c.pos_idx) * size_t(n_bg_units) +
                                                        size_t(u_excl)]);
                        }
                    } else {
                        u_val = pos_alt_u_ptr[pu_idx * 4 + size_t(c.alt_nt)];
                    }
                } else {
                    int active_out_u = -1;
                    if (!cand_is_clean_for_excl(c, u_excl, n_bg_units, active_out_u)) continue;
                    bool excl_was_out = (u_excl < n_bg_units) &&
                                        ((c.n_out >= 1 && int(c.out_u0) == u_excl) ||
                                         (c.n_out >= 2 && int(c.out_u1) == u_excl));
                    if (u_excl < n_bg_units && !excl_was_out) {
                        for (uint32_t zi = c.nz_begin; zi < c.nz_end; ++zi) {
                            if (int(cand_nz_units[zi].unit) == u_excl) {
                                y_val -= cand_nz_units[zi].y;
                                break;
                            }
                        }
                    }
                    if (!pos_alt_u_ptr) {
                        u_val = c.d_sum02;
                        if (u_excl < n_bg_units && !excl_was_out) {
                            u_val -= double(pos_unit_dp[size_t(c.pos_idx) * size_t(n_bg_units) +
                                                        size_t(u_excl)]);
                        }
                    } else {
                        u_val = pos_alt_u_ptr[pu_idx * 4 + size_t(c.alt_nt)];
                        if (active_out_u >= 0) {
                            const FoldParameters& fp_cur =
                                out.folds[size_t(u_excl) * size_t(n_blocks) + size_t(b)];
                            const int32_t* ldp =
                                &pos_bg_lib_dp[size_t(c.pos_idx) * size_t(n_bg_libs)];
                            for (int k : cohort.unit_to_bg_libs[size_t(active_out_u)]) {
                                int32_t dp = ldp[size_t(k)];
                                if (dp > 0)
                                    u_val -= double(dp) *
                                             fp_cur.s_bg_lib[size_t(k) * N_SUB12 + size_t(c.sub12)];
                            }
                        }
                    }
                }
                if (u_val <= 0.0) continue;
                buf_y.push_back(y_val);
                buf_u.push_back(u_val);
                if (y_val > 0) ++nz;
            }

            if (!use_fast_zbins) {
                slice_zb_ptr = nullptr;
                slice_zb_cnt = 0;
                out_n_valid = buf_y.size();
                out_nz = nz;
                return;
            }

            uint32_t zb_beg = zslot_zb_ofs[size_t(2 * bkt_lo)];
            uint32_t zb_end = zslot_zb_ofs[size_t(2 * bkt_hi)];
            slice_zb_ptr = (zb_end > zb_beg) ? &tl_fold_zbins[zb_beg] : nullptr;
            slice_zb_cnt = size_t(zb_end - zb_beg);
            size_t z_n = 0;
            for (uint32_t zb = zb_beg; zb < zb_end; ++zb) z_n += size_t(tl_fold_zbins[zb].cnt);

            slice_zhist.fill(0);
            int64_t z_nz = 0;
            for (int bk = bkt_lo; bk < bkt_hi; ++bk) {
                const int64_t* bh = &tl_fold_hist[size_t(bk) * (MAX_ZBIN_Y + 1)];
                for (int y = 1; y <= MAX_ZBIN_Y; ++y) {
                    slice_zhist[size_t(y)] += bh[y];
                    z_nz += bh[y];
                }
            }
            out_n_valid = buf_y.size() + z_n;
            out_nz = nz + z_nz;
        };

        PriorHierarchyFit res;
        std::array<bool, N_CTX192> qual192{};
        bool any_192_backed_off = false;
        for (int c = 0; c < N_CTX192; ++c) {
            int bkt = (c / 32) * 33 + (c % 32);
            if (cand_bkt_ofs[size_t(bkt + 1)] - cand_bkt_ofs[size_t(bkt)] >= 150) {
                size_t n_val = 0;
                int64_t nz = 0;
                extract_slice(bkt, bkt + 1, n_val, nz);
                if (n_val >= 150 && nz >= 5) {
                    qual192[size_t(c)] = true;
                    double h = hint ? std::log(hint->a192[size_t(c)])
                                    : std::numeric_limits<double>::quiet_NaN();
                    double fb_a = hint ? hint->a192[size_t(c)] : 0.5;
                    double fb_mu = hint ? (hint->a192[size_t(c)] / hint->b192[size_t(c)]) : 2e-5;
                    auto [a, br] = fit_gamma_prior_mle_core(
                        buf_y.data(), buf_u.data(), buf_y.size(), slice_zb_ptr, slice_zb_cnt,
                        slice_zb_cnt ? slice_zhist.data() : nullptr, fb_mu, fb_a, h);
                    res.a192[size_t(c)] = a;
                    res.b192[size_t(c)] = br;
                    res.tier192[size_t(c)] = TIER_CTX192;
                    continue;
                }
            }
            any_192_backed_off = true;
        }

        bool any_nflank = false;
        for (int s6 = 0; s6 < N_SUB6; ++s6) {
            if (cand_bkt_ofs[size_t(s6 * 33 + 33)] > cand_bkt_ofs[size_t(s6 * 33 + 32)]) {
                any_nflank = true;
                break;
            }
        }
        if (!fit_unused_parents && !any_192_backed_off && !any_nflank) {
            res.a_glob = hint ? hint->a_glob : 0.5;
            res.b_glob = hint ? hint->b_glob : 25000.0;
            for (int s6 = 0; s6 < N_SUB6; ++s6) {
                res.a6[size_t(s6)] = hint ? hint->a6[size_t(s6)] : res.a_glob;
                res.b6[size_t(s6)] = hint ? hint->b6[size_t(s6)] : res.b_glob;
                res.tier6[size_t(s6)] = hint ? hint->tier6[size_t(s6)] : uint8_t(TIER_SUB6);
            }
            return res;
        }

        // Fit needed parent tiers (tri96, sub6, global) directly on their contiguous bucket slices
        std::array<double, N_TRI96> a96{}, b96{};
        std::array<uint8_t, N_TRI96> tier96{};
        std::array<bool, N_TRI96> done96{};
        std::array<bool, N_SUB6> need6{};
        for (int t = 0; t < N_TRI96; ++t) {
            if (qual192[size_t(2 * t)] && qual192[size_t(2 * t + 1)]) continue;
            int s6 = t / 16, sub_t = t % 16;
            int b_lo = s6 * 33 + 2 * sub_t, b_hi = b_lo + 2;
            if (cand_bkt_ofs[size_t(b_hi)] - cand_bkt_ofs[size_t(b_lo)] >= 100) {
                size_t n_val = 0;
                int64_t nz = 0;
                extract_slice(b_lo, b_hi, n_val, nz);
                if (n_val >= 100 && nz >= 5) {
                    double h = hint ? std::log(hint->a192[size_t(2 * t)])
                                    : std::numeric_limits<double>::quiet_NaN();
                    double fb_a = hint ? hint->a6[size_t(s6)] : 0.5;
                    double fb_mu = hint ? (hint->a6[size_t(s6)] / hint->b6[size_t(s6)]) : 2e-5;
                    auto [a, br] = fit_gamma_prior_mle_core(
                        buf_y.data(), buf_u.data(), buf_y.size(), slice_zb_ptr, slice_zb_cnt,
                        slice_zb_cnt ? slice_zhist.data() : nullptr, fb_mu, fb_a, h);
                    a96[size_t(t)] = a;
                    b96[size_t(t)] = br;
                    tier96[size_t(t)] = TIER_TRI96;
                    done96[size_t(t)] = true;
                    continue;
                }
            }
            need6[size_t(s6)] = true;
        }

        bool need_glob = fit_unused_parents;
        std::array<bool, N_SUB6> done6{};
        for (int s6 = 0; s6 < N_SUB6; ++s6) {
            bool has_nf =
                (cand_bkt_ofs[size_t(s6 * 33 + 33)] > cand_bkt_ofs[size_t(s6 * 33 + 32)]);
            if (!fit_unused_parents && !need6[size_t(s6)] && !has_nf) {
                res.a6[size_t(s6)] = hint ? hint->a6[size_t(s6)] : 0.5;
                res.b6[size_t(s6)] = hint ? hint->b6[size_t(s6)] : 25000.0;
                res.tier6[size_t(s6)] = hint ? hint->tier6[size_t(s6)] : uint8_t(TIER_SUB6);
                done6[size_t(s6)] = true;
                continue;
            }
            int b_lo = s6 * 33, b_hi = (s6 + 1) * 33;
            if (cand_bkt_ofs[size_t(b_hi)] - cand_bkt_ofs[size_t(b_lo)] >= 25) {
                size_t n_val = 0;
                int64_t nz = 0;
                extract_slice(b_lo, b_hi, n_val, nz);
                if (n_val >= 25 && nz >= 3) {
                    double h = hint ? std::log(hint->a6[size_t(s6)])
                                    : std::numeric_limits<double>::quiet_NaN();
                    double fb_a = hint ? hint->a_glob : 0.5;
                    double fb_mu = hint ? (hint->a_glob / hint->b_glob) : 2e-5;
                    auto [a, br] = fit_gamma_prior_mle_core(
                        buf_y.data(), buf_u.data(), buf_y.size(), slice_zb_ptr, slice_zb_cnt,
                        slice_zb_cnt ? slice_zhist.data() : nullptr, fb_mu, fb_a, h);
                    res.a6[size_t(s6)] = a;
                    res.b6[size_t(s6)] = br;
                    res.tier6[size_t(s6)] = TIER_SUB6;
                    done6[size_t(s6)] = true;
                    continue;
                }
            }
            need_glob = true;
        }

        if (need_glob) {
            size_t n_val = 0;
            int64_t nz = 0;
            extract_slice(0, N_BKT, n_val, nz);
            double sy = 0.0, su = 0.0;
            for (size_t i = 0; i < buf_y.size(); ++i) {
                sy += double(buf_y[i]);
                su += buf_u[i];
            }
            for (size_t z = 0; z < slice_zb_cnt; ++z)
                su += slice_zb_ptr[z].cnt * slice_zb_ptr[z].ubar;
            if (slice_zb_cnt > 0) {
                for (int y = 1; y <= MAX_ZBIN_Y; ++y)
                    sy += double(y) * double(slice_zhist[size_t(y)]);
            }
            double gr = std::clamp((sy + 0.5) / std::max(1.0, su), 1e-7, 1e-2);
            double h =
                hint ? std::log(hint->a_glob) : std::numeric_limits<double>::quiet_NaN();
            auto [ag, bg] = fit_gamma_prior_mle_core(
                buf_y.data(), buf_u.data(), buf_y.size(), slice_zb_ptr, slice_zb_cnt,
                slice_zb_cnt ? slice_zhist.data() : nullptr, gr, 0.5, h);
            res.a_glob = ag;
            res.b_glob = bg;
        } else {
            res.a_glob = hint ? hint->a_glob : 0.5;
            res.b_glob = hint ? hint->b_glob : 25000.0;
        }

        for (int s6 = 0; s6 < N_SUB6; ++s6) {
            if (!done6[size_t(s6)]) {
                res.a6[size_t(s6)] = res.a_glob;
                res.b6[size_t(s6)] = res.b_glob;
                res.tier6[size_t(s6)] = TIER_GLOBAL;
            }
        }
        for (int t = 0; t < N_TRI96; ++t) {
            if (!done96[size_t(t)]) {
                int s6 = t / 16;
                a96[size_t(t)] = res.a6[size_t(s6)];
                b96[size_t(t)] = res.b6[size_t(s6)];
                tier96[size_t(t)] = res.tier6[size_t(s6)];
            }
        }
        for (int c = 0; c < N_CTX192; ++c) {
            if (!qual192[size_t(c)]) {
                int t = c / 2;
                res.a192[size_t(c)] = a96[size_t(t)];
                res.b192[size_t(c)] = b96[size_t(t)];
                res.tier192[size_t(c)] = tier96[size_t(t)];
            }
        }
        return res;
    };

    Workers workers(std::max(1, compute_threads));

    // Pass 1a: Fit EXTERNAL fold (u_excl = n_bg_units) per block without hint
    vector<PriorHierarchyFit> ext_p1(static_cast<size_t>(n_blocks));
    workers.each(size_t(n_blocks), [&](size_t bi) {
        vector<int64_t> buf_y;
        vector<double> buf_u;
        ext_p1[bi] =
            fit_fold_priors(int(bi), n_bg_units, nullptr, nullptr, nullptr, true, buf_y, buf_u);
        for (int c = 0; c < N_CTX192; ++c)
            out.ext_pass1_rate192[bi][size_t(c)] =
                ext_p1[bi].a192[size_t(c)] / ext_p1[bi].b192[size_t(c)];
        for (int s6 = 0; s6 < N_SUB6; ++s6)
            out.ext_pass1_rate6[bi][size_t(s6)] =
                ext_p1[bi].a6[size_t(s6)] / ext_p1[bi].b6[size_t(s6)];
    });

    vector<std::pair<int, int>> fold_tasks;
    for (int u = 0; u <= n_bg_units; ++u) {
        if (!active_excl[size_t(u)]) continue;
        for (int b = 0; b < n_blocks; ++b) fold_tasks.push_back({u, b});
    }

    const bool use_hint = (n_bg_units > 12);
    workers.each(fold_tasks.size(), [&](size_t ti) {
        thread_local vector<int64_t> tl_buf_y;
        thread_local vector<double> tl_buf_u;
        thread_local vector<double> tl_pos_alt_u;

        const auto [u_excl, b] = fold_tasks[ti];
        FoldParameters& fp = out.folds[size_t(u_excl) * size_t(n_blocks) + size_t(b)];
        fp.s_bg_lib.assign(size_t(n_bg_libs) * N_SUB12, 1.0);
        fp.q05_m.fill(1.0);
        fp.q95_m.fill(1.0);
        fp.kappa_m.fill(1e18);
        fp.c_m.fill(1.0);

        // Pass 1: Fit s == 1 priors for (u_excl, b) directly from sorted context buckets / zbins
        PriorHierarchyFit p1 =
            (u_excl == n_bg_units)
                ? ext_p1[size_t(b)]
                : fit_fold_priors(b, u_excl, nullptr, nullptr,
                                  use_hint ? &ext_p1[size_t(b)] : nullptr, false, tl_buf_y,
                                  tl_buf_u);

        auto copy_priors = [&](const PriorHierarchyFit& ph) {
            fp.a_glob = ph.a_glob;
            fp.b_glob = ph.b_glob;
            fp.a6 = ph.a6;
            fp.b6 = ph.b6;
            fp.tier6 = ph.tier6;
            fp.a192 = ph.a192;
            fp.b192 = ph.b192;
            fp.tier192 = ph.tier192;
        };
        copy_priors(p1);

        if (!want_adaptive) {
            fp.hard_gated = true;
            return;
        }

        // Pass 2: Exact winsorized (O_{s, m}, E_{s, m}) across blocks != b for fold (u_excl, b)
        std::array<double, N_RATE_SLOTS> slot_rate{};
        for (int c = 0; c < N_CTX192; ++c)
            slot_rate[size_t(c)] = p1.a192[size_t(c)] / p1.b192[size_t(c)];
        for (int s6 = 0; s6 < N_SUB6; ++s6)
            slot_rate[size_t(N_CTX192 + s6)] = p1.a6[size_t(s6)] / p1.b6[size_t(s6)];

        vector<std::array<double, N_SUB12>> O_samp(n_samp), E_samp(n_samp);
        for (auto& a : O_samp) a.fill(0.0);
        for (auto& a : E_samp) a.fill(0.0);

        for (int m = 0; m < N_SUB12; ++m) {
            const double* ot = &O_low_tot_mk[size_t(m) * n_samp];
            const double* ob = &O_low_bmk[(size_t(b) * N_SUB12 + size_t(m)) * n_samp];
            for (size_t s = 0; s < n_samp; ++s) O_samp[s][size_t(m)] = ot[s] - ob[s];
        }
        for (int dslot = 0; dslot < N_DIR_SLOTS; ++dslot) {
            int rslot = dslot >> 1;
            int m = dir_slot_sub12[size_t(dslot)];
            double rate = slot_rate[size_t(rslot)];
            const double* dt = &D_tot_dk[size_t(dslot) * n_samp];
            const double* db = &D_bdk[(size_t(b) * N_DIR_SLOTS + size_t(dslot)) * n_samp];
            for (size_t s = 0; s < n_samp; ++s) E_samp[s][size_t(m)] += rate * (dt[s] - db[s]);
        }
        for (const auto& hw : high_winsor) {
            if (int(hw.block_id) == b) continue;
            double mu0 = double(hw.dp) * slot_rate[hw.rate_slot];
            double yw = std::min(double(hw.ao), mu0 + 4.0 * std::sqrt(mu0 + 1.0));
            O_samp[hw.sample][hw.sub12] += yw;
        }
        if (!boundary_cand_indices.empty()) {
            vector<int32_t> bnd_ao(n_samp, 0);
            for (size_t bi = 0; bi < boundary_cand_indices.size(); ++bi) {
                const auto& c = cands[boundary_cand_indices[bi]];
                if (int(c.block_id) == b) continue;
                int out_u = -1;
                if (!cand_is_clean_for_excl(c, u_excl, n_bg_units, out_u)) continue;
                int rslot = (c.ctx192 >= 0) ? int(c.ctx192) : (N_CTX192 + int(c.sub6));
                double rate = slot_rate[size_t(rslot)];
                const BaseCell* row = &panel.base_cells[size_t(c.pos_idx) * n_samp];
                for (uint32_t oi = boundary_obs_ofs[bi]; oi < boundary_obs_ofs[bi + 1]; ++oi)
                    bnd_ao[boundary_obs[oi].sample] = boundary_obs[oi].ao;
                for (size_t s = 0; s < n_samp; ++s) {
                    int32_t dp = row[s].dp;
                    int32_t ao = bnd_ao[s];
                    bnd_ao[s] = 0;
                    if (dp <= 0 || double(ao) / double(dp) > outlier_cut) continue;
                    double mu0 = double(dp) * rate;
                    E_samp[s][c.sub12] += mu0;
                    if (ao > 0) {
                        double yw = (ao <= 4) ? double(ao)
                                              : std::min(double(ao),
                                                         mu0 + 4.0 * std::sqrt(mu0 + 1.0));
                        O_samp[s][c.sub12] += yw;
                    }
                }
            }
        }

        // Gather training libraries (bg libs whose unit != u_excl)
        vector<std::array<double, N_SUB12>> O_tr, E_tr;
        vector<int> tr_lib_donor;
        vector<int> tr_lib_global;
        vector<int> unit_remap(size_t(n_bg_units), -1);
        int n_tr_units = 0;
        for (int u = 0; u < n_bg_units; ++u) {
            if (u != u_excl) unit_remap[size_t(u)] = n_tr_units++;
        }
        O_tr.reserve(size_t(n_bg_libs));
        E_tr.reserve(size_t(n_bg_libs));
        tr_lib_donor.reserve(size_t(n_bg_libs));
        tr_lib_global.reserve(size_t(n_bg_libs));
        for (int k = 0; k < n_bg_libs; ++k) {
            int u = cohort.bg_lib_to_unit[size_t(k)];
            if (u == u_excl) continue;
            int s = cohort.bg_lib_to_sample[size_t(k)];
            O_tr.push_back(O_samp[size_t(s)]);
            E_tr.push_back(E_samp[size_t(s)]);
            tr_lib_donor.push_back(unit_remap[size_t(u)]);
            tr_lib_global.push_back(k);
        }

        AdaptiveMultiplierParams mparams;
        MultiplierFoldFit mfit = fit_adaptive_multipliers(O_tr, E_tr, tr_lib_donor, n_tr_units, mparams);

        // Score cohort target samples assigned to this exclusion fold
        double max_dev = 0.0;
        for (const auto& arr : mfit.s_train_libs)
            for (double v : arr) max_dev = std::max(max_dev, std::abs(v - 1.0));
        vector<std::pair<size_t, std::array<double, N_SUB12>>> scored_targets;
        for (size_t s = 0; s < n_samp; ++s) {
            if (cohort.sample_excl_unit[s] != u_excl) continue;
            auto st = mfit.score_sample(O_samp[s], E_samp[s]);
            for (double v : st) max_dev = std::max(max_dev, std::abs(v - 1.0));
            scored_targets.push_back({s, st});
        }

        // Clarification 8: consistent identity snap if all training + scored multipliers within 1e-3
        if (mfit.hard_gated || mfit.snapped_identity || max_dev <= mparams.snap_tol) {
            fp.hard_gated = true;
            fp.kappa0 = 1e18;
            fp.c0 = 1.0;
            return;
        }

        fp.hard_gated = false;
        fp.kappa0 = mfit.kappa0;
        fp.c0 = mfit.c0;
        fp.kappa_m = mfit.kappa_m;
        fp.c_m = mfit.c_m;
        fp.q05_m = mfit.q05_m;
        fp.q95_m = mfit.q95_m;
        for (size_t li = 0; li < tr_lib_global.size(); ++li) {
            int k = tr_lib_global[li];
            for (int m = 0; m < N_SUB12; ++m)
                fp.s_bg_lib[size_t(k) * N_SUB12 + size_t(m)] = mfit.s_train_libs[li][size_t(m)];
        }
        for (const auto& [s_idx, st] : scored_targets) {
            for (int m = 0; m < N_SUB12; ++m) {
                out.cohort_sample_mult[(s_idx * size_t(n_blocks) + size_t(b)) * N_SUB12 + size_t(m)] =
                    st[size_t(m)];
            }
        }

        // Pass 3: Refit priors on multiplier-adjusted training exposures U_{-u_excl, j}
        const size_t n_expl_pos = use_fast_zbins ? explicit_pos_list.size() : n_pos;
        tl_pos_alt_u.assign(n_expl_pos * 4, 0.0);
        std::array<vector<double>, N_SUB12> tr_sm;
        for (int m = 0; m < N_SUB12; ++m) {
            tr_sm[size_t(m)].assign(size_t(n_bg_libs), 0.0);
            for (int k : tr_lib_global) {
                tr_sm[size_t(m)][size_t(k)] = fp.s_bg_lib[size_t(k) * N_SUB12 + size_t(m)];
            }
        }
        const size_t nb_sz = size_t(n_bg_libs);
        for (size_t ei = 0; ei < n_expl_pos; ++ei) {
            const size_t p = use_fast_zbins ? size_t(explicit_pos_list[ei]) : ei;
            const auto& pm = panel.positions[p];
            if (int(pm.block_id) == b || pm.ref_nt >= 4) continue;
            const int32_t* ldp = &pos_bg_lib_dp[p * nb_sz];
            const int r = int(pm.ref_nt);
            const int a0 = (r == 0) ? 1 : 0;
            const int a1 = (r <= 1) ? 2 : 1;
            const int a2 = (r <= 2) ? 3 : 2;
            const double* sm0 = tr_sm[size_t(encode_subst12(r, a0))].data();
            const double* sm1 = tr_sm[size_t(encode_subst12(r, a1))].data();
            const double* sm2 = tr_sm[size_t(encode_subst12(r, a2))].data();
            double u0 = 0.0, u1 = 0.0, u2 = 0.0;
            for (size_t k = 0; k < nb_sz; ++k) {
                double d = double(ldp[k]);
                u0 += d * sm0[k];
                u1 += d * sm1[k];
                u2 += d * sm2[k];
            }
            double* pu = &tl_pos_alt_u[ei * 4];
            pu[size_t(a0)] = u0;
            pu[size_t(a1)] = u1;
            pu[size_t(a2)] = u2;
        }

        PriorHierarchyFit p3 = fit_fold_priors(b, u_excl, tl_pos_alt_u.data(),
                                               use_fast_zbins ? &fp : nullptr, &p1,
                                               (u_excl == n_bg_units), tl_buf_y, tl_buf_u);
        copy_priors(p3);
    });

    if (timings) {
        timings->train_sec +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
    return out;
}

void score_snv_allele(
    const TrainedPgModel& model, const Options& opt, int block_id, int ref_nt, int alt_nt,
    int ctx192, const int32_t* bg_lib_dp, const int32_t* bg_lib_ao, size_t n_target_samples,
    const int32_t* target_dp, const int32_t* target_ao, const int* target_excl_unit,
    const double* target_s_mult, vector<AlleleSampleScore>& out_scores, string& out_ctx_label) {
    out_scores.assign(n_target_samples, {});
    const int n_bg_units = int(model.cohort.bg_unit_names.size());
    const int sub6 = encode_subst6(ref_nt, alt_nt);
    const int sub12 = encode_subst12(ref_nt, alt_nt);

    // Site-level context label from EXTERNAL fold
    const auto& ext_fp = model.fold(n_bg_units, block_id);
    uint8_t site_tier = (ctx192 >= 0) ? ext_fp.tier192[size_t(ctx192)] : ext_fp.tier6[size_t(sub6)];
    out_ctx_label = format_ctx_key(ref_nt, alt_nt, ctx192, site_tier);

    // Precompute per-background-unit usable depth D_u and AO Y_u (both are independent of u_excl)
    vector<int64_t> unit_D(size_t(n_bg_units), 0);
    vector<int64_t> unit_Y(size_t(n_bg_units), 0);
    vector<uint8_t> unit_usable(size_t(n_bg_units), 0);
    vector<uint8_t> unit_carrier(size_t(n_bg_units), 0);
    int tot_usable_units = 0, tot_carrier_units = 0;
    int64_t tot_D = 0, tot_Y = 0;
    for (int u = 0; u < n_bg_units; ++u) {
        int64_t du = 0, yu = 0;
        for (int k : model.cohort.unit_to_bg_libs[size_t(u)]) {
            int32_t d = bg_lib_dp[k];
            if (d >= opt.min_dp) {
                du += d;
                yu += bg_lib_ao[k];
            }
        }
        if (du < opt.min_dp) continue;
        if (double(yu) / double(du) > opt.max_bg_af) {
            unit_carrier[size_t(u)] = 1;
            ++tot_carrier_units;
            continue;
        }
        unit_usable[size_t(u)] = 1;
        unit_D[size_t(u)] = du;
        unit_Y[size_t(u)] = yu;
        ++tot_usable_units;
        tot_D += du;
        tot_Y += yu;
    }

    // Cache U_bg per distinct u_excl encountered at this allele so s==1 or shared-fold cohorts do O(1) work
    vector<double> cached_U_bg(size_t(n_bg_units + 1), -1.0);
    auto get_U_bg = [&](int u_excl, const FoldParameters& fp) -> double {
        double& slot = cached_U_bg[size_t(u_excl)];
        if (slot >= 0.0) return slot;
        if (fp.hard_gated) {
            int64_t d_bg = tot_D - ((u_excl < n_bg_units && unit_usable[size_t(u_excl)])
                                        ? unit_D[size_t(u_excl)]
                                        : 0);
            slot = double(d_bg);
            return slot;
        }
        double u_sum = 0.0;
        for (int u = 0; u < n_bg_units; ++u) {
            if (u == u_excl || !unit_usable[size_t(u)]) continue;
            for (int k : model.cohort.unit_to_bg_libs[size_t(u)]) {
                int32_t d = bg_lib_dp[k];
                if (d >= opt.min_dp)
                    u_sum += double(d) * fp.s_bg_lib[size_t(k) * N_SUB12 + size_t(sub12)];
            }
        }
        slot = u_sum;
        return slot;
    };

    const int64_t min_bg_dp_req = int64_t(opt.min_bg_donors) * int64_t(opt.min_dp);

    for (size_t i = 0; i < n_target_samples; ++i) {
        auto& sc = out_scores[i];
        int u_excl = target_excl_unit[i];
        if (u_excl < 0 || u_excl > n_bg_units) u_excl = n_bg_units;
        const auto& fp = model.fold(u_excl, block_id);

        int32_t n_don = tot_usable_units -
                        ((u_excl < n_bg_units && unit_usable[size_t(u_excl)]) ? 1 : 0);
        int32_t n_car = tot_carrier_units -
                        ((u_excl < n_bg_units && unit_carrier[size_t(u_excl)]) ? 1 : 0);
        int64_t d_bg = tot_D -
                       ((u_excl < n_bg_units && unit_usable[size_t(u_excl)]) ? unit_D[size_t(u_excl)]
                                                                             : 0);
        int64_t y_bg = tot_Y -
                       ((u_excl < n_bg_units && unit_usable[size_t(u_excl)]) ? unit_Y[size_t(u_excl)]
                                                                             : 0);

        sc.s_mult = target_s_mult ? target_s_mult[i] : 1.0;
        sc.bg_don = n_don;
        sc.bg_dp = int32_t(std::min<int64_t>(d_bg, std::numeric_limits<int32_t>::max()));
        sc.bg_ao = int32_t(std::min<int64_t>(y_bg, std::numeric_limits<int32_t>::max()));
        sc.bg_carriers_excluded = (n_car > 0);
        sc.zero_bg_alt = (y_bg == 0);
        sc.insufficient_bg = (n_don < opt.min_bg_donors) || (d_bg < min_bg_dp_req);

        int32_t dp = target_dp[i];
        int32_t ao = target_ao[i];
        if (dp >= opt.min_dp && double(ao) / double(dp) >= opt.max_bg_af)
            sc.suspected_high_af = true;

        if (!fp.hard_gated &&
            (sc.s_mult < fp.q05_m[size_t(sub12)] - 1e-12 ||
             sc.s_mult > fp.q95_m[size_t(sub12)] + 1e-12)) {
            sc.s_extrap = true;
        }

        if (dp <= 0 || sc.insufficient_bg) {
            sc.pgq = std::numeric_limits<double>::quiet_NaN();
            continue;
        }
        double a_c = (ctx192 >= 0) ? fp.a192[size_t(ctx192)] : fp.a6[size_t(sub6)];
        double b_c = (ctx192 >= 0) ? fp.b192[size_t(ctx192)] : fp.b6[size_t(sub6)];
        double u_bg = get_U_bg(u_excl, fp);
        double u_test = double(dp) * sc.s_mult;
        sc.pgq = (ao > 0) ? predictive_pgq(ao, u_test, y_bg, u_bg, a_c, b_c) : 0.0;
    }
}

std::pair<string, string> resolve_bg_model_paths(const string& prefix) {
    if (prefix.empty()) throw runtime_error("empty --bg-model path");
    auto ends_with = [](const string& s, std::string_view suf) {
        return s.size() >= suf.size() &&
               std::string_view(s).substr(s.size() - suf.size()) == suf;
    };
    string stem;
    if (ends_with(prefix, ".bg.json"))
        stem = prefix.substr(0, prefix.size() - 5);
    else if (ends_with(prefix, ".json"))
        stem = prefix.substr(0, prefix.size() - 5);
    else if (ends_with(prefix, ".bg"))
        stem = prefix;
    else
        stem = prefix + ".bg";
    return {stem + ".json", stem + ".counts.gz"};
}

namespace {

constexpr char BG_MAGIC[8] = {'N', 'S', 'B', 'G', 'C', 'N', 'T', '1'};
constexpr char BG_END_MAGIC[8] = {'N', 'S', 'B', 'G', 'E', 'N', 'D', '1'};
constexpr const char* CONTEXT_SPEC_ID = "snv192_pyr6_flank16_hp4_backoff_150n5_100n5_25n3";

const char* model_name(CallingModel m) {
    switch (m) {
    case CallingModel::Compat:
        return "compat";
    case CallingModel::PgLodo:
        return "pg-lodo";
    case CallingModel::PgLodoM2:
        return "pg-lodo-m2";
    }
    return "compat";
}

const char* overlap_name(Overlap o) {
    switch (o) {
    case Overlap::Htslib:
        return "htslib";
    case Overlap::DiscardDiscordant:
        return "discard-discordant";
    case Overlap::Independent:
        return "independent";
    }
    return "htslib";
}

string json_escape(std::string_view s) {
    string out;
    out.reserve(s.size() + 2);
    out.push_back('"');
    for (unsigned char c : s) {
        switch (c) {
        case '"':
            out += "\\\"";
            break;
        case '\\':
            out += "\\\\";
            break;
        case '\b':
            out += "\\b";
            break;
        case '\f':
            out += "\\f";
            break;
        case '\n':
            out += "\\n";
            break;
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (c < 0x20) {
                char buf[8];
                std::snprintf(buf, sizeof(buf), "\\u%04x", unsigned(c));
                out += buf;
            } else {
                out.push_back(char(c));
            }
        }
    }
    out.push_back('"');
    return out;
}

string fmt_double(double v) {
    if (!std::isfinite(v)) return "0";
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", v);
    return string(buf);
}

void bg_write_bytes(BGZF* fp, const void* data, size_t len) {
    const auto* p = static_cast<const uint8_t*>(data);
    size_t rem = len;
    while (rem > 0) {
        ssize_t w = bgzf_write(fp, p, rem);
        if (w <= 0) throw runtime_error("error writing BGZF background model stream");
        p += size_t(w);
        rem -= size_t(w);
    }
}

void bg_read_bytes(BGZF* fp, void* data, size_t len) {
    auto* p = static_cast<uint8_t*>(data);
    size_t rem = len;
    while (rem > 0) {
        ssize_t r = bgzf_read(fp, p, rem);
        if (r <= 0) throw runtime_error("truncated or corrupted background model counts file");
        p += size_t(r);
        rem -= size_t(r);
    }
}

void bg_write_u8(BGZF* fp, uint8_t v) { bg_write_bytes(fp, &v, 1); }
void bg_write_u16(BGZF* fp, uint16_t v) {
    uint8_t b[2] = {uint8_t(v & 0xffu), uint8_t((v >> 8) & 0xffu)};
    bg_write_bytes(fp, b, 2);
}
void bg_write_u32(BGZF* fp, uint32_t v) {
    uint8_t b[4];
    for (int i = 0; i < 4; ++i) b[i] = uint8_t((v >> (8 * i)) & 0xffu);
    bg_write_bytes(fp, b, 4);
}
void bg_write_i32(BGZF* fp, int32_t v) { bg_write_u32(fp, static_cast<uint32_t>(v)); }
void bg_write_u64(BGZF* fp, uint64_t v) {
    uint8_t b[8];
    for (int i = 0; i < 8; ++i) b[i] = uint8_t((v >> (8 * i)) & 0xffu);
    bg_write_bytes(fp, b, 8);
}
void bg_write_i64(BGZF* fp, int64_t v) { bg_write_u64(fp, static_cast<uint64_t>(v)); }
void bg_write_f64(BGZF* fp, double v) {
    uint64_t u = 0;
    std::memcpy(&u, &v, sizeof(u));
    bg_write_u64(fp, u);
}

uint8_t bg_read_u8(BGZF* fp) {
    uint8_t v = 0;
    bg_read_bytes(fp, &v, 1);
    return v;
}
uint16_t bg_read_u16(BGZF* fp) {
    uint8_t b[2];
    bg_read_bytes(fp, b, 2);
    return uint16_t(b[0]) | (uint16_t(b[1]) << 8);
}
uint32_t bg_read_u32(BGZF* fp) {
    uint8_t b[4];
    bg_read_bytes(fp, b, 4);
    uint32_t v = 0;
    for (int i = 0; i < 4; ++i) v |= (uint32_t(b[i]) << (8 * i));
    return v;
}
int32_t bg_read_i32(BGZF* fp) { return static_cast<int32_t>(bg_read_u32(fp)); }
uint64_t bg_read_u64(BGZF* fp) {
    uint8_t b[8];
    bg_read_bytes(fp, b, 8);
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i) v |= (uint64_t(b[i]) << (8 * i));
    return v;
}
int64_t bg_read_i64(BGZF* fp) { return static_cast<int64_t>(bg_read_u64(fp)); }
double bg_read_f64(BGZF* fp) {
    uint64_t u = bg_read_u64(fp);
    double v = 0.0;
    std::memcpy(&v, &u, sizeof(v));
    return v;
}

void check_target_writable(const Options& opt, const string& target) {
    struct stat s;
    if (lstat(target.c_str(), &s) == 0) {
        if (S_ISLNK(s.st_mode) || !S_ISREG(s.st_mode))
            throw runtime_error("unsupported background model target: " + target);
        if (!opt.force) throw runtime_error("background model output already exists: " + target);
        auto protect = [&](const string& in) {
            if (in.empty() || in == "-") return;
            struct stat st_in;
            if (stat(in.c_str(), &st_in) == 0 && st_in.st_dev == s.st_dev &&
                st_in.st_ino == s.st_ino) {
                throw runtime_error("background model output would replace input: " + in);
            }
        };
        for (const auto& f : opt.files) protect(f);
        for (const auto& f : opt.lists) protect(f);
        protect(opt.reference);
        protect(opt.bed);
        protect(opt.pairs);
        protect(opt.donor_map);
        protect(opt.bg_samples);
    } else if (errno != ENOENT) {
        throw runtime_error("cannot inspect background model path " + target + ": " +
                            std::strerror(errno));
    }
}

string create_temp_sibling(const string& target, unsigned mode, int& out_fd) {
    auto parent = std::filesystem::path(target).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    string tmp = target + ".tmp.XXXXXX";
    int fd = mkstemp(tmp.data());
    if (fd < 0)
        throw runtime_error("cannot create temporary file for " + target + ": " +
                            std::strerror(errno));
    if (fchmod(fd, mode) != 0) {
        int code = errno;
        close(fd);
        unlink(tmp.c_str());
        throw runtime_error("cannot set permissions for " + target + ": " + std::strerror(code));
    }
    out_fd = fd;
    return tmp;
}

void publish_temp_file(const string& tmp, const string& target, bool force) {
    if (force) {
        if (rename(tmp.c_str(), target.c_str()) == 0) return;
    } else {
        if (link(tmp.c_str(), target.c_str()) == 0) {
            unlink(tmp.c_str());
            return;
        }
#if defined(__APPLE__)
        if (errno != EEXIST && renamex_np(tmp.c_str(), target.c_str(), RENAME_EXCL) == 0) return;
#elif defined(__linux__) && defined(RENAME_NOREPLACE)
        if (errno != EEXIST &&
            renameat2(AT_FDCWD, tmp.c_str(), AT_FDCWD, target.c_str(), RENAME_NOREPLACE) == 0)
            return;
#endif
    }
    int code = errno;
    unlink(tmp.c_str());
    throw runtime_error("cannot publish " + target + ": " + std::strerror(code));
}

// Minimal strict recursive-descent JSON parser for .bg.json validation
struct JsonVal {
    enum Type { Null, Bool, Number, String, Array, Object } type = Null;
    bool bval = false;
    double nval = 0.0;
    int64_t ival = 0;
    string sval;
    vector<JsonVal> arr;
    std::map<string, JsonVal> obj;

    const JsonVal& at(const string& k) const {
        if (type != Object) throw runtime_error("JSON expected object for key " + k);
        auto it = obj.find(k);
        if (it == obj.end()) throw runtime_error("missing required key in .bg.json: " + k);
        return it->second;
    }
    const string& as_str(const char* ctx = "") const {
        if (type != String) throw runtime_error(string("JSON expected string ") + ctx);
        return sval;
    }
    int64_t as_int(const char* ctx = "") const {
        if (type != Number) throw runtime_error(string("JSON expected integer ") + ctx);
        return ival;
    }
    double as_num(const char* ctx = "") const {
        if (type != Number) throw runtime_error(string("JSON expected number ") + ctx);
        return nval;
    }
    bool as_bool(const char* ctx = "") const {
        if (type != Bool) throw runtime_error(string("JSON expected boolean ") + ctx);
        return bval;
    }
    const vector<JsonVal>& as_arr(const char* ctx = "") const {
        if (type != Array) throw runtime_error(string("JSON expected array ") + ctx);
        return arr;
    }
};

class JsonParser {
    std::string_view s_;
    size_t i_ = 0;

    void skip_ws() {
        while (i_ < s_.size() &&
               (s_[i_] == ' ' || s_[i_] == '\t' || s_[i_] == '\n' || s_[i_] == '\r'))
            ++i_;
    }
    char peek() {
        skip_ws();
        return i_ < s_.size() ? s_[i_] : '\0';
    }
    string parse_str() {
        skip_ws();
        if (i_ >= s_.size() || s_[i_] != '"') throw runtime_error("malformed JSON string");
        ++i_;
        string out;
        while (i_ < s_.size()) {
            char c = s_[i_++];
            if (c == '"') return out;
            if (c == '\\') {
                if (i_ >= s_.size()) throw runtime_error("unterminated JSON escape");
                char e = s_[i_++];
                switch (e) {
                case '"':
                case '\\':
                case '/':
                    out.push_back(e);
                    break;
                case 'b':
                    out.push_back('\b');
                    break;
                case 'f':
                    out.push_back('\f');
                    break;
                case 'n':
                    out.push_back('\n');
                    break;
                case 'r':
                    out.push_back('\r');
                    break;
                case 't':
                    out.push_back('\t');
                    break;
                case 'u': {
                    if (i_ + 4 > s_.size()) throw runtime_error("short \\u escape in JSON");
                    unsigned code = 0;
                    for (int k = 0; k < 4; ++k) {
                        char h = s_[i_++];
                        code <<= 4;
                        if (h >= '0' && h <= '9')
                            code |= unsigned(h - '0');
                        else if (h >= 'a' && h <= 'f')
                            code |= unsigned(h - 'a' + 10);
                        else if (h >= 'A' && h <= 'F')
                            code |= unsigned(h - 'A' + 10);
                        else
                            throw runtime_error("invalid hex in JSON \\u escape");
                    }
                    out.push_back(char(code & 0xffu));
                    break;
                }
                default:
                    throw runtime_error("invalid JSON escape");
                }
            } else {
                out.push_back(c);
            }
        }
        throw runtime_error("unterminated JSON string");
    }

  public:
    explicit JsonParser(std::string_view s) : s_(s) {}
    size_t pos() const { return i_; }
    void finish() {
        skip_ws();
        if (i_ != s_.size()) throw runtime_error("trailing garbage in JSON");
    }
    JsonVal parse_val() {
        char c = peek();
        if (c == '"') {
            JsonVal v;
            v.type = JsonVal::String;
            v.sval = parse_str();
            return v;
        }
        if (c == '{') {
            ++i_;
            JsonVal v;
            v.type = JsonVal::Object;
            if (peek() == '}') {
                ++i_;
                return v;
            }
            for (;;) {
                string k = parse_str();
                if (peek() != ':') throw runtime_error("expected ':' in JSON object");
                ++i_;
                v.obj[std::move(k)] = parse_val();
                char nx = peek();
                if (nx == '}') {
                    ++i_;
                    return v;
                }
                if (nx != ',') throw runtime_error("expected ',' or '}' in JSON object");
                ++i_;
            }
        }
        if (c == '[') {
            ++i_;
            JsonVal v;
            v.type = JsonVal::Array;
            if (peek() == ']') {
                ++i_;
                return v;
            }
            for (;;) {
                v.arr.push_back(parse_val());
                char nx = peek();
                if (nx == ']') {
                    ++i_;
                    return v;
                }
                if (nx != ',') throw runtime_error("expected ',' or ']' in JSON array");
                ++i_;
            }
        }
        if (s_.substr(i_, 4) == "true") {
            i_ += 4;
            JsonVal v;
            v.type = JsonVal::Bool;
            v.bval = true;
            return v;
        }
        if (s_.substr(i_, 5) == "false") {
            i_ += 5;
            JsonVal v;
            v.type = JsonVal::Bool;
            v.bval = false;
            return v;
        }
        if (s_.substr(i_, 4) == "null") {
            i_ += 4;
            return JsonVal{};
        }
        if (c == '-' || (c >= '0' && c <= '9')) {
            size_t start = i_;
            if (s_[i_] == '-') ++i_;
            bool is_float = false;
            while (i_ < s_.size() && (std::isdigit(static_cast<unsigned char>(s_[i_])) ||
                                      s_[i_] == '.' || s_[i_] == 'e' || s_[i_] == 'E' ||
                                      s_[i_] == '+' || s_[i_] == '-')) {
                if (s_[i_] == '.' || s_[i_] == 'e' || s_[i_] == 'E') is_float = true;
                ++i_;
            }
            string num_s(s_.substr(start, i_ - start));
            char* endp = nullptr;
            JsonVal v;
            v.type = JsonVal::Number;
            v.nval = std::strtod(num_s.c_str(), &endp);
            if (!endp || *endp != '\0' || !std::isfinite(v.nval))
                throw runtime_error("invalid number in JSON: " + num_s);
            if (!is_float) {
                char* endi = nullptr;
                long long iv = std::strtoll(num_s.c_str(), &endi, 10);
                if (endi && *endi == '\0') v.ival = int64_t(iv);
            } else {
                v.ival = int64_t(v.nval);
            }
            return v;
        }
        throw runtime_error("unexpected token in JSON");
    }
};

} // namespace

void export_bg_model(const Options& opt, const TrainedPgModel& model, const PanelCounts& panel,
                     PgTimings* timings) {
    auto t0 = std::chrono::steady_clock::now();
    auto [json_path, counts_path] = resolve_bg_model_paths(opt.export_bg_model);
    if (json_path == counts_path) throw runtime_error("conflicting background model paths");
    check_target_writable(opt, json_path);
    check_target_writable(opt, counts_path);

    const int n_blocks = model.n_blocks;
    const int n_excl = model.n_excl_states;
    const int n_bg_libs = int(model.cohort.bg_lib_to_sample.size());
    const int n_bg_units = int(model.cohort.bg_unit_names.size());
    const size_t n_samp = model.cohort.sample_names.size();
    const size_t n_pos = panel.positions.size();
    const double carrier_cut = model.max_bg_af;
    const double outlier_cut = std::min(0.02, model.max_bg_af);

    int counts_fd = -1;
    string tmp_counts = create_temp_sibling(counts_path, opt.output_mode, counts_fd);
    vector<BgChunkIndexEntry> chunks;

    try {
        BGZF* fp = bgzf_dopen(counts_fd, "w");
        if (!fp) {
            close(counts_fd);
            throw runtime_error("cannot open BGZF writer for " + counts_path);
        }
        counts_fd = -1;

        bg_write_bytes(fp, BG_MAGIC, 8);
        bg_write_u32(fp, 1); // format_version
        bg_write_u32(fp, uint32_t(n_blocks));
        bg_write_u32(fp, uint32_t(n_excl));
        bg_write_u32(fp, uint32_t(n_bg_libs));
        bg_write_u32(fp, uint32_t(n_bg_units));
        bg_write_u32(fp, uint32_t(n_samp));
        bg_write_u8(fp, model.model == CallingModel::PgLodo ? 1 : 0);

        for (int b = 0; b < n_blocks; ++b) {
            for (int c = 0; c < N_CTX192; ++c)
                bg_write_f64(fp, model.ext_pass1_rate192[size_t(b)][size_t(c)]);
            for (int s6 = 0; s6 < N_SUB6; ++s6)
                bg_write_f64(fp, model.ext_pass1_rate6[size_t(b)][size_t(s6)]);
        }

        for (int u = 0; u < n_excl; ++u) {
            for (int b = 0; b < n_blocks; ++b) {
                const auto& f = model.fold(u, b);
                bg_write_f64(fp, f.a_glob);
                bg_write_f64(fp, f.b_glob);
                for (int s6 = 0; s6 < N_SUB6; ++s6) {
                    bg_write_f64(fp, f.a6[size_t(s6)]);
                    bg_write_f64(fp, f.b6[size_t(s6)]);
                    bg_write_u8(fp, f.tier6[size_t(s6)]);
                }
                for (int c = 0; c < N_CTX192; ++c) {
                    bg_write_f64(fp, f.a192[size_t(c)]);
                    bg_write_f64(fp, f.b192[size_t(c)]);
                    bg_write_u8(fp, f.tier192[size_t(c)]);
                }
                bg_write_u8(fp, f.hard_gated ? 1 : 0);
                bg_write_f64(fp, f.kappa0);
                bg_write_f64(fp, f.c0);
                for (int m = 0; m < N_SUB12; ++m) {
                    bg_write_f64(fp, f.kappa_m[size_t(m)]);
                    bg_write_f64(fp, f.c_m[size_t(m)]);
                    bg_write_f64(fp, f.q05_m[size_t(m)]);
                    bg_write_f64(fp, f.q95_m[size_t(m)]);
                }
                if (!f.hard_gated) {
                    for (int k = 0; k < n_bg_libs; ++k)
                        for (int m = 0; m < N_SUB12; ++m)
                            bg_write_f64(fp, f.s_bg_lib[size_t(k) * N_SUB12 + size_t(m)]);
                }
            }
        }

        for (double v : model.cohort_sample_mult) bg_write_f64(fp, v);

        // Flush header before writing indexed locus chunks
        if (bgzf_flush(fp) != 0) throw runtime_error("BGZF flush failed on " + counts_path);

        constexpr size_t CHUNK_MAX = 4096;
        vector<int32_t> unit_dp(size_t(n_bg_units), 0);
        std::array<vector<int32_t>, 4> unit_y;
        for (auto& uy : unit_y) uy.assign(size_t(n_bg_units), 0);
        vector<std::tuple<uint16_t, uint8_t, int32_t>> nz_bg_alts;

        size_t i = 0;
        while (i < n_pos) {
            int32_t rid = panel.positions[i].rid;
            size_t j = i;
            while (j < n_pos && panel.positions[j].rid == rid && (j - i) < CHUNK_MAX) ++j;
            int64_t voff = bgzf_tell(fp);
            uint32_t cnt = uint32_t(j - i);
            chunks.push_back(
                {rid, panel.positions[i].pos0, panel.positions[j - 1].pos0 + 1, cnt, voff});

            bg_write_u32(fp, cnt);
            for (size_t p = i; p < j; ++p) {
                const auto& pm = panel.positions[p];
                const BaseCell* row = &panel.base_cells[p * n_samp];
                std::fill(unit_dp.begin(), unit_dp.end(), 0);
                for (int a = 0; a < 4; ++a) std::fill(unit_y[size_t(a)].begin(), unit_y[size_t(a)].end(), 0);

                for (int k = 0; k < n_bg_libs; ++k) {
                    int s = model.cohort.bg_lib_to_sample[size_t(k)];
                    if (row[size_t(s)].dp > 0)
                        unit_dp[size_t(model.cohort.bg_lib_to_unit[size_t(k)])] += row[size_t(s)].dp;
                }
                nz_bg_alts.clear();
                for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
                    const auto& ac = panel.alt_cells[ai];
                    int bg_lib = model.cohort.sample_to_bg_lib[ac.sample];
                    int32_t ao = ac.plus + ac.minus;
                    if (bg_lib < 0 || ao <= 0 || ac.alt_nt >= 4 || row[ac.sample].dp <= 0) continue;
                    nz_bg_alts.emplace_back(uint16_t(bg_lib), ac.alt_nt, ao);
                    unit_y[ac.alt_nt][size_t(model.cohort.bg_lib_to_unit[size_t(bg_lib)])] += ao;
                }

                uint8_t ext_clean_mask = 0;
                if (pm.ref_nt < 4) {
                    for (int ant = 0; ant < 4; ++ant) {
                        if (ant == int(pm.ref_nt)) continue;
                        int n_car = 0, n_out = 0;
                        int64_t d_ok = 0;
                        for (int u = 0; u < n_bg_units; ++u) {
                            int32_t du = unit_dp[size_t(u)];
                            if (du <= 0) continue;
                            double af = double(unit_y[size_t(ant)][size_t(u)]) / double(du);
                            if (af > carrier_cut) ++n_car;
                            if (af > outlier_cut)
                                ++n_out;
                            else
                                d_ok += du;
                        }
                        if (n_car == 0 && n_out < 2 && d_ok > 0)
                            ext_clean_mask |= uint8_t(1u << ant);
                    }
                }

                bg_write_i32(fp, pm.rid);
                bg_write_i64(fp, pm.pos0);
                bg_write_u16(fp, pm.block_id);
                bg_write_u8(fp, pm.ref_nt);
                bg_write_u8(fp, pm.flank_l);
                bg_write_u8(fp, pm.flank_r);
                bg_write_u8(fp, pm.hp_mask);
                bg_write_u8(fp, ext_clean_mask);
                for (int k = 0; k < n_bg_libs; ++k) {
                    int s = model.cohort.bg_lib_to_sample[size_t(k)];
                    bg_write_i32(fp, row[size_t(s)].dp);
                }
                if (nz_bg_alts.size() > 65535)
                    throw runtime_error("exceeded 65535 nonzero background entries at one locus");
                bg_write_u16(fp, uint16_t(nz_bg_alts.size()));
                for (const auto& [k_idx, ant, ao] : nz_bg_alts) {
                    bg_write_u16(fp, k_idx);
                    bg_write_u8(fp, ant);
                    bg_write_i32(fp, ao);
                }
            }
            if (bgzf_flush(fp) != 0) throw runtime_error("BGZF chunk flush failed on " + counts_path);
            i = j;
        }

        bg_write_bytes(fp, BG_END_MAGIC, 8);
        if (bgzf_close(fp) != 0) throw runtime_error("cannot close BGZF file " + counts_path);
    } catch (...) {
        if (counts_fd >= 0) close(counts_fd);
        unlink(tmp_counts.c_str());
        throw;
    }

    string counts_sha = sha256_file(tmp_counts);

    // Build canonical JSON payload string
    std::ostringstream pj;
    pj << "{\"format\":\"needlestack-bg-model\",\"format_version\":1"
       << ",\"context_spec\":" << json_escape(CONTEXT_SPEC_ID)
       << ",\"model\":" << json_escape(model_name(model.model))
       << ",\"options\":{"
       << "\"min_dp\":" << model.min_dp
       << ",\"max_bg_af\":" << fmt_double(model.max_bg_af)
       << ",\"min_bg_donors\":" << model.min_bg_donors
       << ",\"bg_unit\":" << json_escape(model.bg_unit == BgUnit::Donor ? "donor" : "library")
       << ",\"mapq\":" << model.mapq << ",\"baseq\":" << model.baseq
       << ",\"max_depth\":" << model.max_depth << ",\"baq\":" << (model.baq ? "true" : "false")
       << ",\"redo_baq\":" << (model.redo_baq ? "true" : "false")
       << ",\"overlap_mode\":" << json_escape(overlap_name(model.overlap)) << "}"
       << ",\"reference\":{"
       << "\"n_contigs\":" << model.contigs.size()
       << ",\"contigs_sha256\":" << json_escape(model.contigs_sha256)
       << ",\"target_seq_sha256\":" << json_escape(model.target_seq_sha256) << "}"
       << ",\"targets\":[";
    for (size_t i = 0; i < model.targets.size(); ++i) {
        if (i) pj << ',';
        pj << "{\"rid\":" << model.targets[i].rid << ",\"begin\":" << model.targets[i].begin
           << ",\"end\":" << model.targets[i].end << '}';
    }
    pj << "],\"blocks\":[";
    for (size_t b = 0; b < model.block_plan.blocks.size(); ++b) {
        if (b) pj << ',';
        pj << '[';
        const auto& ivs = model.block_plan.blocks[b];
        for (size_t j = 0; j < ivs.size(); ++j) {
            if (j) pj << ',';
            pj << "{\"rid\":" << ivs[j].rid << ",\"begin\":" << ivs[j].begin
               << ",\"end\":" << ivs[j].end << '}';
        }
        pj << ']';
    }
    pj << "],\"bg_units\":[";
    for (size_t u = 0; u < model.cohort.bg_unit_names.size(); ++u) {
        if (u) pj << ',';
        pj << json_escape(model.cohort.bg_unit_names[u]);
    }
    pj << "],\"cohort_samples\":[";
    for (size_t s = 0; s < n_samp; ++s) {
        if (s) pj << ',';
        pj << "{\"name\":" << json_escape(model.cohort.sample_names[s])
           << ",\"donor\":" << json_escape(model.cohort.donor_names[s])
           << ",\"unit\":" << json_escape(model.cohort.unit_names[s])
           << ",\"is_bg\":" << (model.cohort.is_bg[s] ? "true" : "false")
           << ",\"bg_lib_idx\":" << model.cohort.sample_to_bg_lib[s]
           << ",\"excl_unit\":" << model.cohort.sample_excl_unit[s] << '}';
    }
    pj << "],\"n_positions\":" << n_pos
       << ",\"counts_sha256\":" << json_escape(counts_sha) << ",\"chunks\":[";
    for (size_t c = 0; c < chunks.size(); ++c) {
        if (c) pj << ',';
        pj << "{\"rid\":" << chunks[c].rid << ",\"begin\":" << chunks[c].begin_pos0
           << ",\"end\":" << chunks[c].end_pos0 << ",\"count\":" << chunks[c].count
           << ",\"voff\":" << chunks[c].voffset << '}';
    }
    pj << "]}";

    string payload_str = pj.str();
    string meta_sha = sha256_bytes(payload_str);
    string full_json =
        "{\"needlestack_bg_meta_sha256\":" + json_escape(meta_sha) + ",\"payload\":" + payload_str +
        "}\n";

    int json_fd = -1;
    string tmp_json = create_temp_sibling(json_path, opt.output_mode, json_fd);
    try {
        size_t off = 0;
        while (off < full_json.size()) {
            ssize_t w = write(json_fd, full_json.data() + off, full_json.size() - off);
            if (w <= 0) throw runtime_error("error writing " + json_path);
            off += size_t(w);
        }
        if (close(json_fd) != 0) {
            json_fd = -1;
            throw runtime_error("error closing " + json_path);
        }
        json_fd = -1;
    } catch (...) {
        if (json_fd >= 0) close(json_fd);
        unlink(tmp_json.c_str());
        unlink(tmp_counts.c_str());
        throw;
    }

    try {
        publish_temp_file(tmp_counts, counts_path, opt.force);
    } catch (...) {
        unlink(tmp_json.c_str());
        throw;
    }
    publish_temp_file(tmp_json, json_path, opt.force);

    if (timings) {
        timings->export_sec +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
}

LoadedBgArtifact load_bg_model_metadata(
    const Options& opt, const vector<std::pair<string, int64_t>>& contigs, PgTimings* timings) {
    auto t0 = std::chrono::steady_clock::now();
    auto [json_path, counts_path] = resolve_bg_model_paths(opt.bg_model);
    std::ifstream jf(json_path, std::ios::binary);
    if (!jf) throw runtime_error("cannot open background model metadata: " + json_path);
    std::ostringstream jb;
    jb << jf.rdbuf();
    if (!jf.eof() && jf.fail())
        throw runtime_error("error reading background model metadata: " + json_path);
    string raw_json = jb.str();

    // Verify metadata_sha256 over exact payload substring before trusting parsed contents
    const string key = "\"payload\":";
    size_t kpos = raw_json.find(key);
    if (kpos == string::npos)
        throw runtime_error("invalid background model metadata (missing payload): " + json_path);
    size_t pay_start = kpos + key.size();
    size_t end_brace = raw_json.find_last_of('}');
    if (end_brace == string::npos || end_brace <= pay_start)
        throw runtime_error("corrupted background model metadata envelope: " + json_path);
    string payload_slice = raw_json.substr(pay_start, end_brace - pay_start);

    JsonParser parser(raw_json);
    JsonVal env = parser.parse_val();
    parser.finish();
    string declared_meta_sha = env.at("needlestack_bg_meta_sha256").as_str();
    if (sha256_bytes(payload_slice) != declared_meta_sha) {
        throw runtime_error("background model metadata SHA-256 mismatch (corrupted or edited): " +
                            json_path);
    }

    const JsonVal& pay = env.at("payload");
    if (pay.at("format").as_str() != "needlestack-bg-model" ||
        pay.at("format_version").as_int() != 1) {
        throw runtime_error("unsupported background model format or version in " + json_path);
    }
    if (pay.at("context_spec").as_str() != CONTEXT_SPEC_ID) {
        throw runtime_error("incompatible context specification in " + json_path);
    }

    LoadedBgArtifact art;
    art.json_path = json_path;
    art.counts_path = counts_path;

    string m_str = pay.at("model").as_str();
    CallingModel art_model =
        (m_str == "pg-lodo")
            ? CallingModel::PgLodo
            : (m_str == "pg-lodo-m2" ? CallingModel::PgLodoM2
                                     : throw runtime_error("unknown model in " + json_path));
    if (art_model != opt.model) {
        throw runtime_error("background model was trained for --model " + m_str +
                            ", incompatible with requested --model " + model_name(opt.model));
    }

    const JsonVal& jopt = pay.at("options");
    int art_min_dp = int(jopt.at("min_dp").as_int());
    double art_max_bg_af = jopt.at("max_bg_af").as_num();
    int art_min_bg_don = int(jopt.at("min_bg_donors").as_int());
    string art_unit_s = jopt.at("bg_unit").as_str();
    BgUnit art_unit = (art_unit_s == "donor")
                          ? BgUnit::Donor
                          : (art_unit_s == "library"
                                 ? BgUnit::Library
                                 : throw runtime_error("invalid bg_unit in " + json_path));
    int art_mapq = int(jopt.at("mapq").as_int());
    int art_baseq = int(jopt.at("baseq").as_int());
    int art_max_depth = int(jopt.at("max_depth").as_int());
    bool art_baq = jopt.at("baq").as_bool();
    bool art_redo_baq = jopt.at("redo_baq").as_bool();
    string art_ov_s = jopt.at("overlap_mode").as_str();
    Overlap art_ov =
        (art_ov_s == "htslib")
            ? Overlap::Htslib
            : (art_ov_s == "discard-discordant"
                   ? Overlap::DiscardDiscordant
                   : (art_ov_s == "independent"
                          ? Overlap::Independent
                          : throw runtime_error("invalid overlap_mode in " + json_path)));

    if (art_min_dp != opt.min_dp)
        throw runtime_error("--min-dp does not match --bg-model (" + std::to_string(opt.min_dp) +
                            " vs " + std::to_string(art_min_dp) + ")");
    if (std::abs(art_max_bg_af - opt.max_bg_af) > 1e-12)
        throw runtime_error("--max-bg-af does not match --bg-model");
    if (art_unit != opt.bg_unit)
        throw runtime_error("--bg-unit does not match --bg-model");
    if (art_mapq != opt.mapq || art_baseq != opt.baseq || art_max_depth != opt.max_depth ||
        art_baq != opt.baq || art_redo_baq != opt.redo_baq || art_ov != opt.overlap) {
        throw runtime_error(
            "pileup filtering options (-q/-Q/-d/-B/-E/--overlap-mode) do not match --bg-model");
    }

    const JsonVal& jref = pay.at("reference");
    string expected_csha = compute_contigs_sha256(contigs);
    if (size_t(jref.at("n_contigs").as_int()) != contigs.size() ||
        jref.at("contigs_sha256").as_str() != expected_csha) {
        throw runtime_error("reference FASTA contigs do not match --bg-model");
    }

    TrainedPgModel& tm = art.model;
    tm.model = art_model;
    tm.bg_unit = art_unit;
    tm.min_dp = art_min_dp;
    tm.min_bg_donors = opt.min_bg_donors;
    (void)art_min_bg_don;
    tm.max_bg_af = art_max_bg_af;
    tm.mapq = art_mapq;
    tm.baseq = art_baseq;
    tm.max_depth = art_max_depth;
    tm.baq = art_baq;
    tm.redo_baq = art_redo_baq;
    tm.overlap = art_ov;
    tm.contigs = contigs;
    tm.contigs_sha256 = expected_csha;
    tm.target_seq_sha256 = jref.at("target_seq_sha256").as_str();

    for (const auto& jiv : pay.at("targets").as_arr()) {
        tm.targets.push_back(
            {int32_t(jiv.at("rid").as_int()), jiv.at("begin").as_int(), jiv.at("end").as_int()});
    }
    for (const auto& jb_arr : pay.at("blocks").as_arr()) {
        vector<GenomicInterval> bivs;
        for (const auto& jiv : jb_arr.as_arr()) {
            bivs.push_back({int32_t(jiv.at("rid").as_int()), jiv.at("begin").as_int(),
                            jiv.at("end").as_int()});
        }
        tm.block_plan.blocks.push_back(std::move(bivs));
    }
    for (const auto& ju : pay.at("bg_units").as_arr())
        tm.cohort.bg_unit_names.push_back(ju.as_str());
    tm.cohort.unit_to_bg_libs.resize(tm.cohort.bg_unit_names.size());

    std::unordered_map<string, int> unit_map;
    for (size_t u = 0; u < tm.cohort.bg_unit_names.size(); ++u)
        unit_map[tm.cohort.bg_unit_names[u]] = int(u);

    for (const auto& js : pay.at("cohort_samples").as_arr()) {
        int s_idx = int(tm.cohort.sample_names.size());
        tm.cohort.sample_names.push_back(js.at("name").as_str());
        tm.cohort.donor_names.push_back(js.at("donor").as_str());
        tm.cohort.unit_names.push_back(js.at("unit").as_str());
        bool is_bg = js.at("is_bg").as_bool();
        tm.cohort.is_bg.push_back(is_bg ? 1 : 0);
        int bg_lib = int(js.at("bg_lib_idx").as_int());
        int excl_u = int(js.at("excl_unit").as_int());
        tm.cohort.sample_to_bg_lib.push_back(bg_lib);
        tm.cohort.sample_excl_unit.push_back(excl_u);
        if (is_bg) {
            if (bg_lib != int(tm.cohort.bg_lib_to_sample.size()))
                throw runtime_error("inconsistent bg_lib_idx ordering in " + json_path);
            auto uit = unit_map.find(tm.cohort.unit_names.back());
            if (uit == unit_map.end())
                throw runtime_error("inconsistent bg_unit mapping in " + json_path);
            tm.cohort.bg_lib_to_sample.push_back(s_idx);
            tm.cohort.bg_lib_to_unit.push_back(uit->second);
            tm.cohort.unit_to_bg_libs[size_t(uit->second)].push_back(bg_lib);
        }
    }

    for (const auto& jc : pay.at("chunks").as_arr()) {
        art.chunks.push_back({int32_t(jc.at("rid").as_int()), jc.at("begin").as_int(),
                              jc.at("end").as_int(), uint32_t(jc.at("count").as_int()),
                              jc.at("voff").as_int()});
    }

    // Verify .counts.gz checksum and load fold tensors
    if (!std::filesystem::exists(counts_path))
        throw runtime_error("missing background model counts file: " + counts_path);
    string expected_counts_sha = pay.at("counts_sha256").as_str();
    if (sha256_file(counts_path) != expected_counts_sha) {
        throw runtime_error("background model counts SHA-256 mismatch (corrupted): " + counts_path);
    }

    std::unique_ptr<BGZF, decltype(&bgzf_close)> fp(bgzf_open(counts_path.c_str(), "r"),
                                                    bgzf_close);
    if (!fp) throw runtime_error("cannot open BGZF background counts: " + counts_path);
    char magic[8];
    bg_read_bytes(fp.get(), magic, 8);
    if (std::memcmp(magic, BG_MAGIC, 8) != 0 || bg_read_u32(fp.get()) != 1)
        throw runtime_error("invalid BGZF header in " + counts_path);

    uint32_t nb = bg_read_u32(fp.get());
    uint32_t ne = bg_read_u32(fp.get());
    uint32_t nbl = bg_read_u32(fp.get());
    uint32_t nbu = bg_read_u32(fp.get());
    uint32_t ns = bg_read_u32(fp.get());
    (void)bg_read_u8(fp.get());
    if (nb != tm.block_plan.blocks.size() || ne != tm.cohort.bg_unit_names.size() + 1 ||
        nbl != tm.cohort.bg_lib_to_sample.size() || nbu != tm.cohort.bg_unit_names.size() ||
        ns != tm.cohort.sample_names.size()) {
        throw runtime_error("dimension mismatch between metadata and counts in " + counts_path);
    }

    tm.n_blocks = int(nb);
    tm.n_excl_states = int(ne);
    tm.ext_pass1_rate192.resize(nb);
    tm.ext_pass1_rate6.resize(nb);
    for (uint32_t b = 0; b < nb; ++b) {
        for (int c = 0; c < N_CTX192; ++c)
            tm.ext_pass1_rate192[b][size_t(c)] = bg_read_f64(fp.get());
        for (int s6 = 0; s6 < N_SUB6; ++s6)
            tm.ext_pass1_rate6[b][size_t(s6)] = bg_read_f64(fp.get());
    }

    tm.folds.resize(size_t(ne) * size_t(nb));
    for (uint32_t u = 0; u < ne; ++u) {
        for (uint32_t b = 0; b < nb; ++b) {
            FoldParameters& f = tm.folds[size_t(u) * size_t(nb) + size_t(b)];
            f.a_glob = bg_read_f64(fp.get());
            f.b_glob = bg_read_f64(fp.get());
            for (int s6 = 0; s6 < N_SUB6; ++s6) {
                f.a6[size_t(s6)] = bg_read_f64(fp.get());
                f.b6[size_t(s6)] = bg_read_f64(fp.get());
                f.tier6[size_t(s6)] = bg_read_u8(fp.get());
            }
            for (int c = 0; c < N_CTX192; ++c) {
                f.a192[size_t(c)] = bg_read_f64(fp.get());
                f.b192[size_t(c)] = bg_read_f64(fp.get());
                f.tier192[size_t(c)] = bg_read_u8(fp.get());
            }
            f.hard_gated = (bg_read_u8(fp.get()) != 0);
            f.kappa0 = bg_read_f64(fp.get());
            f.c0 = bg_read_f64(fp.get());
            for (int m = 0; m < N_SUB12; ++m) {
                f.kappa_m[size_t(m)] = bg_read_f64(fp.get());
                f.c_m[size_t(m)] = bg_read_f64(fp.get());
                f.q05_m[size_t(m)] = bg_read_f64(fp.get());
                f.q95_m[size_t(m)] = bg_read_f64(fp.get());
            }
            f.s_bg_lib.assign(size_t(nbl) * N_SUB12, 1.0);
            if (!f.hard_gated) {
                for (uint32_t k = 0; k < nbl; ++k)
                    for (int m = 0; m < N_SUB12; ++m)
                        f.s_bg_lib[size_t(k) * N_SUB12 + size_t(m)] = bg_read_f64(fp.get());
            }
        }
    }

    tm.cohort_sample_mult.resize(size_t(ns) * size_t(nb) * N_SUB12);
    for (double& v : tm.cohort_sample_mult) v = bg_read_f64(fp.get());

    if (timings) {
        timings->load_sec +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
    return art;
}

vector<BgLocusRecord> read_bg_locus_slice(const LoadedBgArtifact& art, int32_t rid,
                                          int64_t begin_pos0, int64_t end_pos0) {
    vector<BgLocusRecord> out;
    if (end_pos0 <= begin_pos0 || art.chunks.empty()) return out;

    const size_t n_bg_libs = art.model.cohort.bg_lib_to_sample.size();
    std::unique_ptr<BGZF, decltype(&bgzf_close)> fp(bgzf_open(art.counts_path.c_str(), "r"),
                                                    bgzf_close);
    if (!fp) throw runtime_error("cannot open BGZF background counts: " + art.counts_path);

    for (const auto& ck : art.chunks) {
        if (ck.rid < rid || (ck.rid == rid && ck.end_pos0 <= begin_pos0)) continue;
        if (ck.rid > rid || (ck.rid == rid && ck.begin_pos0 >= end_pos0)) break;
        if (bgzf_seek(fp.get(), ck.voffset, SEEK_SET) != 0)
            throw runtime_error("BGZF seek failed in " + art.counts_path);
        uint32_t cnt = bg_read_u32(fp.get());
        if (cnt != ck.count)
            throw runtime_error("corrupted chunk header in " + art.counts_path);
        for (uint32_t i = 0; i < cnt; ++i) {
            BgLocusRecord r;
            r.rid = bg_read_i32(fp.get());
            r.pos0 = bg_read_i64(fp.get());
            r.block_id = bg_read_u16(fp.get());
            r.ref_nt = bg_read_u8(fp.get());
            r.flank_l = bg_read_u8(fp.get());
            r.flank_r = bg_read_u8(fp.get());
            r.hp_mask = bg_read_u8(fp.get());
            r.ext_clean_mask = bg_read_u8(fp.get());
            r.bg_dp.resize(n_bg_libs);
            for (size_t k = 0; k < n_bg_libs; ++k) r.bg_dp[k] = bg_read_i32(fp.get());
            uint16_t nnz = bg_read_u16(fp.get());
            for (uint16_t z = 0; z < nnz; ++z) {
                uint16_t k_idx = bg_read_u16(fp.get());
                uint8_t ant = bg_read_u8(fp.get());
                int32_t ao = bg_read_i32(fp.get());
                if (k_idx >= n_bg_libs || ant >= 4)
                    throw runtime_error("out-of-bounds sparse entry in " + art.counts_path);
                r.bg_alt[ant].push_back({k_idx, ao});
            }
            if (r.rid == rid && r.pos0 >= begin_pos0 && r.pos0 < end_pos0)
                out.push_back(std::move(r));
        }
    }
    return out;
}

} // namespace ns::pg


