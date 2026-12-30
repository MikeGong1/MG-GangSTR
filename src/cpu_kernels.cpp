// Runtime dispatch keeps the baseline binary usable without AVX. No variant
// may reassociate evidence or change GangSTR's original read alphabet.
#include "src/cpu_kernels.h"
#include "src/likelihood_maximizer.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define GANGSTR_X86_DISPATCH
#endif

namespace cpu {
namespace {

void decode_scalar(int n, const uint8_t* seq, const uint8_t* qual, char* bases, char* scores) {
  for (int i = 0; i < n; ++i) {
    bases[i] = HTSLIB_INT_TO_BASE[bam_seqi(seq, i)];
    scores[i] = static_cast<char>(qual[i] + 33);
  }
}

bool stretch_scalar(const std::string& seq, const std::string& motif, int32_t* longest, int32_t* total) {
  const int period = motif.size();
  const int limit = static_cast<int>(seq.size()) - period;
  *longest = *total = 0;
  int run = 0;
  // Preserve the strict upper bound in GangSTR 2.5, even on an exact suffix.
  for (int i = 0; i < limit; ) {
    if (std::memcmp(seq.data() + i, motif.data(), period) == 0) {
      ++*total;
      *longest = std::max(*longest, ++run);
      i += period;
    } else {
      ++i;
      run = 0;
    }
  }
  return true;
}

void accumulate_scalar(const ReadRecord* draws, size_t n, size_t width, const double* scores, double* sums) {
  for (size_t i = 0; i < n; ++i) {
    if (draws[i].read_type == RC_OFFT) continue;
    const double* src = scores + draws[i].row * width;
    double* dst = sums + draws[i].read_type * width;
    for (size_t j = 0; j < width; ++j) dst[j] += src[j];
  }
}

// Translation code 4 (unknown base) is a mismatch even against itself.
// A non-perfect witness certifies only the need for 16-bit scoring; the
// unchanged word DP still determines the winning alignment and both ends.
Diagonal probe_scalar(const int8_t* q, int n, const int8_t* ref, int len, int budget) {
  for (int pos = 0; pos <= len - n; ++pos) {
    int mismatches = 0;
    for (int i = 0; i < n && mismatches <= budget; ++i)
      mismatches += q[i] == 4 || q[i] != ref[pos + i];
    if (mismatches <= budget) return {mismatches ? -1 : pos, mismatches != 0};
  }
  return {-1, false};
}

const Kernels scalar = {"scalar", decode_scalar, stretch_scalar, probe_scalar, accumulate_scalar};

#ifdef GANGSTR_X86_DISPATCH
// Expand each BAM byte to a little-endian word [high nibble, low nibble].
// Each 128-bit shuffle lane has its own copy of GangSTR's 16-symbol table.
__attribute__((target("avx2")))
void decode_avx2(int n, const uint8_t* seq, const uint8_t* qual, char* bases, char* scores) {
  const __m256i lut = _mm256_broadcastsi128_si256(_mm_loadu_si128(
      reinterpret_cast<const __m128i*>(HTSLIB_INT_TO_BASE)));
  int i = 0;
  for (; i <= n - 32; i += 32) {
    const auto bytes = _mm_loadu_si128(reinterpret_cast<const __m128i*>(seq + i / 2));
    const auto p = _mm256_cvtepu8_epi16(bytes);
    const auto idx = _mm256_or_si256(_mm256_srli_epi16(p, 4),
        _mm256_slli_epi16(_mm256_and_si256(p, _mm256_set1_epi16(15)), 8));
    const auto q = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qual + i));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(bases + i), _mm256_shuffle_epi8(lut, idx));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(scores + i), _mm256_add_epi8(q, _mm256_set1_epi8(33)));
  }
  decode_scalar(n - i, seq + i / 2, qual + i, bases + i, scores + i);
}

__attribute__((target("avx512f,avx512bw")))
void decode_avx512(int n, const uint8_t* seq, const uint8_t* qual, char* bases, char* scores) {
  const __m512i lut = _mm512_broadcast_i32x4(_mm_loadu_si128(
      reinterpret_cast<const __m128i*>(HTSLIB_INT_TO_BASE)));
  for (int i = 0; i < n; i += 64) {
    const int count = std::min(64, n - i);
    const __mmask64 lanes = UINT64_MAX >> (64 - count);
    const __mmask64 pairs = (uint64_t(1) << ((count + 1) / 2)) - 1;
    const auto bytes = _mm512_maskz_loadu_epi8(pairs, seq + i / 2);
    const auto p = _mm512_cvtepu8_epi16(_mm512_castsi512_si256(bytes));
    const auto idx = _mm512_or_si512(_mm512_srli_epi16(p, 4),
        _mm512_slli_epi16(_mm512_and_si512(p, _mm512_set1_epi16(15)), 8));
    const auto q = _mm512_maskz_loadu_epi8(lanes, qual + i);
    _mm512_mask_storeu_epi8(bases + i, lanes, _mm512_shuffle_epi8(lut, idx));
    _mm512_mask_storeu_epi8(scores + i, lanes, _mm512_add_epi8(q, _mm512_set1_epi8(33)));
  }
}

// Bits denote matching START positions. Greedy selection is carried across
// vector boundaries, including when a motif overlaps itself.
struct Hits {
  int next = 0, run = 0, longest = 0, total = 0;
  void add(int pos, int period) {
    if (pos < next) return;
    run = (pos == next ? run + 1 : 1);
    next = pos + period;
    longest = std::max(longest, run);
    ++total;
  }
  void consume(uint64_t mask, int base, int period) {
    while (mask) {
      add(base + __builtin_ctzll(mask), period);
      mask &= mask - 1;
    }
  }
};

__attribute__((target("avx2")))
bool stretch_avx2(const std::string& seq, const std::string& motif, int32_t* longest, int32_t* total) {
  const int period = motif.size();
  const int limit = static_cast<int>(seq.size()) - period;
  Hits hits;
  int i = 0;
  for (; i <= limit - 32; i += 32) {
    uint32_t mask = UINT32_MAX;
    for (int j = 0; j < period && mask; ++j) {
      const auto v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(seq.data() + i + j));
      mask &= _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8(motif[j])));
    }
    hits.consume(mask, i, period);
  }
  for (; i < limit; ++i)
    if (std::memcmp(seq.data() + i, motif.data(), period) == 0) hits.add(i, period);
  *longest = hits.longest;
  *total = hits.total;
  return true;
}

__attribute__((target("avx512f,avx512bw")))
bool stretch_avx512(const std::string& seq, const std::string& motif, int32_t* longest, int32_t* total) {
  const int period = motif.size();
  const int limit = static_cast<int>(seq.size()) - period;
  Hits hits;
  for (int i = 0; i < limit; i += 64) {
    __mmask64 mask = UINT64_MAX >> (64 - std::min(64, limit - i));
    for (int j = 0; j < period && mask; ++j) {
      const auto v = _mm512_maskz_loadu_epi8(mask, seq.data() + i + j);
      mask &= _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8(motif[j]));
    }
    hits.consume(mask, i, period);
  }
  *longest = hits.longest;
  *total = hits.total;
  return true;
}

__attribute__((target("avx2,popcnt")))
Diagonal probe_avx2(const int8_t* q, int n, const int8_t* ref, int len, int budget) {
  const auto unknown = _mm256_set1_epi8(4);
  for (int pos = 0; pos <= len - n; ++pos) {
    int mismatches = 0, i = 0;
    for (; i <= n - 32 && mismatches <= budget; i += 32) {
      const auto a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(q + i));
      const auto b = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ref + pos + i));
      const auto hits = _mm256_andnot_si256(_mm256_cmpeq_epi8(a, unknown), _mm256_cmpeq_epi8(a, b));
      mismatches += __builtin_popcount(~static_cast<unsigned>(_mm256_movemask_epi8(hits)));
    }
    for (; i < n && mismatches <= budget; ++i)
      mismatches += q[i] == 4 || q[i] != ref[pos + i];
    if (mismatches <= budget) return {mismatches ? -1 : pos, mismatches != 0};
  }
  return {-1, false};
}

__attribute__((target("avx512f,avx512bw,popcnt")))
Diagonal probe_avx512(const int8_t* q, int n, const int8_t* ref, int len, int budget) {
  const auto unknown = _mm512_set1_epi8(4);
  for (int pos = 0; pos <= len - n; ++pos) {
    int mismatches = 0;
    for (int i = 0; i < n && mismatches <= budget; i += 64) {
      const __mmask64 lanes = UINT64_MAX >> (64 - std::min(64, n - i));
      const auto a = _mm512_maskz_loadu_epi8(lanes, q + i);
      const auto b = _mm512_maskz_loadu_epi8(lanes, ref + pos + i);
      const __mmask64 misses = _mm512_cmpneq_epi8_mask(a, b) | _mm512_cmpeq_epi8_mask(a, unknown);
      mismatches += __builtin_popcountll(misses & lanes);
    }
    if (mismatches <= budget) return {mismatches ? -1 : pos, mismatches != 0};
  }
  return {-1, false};
}

// Each lane is a separate candidate. There is no horizontal reduction:
// draws are visited in exactly the GSL order, including duplicate reads.
__attribute__((target("avx2")))
void accumulate_avx2(const ReadRecord* draws, size_t n, size_t width, const double* scores, double* sums) {
  for (size_t i = 0; i < n; ++i) {
    if (draws[i].read_type == RC_OFFT) continue;
    const double* src = scores + draws[i].row * width;
    double* dst = sums + draws[i].read_type * width;
    size_t j = 0;
    for (; j + 4 <= width; j += 4) {
      _mm256_storeu_pd(dst + j, _mm256_add_pd(_mm256_loadu_pd(dst + j), _mm256_loadu_pd(src + j)));
    }
    for (; j < width; ++j) dst[j] += src[j];
  }
}

__attribute__((target("avx512f")))
void accumulate_avx512(const ReadRecord* draws, size_t n, size_t width, const double* scores, double* sums) {
  const size_t last = width - (width % 8);
  const __mmask8 tail = (1u << (width % 8)) - 1;
  for (size_t i = 0; i < n; ++i) {
    if (draws[i].read_type == RC_OFFT) continue;
    const double* src = scores + draws[i].row * width;
    double* dst = sums + draws[i].read_type * width;
    for (size_t j = 0; j < last; j += 8)
      _mm512_storeu_pd(dst + j, _mm512_add_pd(_mm512_loadu_pd(dst + j), _mm512_loadu_pd(src + j)));
    if (tail) {
      const auto x = _mm512_maskz_loadu_pd(tail, dst + last);
      const auto y = _mm512_maskz_loadu_pd(tail, src + last);
      _mm512_mask_storeu_pd(dst + last, tail, _mm512_add_pd(x, y));
    }
  }
}

const Kernels avx2 = {"avx2", decode_avx2, stretch_avx2, probe_avx2, accumulate_avx2};
const Kernels avx512 = {"avx512", decode_avx512, stretch_avx512, probe_avx512, accumulate_avx512};
#endif

const Kernels& choose() {
  // The override is for matched-kernel validation, never a genotype option.
  const char* env = std::getenv("GANGSTR_CPU_ISA");
  const std::string mode = env ? env : "auto";
  if (mode == "scalar") return scalar;
#ifdef GANGSTR_X86_DISPATCH
  if ((mode == "auto" || mode == "avx512") &&
      __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
      __builtin_cpu_supports("popcnt")) return avx512;
  if ((mode == "auto" || mode == "avx2") && __builtin_cpu_supports("avx2") &&
      __builtin_cpu_supports("popcnt")) return avx2;
#endif
  if (mode == "auto") return scalar;
  throw std::runtime_error("Unsupported GANGSTR_CPU_ISA: " + mode);
}

}  // namespace

const Kernels& kernels() {
  static const Kernels& selected = choose();
  return selected;
}

}  // namespace cpu
