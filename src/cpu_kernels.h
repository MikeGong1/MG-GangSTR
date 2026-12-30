#ifndef GANGSTR_CPU_KERNELS_H
#define GANGSTR_CPU_KERNELS_H

#include <cstddef>
#include <cstdint>
#include <string>

struct ReadRecord;

namespace cpu {
// A full match certifies both endpoints. A lower bound on a diagonal may
// also prove the byte pass has to saturate and be replaced by the word pass.
struct Diagonal {
  int perfect;
  bool saturated;
};

struct Kernels {
  const char* name;
  void (*decode)(int, const uint8_t*, const uint8_t*, char*, char*);
  bool (*stretch)(const std::string&, const std::string&, int32_t*, int32_t*);
  Diagonal (*probe)(const int8_t*, int, const int8_t*, int, int);
  void (*accumulate)(const ReadRecord*, size_t, size_t, const double*, double*);
};

const Kernels& kernels();
}  // namespace cpu
#endif
