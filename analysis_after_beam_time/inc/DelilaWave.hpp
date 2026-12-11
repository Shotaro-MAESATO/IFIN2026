// DelilaWave.hpp — waveform codec of DELILA's compressed waveform ROOT files
// (`*_wave.root`, tree `wave`, written by delila2wave; TODO 93).
//
// Each waveform is stored in two byte vectors, `wf_lo` and `wf_hi`:
//
//   d[i] = x[i] - x[i-1]  (mod 2^16, x[-1] = 0)   first difference, per waveform
//   z[i] = zigzag(d[i])                           small |d| -> small z
//   wf_lo[i] = z[i] & 0xff,  wf_hi[i] = z[i] >> 8
//
// Baseline noise lives in the low bytes and the high bytes are almost all 0,
// so ROOT's ZSTD codes the two branches separately and far better than one
// int16 branch (3.4x against 1.7x on IFIN2026 run 42). Every entry decodes on
// its own; signed and unsigned samples round-trip bit for bit.
//
// Reading, C++ (no ROOT needed for this header):
//   std::vector<unsigned char>* lo = nullptr; std::vector<unsigned char>* hi = nullptr;
//   t->SetBranchAddress("wf_lo", &lo); t->SetBranchAddress("wf_hi", &hi);
//   std::vector<short> x; dwave::decode(*lo, *hi, x);
// RDataFrame:  df.Define("wf", "dwave::decoded(wf_lo, wf_hi)")
// Python (uproot + numpy), per entry:
//   z = lo.astype('u2') | (hi.astype('u2') << 8)
//   d = (z >> 1) ^ (-(z & 1)).astype('u2')
//   x = np.cumsum(d, dtype='u2').view('i2')
// A waveform from an unsigned ADC (wf_signed = false) reads as x.astype(np.uint16)
// or (unsigned short)x[i].
//
// License: BSD-3-Clause (same as delila-rs).
#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace dwave {

// Bumped only when the byte layout above changes (test_delila_wave.cpp freezes it).
constexpr int kFormatVersion = 1;

// Encode n samples into lo/hi (resized to n; old contents are overwritten).
// LoVec/HiVec: std::vector<unsigned char> or anything with resize() and [].
template <class LoVec, class HiVec>
inline void encode(const short* x, std::size_t n, LoVec& lo, HiVec& hi) {
  lo.resize(n);
  hi.resize(n);
  uint16_t prev = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const uint16_t u = static_cast<uint16_t>(x[i]);
    const uint16_t d = static_cast<uint16_t>(u - prev);
    prev = u;
    // zigzag of d read as int16: (d << 1) ^ (d < 0 ? 0xFFFF : 0)
    const uint16_t z = static_cast<uint16_t>((d << 1) ^ static_cast<uint16_t>(0u - (d >> 15)));
    lo[i] = static_cast<unsigned char>(z & 0xFFu);
    hi[i] = static_cast<unsigned char>(z >> 8);
  }
}

// Decode lo/hi into x. Returns false (and leaves x empty) when the two
// vectors differ in length, which a valid file never has.
// V: std::vector<unsigned char>, ROOT::RVec<unsigned char>, ...
template <class V1, class V2>
inline bool decode(const V1& lo, const V2& hi, std::vector<short>& x) {
  const std::size_t n = lo.size();
  if (hi.size() != n) {
    x.clear();
    return false;
  }
  x.resize(n);
  uint16_t acc = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const uint16_t z = static_cast<uint16_t>(static_cast<uint16_t>(lo[i]) |
                                             static_cast<uint16_t>(static_cast<uint16_t>(hi[i]) << 8));
    acc = static_cast<uint16_t>(acc + ((z >> 1) ^ static_cast<uint16_t>(0u - (z & 1u))));
    x[i] = static_cast<short>(acc);
  }
  return true;
}

// Value-returning form for RDataFrame's Define. Throws on a size mismatch.
template <class V1, class V2>
inline std::vector<short> decoded(const V1& lo, const V2& hi) {
  std::vector<short> x;
  if (!decode(lo, hi, x)) throw std::invalid_argument("dwave::decoded: wf_lo and wf_hi differ in length");
  return x;
}

}  // namespace dwave
