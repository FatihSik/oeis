// gpu_backend.hpp - small C++ interface to the GPU (Metal on macOS: gpu_backend.mm).
// The GPU only ever sees "plain" slices of prime gaps; everything else stays on the CPU.
#pragma once
#include <cstdint>
#include <functional>
#include <string>

namespace gpu {
// K = rows tracked, slots = batches in flight, slotCols = max columns per batch,
// sliceCols = columns per GPU slice. On failure returns false and info holds the reason;
// on success info holds the device name.
bool init(int K, int slots, int64_t slotCols, int64_t sliceCols, std::string& info);
// a free slot, or -1 if all are busy (the caller then uses the CPU)
int try_acquire();
// gap buffer of a slot: capacity slotCols + K
uint16_t* gaps(int slot);
// run the triangle on the first ncols columns of the slot (gaps 0 .. ncols+K-2);
// done(depth, ok) is called from another thread; the slot is released after done returns
void submit(int slot, int64_t ncols, std::function<void(int, bool)> done);
// give a slot back without submitting
void release(int slot);
}  // namespace gpu
