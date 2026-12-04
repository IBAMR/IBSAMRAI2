#include "tbox/Allocator.h"
#include "tbox/Utilities.h"

#include <cmath>
#include <cstdlib>
#include <deque>
#include <iterator>
#include <vector>

namespace SAMRAI {
namespace tbox {

namespace {
// Stop with the number of bytes requested, whatever block size serves it,
// so the message does not depend on how the pools round requests.
void stopOnFailedAllocation(const std::size_t n_bytes)
{
   TBOX_ERROR("tbox::Allocator: could not allocate " << n_bytes
              << " bytes." << std::endl);
}

/**
 * Whether or not the Allocator is available.
 *
 * In unusual circumstances (e.g., tbox::Array objects destroyed after main()
 * finishes) we may need to deallocate memory after the Allocator has been
 * destroyed. In that case simply deallocate the memory.
 */
static bool s_is_available = false;

std::size_t get_block_id(const std::size_t block_size) {
  return (block_size < 2 ? 0 : std::ilogb(block_size - 1) + 1);
}

/**
 * Requests up to 2 MiB use the pool of the next power of two. A larger
 * request of n bytes, with b < n <= 2 b for b = 2 MiB times a power of two,
 * uses one of eight pools per octave, of blocks of b + k b / 8 bytes for k
 * from 1 to 8: a block is at most 12.5% larger than the request.
 */
const std::size_t s_large_threshold = std::size_t(2) * 1024 * 1024;
const std::size_t s_first_large_id = 22;
const std::size_t s_pools_per_octave = 8;

/**
 * Free blocks above 2 MiB stay in a list in the order they were freed. When
 * their total exceeds the peak of the bytes in large blocks in use, the oldest
 * return to the system.
 */
std::size_t s_large_bytes_in_use = 0;
std::size_t s_large_bytes_peak = 0;
std::size_t s_large_bytes_free = 0;

void get_pool(const std::size_t n_bytes, std::size_t &pool_id,
              std::size_t &block_size) {
  if (n_bytes <= s_large_threshold) {
    pool_id = get_block_id(n_bytes);
    block_size = std::size_t(1) << pool_id;
    return;
  }
  std::size_t octave = 0;
  std::size_t base = s_large_threshold;
  while (base < n_bytes - base) {
    base *= 2;
    ++octave;
  }
  const std::size_t step = base / s_pools_per_octave;
  const std::size_t steps = (n_bytes - base + step - 1) / step;
  pool_id = s_first_large_id + s_pools_per_octave * octave + (steps - 1);
  block_size = base + steps * step;
}

/**
 * Manually manage the pools of blocks up to 2 MiB, one for each power of two.
 *
 * The pools must be deleted (and their stored buffers freed) in
 * Allocator::~Allocator(). At the same time, it is preferrable to not make them
 * class members so they can be used in static functions (and also so we do not
 * need to make them visible outside this translation unit), so they need to be
 * created, but not destroyed by static functions: hence, create them with
 * pointers and destroy them in Allocator::~Allocator().
 *
 * Rather than allocating on the heap, create them in a static buffer to
 * decrease the chance a second exception (std::bad_alloc) is thrown if we
 * allocate during stack unwinding.
 */
std::vector<std::vector<void *>> *&
get_block_stacks()
{
  using vector_type = std::vector<std::vector<void *>>;
  alignas(vector_type) static char buffer[sizeof(vector_type)];
  static auto *s_block_stacks = new(buffer) vector_type();
  return s_block_stacks;
}

std::deque<std::pair<void*, std::size_t>> *&
get_large_blocks()
{
  using deque_type = std::deque<std::pair<void*, std::size_t>>;
  alignas(deque_type) static char buffer[sizeof(deque_type)];
  static auto *s_large_blocks = new(buffer) deque_type();
  return s_large_blocks;
}
}

Allocator &
Allocator::getAllocator() {
  // We create exactly one Allocator so that all allocations are pooled.
  static Allocator s_allocator;
  return s_allocator;
}

Allocator::Allocator() {
   s_is_available = true;
}

Allocator::~Allocator() {
  for (auto &block_stack : *get_block_stacks()) {
    for (auto &block : block_stack) {
      std::free(block);
     }
  }

  for (auto &pair : *get_large_blocks()) {
    std::free(pair.first);
  }

  // 1 of 2: we may run ~Allocator() before every ~Array() is run. To
  // avoid problems, clear data and set the boolean to false
  (*get_block_stacks()).~vector();
  get_block_stacks() = nullptr;
  (*get_large_blocks()).~deque();
  get_large_blocks() = nullptr;
  s_is_available = false;
}

std::pair<bool, void *>
Allocator::internal_allocate(std::size_t n_bytes) {
  if (!s_is_available) {
     // In unusual circumstances (such as code running after main() finishes) we
     // may allocate memory after ~Allocator() is called: in that case, just
     // completely ignore the pool infrastructure
     auto *block = std::malloc(n_bytes);
     if (block == nullptr) {
        stopOnFailedAllocation(n_bytes);
     }
     return std::make_pair(true, block);
  }

  std::size_t block_id = 0, allocation_size = 0;
  get_pool(n_bytes, block_id, allocation_size);
  if (allocation_size < n_bytes) {
     stopOnFailedAllocation(n_bytes);
  }
  TBOX_ASSERT(allocation_size >= n_bytes);
  if (block_id >= s_first_large_id) {
    s_large_bytes_in_use += allocation_size;
    if (s_large_bytes_in_use > s_large_bytes_peak) {
      s_large_bytes_peak = s_large_bytes_in_use;
    }
    // Reuse the most recently freed block of this size.
    auto &large_blocks = *get_large_blocks();
    for (auto it = large_blocks.rbegin(); it != large_blocks.rend(); ++it) {
      if (it->second == allocation_size) {
        auto *block = it->first;
        large_blocks.erase(std::next(it).base());
        s_large_bytes_free -= allocation_size;
        return std::make_pair(false, block);
      }
    }
    auto *block = std::malloc(allocation_size);
    if (block == nullptr) {
       stopOnFailedAllocation(n_bytes);
    }
    return std::make_pair(true, block);
  }

  auto &block_stacks = *get_block_stacks();
  if (block_id >= block_stacks.size()) {
    block_stacks.resize(block_id + 1);
  }

  bool new_allocation = false;
  if (block_stacks[block_id].empty()) {
    auto block = std::malloc(allocation_size);
    if (block == nullptr) {
       stopOnFailedAllocation(n_bytes);
    }
    new_allocation = true;
    block_stacks[block_id].push_back(block);
  }

  auto *block = block_stacks[block_id].back();
  block_stacks[block_id].pop_back();
  return std::make_pair(new_allocation, block);
}

void
Allocator::internal_deallocate(void *buffer, std::size_t n_bytes) {
  if (!s_is_available) {
    // 2 of 2: don't return memory to the Allocator if it has already been
    // destructed
    std::free(buffer);
  } else {
    std::size_t block_id = 0, allocation_size = 0;
    get_pool(n_bytes, block_id, allocation_size);
    TBOX_ASSERT(allocation_size >= n_bytes);
    if (block_id >= s_first_large_id) {
      TBOX_ASSERT(s_large_bytes_in_use >= allocation_size);
      s_large_bytes_in_use -= allocation_size;
      auto &large_blocks = *get_large_blocks();
      large_blocks.emplace_back(buffer, allocation_size);
      s_large_bytes_free += allocation_size;
      while (s_large_bytes_free > s_large_bytes_peak) {
        std::free(large_blocks.front().first);
        s_large_bytes_free -= large_blocks.front().second;
        large_blocks.pop_front();
      }
      return;
    }
    auto &block_stacks = *get_block_stacks();
    TBOX_ASSERT(block_id < block_stacks.size());
    block_stacks[block_id].push_back(buffer);
    // Every 65536th free of a small block, free three quarters of the blocks
    // in every small pool, so that blocks freed after a peak in memory use
    // return to the system.
    static std::size_t counter = 0;
    ++counter;
    if (counter % 65536 == 0) {
        for (auto &block_stack : block_stacks) {
            const auto n_frees = 3 * block_stack.size() / 4;
            for (std::size_t i = 0; i < n_frees; ++i) {
                std::free(block_stack[i]);
            }
            block_stack.erase(block_stack.begin(),
                              block_stack.begin() + n_frees);
        }
    }
  }
}

}
}
