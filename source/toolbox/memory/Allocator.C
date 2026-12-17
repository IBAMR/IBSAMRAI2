#include "tbox/Allocator.h"
#include "tbox/Utilities.h"

#include <cmath>
#include <cstdlib>
#include <iterator>
#include <list>
#include <map>
#include <new>
#include <vector>

namespace SAMRAI {
namespace tbox {

namespace {
// Report the requested size, not the size of the block that serves it.
void stop_on_failed_allocation(const std::size_t n_bytes)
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

/**
 * Requests up to 2 MiB use a block of the next power of two. A larger request
 * uses a block of exactly its size.
 *
 * Free blocks above 2 MiB stay in a list in the order they were freed. When
 * their total exceeds the peak of the bytes in large blocks in use, the oldest
 * return to the system. A second index finds the most recently freed block of
 * a given size without searching the list.
 */
constexpr std::size_t s_large_threshold = 2 * 1024 * 1024;
std::size_t s_large_bytes_in_use = 0;
std::size_t s_large_bytes_peak = 0;
std::size_t s_large_bytes_free = 0;

std::size_t get_block_id(const std::size_t block_size) {
  return (block_size < 2 ? 0 : std::ilogb(block_size - 1) + 1);
}

/**
 * Manually manage the pools of smaller and larger objects.
 *
 * These objects must be deleted (and their stored buffers freed) in
 * Allocator::~Allocator(). At the same time, it is preferrable to not make them
 * class members so they can be used in static functions (and also so we do not
 * need to make them visible outside this translation unit), so they need to be
 * created, but not destroyed by static functions: hence, create them with
 * pointers and destroy them in Allocator::~Allocator().
 *
 * Rather than allocating on the heap, create these objects in static buffers to
 * decrease the chance a second exception (std::bad_alloc) is thrown if we
 * allocate during stack unwinding. Caching a freed large block allocates a list
 * node and an index node. Since deallocation runs in destructors, a failure
 * there returns the block to the system instead of throwing.
 */
std::vector<std::vector<void *>> *&
get_block_stacks()
{
  using vector_type = std::vector<std::vector<void *>>;
  alignas(vector_type) static char buffer[sizeof(vector_type)];
  static auto *s_block_stacks = new(buffer) vector_type();
  return s_block_stacks;
}

// Free large blocks and their sizes, oldest first.
using large_block_list = std::list<std::pair<void *, std::size_t>>;

// Free large blocks by size. Blocks of one size are in the order they were
// freed, since std::multimap inserts after the elements with the same key.
using large_block_index =
  std::multimap<std::size_t, large_block_list::iterator>;

large_block_list *&
get_large_blocks()
{
  alignas(large_block_list) static char buffer[sizeof(large_block_list)];
  static auto *s_large_blocks = new(buffer) large_block_list();
  return s_large_blocks;
}

large_block_index *&
get_large_blocks_by_size()
{
  alignas(large_block_index) static char buffer[sizeof(large_block_index)];
  static auto *s_large_blocks_by_size = new(buffer) large_block_index();
  return s_large_blocks_by_size;
}

void
record_large_block_in_use(const std::size_t n_bytes)
{
  s_large_bytes_in_use += n_bytes;
  if (s_large_bytes_in_use > s_large_bytes_peak) {
    s_large_bytes_peak = s_large_bytes_in_use;
  }
}

// Remove the most recently freed block of exactly n_bytes from the cache and
// return it, or return nullptr if there is none.
void *
take_free_large_block(const std::size_t n_bytes)
{
  auto &by_size = *get_large_blocks_by_size();
  const auto same_size = by_size.equal_range(n_bytes);
  if (same_size.first == same_size.second) {
    return nullptr;
  }
  const auto newest = std::prev(same_size.second);
  auto *block = newest->second->first;
  get_large_blocks()->erase(newest->second);
  by_size.erase(newest);
  s_large_bytes_free -= n_bytes;
  return block;
}

// Add a freed block to the cache, then return the oldest free blocks to the
// system while their total exceeds the peak in use.
void
keep_free_large_block(void *buffer, const std::size_t n_bytes)
{
  auto &large_blocks = *get_large_blocks();
  auto &by_size = *get_large_blocks_by_size();
  try {
    large_blocks.emplace_back(buffer, n_bytes);
  } catch (const std::bad_alloc &) {
    std::free(buffer);
    return;
  }
  try {
    by_size.emplace(n_bytes, std::prev(large_blocks.end()));
  } catch (const std::bad_alloc &) {
    large_blocks.pop_back();
    std::free(buffer);
    return;
  }
  s_large_bytes_free += n_bytes;
  while (s_large_bytes_free > s_large_bytes_peak) {
    // The oldest free block is also the first entry of its size.
    const auto oldest = large_blocks.begin();
    const auto entry = by_size.lower_bound(oldest->second);
    TBOX_ASSERT(entry != by_size.end() && entry->second == oldest);
    by_size.erase(entry);
    std::free(oldest->first);
    s_large_bytes_free -= oldest->second;
    large_blocks.erase(oldest);
  }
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
  (*get_large_blocks_by_size()).~large_block_index();
  get_large_blocks_by_size() = nullptr;
  (*get_large_blocks()).~large_block_list();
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
       stop_on_failed_allocation(n_bytes);
     }
     return std::make_pair(true, block);
  }

  if (n_bytes <= s_large_threshold) {
    const auto block_id = get_block_id(n_bytes);
    const std::size_t allocation_size = std::size_t(1) << block_id;
    TBOX_ASSERT(allocation_size >= n_bytes);
    auto &block_stacks = *get_block_stacks();
    if (block_id >= block_stacks.size()) {
      block_stacks.resize(block_id + 1);
    }

    bool new_allocation = false;
    if (block_stacks[block_id].empty()) {
      auto block = std::malloc(allocation_size);
      if (block == nullptr) {
        stop_on_failed_allocation(n_bytes);
      }
      new_allocation = true;
      block_stacks[block_id].push_back(block);
    }

    auto *block = block_stacks[block_id].back();
    block_stacks[block_id].pop_back();
    return std::make_pair(new_allocation, block);
  } else {
    bool new_allocation = false;
    auto *block = take_free_large_block(n_bytes);
    if (block == nullptr) {
      block = std::malloc(n_bytes);
      if (block == nullptr) {
        stop_on_failed_allocation(n_bytes);
      }
      new_allocation = true;
    }
    // Count the block only once it exists, so that a failed request does not
    // raise the peak.
    record_large_block_in_use(n_bytes);
    return std::make_pair(new_allocation, block);
  }
}

void
Allocator::internal_deallocate(void *buffer, std::size_t n_bytes) {
  if (!s_is_available) {
    // 2 of 2: don't return memory to the Allocator if it has already been
    // destructed
    std::free(buffer);
  } else {
    if (n_bytes <= s_large_threshold) {
      auto &block_stacks = *get_block_stacks();
      // Deallocation runs in destructors, so if the free list cannot grow,
      // return the block to the system instead of throwing.
      try {
        block_stacks[get_block_id(n_bytes)].push_back(buffer);
      } catch (const std::bad_alloc &) {
        std::free(buffer);
        return;
      }
      // Every 65536th release of a small block, return three quarters of the
      // free blocks of each size to the system, so that blocks freed in bulk
      // do not stay cached. Profiling over 100 time steps on 8 processors
      // counted about 500k small and 20k large allocations.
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
    } else {
      TBOX_ASSERT(s_large_bytes_in_use >= n_bytes);
      s_large_bytes_in_use -= n_bytes;
      keep_free_large_block(buffer, n_bytes);
    }
  }
}

}
}
