/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef CHUNKMAKER_HPP
#define CHUNKMAKER_HPP

#include "Basics.hpp"
#include <atomic>
#include <functional>

//////////////////////////////////////////////////////////////////////

/** The ChunkMaker class implements a heuristic for chopping a range of indices from zero to
    \f$N-1\f$ into smaller ranges of consecutive indices called \em chunks. An instance of the
    ChunkMaker class is used, for example, by some Parallel subclasses to distribute a range of
    tasks over parallel execution threads and/or processes. Assuming that each index maps to a
    particular task, the function performing the tasks is repeatedly handed the first index of the
    chunk and the number of indices in the chunk, and it is expected to iterate over the specified
    index range. The chunk sizes are determined by the heuristic in the ChunkMaker object to
    achieve optimal load balancing given the available parallel resources, while still maximally
    reducing the overhead of handing out the chunks.

    The size of a chunk is a compromise. If the chunks are too large, some threads are still
    working on their last chunk while the other threads have nothing left to do. This happens
    especially when the tasks that take a long time have consecutive indices, for example because
    they represent the photon packets launched from a dense region. If the chunks are too small,
    handing them out takes too much time, especially when a chunk must be requested from another
    process. Also, the target function may need to perform some work at the start of each chunk.
    The heuristic takes the following considerations into account:

    - A chunk contains at most 1/50 of the average number of indices per thread, so that even a
      loop that takes little time is reasonably balanced.

    - A chunk should take no more than 0.25 seconds, regardless of the duration of the loop. The
      corresponding number of indices is estimated from the time spent by the same thread on its
      previous chunk. Because there is no such information for the first chunk, that chunk is 32
      times smaller than the maximum size, and the size grows by at most a factor of four from one
      chunk to the next.

    - The chunks become smaller towards the end of the loop, so that all threads finish at nearly
      the same time. Specifically, a chunk contains at most half of the remaining number of indices
      divided by the total number of threads.

    A chunk always contains at least one index.

    In a program with multiple processes, a ChunkMaker object in one of the processes hands out the
    chunks to all threads in all processes. Each of the other processes has its own ChunkMaker
    object to keep track of the time spent on the chunks handled by its threads. */
class ChunkMaker
{
public:
    /** The default (and only) constructor initializes the ChunkMaker object to an empty range. */
    ChunkMaker();

    /** This function initializes the ChunkMaker object to the specified range (from zero to
        \f$N-1\f$), using the specified number of threads in each process and the specified number
        of processes to help determine the appropriate chunk sizes. */
    void initialize(size_t maxIndex, int numThreads, int numProcs = 1);

    /** This function returns the preferred number of indices in the next chunk for the thread with
        the specified index, given the time spent by the thread on its previous chunk. The thread
        index ranges from zero to the number of threads in the current process minus one. The
        function should be called only from the thread with that index. */
    size_t preferredSize(int threadIndex) const;

    /** This function gets the next chunk, or the specified number of consecutive chunks combined
        into a single index range, given the preferred number of indices in each chunk. It returns
        the first index and the number of indices in the range. The number of indices may be
        smaller than requested, depending on the number of remaining indices. If no more indices
        are available, both returned values are zero. This function uses atomic operations to
        obtain the index range so it can safely be called from multiple concurrent execution
        threads. */
    std::pair<size_t, size_t> next(size_t preferredSize, int numChunks = 1);

    /** This function calls the specified target with the specified first index and number of
        indices, and remembers the time spent by the target for the thread with the specified
        index. The function can safely be called from multiple concurrent execution threads with a
        different thread index, as long as the target function is thread-safe as well. */
    void call(int threadIndex, const std::function<void(size_t firstIndex, size_t numIndices)>& target,
              size_t firstIndex, size_t numIndices);

    /** This function gets the next chunk for the thread with the specified index, and if one is
        still available, it calls the specified target with the corresponding first index and
        number of indices, and returns true. If no more chunks are available, the target is not
        invoked and this function returns false. The function can safely be called from multiple
        concurrent execution threads with a different thread index, as long as the target function
        is thread-safe as well. */
    bool callForNext(int threadIndex, const std::function<void(size_t firstIndex, size_t numIndices)>& target);

private:
    // information on the previous chunk handled by a thread
    struct PreviousChunk
    {
        size_t numIndices{0};  // the number of indices, or zero if there is no previous chunk
        double duration{0.};   // the time spent on the chunk, in seconds
    };

    size_t _maxIndex{0};                // the maximum index (i.e. limiting the last chunk)
    size_t _numThreads{0};              // the total number of threads in all processes
    size_t _maxChunkSize{1};            // the maximum number of indices in a chunk
    std::atomic<size_t> _nextIndex{0};  // the first index of the next available chunk
    vector<PreviousChunk> _previousv;   // the previous chunk for each thread in the current process
};

//////////////////////////////////////////////////////////////////////

#endif
