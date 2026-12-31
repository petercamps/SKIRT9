/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "ChunkMaker.hpp"
#include <chrono>

//////////////////////////////////////////////////////////////////////

namespace
{
    // these empirical values achieve good load balancing with little overhead for a wide range of loops
    constexpr size_t minChunksPerThread = 50;  // the minimum number of chunks per thread
    constexpr double maxDuration = 0.25;       // the preferred maximum duration of a chunk, in seconds
    constexpr size_t firstReduction = 32;      // the factor by which the first chunk is smaller than the maximum
    constexpr double maxGrowth = 4.;           // the maximum growth factor from one chunk to the next
    constexpr size_t endReduction = 2;         // the minimum number of chunks per thread in the remaining range
}

//////////////////////////////////////////////////////////////////////

ChunkMaker::ChunkMaker() {}

//////////////////////////////////////////////////////////////////////

void ChunkMaker::initialize(size_t maxIndex, int numThreads, int numProcs)
{
    _maxIndex = maxIndex;
    _numThreads = numThreads * numProcs;
    _maxChunkSize = max(static_cast<size_t>(1), maxIndex / (_numThreads * minChunksPerThread));
    _nextIndex = 0;
    _previousv.assign(numThreads, PreviousChunk());
}

//////////////////////////////////////////////////////////////////////

size_t ChunkMaker::preferredSize(int threadIndex) const
{
    // for the first chunk, we have no information on the duration
    auto [numIndices, duration] = _previousv[threadIndex];
    if (!numIndices) return max(static_cast<size_t>(1), _maxChunkSize / firstReduction);

    // for subsequent chunks, assume that each index takes the same time as in the previous chunk
    double growth = maxGrowth * duration > maxDuration ? maxDuration / duration : maxGrowth;
    return std::clamp(static_cast<size_t>(growth * numIndices), static_cast<size_t>(1), _maxChunkSize);
}

//////////////////////////////////////////////////////////////////////

std::pair<size_t, size_t> ChunkMaker::next(size_t preferredSize, int numChunks)
{
    size_t firstIndex = _nextIndex;
    size_t numIndices = 0;
    do
    {
        // exit if there are no more indices
        if (firstIndex >= _maxIndex) return {0, 0};

        // determine the number of indices, handing out smaller chunks towards the end of the range
        size_t remaining = _maxIndex - firstIndex;
        size_t chunkSize = max(static_cast<size_t>(1), min(preferredSize, remaining / (_numThreads * endReduction)));
        numIndices = min(remaining, chunkSize * numChunks);
    }
    // try again if another thread got here first, in which case firstIndex has been updated
    while (!_nextIndex.compare_exchange_weak(firstIndex, firstIndex + numIndices));

    return {firstIndex, numIndices};
}

//////////////////////////////////////////////////////////////////////

void ChunkMaker::call(int threadIndex, const std::function<void(size_t, size_t)>& target, size_t firstIndex,
                      size_t numIndices)
{
    auto start = std::chrono::steady_clock::now();
    target(firstIndex, numIndices);
    std::chrono::duration<double> duration = std::chrono::steady_clock::now() - start;
    _previousv[threadIndex] = {numIndices, duration.count()};
}

//////////////////////////////////////////////////////////////////////

bool ChunkMaker::callForNext(int threadIndex, const std::function<void(size_t, size_t)>& target)
{
    auto [firstIndex, numIndices] = next(preferredSize(threadIndex));
    if (!numIndices) return false;
    call(threadIndex, target, firstIndex, numIndices);
    return true;
}

//////////////////////////////////////////////////////////////////////
