/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "MultiHybridParallel.hpp"
#include "ProcessManager.hpp"

////////////////////////////////////////////////////////////////////

MultiHybridParallel::MultiHybridParallel(int threadCount)
{
    constructThreads(threadCount);
}

////////////////////////////////////////////////////////////////////

MultiHybridParallel::~MultiHybridParallel()
{
    destroyThreads();
}

////////////////////////////////////////////////////////////////////

void MultiHybridParallel::call(size_t maxIndex, const std::function<void(size_t, size_t)>& target)
{
    // Copy the target function so it can be invoked from the child threads
    _target = target;

    // Initialize the chunk maker
    _chunkMaker.initialize(maxIndex, numThreads(), ProcessManager::size());

    // In the root process, the parent thread serves chunks to other processes
    if (ProcessManager::isRoot())
    {
        // Activate child threads
        activateThreads();

        // Serve chunks to other processes until each of them has received an empty chunk as a terminating signal
        int numActive = ProcessManager::size() - 1;
        while (numActive)
        {
            auto request = ProcessManager::waitForChunkRequest();
            if (hasException()) waitForThreads();  // throws the exception reported by the child thread
            auto [firstIndex, numIndices] = _chunkMaker.next(request.preferredSize, request.numChunks);
            ProcessManager::serveChunkRequest(request.rank, firstIndex, numIndices);
            if (!numIndices) numActive--;
        }

        // wait for our child threads to finish as well
        waitForThreads();
    }

    // In non-root processes, the parent thread requests chunks from the root process
    else
    {
        // Initialize the variables used to synchronize chunk requests with the child threads
        _requests.clear();
        _chunks.assign(numThreads(), Chunk());
        _error = false;
        _done = false;

        // Activate child threads
        activateThreads();

        // Serve chunks to the child threads upon their request
        while (true)
        {
            // Wait for one or more new chunk requests, or for an exception in one of the child threads
            vector<Request> requests;
            {
                std::unique_lock<std::mutex> lock(_mutex);
                while (!_error && _requests.empty()) _conditionParent.wait(lock);

                // After an exception, release any child threads that are waiting for a chunk;
                // the exception is thrown when we wait for our child threads to finish below
                if (_error)
                {
                    _done = true;
                    _conditionChildren.notify_all();
                    break;
                }

                // Handle all outstanding requests at once
                std::swap(requests, _requests);
            }

            // Determine the preferred chunk size corresponding to the average time per index for these threads;
            // because the time per index is inversely proportional to the preferred size, this is a harmonic mean
            size_t numChunks = requests.size();
            double sum = 0.;
            for (const auto& request : requests) sum += 1. / request.preferredSize;
            size_t preferredSize = max(static_cast<size_t>(1), static_cast<size_t>(numChunks / sum));

            // Request the chunks from the root process as a single index range
            auto [firstIndex, numIndices] = ProcessManager::requestChunks(numChunks, preferredSize);

            // Divide the range among the child threads, or tell our child threads that there are no more chunks
            {
                std::unique_lock<std::mutex> lock(_mutex);
                _done = !numIndices;
                for (size_t i = 0; i != numChunks; ++i)
                {
                    size_t begin = i * numIndices / numChunks;
                    size_t end = (i + 1) * numIndices / numChunks;
                    if (end > begin)
                        _chunks[requests[i].threadIndex] = {firstIndex + begin, end - begin};
                    else
                        _requests.push_back(requests[i]);  // there are fewer indices than threads
                }
            }
            _conditionChildren.notify_all();
            if (!numIndices) break;
        }

        // wait for our child threads to finish as well
        waitForThreads();
    }

    // Wait for the other processes to finish this call, so that none of them can request a chunk for the next call
    // while the root process is still serving chunks for this one
    ProcessManager::wait();
}

////////////////////////////////////////////////////////////////////

bool MultiHybridParallel::doSomeWork(int threadIndex)
{
    // In the root process, we share the chunk maker with the parent thread
    if (ProcessManager::isRoot())
    {
        return _chunkMaker.callForNext(threadIndex, _target);
    }

    // In non-root processes, we ask the parent thread to request a chunk from the root process
    else
    {
        // Request a new chunk
        {
            std::unique_lock<std::mutex> lock(_mutex);
            if (_done) return false;  // exit if there are no more chunks
            _requests.push_back({threadIndex, _chunkMaker.preferredSize(threadIndex)});
        }
        _conditionParent.notify_all();

        // Get the new chunk
        Chunk chunk;
        {
            std::unique_lock<std::mutex> lock(_mutex);
            while (!_chunks[threadIndex].numIndices && !_done) _conditionChildren.wait(lock);

            std::swap(chunk, _chunks[threadIndex]);
            if (!chunk.numIndices) return false;  // exit if there are no more chunks
        }

        // Invoke the target function; after an exception, this thread no longer requests chunks,
        // so tell the parent thread to stop waiting for such a request
        try
        {
            _chunkMaker.call(threadIndex, _target, chunk.firstIndex, chunk.numIndices);
        }
        catch (...)
        {
            {
                std::unique_lock<std::mutex> lock(_mutex);
                _error = true;
            }
            _conditionParent.notify_all();
            throw;
        }
        return true;
    }
}

///////////////////////////////////////////////////////////////////
