/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "MultiParallel.hpp"
#include "FatalError.hpp"

////////////////////////////////////////////////////////////////////

void MultiParallel::constructThreads(int numThreads)
{
    // Remember the number of threads
    _numThreads = numThreads;

    // Launch the child threads in a critical section
    {
        std::unique_lock<std::mutex> lock(_mutex);
        _active.assign(_numThreads, 1);
        for (int index = 0; index != _numThreads; ++index)
        {
            _threads.push_back(std::thread(&MultiParallel::run, this, index));
        }
    }

    // Wait until all child threads are ready
    waitForThreads();
}

////////////////////////////////////////////////////////////////////

void MultiParallel::destroyThreads()
{
    // Ask the child threads to exit in a critical section
    {
        std::unique_lock<std::mutex> lock(_mutex);
        _terminate = true;
        _conditionChildren.notify_all();
    }

    // Wait for them to do so
    for (auto& thread : _threads) thread.join();
}

////////////////////////////////////////////////////////////////////

void MultiParallel::activateThreads()
{
    // Initialize shared data members and activate threads in a critical section
    std::unique_lock<std::mutex> lock(_mutex);
    _active.assign(_numThreads, 1);
    _exception = nullptr;
    _failed = false;
    _conditionChildren.notify_all();
}

////////////////////////////////////////////////////////////////////

void MultiParallel::waitForThreads()
{
    // Wait until all parallel threads are inactive
    {
        std::unique_lock<std::mutex> lock(_mutex);
        while (threadsActive()) _conditionParent.wait(lock);
    }

    // Pass on the exception, if any
    if (_exception) std::rethrow_exception(_exception);
}

////////////////////////////////////////////////////////////////////

void MultiParallel::run(int threadIndex)
{
    while (true)
    {
        // Wait for new work in a critical section
        {
            std::unique_lock<std::mutex> lock(_mutex);

            // Indicate that this thread is no longer doing work
            _active[threadIndex] = 0;

            // Tell the main thread when all parallel threads are inactive
            if (!threadsActive()) _conditionParent.notify_all();

            // Wait for new work or for a termination request
            while (!_terminate && !_active[threadIndex]) _conditionChildren.wait(lock);

            // Exit upon a termination request (don't bother with _active; it's no longer used)
            if (_terminate) return;
        }

        // Do work as long as some is available for this cycle, and handle exceptions
        try
        {
            while (!_terminate && !_failed && doSomeWork(threadIndex))

                ;
        }
        catch (const FatalError&)
        {
            reportException(std::current_exception());
        }
        catch (const std::exception&)
        {
            reportException(std::current_exception());
        }
        catch (...)
        {
            // Replace an exception of any other type, because it would not be caught at the top level
            reportException(std::make_exception_ptr(FATALERROR("Exception of unknown type in a parallel thread")));
        }
    }
}

////////////////////////////////////////////////////////////////////

bool MultiParallel::threadsActive() const
{
    // Check for active threads
    return std::any_of(_active.cbegin(), _active.cend(), [](char flag) { return flag != 0; });
}

////////////////////////////////////////////////////////////////////

void MultiParallel::reportException(const std::exception_ptr& exception)
{
    // Need to lock, in case multiple threads throw simultaneously
    std::unique_lock<std::mutex> lock(_mutex);
    if (!_exception)  // only store the first exception thrown
    {
        _exception = exception;

        // Make the other threads stop doing work; they must not exit, because the parent thread waits
        // until each of them has become inactive
        _failed = true;
    }
}

////////////////////////////////////////////////////////////////////
